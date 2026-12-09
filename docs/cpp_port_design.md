# nozzle_2d C++ 重写：架构设计文档

> 状态：草案 v0.1（仅设计，无代码）
>
> 适用范围：`src/solver`、`src/mesh`、`src/sod` 全部 Fortran 代码的 C++ 重写
>
> 目标读者：参与移植的开发者，以及需要审阅数值等价性的使用者

---

## 0. 速览

| 决策 | 内容 | 影响 |
| --- | --- | --- |
| 重写方式 | 冻结 Fortran 为参考实现，分 P0–P4 阶段重写，每阶段有验收门 | 避免"大爆炸"无法归因 |
| 状态管理 | 全部状态收进 `Simulation`，取消模块级全局变量 | 可测试、可并行、可多实例 |
| 通量组织 | 单元基 → **面基**：每个内部面只算一次 | 单线程 1.5–1.8× |
| 数据布局 | AoS（352 B/单元）→ **SoA** 分量连续 + 几何量拆开 | 带宽利用率 9% → 60%+ |
| 物性分发 | `template<ThermoModel>` 编译期分发，`variant` 只在入口 | 内层零间接开销 |
| 计算复用 | 每步缓存原始量、每单元算一次梯度、几何量预计算 | 去掉 15–25 次/单元的重复物性反查 |
| 1D/2D | Sod 与喷管共用一套 Roe/MUSCL/限制器 | 消除约 300 行重复 |
| 工程化 | 单二进制 + 子命令、TOML、`Result<T>`、退出码、CTest + 三平台 CI | 使自动化验证成为可能 |
| **方案可插拔** | 策略 concept + `Scheme` 组合 + 注册表；内层模板、外层变体 | 换 Riemann/限制器/时间推进 = 1 个新文件 + 1 行注册（§5.8） |
| **并行可替换** | `exec::Context` + `parallel_for` + `Reducer` + `HaloExchange` 四个 seam；OpenMP 只是首个后端 | 后续 TBB/MPI/GPU 不改数值代码（§5.9、§10） |

> 后两项是为"后续试验其它格式"和"并行加速研究"预留的**接缝（seam）**，不是完整实现。接缝的边界在 §5.8/§5.9 里逐条写清，包括**哪些东西刻意不抽象**（§10.3）。

**关键前置发现（阻塞 P0，见 §14 ADR-2 与 §13）**：

1. 工作区 `data/input/solver.conf` 的 `viscosity sun` 不是合法值，会被静默当作"关闭黏性"，而注释写的是 Sutherland。现有 `data/output/*.sutherland` 产物的物理标签因此不可信。
2. `docs/sod_validation.md` §7.3 声称 2D 代码用非标准 Roe 平均密度 `((√ρL+√ρR)/2)²`，但 2D 代码自首个提交起一直用标准形式 `√(ρLρR)`；非标准形式只存在于 1D 验证程序。

**工作量**：约 20–26 人日（§13，含方案接缝与并行接缝），可两人并行。

---

## 目录

1. [目的、范围与非目标](#1-目的范围与非目标)
2. [设计原则](#2-设计原则)
3. [分层与依赖图](#3-分层与依赖图)
4. [目录与构建布局](#4-目录与构建布局)
5. [核心接口签名](#5-核心接口签名)
6. [数据布局与内存模型](#6-数据布局与内存模型)
7. [单步计算流程](#7-单步计算流程)
8. [配置与命令行](#8-配置与命令行)
9. [错误处理、日志与可诊断性](#9-错误处理日志与可诊断性)
10. [并行与性能：从接口到后端的路线](#10-并行与性能从接口到后端的路线)
11. [测试与验证策略](#11-测试与验证策略)
12. [Fortran → C++ 迁移映射](#12-fortran--c-迁移映射)
13. [分阶段落地计划](#13-分阶段落地计划)
14. [待决策项（ADR）](#14-待决策项adr)
15. [风险与对策](#15-风险与对策)
16. [附录：术语与参考](#16-附录术语与参考)

---

## 1. 目的、范围与非目标

### 1.1 背景

现有实现为 Fortran 2003 + fpm，共 21 个源文件、约 4,100 行，分三个可执行程序：

- `nozzle_2d_mesh`：喷管型面样条 + 代数初值 + Hilgenstock 椭圆修正，输出 VTK/PLOT3D；
- `nozzle_2d_solver`：二维轴对称 RANS（层流）求解器，Roe + MUSCL + LU-SGS，变比热物性表；
- `sod1d`：一维 Sod 验证程序，自带一套 Roe/MUSCL 与精确解。

计算规模：默认网格 1111 × 200 节点 → **1110 × 199 ≈ 22.1 万个单元**，`max_steps = 3000`。这个规模足以让结构问题（AoS 跨步访问、通量重复计算、物性反查）在运行时间上直接体现出来，但还小到"重写可控"。

### 1.2 目标

1. **语义等价**：同一网格、同一配置、同样步数下，流场与 Fortran 版本相对偏差 ≤ 1e-12（可达）；重构顺序改变后放宽到 1e-10。
2. **可测试**：任一模块可脱离全局状态单测；核心数值内核允许构造小网格做白盒测试。
3. **可并行**：面/单元循环可安全 OpenMP 化，无需全局锁。
4. **可诊断**：错误可传播、退出码可用、日志可分级、诊断计数器可查询（熵修正触发次数、物性表截断次数）。
5. **可移植**：MSVC / GCC / Clang 三平台，无平台相关代码。

### 1.3 非目标（本轮明确不做）

- **不改数值格式**。Roe、MUSCL/Barth-Jespersen、LU-SGS、黏性中心差分的公式在 P2/P3 阶段逐项等价移植。格式改进（见 §14）放在 P4 之后、有独立 ADR 时再做。
- 不做并行分区/MPI。目标上限是单机 OpenMP。
- 不做非结构网格。网格仍是逻辑矩形（structured, 1-block）。
- 不追求"Fortran 与 C++ 双实现长期共存"。达成 parity 后 Fortran 代码冻结归档。

### 1.4 术语

| 术语 | 含义 |
| --- | --- |
| cell / 单元 | 有限体积的控制体，`Grid` 的索引单位 |
| face / 面 | 单元之间或单元与边界之间的交界面，通量计算单位 |
| 面基（face-based） | 通量按面计算一次，再散射到两侧单元 |
| 单元基（cell-based） | 通量按"单元 × 4 边"计算，同一内部面被算两次（现状） |
| SoA | Structure of Arrays，分量各自连续存储 |
| ghost / 面状态 | 边界面另一侧的状态，由边界条件构造。**本项目不使用 ghost 单元**，而是用边界面状态数组（§5.6.1、ADR-12） |

---

## 2. 设计原则

以下 9 条是评审代码时的硬约束，违反即拒绝合并。

**P1 无全局可变状态。** 所有状态由 `Simulation` 持有，以参数或成员形式传递。禁止出现 C++ 版的 `meshes(:,:)`、`total_x`、`res_l2`、`conv_norm`。理由：现有模块级变量使测试、多实例、并行全部不可行，是本次重写的首要动因。

**P2 单向依赖。** 依赖图（§3）只有向上箭头，不允许环。特别地：`discretization` 不得包含 `io` 或 `solver`；`solver` 不得包含 `io`（输出通过返回值交给上层）。

**P3 数据与算法分离。** `Grid` / `Fields` 是纯数据（无虚函数、无计算逻辑）；算法是自由函数模板，输入输出全是 `const&` / `span`。这样内核可以在测试里喂假数据。

**P4 面基残差。** 每个内部面只计算一次通量，pass 1 写 `flux[face]`，pass 2 按单元累加。这是本次重写收益最大的结构性改动，同时消除"左右两侧通量不一致"的隐患。

**P5 静态组合，动态分派在外层。** 数值方案（物性、Riemann、重构、限制器、黏性、时间推进）以模板/策略组合，内层内核完全静态、可内联；运行期选择只允许出现在**循环外层**（`std::visit` 提到循环外，或每步一次虚调用），不得进入单元/面循环体。这是"可插拔"与"高性能"同时成立的前提（§5.8）。

**P6 错误可传播。** 库代码不 `abort`、不 `error stop`、不静默继续。返回 `Result<T>`；只有 `main` 决定退出码。理由：现有 `print_error` 后继续计算，CI 无法发现失败。

**P7 可复现。** 固定编译选项与固定线程数下结果确定；回归测试用固定步长（禁用 CFL ramp）比较场，不比较残差历史。

**P8 扩展点即契约。** 每个可替换的数值方案对应一个 concept（§5.8）；新增方案只允许"新增类型 + 注册"，不允许修改内核、`Grid`、`Simulation`。注册表是唯一允许列举全部具体组合的地方，也是编译时间与二进制的唯一热点。

**P9 并行原语与数值代码分离。** 并行只通过 `exec` 层的 `Context` / `parallel_for` / `Reducer` / `HaloExchange` 四个接缝进入；数值内核不得出现 `#pragma omp`、线程、锁、原子操作（诊断计数器除外，且必须封装）。换后端只替换 `exec` 的实现文件（§5.9）。

---

## 3. 分层与依赖图

### 3.1 模块图

```mermaid
graph TD
    app["nozzle2d<br/>（app：CLI、子命令、bench / study）"]
    io["nozzle_io<br/>config 解析 · VTU · CSV · compare"]
    scheme["nozzle_scheme<br/>concepts · Scheme 组合 · 注册表 · Stepper"]
    solver["nozzle_solver<br/>Simulation · LuSgs · Convergence"]
    disc["nozzle_discretization<br/>gradient · limiter · riemann · viscous · residual · boundary"]
    mesh["nozzle_mesh<br/>Grid · generate · grid I/O"]
    thermo["nozzle_thermo<br/>ConstantCp · Table · Transport"]
    cfg["nozzle_config<br/>SolverConfig · SchemeConfig"]
    exec["nozzle_exec<br/>Context · parallel_for · Reducer · HaloExchange"]
    core["nozzle_core<br/>Result/Error · log · Vec2/Mat2 · Fields · Residual"]

    app --> scheme
    app --> io
    app --> mesh
    app --> thermo
    app --> exec
    scheme --> solver
    scheme --> cfg
    io --> cfg
    io --> mesh
    io --> thermo
    solver --> disc
    solver --> cfg
    solver --> exec
    disc --> mesh
    disc --> thermo
    disc --> cfg
    disc --> exec
    mesh --> cfg
    mesh --> core
    thermo --> cfg
    thermo --> core
    cfg --> core
    exec --> core
```

### 3.2 层规则

| 层 | 模块 | 允许依赖 | 禁止依赖 |
| --- | --- | --- | --- |
| L0 | `core` | 仅标准库 | 其他所有 |
| L0 | `exec` | `core` | 其他所有；**不认识 Grid，只接受下标区间** |
| L1 | `config` | `core` | 其他所有 |
| L1 | `thermo` | `core`, `config` | mesh / disc / solver / scheme / io |
| L1 | `mesh` | `core`, `config` | thermo / disc / solver / scheme / io / **exec**（网格生成刻意串行） |
| L2 | `discretization` | `core`, `config`, `mesh`, `thermo`, `exec` | solver / scheme / io |
| L3 | `solver` | `core`, `config`, `mesh`, `thermo`, `discretization`, `exec` | scheme / io |
| L4 | `scheme` | `core`, `config`, `solver` | io / apps |
| L5 | `io` | `core`, `config`, `mesh`, `thermo` | disc / solver / scheme |
| L6 | `apps/nozzle2d` | 全部 | — |

> 为什么 `io` 在 `solver` 之上而不是之下：`Simulation::advance()` 返回 `StepReport`（纯数据），由 app 交给 `io` 写收敛 CSV。这样 solver 不依赖任何输出格式，测试里可以只调用 `advance()` 而不产生文件。
>
> 为什么 `scheme` 单独成层：它是唯一知道"有哪些具体组合"的模块（§5.8）。把它从 `solver` 里拆出去，才能做到"加一个 HLLC 只碰 `discretization` + `scheme`，不动 `solver`"，也才能让 `solver` 保持模板化、零实例化负担。

### 3.3 关键边界

- `discretization` 不知道"喷管"这个概念。它只认识 `Grid` + `Fields` + `Thermo` + 边界 patch 的 kind。物理算例（喷管、Sod）在 app 层组装。
- `mesh` 不知道流场。网格生成器输出 `Grid`，求解器读 `Grid`。**两者不再通过 VTK ASCII 文件传数据**（现状是：`load_vtk_mesh_point` 靠"前 4 行无关"+ `read(11,*) space, total_x, total_y, empty` 解析，是脆弱点）。
- `sod1d` 不是独立程序，是 `nozzle2d sod` 子命令。1D 网格在 `mesh` 层由 `make_cartesian_1d(nx)` 生成，`ny = 1`，走同一套 `discretization` 内核。
- `discretization` 只认识 concept（`RiemannFlux`、`Reconstruction`、…），**不认识具体类型名**；具体类型名单只出现在 `scheme` 层。
- `exec` 不认识 `Grid`/`Fields`，只接受 `(int begin, int end)` 与函数对象。这条是并行后端可替换的前提：换成 TBB、线程池或 GPU 启动器时，后端不需要理解任何物理语义。

---

## 4. 目录与构建布局

### 4.1 目标目录树

```
nozzle_2d/
├── CMakeLists.txt
├── CMakePresets.json
├── cmake/CompilerWarnings.cmake
├── include/nozzle/
│   ├── core/
│   │   ├── error.hpp          Result<T>, Error, Errc
│   │   ├── log.hpp            log::info/warn/error，分级 + 可选 ANSI 色
│   │   ├── vec.hpp            Vec2, Mat2, dot, cross
│   │   ├── types.hpp          CellId, FaceId, State<N>, Flux<N>
│   │   ├── fields.hpp         Fields<N>（SoA）
│   │   └── residual.hpp       Residual, ReferenceState
│   ├── config/
│   │   └── config.hpp         SolverConfig, ThermoConfig, ViscousConfig, ControlConfig
│   ├── thermo/
│   │   ├── model.hpp          ThermoModel concept, Prim
│   │   ├── constant.hpp       ConstantCpThermo
│   │   ├── table.hpp          Table1D, TableThermo
│   │   └── transport.hpp      TransportModel（const / Sutherland / table）
│   ├── mesh/
│   │   ├── grid.hpp           Grid, Face, BoundaryPatch, BoundaryKind
│   │   ├── generate.hpp       MeshGenerator（样条 + 代数 + Hilgenstock）
│   │   └── grid_io.hpp        load/save 二进制网格
│   ├── exec/                  ← 并行接缝（不认识 Grid）
│   │   ├── context.hpp        Context, Backend
│   │   ├── parallel_for.hpp   循环原语：Serial / OpenMP（header-only 模板）
│   │   ├── reduce.hpp         Reducer（固定分块树归约，保证可复现）
│   │   └── halo.hpp           HaloExchange 接口 + NullHaloExchange
│   ├── discretization/        ← 只认识 concept，不认识具体方案名
│   │   ├── concepts.hpp       RiemannFlux / Reconstruction / GradientLimiter / ViscousOperator
│   │   ├── gradient.hpp       compute_cell_gradients
│   │   ├── riemann/
│   │   │   ├── roe.hpp        RoeRiemann<Thermo>
│   │   │   ├── entropy_fix.hpp Harten-Hyman
│   │   │   └── hllc.hpp       （示例：新增方案只加一个文件，见 §5.8）
│   │   ├── recon/
│   │   │   ├── muscl.hpp      MusclRecon
│   │   │   └── limiter.hpp    None / BarthJespersen / Venkatakrishnan
│   │   ├── viscous.hpp        ViscousFields, prepare, viscous_flux, source
│   │   ├── boundary.hpp       patch 策略：axis / wall / inlet / outlet
│   │   └── residual.hpp       assemble_residual, assemble_face_fluxes
│   ├── solver/
│   │   ├── lusgs.hpp          LuSgs（实现 TimeIntegrator）
│   │   ├── convergence.hpp    ConvergenceMonitor, CflRamp
│   │   └── simulation.hpp     Simulation<Scheme>, StepReport
│   ├── scheme/                ← 唯一知道"有哪些组合"的地方
│   │   ├── scheme.hpp         Scheme<Th, Ri, Rec, Lim, Vis, Ti>
│   │   ├── registry.hpp       名称 → 组合；make_stepper()
│   │   └── instantiate.hpp    显式实例化清单（唯一编译热点）
│   └── io/
│       ├── config_io.hpp      parse_config(path) -> Result<SolverConfig>
│       ├── vtk.hpp            write_vtu / write_legacy_vtk
│       ├── csv.hpp            write_flow_csv, write_convergence_row
│       └── compare.hpp        compare_fields（回归工具）
├── src/                       与 include 一一对应的 .cpp（只放非模板实现）
├── apps/
│   └── nozzle2d.cpp           子命令分发：mesh / solve / sod / study / bench / compare
├── tests/
│   ├── unit/                  thermo / riemann / limiter / table / grid
│   ├── scheme/                方案一致性测试（遍历注册表，加方案自动覆盖）
│   ├── regression/            sod, nozzle, viscous（黄金数据驱动）
│   └── data/                  小样本黄金文件（二进制）
├── legacy/                    Fortran 代码归档（只读，含构建说明）
└── docs/
```

### 4.2 CMake 目标

```cmake
# 除 core / exec 外均为静态库；core、exec 是纯头文件模板
add_library(nozzle_core   INTERFACE)
add_library(nozzle_exec   INTERFACE)      # 后端仍全在头文件里；换成 GPU/TBB 时改这一行
add_library(nozzle_config STATIC)
add_library(nozzle_thermo STATIC)
add_library(nozzle_mesh   STATIC)
add_library(nozzle_disc   STATIC)
add_library(nozzle_solver STATIC)
add_library(nozzle_scheme STATIC)         # 编译热点：显式实例化全部在这里
add_library(nozzle_io     STATIC)
add_executable(nozzle2d apps/nozzle2d.cpp)

find_package(OpenMP)                      # 只在 exec 这一处挂并行运行时
target_link_libraries(nozzle_exec INTERFACE OpenMP::OpenMP_CXX)   # 可选

target_link_libraries(nozzle_config PUBLIC nozzle_core)
target_link_libraries(nozzle_thermo PUBLIC nozzle_core nozzle_config)
target_link_libraries(nozzle_mesh   PUBLIC nozzle_core nozzle_config)   # 不链 thermo / exec
target_link_libraries(nozzle_disc   PUBLIC nozzle_core nozzle_mesh nozzle_thermo nozzle_config nozzle_exec)
target_link_libraries(nozzle_solver PUBLIC nozzle_disc nozzle_exec)
target_link_libraries(nozzle_scheme PUBLIC nozzle_solver nozzle_config)
target_link_libraries(nozzle_io     PUBLIC nozzle_core nozzle_config nozzle_mesh nozzle_thermo)
target_link_libraries(nozzle2d      PRIVATE nozzle_scheme nozzle_io nozzle_mesh nozzle_thermo nozzle_exec)
```

链接关系即依赖图的编译期强制版本：`nozzle_disc` 拿不到 `nozzle_io`，违反 P2 会直接链接失败；`nozzle_solver` 拿不到 `nozzle_scheme`，所以内核代码里不可能出现具体方案名（P8）。

> **并行运行时只允许从 `exec` 一个入口进入。** 后续加 TBB 就是 `add_library(nozzle_exec_tbb STATIC)` + 一个 `FindTBB`，把 `nozzle_exec` 从 INTERFACE 换成 STATIC 并在内部选后端；其他 8 个库一行不改。这是"并行研究"能低成本试不同后端的关键——不是抽象出万能接口，而是把**变化点收敛到单个可替换的编译单元**。

### 4.3 编译选项

| 用途 | MSVC | GCC/Clang |
| --- | --- | --- |
| 警告 | `/W4 /permissive-` | `-Wall -Wextra -Wpedantic -Wshadow -Wconversion` |
| 优化 | `/O2 /fp:precise` | `-O3 -fno-math-errno` |
| 回归构建 | 同上 + `/fp:strict` | 同上 + `-ffp-contract=off` |
| 调试 | `/Od /Zi` | `-O1 -g -fsanitize=address,undefined` |
| 浮点陷阱 | — | `-ffpe-trap=invalid,zero,overflow`（仅 debug preset） |

**回归 preset 必须关掉 FMA 合并**（`/fp:strict`、`-ffp-contract=off`），否则同一个表达式在不同编译器/CPU 上结果不同，1e-12 的对比无法进行。生产 preset 可以开。

### 4.4 依赖

- 唯一第三方依赖：**TOML 解析器**（推荐 `toml++`，header-only，或 200 行手写 kv 解析器，见 ADR-5）。
- **删除 BLAS/LAPACK**。现有代码只用手写 2×2 求逆和 2×2 `matmul`，没有真正的 BLAS 调用，链库纯属负担。
- 不引 Eigen。2×2/4×4 用 `Vec2`/`Mat2`/`std::array` 足够，且能保证内联。

---

## 5. 核心接口签名

以下签名是设计契约。P1 阶段先落地接口 + 空实现，再填内核。

### 5.1 core

```cpp
// core/types.hpp
namespace nozzle {

using CellId = std::int32_t;
using FaceId = std::int32_t;
inline constexpr CellId kInvalidCell = -1;

template <std::size_t N> using State = std::array<double, N>;
template <std::size_t N> using Flux  = std::array<double, N>;

// 索引约定：idx = y * nx + x，x 连续（见 ADR-1）
[[nodiscard]] constexpr CellId cell_index(int nx, int x, int y) noexcept { return y * nx + x; }

} // namespace nozzle
```

```cpp
// core/error.hpp
namespace nozzle {

enum class Errc { io, parse, dimension, physics, config, unimplemented, invalid_argument };

struct Error {
    Errc code;
    std::string message;
    std::source_location where = std::source_location::current();
};

template <class T> using Result = std::expected<T, Error>;
template <> struct Result<void> { /* std::expected<void, Error> */ };

[[nodiscard]] std::string_view to_string(Errc) noexcept;

} // namespace nozzle
```

```cpp
// core/vec.hpp
namespace nozzle {

struct Vec2 { double x = 0.0, y = 0.0; };

[[nodiscard]] constexpr Vec2   operator+(Vec2 a, Vec2 b) noexcept;
[[nodiscard]] constexpr Vec2   operator-(Vec2 a, Vec2 b) noexcept;
[[nodiscard]] constexpr Vec2   operator*(double s, Vec2 a) noexcept;
[[nodiscard]] constexpr double dot(Vec2 a, Vec2 b) noexcept;
[[nodiscard]] constexpr double cross(Vec2 a, Vec2 b) noexcept;
[[nodiscard]] constexpr double norm(Vec2 a) noexcept;
[[nodiscard]] Vec2 normalized(Vec2 a) noexcept;        // 零向量返回 (0,0)

// 行主序 [[a,b],[c,d]]
struct Mat2 { double a = 0, b = 0, c = 0, d = 0; };
[[nodiscard]] Mat2 inverse(Mat2 m) noexcept;           // det 过小返回零矩阵
[[nodiscard]] Vec2 apply(Mat2 m, Vec2 v) noexcept;

// 外法向 = 切向旋转 -90°：与 Fortran 的 rot_mat = [0,-1; 1,0] 等价
[[nodiscard]] constexpr Vec2 outward_normal(Vec2 tangent) noexcept;

} // namespace nozzle
```

```cpp
// core/log.hpp
namespace nozzle::log {

enum class Level { trace, debug, info, warn, error };

void set_level(Level) noexcept;
void set_color(bool) noexcept;                 // 非 TTY 时关闭，默认自动判断
void set_stream(std::FILE*) noexcept;          // 测试可捕获

void write(Level, std::string_view) noexcept;  // 底层
template <class... A>
void infof(std::format_string<A...> fmt, A&&... args) noexcept;
template <class... A>
void warnf(std::format_string<A...> fmt, A&&... args) noexcept;
template <class... A>
void errorf(std::format_string<A...> fmt, A&&... args) noexcept;

} // namespace nozzle::log
```

> 替代 `print_info` / `print_log` / `print_error`（[solver_general.f90:195-213](../src/solver/solver_general.f90#L195-L213)）。现有实现在非 TTY 环境也会写 ANSI 转义序列，重定向到文件时是脏数据；新实现自动关闭。

### 5.2 config

```cpp
// config/config.hpp  —— 纯数据，无解析逻辑（解析在 io）
namespace nozzle::config {

struct GasConfig {
    double R      = 409.56;
    double pc     = 4.0e6;
    double Tc     = 3400.0;
    double pa     = 101325.0;
    double L_ref  = 1.0;            // 米
};

struct ThermoConfig {
    enum class Model { Constant, Table };
    Model  model        = Model::Table;
    double gamma        = 1.16;
    double gamma_init   = 1.16;
    std::filesystem::path table_dir{"./data/input"};
    std::filesystem::path mu_table{"transportData_fr_mu.txt"};
    std::filesystem::path cp_table{"transportData_fr_cp.txt"};
    std::filesystem::path gamma_table{"transportData_fr_gamma.txt"};
    enum class Interp { Linear, LogLog };
    Interp mu_interp    = Interp::LogLog;
};

struct ViscousConfig {
    enum class Model { Off, Const, Sutherland, Table };
    enum class Wall  { NoSlip, Slip };
    Model  model        = Model::Off;
    Wall   wall         = Wall::NoSlip;
    double mu           = 1.0e-4;
    double reynolds     = 0.0;       // > 0 且 model == Const 时覆盖 mu
    double prandtl      = 0.72;
    double wall_temp    = -1.0;      // <= 0 表示绝热
    double sutherland_mu0 = 1.716e-5;
    double sutherland_T0  = 273.15;
    double sutherland_S   = 110.4;
};

struct InitialConfig {
    bool wall_tangent        = true;
    bool radial_equilibrium  = false;
};

struct ControlConfig {
    double cfl            = 0.5;
    double cfl_max        = 5.0;
    double cfl_ramp       = 0.02;
    int    max_steps      = 3000;
    double eps_abs        = 1.0e-3;
    int    consecutive    = 20;
    enum class Norm { Max, L2 };
    Norm   norm           = Norm::L2;
};

struct SolverConfig {
    GasConfig gas;
    ThermoConfig thermo;
    ViscousConfig viscous;
    InitialConfig initial;
    ControlConfig control;
};

} // namespace nozzle::config
```

> **一处刻意的语义修正**：现有 `R`、`pc`、`Tc` 是 `parameter`（编译期常量），`pa` 却可由配置覆盖（[solver_general.f90:10-14](../src/solver/solver_general.f90#L10-L14)），不对称。新版全部进 `GasConfig`，默认值等于现有常量，所以行为不变。

### 5.3 fields

```cpp
// core/fields.hpp
namespace nozzle {

template <std::size_t N>
class Fields {
public:
    Fields() = default;
    Fields(int nx, int ny) : nx_(nx), ny_(ny) {
        for (auto& c : q_) c.assign(static_cast<std::size_t>(nx) * ny, 0.0);
    }

    [[nodiscard]] int nx() const noexcept { return nx_; }
    [[nodiscard]] int ny() const noexcept { return ny_; }
    [[nodiscard]] int size() const noexcept { return nx_ * ny_; }

    [[nodiscard]] std::span<double>       comp(std::size_t c) noexcept       { return q_[c]; }
    [[nodiscard]] std::span<const double> comp(std::size_t c) const noexcept { return q_[c]; }
    [[nodiscard]] double*       data(std::size_t c) noexcept       { return q_[c].data(); }
    [[nodiscard]] const double* data(std::size_t c) const noexcept { return q_[c].data(); }

    [[nodiscard]] State<N> at(CellId i) const noexcept;   // gather
    void set(CellId i, const State<N>& s) noexcept;       // scatter

private:
    int nx_ = 0, ny_ = 0;
    std::array<std::vector<double>, N> q_;   // 分量连续：q_[c][y*nx + x]
};

} // namespace nozzle
```

### 5.4 mesh

```cpp
// mesh/grid.hpp
namespace nozzle {

enum class BoundaryKind : std::uint8_t { Axis, Wall, Inlet, Outlet };

// 与 Fortran 的 nb(2,4) 一一对应：e = 1..4 → dir = 0..3
// dir 0: -y(南/轴)  1: +x(东/出口)  2: +y(北/壁)  3: -x(西/入口)
enum class FaceDir : std::uint8_t { South = 0, East = 1, North = 2, West = 3 };

struct Face {
    CellId  owner    = kInvalidCell;
    CellId  neighbor = kInvalidCell;      // 边界面为 kInvalidCell
    std::int8_t dir  = 0;                 // FaceDir
    Vec2    normal{};                     // 单位外法向，指向 owner 外侧
    double  len      = 0.0;               // 边长 |e|
    double  radius   = 0.0;               // 面中点 r，轴对称面积权重
    double  area     = 0.0;               // = radius * len（楔形实际面积）
    double  dn       = 0.0;               // dot(面中心 - 单元中心, normal)
    Vec2    center_rel{};                 // 面中心 - owner 中心（黏性梯度用）
};

struct BoundaryPatch {
    BoundaryKind kind   = BoundaryKind::Wall;
    std::string  name;                    // "axis" / "wall" / "inlet" / "outlet"
    std::vector<FaceId> faces;
};

class Grid {
public:
    // 构造后只读
    [[nodiscard]] static Grid from_nodes(std::span<const Vec2> nodes, int nnode_x, int nnode_y);

    [[nodiscard]] int nx() const noexcept;
    [[nodiscard]] int ny() const noexcept;
    [[nodiscard]] int ncell() const noexcept;
    [[nodiscard]] int nface() const noexcept;              // 含边界面
    [[nodiscard]] int nface_interior() const noexcept;
    [[nodiscard]] CellId index(int x, int y) const noexcept { return y * nx_ + x; }

    [[nodiscard]] std::span<const Face>        faces() const noexcept;
    [[nodiscard]] std::span<const BoundaryPatch> patches() const noexcept;
    [[nodiscard]] std::array<FaceId, 4> cell_faces(CellId) const noexcept;

    // 几何量（与 Fortran QuadMesh 字段一一对应）
    [[nodiscard]] std::span<const Vec2>   cell_center() const noexcept;
    [[nodiscard]] std::span<const double> cell_area() const noexcept;
    [[nodiscard]] std::span<const double> cell_radius() const noexcept;  // center(2)
    [[nodiscard]] std::span<const double> cell_h_min() const noexcept;   // min(c_to_edge)
    [[nodiscard]] std::span<const Mat2>   cell_lsq_inverse() const noexcept; // Minv

    // 一致性自检（P1 验收用）
    [[nodiscard]] Result<void> validate(double rel_tol = 1e-12) const;

private:
    int nx_ = 0, ny_ = 0;
    std::vector<Vec2>   cell_center_;
    std::vector<double> cell_area_, cell_radius_, cell_h_min_;
    std::vector<Mat2>   minv_;
    std::vector<Face>   faces_;
    std::vector<FaceId> cell_faces_;      // 4 * ncell
    std::vector<BoundaryPatch> patches_;
};

} // namespace nozzle
```

要点：

- `Grid` 一次性构造全部几何量，之后**只读**。现有代码在 `load_mesh` 里构造、在 `lusgs_assemble` 里反复读取 `meshes(x,y)%center`，还顺手把 `total_x/total_y` 从"节点数"改成"单元数"（[solver_general.f90:175-176](../src/solver/solver_general.f90#L175-L176)）——这种同名不同义在 C++ 里用 `nnode_*` / `nx()` 两个名字彻底分开。
- `Face::radius` 就是 `r_edge`，`Face::area` 就是 `r_edge * edge_len`（现有代码在每个通量调用里现算，[solver_lusgs.f90:93](../src/solver/solver_lusgs.f90#L93)），预计算后每步省两次乘法 × 4 面 × 22 万单元。
- `Grid::validate()` 在 P1 阶段用来对拍 Fortran：面积、法向、`Minv`、`center`、`h_min` 全部逐项比较。

```cpp
// mesh/generate.hpp
namespace nozzle::mesh {

struct GeneratorConfig {           // 对应 data/input/nozzle.conf
    double LL = 0.0, LR = 0.0, omega = 0.8, sigma = 1.0;
    int    nL = 0, nR = 0, nY = 0, ni = 0;
    double ortho_limit_deg = 12.0;
};

struct Profile {
    std::vector<Vec2> points;      // 型面设计点，x 严格递增
};

// 三次样条（自然边界 + Thomas 求解），对应 mesh_spline3
class Spline1D {
public:
    static Result<Spline1D> from_points(std::span<const Vec2>);
    [[nodiscard]] double operator()(double x) const noexcept;   // 域外按端点截断
};

// 完整网格生成：样条 → 代数初值 → Hilgenstock 椭圆修正
[[nodiscard]] Result<Grid> generate(const Profile&, const GeneratorConfig&,
                                    Grid* algebraic_only = nullptr);

} // namespace nozzle::mesh
```

> `algebraic_only` 对应现有流程里 `mesh_init` 之后立刻导出 `mesh_no_fix.vtk` 的行为，方便对比"修正前/修正后"。

### 5.5 thermo

```cpp
// thermo/model.hpp
namespace nozzle {

struct Prim {
    double rho = 0.0, u = 0.0, v = 0.0;
    double p = 0.0, T = 0.0, a = 0.0, H = 0.0;
};

template <class T>
concept ThermoModel = requires(const T& th, double t) {
    { th.cp(t) }                           -> std::convertible_to<double>;
    { th.cv(t) }                           -> std::convertible_to<double>;
    { th.gamma(t) }                        -> std::convertible_to<double>;  // 声速用
    { th.gamma_cv(t) }                     -> std::convertible_to<double>;  // cp/cv，雅可比用
    { th.energy(t) }                       -> std::convertible_to<double>;  // e(T)
    { th.enthalpy(t) }                     -> std::convertible_to<double>;  // h(T)
    { th.sound_speed(t) }                  -> std::convertible_to<double>;  // a(T)
    { th.temperature_from_energy(t) }      -> std::convertible_to<double>;  // T(e)
    { th.temperature_from_enthalpy(t) }    -> std::convertible_to<double>;  // T(h)
    { th.clamp_temperature(t) }            -> std::convertible_to<double>;
};

} // namespace nozzle
```

```cpp
// thermo/constant.hpp
namespace nozzle {

class ConstantCpThermo {
public:
    ConstantCpThermo(double R, double gamma);
    [[nodiscard]] double cp(double) const noexcept;              // γR/(γ-1)
    [[nodiscard]] double cv(double) const noexcept;              // R/(γ-1)
    [[nodiscard]] double gamma(double) const noexcept;
    [[nodiscard]] double gamma_cv(double) const noexcept;
    [[nodiscard]] double energy(double T) const noexcept;        // cv·T
    [[nodiscard]] double enthalpy(double T) const noexcept;      // cp·T
    [[nodiscard]] double sound_speed(double T) const noexcept;   // sqrt(γRT)
    [[nodiscard]] double temperature_from_energy(double e) const noexcept;
    [[nodiscard]] double temperature_from_enthalpy(double h) const noexcept;
    [[nodiscard]] double clamp_temperature(double T) const noexcept;   // max(T,0)
private:
    double R_, gamma_;
};

} // namespace nozzle
```

```cpp
// thermo/table.hpp
namespace nozzle {

class Table1D {
public:
    enum class Interp { Linear, LogLog };

    [[nodiscard]] static Result<Table1D> load(const std::filesystem::path&,
                                              Interp, std::string_view label);

    [[nodiscard]] double eval(double x) const noexcept;     // 域外 clamp，并计数
    [[nodiscard]] double invert(double y) const noexcept;   // 单调反查
    [[nodiscard]] double xmin() const noexcept;
    [[nodiscard]] double xmax() const noexcept;
    [[nodiscard]] std::size_t node_count() const noexcept;
    [[nodiscard]] std::uint64_t clamp_count() const noexcept;

private:
    std::vector<double> x_, f_;
    Interp interp_ = Interp::Linear;
    std::string label_;
    mutable std::atomic<std::uint64_t> clamps_{0};   // 并行安全
};

class TableThermo {
public:
    [[nodiscard]] static Result<TableThermo> load(const config::ThermoConfig&);

    // 与 ConstantCpThermo 同名接口，满足 ThermoModel concept
    [[nodiscard]] double cp(double T) const noexcept    { return cp_.eval(T); }
    [[nodiscard]] double cv(double T) const noexcept    { return cp_.eval(T) - R_; }
    [[nodiscard]] double gamma(double T) const noexcept { return gam_.eval(T); }
    [[nodiscard]] double gamma_cv(double T) const noexcept;
    [[nodiscard]] double energy(double T) const noexcept;          // 区间内二次式
    [[nodiscard]] double enthalpy(double T) const noexcept;        // e + RT
    [[nodiscard]] double sound_speed(double T) const noexcept;
    [[nodiscard]] double temperature_from_energy(double e) const noexcept;
    [[nodiscard]] double temperature_from_enthalpy(double h) const noexcept;
    [[nodiscard]] double clamp_temperature(double T) const noexcept;

private:
    double R_ = 409.56;
    Table1D cp_, gam_;
    std::vector<double> e_node_, h_node_;    // 节点上的 e、h（由 cp 积分）
};

} // namespace nozzle
```

`TableThermo` 必须保持与 `solver_props` 完全相同的数值行为，包括：

- `cv = cp - R`，`gamma_cv = cp/(cp-R)`；
- `e(T)` 在区间内严格按 `e_i + cv_i·dT + 0.5·s·dT²` 求值（[solver_props.f90:331-344](../src/solver/solver_props.f90#L331-L344)）；
- `T(e)` 用数值稳定形式 `dT = 2dF/(f0 + sqrt(f0² + 2s·dF))`（[solver_props.f90:385-412](../src/solver/solver_props.f90#L385-L412)）；
- 表外按端点 clamp 并计数。

> P4 才允许换用单调三次 Hermite，且必须有 ADR。P2/P3 阶段等价优先。

```cpp
// thermo/transport.hpp
namespace nozzle {

class TransportModel {
public:
    explicit TransportModel(const config::ViscousConfig&);

    [[nodiscard]] bool enabled() const noexcept;
    [[nodiscard]] double mu(double T) const noexcept;      // const / Sutherland / table
    [[nodiscard]] double conductivity(double mu, double T, const auto& thermo) const noexcept;
    //                                                      k = mu·cp(T)/Pr

private:
    config::ViscousConfig cfg_;
    std::optional<Table1D> mu_table_;
};

} // namespace nozzle
```

### 5.6 discretization

```cpp
// discretization/gradient.hpp
namespace nozzle {

// 每步一次：4 分量最小二乘梯度，grad[c*ncell + cell]
void compute_cell_gradients(const Grid&, std::span<const double> u0,
                            std::span<const double> u1, std::span<const double> u2,
                            std::span<const double> u3, std::span<Vec2> grad);

} // namespace nozzle
```

```cpp
// discretization/limiter.hpp
namespace nozzle {

enum class Limiter { None, BarthJespersen };

// 对单元 gradient 逐分量施加限制器（就地）
void limit_gradients(const Grid&, std::span<const double> u0, std::span<const double> u1,
                     std::span<const double> u2, std::span<const double> u3,
                     std::span<Vec2> grad);

} // namespace nozzle
```

```cpp
// discretization/riemann.hpp
namespace nozzle {

enum class EntropyFix { None, HartenHyman /*, Harten */ };
enum class RoeDensity { Standard, Project };   // 见 ADR-2

struct RoeOptions {
    EntropyFix fix     = EntropyFix::HartenHyman;
    RoeDensity density = RoeDensity::Standard;
};

struct RoeDiagnostics {                       // 并行安全
    std::atomic<std::uint64_t> entropy_fixes{0};
};

template <ThermoModel Th>
[[nodiscard]] Flux<4> roe_flux(const Th&, const State<4>& left, const State<4>& right,
                               Vec2 normal, const RoeOptions&,
                               RoeDiagnostics* diag = nullptr) noexcept;

} // namespace nozzle
```

必须是 `noexcept` + 无状态 + 只读输入。这样它可以脱离求解器单测（例如 `U_L == U_R` 时通量应等于物理通量，这已经是 [sod.f90:722](../src/sod/sod.f90#L722) 的自检思路）。

```cpp
// discretization/boundary.hpp
namespace nozzle {

// 边界面另一侧的守恒量，按 FaceId 索引，只为边界面分配
// （约 1.1k 个面 × 32 B ≈ 36 KB，对比一圈 ghost 单元约 1.5 MB）
//
// 接缝在"取右状态"这个函数上，而不在数据结构上：
// 以后若要换成真正的 ghost cell 环，只换本类实现，面循环与所有内核不动（ADR-12）。
class BoundaryState {
public:
    void resize(const Grid&);

    // 每步一次。按 patch 分派（分派在 patch 循环外，与 §5.8.4 同一原则）
    template <ThermoModel Th>
    void fill(const Grid&, const Fields<4>&, const Th&, const config::SolverConfig&);

    [[nodiscard]] State<4> at(FaceId f) const noexcept;

private:
    std::vector<State<4>> state_;      // size = nface，只有边界面被填充
};

// 四个具名策略，逐一对应 solver_bc.f90 的四个 select case 分支
template <ThermoModel Th> void bc_axis  (const Grid&, const Fields<4>&, const Th&, const Face&, State<4>&);
template <ThermoModel Th> void bc_wall  (const Grid&, const Fields<4>&, const Th&, const Face&, State<4>&);
template <ThermoModel Th> void bc_inlet (const Grid&, const Fields<4>&, const Th&, const Face&, State<4>&);
template <ThermoModel Th> void bc_outlet(const Grid&, const Fields<4>&, const Th&, const Face&, State<4>&);

} // namespace nozzle
```

#### 5.6.1 边界处理：本项目没有 ghost cell，怎么结合

**先确认事实。** 现有实现确实没有 ghost cell 层，这是设计选择而不是遗漏：

| 证据 | 位置 |
| --- | --- |
| 单元容器只有 `total_x × total_y`，没有任何外围层 | [solver_general.f90:110](../src/solver/solver_general.f90#L110) |
| 边界靠"邻居索引越界"判断，而不是读 ghost 单元 | [solver_roe.f90:49-52](../src/solver/solver_roe.f90#L49-L52)、[solver_visc.f90:346](../src/solver/solver_visc.f90#L346) |
| 另一侧状态由 `bc_interpolat_face` 现场合成 | [solver_bc.f90:14-99](../src/solver/solver_bc.f90#L14-L99) |

**所以重构时不要"补上 ghost cell"**，而是沿用这个思路并把接缝抽干净。理由有三条：

1. **边界状态只被它自己那个面消费一次**。它不进入邻居的梯度、不进入限制器 stencil、不参与 LU-SGS 的邻接项。存在单元里（ghost 环）是把一次性数据放进了会被 stencil 扫到的位置——既浪费内存，又给"ghost 值意外参与内部重构"留了后门。
2. **面循环可以完全统一**。每个面都有左右状态，`neighbor == kInvalidCell` 只决定右状态从哪来，不再是"内部一套分支、边界一套分支"。
3. **能做到与 Fortran 逐位一致（parity）**，这是 P2/P3 验收的前提。真 ghost 环会改变边界面的重构与 LU-SGS 对角，parity 立刻断掉（见下面的三个陷阱）。

**三个必须写下来的 parity 陷阱。** 换成"面状态"结构时，这三处的行为必须原样保留，否则回归会莫名其妙地不过：

| 陷阱 | 现有行为 | 若改成 ghost 环会怎样 |
| --- | --- | --- |
| 边界面不重构 | 边界分支直接用单元中心值 `Ul = meshes(x,y)%U`（[solver_roe.f90:51](../src/solver/solver_roe.f90#L51)），**边界面是空间一阶** | ghost 值 + MUSCL 后边界面变二阶，壁面剪切与入口流量都会变 |
| LU-SGS 边界对角 | 边界面无邻居项，整块谱半径计入对角：`diag += S*spec`（[solver_lusgs.f90:116-122](../src/solver/solver_lusgs.f90#L116-L122)），内部面才是 `0.5*S*max(spec_i,spec_j)` | 有 ghost 邻居后自然变成 0.5 系数 + 真实邻接项，收敛路径改变（稳态解不变） |
| 残差统计域 | 只统计 `x>1 && x<total_x && y>1 && y<total_y` 的内部单元（[solver_lusgs.f90:146](../src/solver/solver_lusgs.f90#L146)） | ghost 环引入后通常统计全部单元，L2 残差量级与收敛判据阈值都要重标定 |

这三条不是"要不要保留老行为"的争论，而是**必须显式决定**。建议：P2/P3 一律保持现状（`BoundaryConfig::reconstruct = false`、边界对角全谱半径、残差域 = interior），把"边界面二阶重构"作为 P5 的独立实验，单独验证壁面剪切/热流/入流流量的变化。

**与 MPI 的分工（重要）。** 物理边界与分区边界是两件事，不要用同一套机制硬凑：

| | 物理边界 | 分区边界 |
| --- | --- | --- |
| 语义 | 对侧物理上不存在 | 对侧存在，但在别的进程 |
| 机制 | `BoundaryState`（边界面数组，每步 fill 一次） | `HaloExchange` + `DomainView`（单元 halo 环） |
| 数据形状 | 每边界面一个 `State<4>` | 每 halo 单元一个 `State<4>` |
| 何时引入 | P2 | 只有上 MPI 时 |
| 是否需要邻居项 | 不需要（边界条件直接闭合） | 需要（雅可比邻居项跨进程） |

也就是说：**做并行不需要 ghost cell 环**。OpenMP 共享内存下根本没有分区；将来上 MPI 时，halo 是"内部面"的延伸，与边界条件无关——那时新增一个 `HaloExchange` 实现即可，`BoundaryState` 一行不改。

**唯一的"以后可能要 ghost 环"的场景**：如果要换成真正的高阶边界处理（例如壁面用 ghost 值做高阶单侧重构）、或者引入重叠网格/浸入边界。那时 `BoundaryState` 的内部实现换成"读 ghost 单元"即可，`at(FaceId)` 的签名不变，调用方零改动——这就是把接缝放在函数而不是数据结构上的收益。

```cpp
// discretization/viscous.hpp
namespace nozzle {

struct ViscousFields {
    std::vector<double> rho, u, v, p, T;      // 单元中心原始量缓存
    std::vector<double> mu, k, tau_tt;
    std::vector<Vec2>   grad_u, grad_v, grad_T;
};

// 每步一次：填充上表（替代 visc_prepare）
template <ThermoModel Th>
void prepare_viscous(const Grid&, const Fields<4>&, const Th&, const TransportModel&,
                     ViscousFields&);

template <ThermoModel Th>
[[nodiscard]] Flux<4> viscous_flux(const Grid&, const Fields<4>&, const ViscousFields&,
                                   const Face&, const Th&, const TransportModel&,
                                   const config::ViscousConfig&) noexcept;

[[nodiscard]] State<4> viscous_source(const ViscousFields&, CellId) noexcept;

} // namespace nozzle
```

```cpp
// discretization/residual.hpp
namespace nozzle {

struct StepScratch {
    std::vector<double>       dt;        // 单元局部时间步长
    std::vector<double>       dt_face;   // 面黏性系数 S·ν/dn
    std::vector<double>       spec;      // 面谱半径
    std::vector<Flux<4>>      flux;      // 面通量（nface）
    std::vector<Vec2>         grad;      // 4·ncell
    std::vector<double>       prim;      // 原始量缓存（可选）
};

// pass 1：面通量。模板参数由 Scheme 提供（§5.8），此处只出现概念约束
template <class S>
void assemble_face_fluxes(const Grid&, const Fields<4>&, StepScratch&,
                          const typename S::Thermo&, const typename S::Riemann&,
                          const typename S::Recon&, const typename S::Viscous&,
                          RoeDiagnostics*);

// pass 2：单元散度 + 源项 + 残差统计
template <class S>
[[nodiscard]] Residual assemble_residual(const Grid&, const Fields<4>&,
                                         const typename S::Thermo&,
                                         const StepScratch&, ConvergenceMonitor&);

} // namespace nozzle
```

### 5.7 solver

```cpp
// solver/lusgs.hpp
namespace nozzle {

class LuSgs {                                   // 实现 TimeIntegrator（§5.8.1 concept 5）
public:
    void resize(const Grid&);

    template <ThermoModel Th>
    void assemble(const Grid&, const Fields<4>&, const Th&, const TransportModel&,
                  const config::ViscousConfig&, const StepScratch&, std::span<const Flux<4>>);

    void sweep();                                  // 前扫 + 后扫
    void update(Fields<4>&) const noexcept;        // 含正性保护 θ

private:
    std::vector<double> diag_;        // ncell
    std::vector<double> nu_;          // ncell，ν_eff
    std::vector<Flux<4>> du_;         // 4·ncell
    std::vector<Flux<4>> res_;        // 4·ncell
};

} // namespace nozzle
```

> `update()` 的 θ 限制必须与 [solver_lusgs.f90:217-249](../src/solver/solver_lusgs.f90#L217-L249) 完全一致，特别是 `dp` 的线性化形式（`dp = R T dρ + (R/cv)(dE − u d(ρu) − v d(ρv) − (e−|V|²/2)dρ)`）。这是唯一一处"看起来可以简化、但简化会改变收敛路径"的地方。

```cpp
// solver/convergence.hpp
namespace nozzle {

class CflRamp {
public:
    explicit CflRamp(const config::ControlConfig&);
    double next() noexcept;             // cfl = min(cfl_max, cfl + cfl_ramp)
};

class ConvergenceMonitor {
public:
    explicit ConvergenceMonitor(const config::ControlConfig&, const ReferenceState&);
    void begin_step() noexcept;                                  // 清零
    void accumulate(CellId, std::span<const double> sigma) noexcept;
    [[nodiscard]] Residual finish_step() noexcept;               // 归一化 + 位置
    [[nodiscard]] bool converged() noexcept;                     // 连续 consecutive 步
private:
    /* max / l2 / count / pos / streak */
};

} // namespace nozzle
```

```cpp
// solver/simulation.hpp
namespace nozzle {

struct StepReport {
    int      step      = 0;
    Residual max_res{};
    Residual l2_res{};
    double   cfl       = 0.0;
    bool     converged = false;
    bool     diverged  = false;   // 残差出现 NaN
    std::array<CellId, 4> max_pos{};   // 各分量最大残差所在单元（诊断）
};

template <class S>                  // S = Scheme<...>（§5.8）
class Simulation {
public:
    using Thermo = typename S::Thermo;

    Simulation(Grid, Thermo, TransportModel, config::SolverConfig);

    [[nodiscard]] Result<StepReport> advance();        // 推进一步
    [[nodiscard]] const Fields<4>&      state() const noexcept;
    [[nodiscard]] Fields<4>&            state()       noexcept;
    [[nodiscard]] const Grid&           grid()  const noexcept;
    [[nodiscard]] const Thermo&         thermo() const noexcept;
    [[nodiscard]] std::span<const Prim> primitives() const noexcept;

    void initialize_field();                           // 一维等熵初场（sol_field_init）
    void reseed(Fields<4>);                            // 从文件/测试注入状态
    void advance_fixed(int steps, std::optional<double> dt);   // 回归/基准用：固定 dt

private:
    Grid grid_;
    Thermo thermo_;
    TransportModel transport_;
    config::SolverConfig cfg_;
    Fields<4> U_;
    typename S::Riemann   riemann_;
    typename S::Recon     recon_;
    typename S::Limiter   limiter_;
    typename S::Viscous   viscous_;
    typename S::Integrator integrator_;
    ViscousFields vf_;
    StepScratch scratch_;
    ConvergenceMonitor monitor_;
    CflRamp ramp_;
    RoeDiagnostics diag_;
};

} // namespace nozzle
```

> `Simulation` 的唯一模板参数是 `Scheme`——一个不持有状态的类型清单（§5.8）。这样"物性 + Riemann + 重构 + 限制器 + 黏性 + 时间推进"整套组合只产生**一个**模板实例，而不是六个参数相乘。app 层通过 `make_stepper()` 拿到类型擦除的 `Stepper`，`main` 里看不到任何具体方案类型。
>
> 编译时间控制：`scheme/instantiate.hpp` 是唯一写 `template class Simulation<...>;` 的地方，且只列注册表里的组合（实例化预算见 §5.8.4）。

### 5.8 方案策略层（可插拔数值格式）

目标：**换/加一个数值格式，只写一个新文件 + 两处注册，不动内核、不动 `Grid`、不动 `Simulation`。**

#### 5.8.1 五个 concept

每个可替换的数值组件对应一个 concept。concept 是契约，也是编译期文档：`Scheme` 里的 `static_assert` 会在实例化处给出可读的错误，而不是几百行模板报错。

```cpp
// discretization/concepts.hpp
namespace nozzle {

// 1) Riemann 求解器：面左右状态 + 法向 → 数值通量
template <class R>
concept RiemannFlux = requires(const R& r, const Prim& lp, const Prim& rp,
                               const State<4>& UL, const State<4>& UR,
                               Vec2 n, RoeDiagnostics* diag) {
    { R::name }                         -> std::convertible_to<std::string_view>;
    { r.flux(UL, UR, n, lp, rp, diag) } -> std::same_as<Flux<4>>;
};

// 2) 重构：单元中心 → 面左右状态（传 Grid 是为了允许 WENO 这类更大模板）
template <class C>
concept Reconstruction = requires(const C& c, const Grid& g, const Fields<4>& U,
                                  std::span<const Vec2> grad, const Face& f) {
    { C::name }                -> std::convertible_to<std::string_view>;
    { c.left(g, U, grad, f) }  -> std::same_as<State<4>>;
    { c.right(g, U, grad, f) } -> std::same_as<State<4>>;
};

// 3) 梯度限制器：就地缩放单元梯度
template <class L>
concept GradientLimiter = requires(const L& l, const Grid& g,
                                   std::span<const double> q, std::span<Vec2> grad) {
    { L::name }             -> std::convertible_to<std::string_view>;
    { l.apply(g, q, grad) } -> std::same_as<void>;
};

// 4) 黏性离散：准备 + 面通量 + 几何源项
template <class V, class Th>
concept ViscousOperator = ThermoModel<Th> &&
    requires(const V& v, const Grid& g, const ViscousFields& vf,
             const Face& f, const Th& th, CellId c) {
        { V::name }              -> std::convertible_to<std::string_view>;
        { v.prepare(g, vf, th) } -> std::same_as<void>;
        { v.flux(g, vf, f, th) } -> std::same_as<Flux<4>>;
        { v.source(g, vf, c) }   -> std::same_as<State<4>>;
    };

// 5) 时间推进：LU-SGS / RK / 双时间步都挂这里
template <class T>
concept TimeIntegrator = requires(T& t, const Grid& g, Fields<4>& U,
                                  const exec::Context& ec) {
    { T::name }          -> std::convertible_to<std::string_view>;
    { t.prepare(g, ec) } -> std::same_as<void>;
    { t.assemble() }     -> std::same_as<void>;
    { t.solve() }        -> std::same_as<void>;
    { t.update(U) }      -> std::same_as<void>;
};

} // namespace nozzle
```

> 特别注意 `Reconstruction::left/right` 拿到的是 `const Grid&` 而不只是"4 个邻居"。这是给 WENO/ENO 这类需要更大模板的方案留的：concept 若把访问限制成"仅四面邻居"，日后加高阶格式就得改 concept，等于改契约。

#### 5.8.2 `Scheme`：把六个策略打包成一个模板参数

```cpp
// scheme/scheme.hpp
namespace nozzle {

template <class Th, class Ri, class Rec, class Lim, class Vis, class Ti>
struct Scheme {
    using Thermo     = Th;   using Riemann  = Ri;   using Recon    = Rec;
    using Limiter    = Lim;  using Viscous  = Vis;  using Integrator = Ti;

    static_assert(ThermoModel<Th>);
    static_assert(RiemannFlux<Ri>);
    static_assert(Reconstruction<Rec>);
    static_assert(GradientLimiter<Lim>);
    static_assert(ViscousOperator<Vis, Th>);
    static_assert(TimeIntegrator<Ti>);
};

// 已注册的具体组合（Type alias 集中在一处，便于评审"我们现在支持哪些格式"）
using SchemeRoeConst   = Scheme<ConstantCpThermo, RoeRiemann, MusclRecon, BarthJespersen, NoViscous,  LuSgs>;
using SchemeRoeTable   = Scheme<TableThermo,      RoeRiemann, MusclRecon, BarthJespersen, Central2,   LuSgs>;
using SchemeRoeNoLim   = Scheme<ConstantCpThermo, RoeRiemann, MusclRecon, NoLimiter,     NoViscous,  LuSgs>;
using SchemeRoeVenkat  = Scheme<ConstantCpThermo, RoeRiemann, MusclRecon, Venkatakrishnan, NoViscous, LuSgs>;
using SchemeHllcTable  = Scheme<TableThermo,      HllcRiemann, MusclRecon, BarthJespersen, Central2,  LuSgs>;
using SchemeRoeRk3     = Scheme<ConstantCpThermo, RoeRiemann, MusclRecon, BarthJespersen, NoViscous,  SspRk3>;

// P4-e 先落前四个（对应现有能力）；后两个是"接口已就位、按需实现"的占位，见 §13 P5

} // namespace nozzle
```

**为什么打包成一个参数**：如果 `Simulation<Th, Ri, Rec, Lim, Vis, Ti>` 六参数，`2×2×2×3×2×2 = 96` 个潜在实例；打包成 `Scheme` 后只有"注册表里列出的 N 个"。参数越少，编译时间和二进制越可控，评审时也更容易回答"支持哪些方案"。

#### 5.8.3 注册表与类型擦除：每步一次虚调用

```cpp
// scheme/stepper.hpp
namespace nozzle {

// 类型擦除的唯一入口。每步一次虚调用，热循环内没有间接。
class Stepper {
public:
    virtual ~Stepper() = default;
    [[nodiscard]] virtual Result<StepReport> advance() = 0;
    [[nodiscard]] virtual std::span<const Prim> primitives() const noexcept = 0;
    [[nodiscard]] virtual const Grid& grid() const noexcept = 0;
    [[nodiscard]] virtual Fields<4>&  state() noexcept = 0;
    [[nodiscard]] virtual std::string_view id() const noexcept = 0;   // "table/roe/muscl/bj/central2/lusgs"
    virtual void set_threads(int) noexcept = 0;
};

} // namespace nozzle
```

```cpp
// scheme/registry.hpp
namespace nozzle {

struct SchemeId {
    std::string thermo;      // "const" | "table"
    std::string riemann;     // "roe" | "hllc"
    std::string recon;       // "muscl"
    std::string limiter;     // "none" | "bj" | "venkat"
    std::string viscous;     // "none" | "central2"
    std::string integrator;  // "lusgs" | "rk3"
    friend bool operator==(const SchemeId&, const SchemeId&) = default;
};

[[nodiscard]] std::span<const SchemeId> available_schemes() noexcept;
[[nodiscard]] bool is_available(const SchemeId&) noexcept;

[[nodiscard]] Result<std::unique_ptr<Stepper>>
make_stepper(const SchemeId&, config::SolverConfig, Grid);

} // namespace nozzle
```

#### 5.8.4 分派提升：可插拔不等于慢

这是整套设计里唯一需要被反复强调的性能纪律（P5）：

```cpp
// ✗ 反例：分派在循环体内 —— 每个面一次间接调用，内层无法内联与向量化
for (FaceId f = 0; f < nface; ++f) {
    flux_[f] = std::visit([&](const auto& ri) { return ri.flux(/*…*/); }, riemann_);
}

// ✓ 正例：分派提到循环外 —— 每次扫描一次，内层完全静态
std::visit([&](const auto& ri) {                       // 1 次
    exec::parallel_for(0, grid_.nface(), ctx_, [&](FaceId f) {
        const Face& face = grid_.face(f);
        const State<4> UL = recon_.left (grid_, U_, grad_, face);
        const State<4> UR = recon_.right(grid_, U_, grad_, face);
        flux_[f] = ri.flux(UL, UR, face.normal, lp, rp, &diag_);   // 静态、可内联
    });
}, riemann_);
```

同样的写法适用于 `limiter_`、`viscous_`、`integrator_`。因为 `Scheme` 已经把六个策略绑定成静态类型，`Simulation` 内部其实**不需要** `std::variant`——变体只出现在 `make_stepper` 里一次，用来把 `Simulation<SchemeX>` 包成 `Stepper`。所以"分派提升"在 `Simulation` 内部是自动成立的，这条纪律主要约束的是**将来若在运行时混搭策略**（例如"每个面按马赫数选 Roe/HLLC"）的实现方式：那时必须把选择提到面循环外按块处理，而不是逐面 `visit`。

#### 5.8.5 新增一个方案的完整步骤

| # | 改哪里 | 以 HLLC 为例 |
| --- | --- | --- |
| 1 | 新增 `discretization/riemann/hllc.hpp` | `struct HllcRiemann { static constexpr auto name = "hllc"; Flux<4> flux(...) const noexcept; };` |
| 2 | 不改 concept | `Scheme` 里的 `static_assert(RiemannFlux<HllcRiemann>)` 自动检查 |
| 3 | `scheme/instantiate.hpp` 加一行 | `template class Simulation<SchemeHllcTable>;` |
| 4 | `scheme/registry.hpp` 的 `available_schemes()` 加一项 | `{"table","hllc","muscl","bj","central2","lusgs"}` |
| 5 | 跑 `tests/scheme/` | 注册表驱动，**0 个新用例** |

合计：**1 个新文件 + 2 处注册**。`discretization` 其他文件、`solver`、`Grid`、`Simulation` 零改动——这就是"模块化"的可操作定义。

新增**时间推进器**或**限制器**同理；新增**物性模型**多一步（要在 `SchemeId` 加字段并在 `make_stepper` 的工厂里构造）。

#### 5.8.6 实例化预算

| 项 | 数量 | 单实例成本 | 合计 |
| --- | --- | --- | --- |
| 注册表列出的组合 | 8（不是笛卡尔积 96） | 编译 2–4 s，二进制 ≈ 150 KB | 20–30 s / 1.2 MB |

- 注册表之外**不允许**出现第二个实例化点。`scheme/instantiate.hpp` 是唯一写 `template class ...;` 的文件。
- 组合数超过 ~30 时再拆：按"方案族"分 TU（每族一个 `.cpp`），并用 `-ftime-trace` 定位热点。**不要**为了预防这件事现在就拆。

#### 5.8.7 方案研究：`study` 子命令

现在的方案对比是 `scripts/run_sod_validation.py` 在 Python 里重组一遍方案矩阵，产出 `data/output/sod/*.csv`。新设计把这个能力内建：

```bash
nozzle2d study --case nozzle --n 200 \
               --sweep riemann=roe,hllc \
               --sweep limiter=none,bj,venkat \
               --out data/output/study.csv
```

输出每行一个组合：`scheme_id, L1(rho), steps, wall_time_ms, MLUPS`。这样"试验其它格式"是改命令行参数，而不是改代码 + 改脚本。

### 5.9 执行后端接口（并行）

目标：**并行研究换后端时，只替换 `exec` 的实现，数值代码零改动。** 四个接缝，全部窄接口。

#### 5.9.1 四个接缝

```cpp
// exec/context.hpp
namespace nozzle::exec {

enum class Backend { Serial, OpenMP };     // 预留：Tbb, Cuda, Mpi

struct Context {
    Backend backend = Backend::Serial;
    int     threads = 1;
    bool    deterministic_reduction = true;   // 研究用：固定归约顺序，保证同线程数可复现
};

} // namespace nozzle::exec
```

```cpp
// exec/parallel_for.hpp
namespace nozzle::exec {

// 语义：对每个 i ∈ [begin, end) 恰好执行一次 f(i)；调用方保证不同 i 无写冲突。
// 这是全项目唯一允许出现 #pragma omp 的地方（P9）。
template <class F>
void parallel_for(int begin, int end, const Context& ctx, F&& f);

} // namespace nozzle::exec
```

```cpp
// exec/reduce.hpp
namespace nozzle::exec {

// 固定分块树归约：同样的线程数下，浮点求和顺序固定 → 结果可复现
template <class Acc, class BinOp>
class Reducer {
public:
    Reducer(int threads, Acc init, BinOp op);
    [[nodiscard]] Acc& local() noexcept;    // 当前线程的累加器
    [[nodiscard]] Acc  total() const;       // 归约（顺序固定）
};

} // namespace nozzle::exec
```

```cpp
// exec/halo.hpp —— 只定义接缝；现在唯一的实现是 no-op
namespace nozzle::exec {

struct DomainView {                          // 串行时就是整个网格
    std::span<const CellId> owned_cells;
    std::span<const FaceId> owned_faces;
    std::span<const FaceId> halo_faces;      // 串行：空
};

class HaloExchange {
public:
    virtual ~HaloExchange() = default;
    virtual void exchange(std::span<double> field) = 0;
};

class NullHaloExchange final : public HaloExchange {
public:
    void exchange(std::span<double>) override {}
};

} // namespace nozzle::exec
```

#### 5.9.2 内核算子的可移植子集（K1–K5）

被 `parallel_for` 调用的内核必须满足以下 5 条。它们同时是"将来能上 GPU"的必要条件——**不是为了 GPU 提前抽象，而是这 5 条本来就该这么写**（否则连 SIMD 都拿不到）：

| 条款 | 要求 | 反例 |
| --- | --- | --- |
| K1 | 只接收 `span` / 裸指针 / 标量；不分配内存、不持有容器 | 在通量函数里 `std::vector` 临时数组 |
| K2 | 不抛异常、不写日志、不读配置 | 内核里调 `log::warnf` |
| K3 | 不用 `std::vector` / `std::string` / `std::map` / `std::function` | 用 `std::function` 传限制器 |
| K4 | 用显式下标循环，不用 range-for | `for (auto& x : field)` |
| K5 | 标注 `NOZZLE_KERNEL`（当前展开为空） | — |

```cpp
#define NOZZLE_KERNEL      // 现在为空；将来若做 GPU，改为 __device__ 即可复用函数体
```

#### 5.9.3 现在就必须按并行写的三处

| 位置 | 为什么现在就要写对 | 做法 |
| --- | --- | --- |
| 面通量缓冲 `flux_[4][nface]` | 面并行后每个面写自己的槽位，必须天然不相交 | pass1/pass2 两趟（§7） |
| 残差归约 | 直接对全局 `res_l2` 累加会竞争 | 走 `Reducer`，`ConvergenceMonitor` 只接收归约结果 |
| 诊断计数器 | `hh_trig++` 是数据竞争 | `RoeDiagnostics` 内用原子，接口只暴露 `count()` |

#### 5.9.4 接缝预算：什么该抽象、什么不该

这是防止"模块化"退化成"过度设计"的清单。每条抽象都要有明确的使用者，否则删掉。

| 接缝 | 现在 | 将来 | 成本 | 判断 |
| --- | --- | --- | --- | --- |
| 方案 concept + 注册表 | Roe / MUSCL / BJ / LU-SGS | HLLC / WENO / GMRES | 中 | **要**（有明确的格式试验计划） |
| `parallel_for` | Serial / OpenMP | TBB / 线程池 | 低 | **要** |
| `Reducer` | 串行 / 分块 | 确定性可复现 | 低 | **要** |
| `HaloExchange` | no-op | MPI 区域分解 | 低（只定义接口） | **要**，但只到接口 |
| `DomainView` | 单块（整体） | 多块 | 低 | **要**，但只在 `Grid` 一处使用 |
| 通用网格接口（cell 任意多边形） | 结构化 | 非结构 | 高 | **不要**：会毁掉索引与向量化，且无需求 |
| GPU 运行时 / 显存管理 | — | CUDA | 高 | **不要**，等 K1–K5 让函数体自然可移植后再说 |
| 运行期后端热切换 | 一次启动选一个 | 混用 | 中 | **不要**：没有场景 |
| 通用 `Operator` / 稀疏矩阵层 | — | 换线性求解器 | 高 | **不要**：LU-SGS 是矩阵自由的，加一层只会变慢 |

> 并行研究最可能踩的三个坑，已在接口里预留：
> 1. **归约顺序**导致数值不可复现 → `Reducer` 固定树 + `deterministic_reduction`；
> 2. **LU-SGS 前后扫的串行依赖** → `TimeIntegrator` 接口已留，换成波前/红黑实现即可；
> 3. **伪共享**（`dt_`、`diag_` 相邻元素被不同线程写，线程数增加时性能不线性）→ 分块 padding，`StepScratch` 的分配策略集中在一处。

### 5.10 io

```cpp
// io/config_io.hpp
namespace nozzle::io {

// TOML（首选）或 key-value 兼容格式；错误信息带行号与键名
[[nodiscard]] Result<config::SolverConfig> parse_solver_config(const std::filesystem::path&);
[[nodiscard]] Result<GeneratorConfig>      parse_mesh_config(const std::filesystem::path&);

} // namespace nozzle::io
```

```cpp
// io/vtk.hpp
namespace nozzle::io {

enum class VtkFormat { Binary, Ascii };

// 真正的 .vtu：点数据 + 单元数据（rho/u/v/p/T/Ma），可选 XML 或 legacy
[[nodiscard]] Result<void> write_vtu(const std::filesystem::path&, const Grid&,
                                     const Fields<4>&, const ThermoModel auto&,
                                     VtkFormat = VtkFormat::Binary);

// 兼容旧后处理脚本的 legacy ASCII（可选，默认关闭）
[[nodiscard]] Result<void> write_legacy_vtk(const std::filesystem::path&, const Grid&,
                                            const Fields<4>&, VtkFormat);

} // namespace nozzle::io
```

```cpp
// io/csv.hpp
namespace nozzle::io {

[[nodiscard]] Result<void> write_flow_csv(const std::filesystem::path&, const Grid&,
                                          const Fields<4>&, const ThermoModel auto&);

void write_convergence_header(std::ostream&);
void write_convergence_row(std::ostream&, const StepReport&);
void write_convergence_row(std::ostream&, int step, const Residual& max,
                           const Residual& l2);

} // namespace nozzle::io
```

```cpp
// io/compare.hpp  —— 回归工具，也是 P2/P3 的验收手段
namespace nozzle::io {

struct CompareOptions {
    double rtol = 1e-12;
    double atol = 0.0;
    bool   report_first_mismatch = true;
};

struct CompareReport {
    bool   passed = false;
    double max_rel_diff = 0.0;
    CellId worst_cell = 0;
    std::string message;
};

[[nodiscard]] Result<CompareReport> compare_fields(const std::filesystem::path& golden,
                                                   const std::filesystem::path& candidate,
                                                   CompareOptions);

} // namespace nozzle::io
```

### 5.11 app

```cpp
// apps/nozzle2d.cpp
// nozzle2d mesh      -c data/input/nozzle.conf -o data/output
// nozzle2d solve     -m data/output/nozzle_mesh.bin -c data/input/solver.toml -o data/output/solution
// nozzle2d sod       --n 200 --order 2 --limiter bj --roe-density standard --entropy project
// nozzle2d compare   --golden g.bin --candidate c.bin --rtol 1e-12
// nozzle2d validate  --case sod|visc|nozzle
int main(int argc, char** argv);
```

退出码约定：`0` 成功；`1` 未收敛（仍未发散）；`2` 发散/物理越界；`3` 输入或配置错误；`4` I/O 失败。CI 依赖这个。

---

## 6. 数据布局与内存模型

### 6.1 现状的问题，用数字说明

`QuadMesh` 的字段（[solver_general.f90:38-53](../src/solver/solver_general.f90#L38-L53)）合计 44 个 `real(8)` = **352 字节/单元**，内存布局为：

| 偏移 | 字段 |
| --- | --- |
| 0 | `center(2)` |
| 16 | `r_edge(4)` |
| 48 | `c_to_edge(4)` |
| 80 | `face_center(2,4)` |
| 144 | `edge_len(4)` |
| 176 | `area` |
| 184 | `ne(2,4)` |
| 248 | `Minv(2,2)` |
| **280** | **`U(4)`** ← 真正每步都要读写的数据 |
| 312 | `Unew(4)` |
| 344 | `dt_loc` |

也就是说：每个单元的有效载荷 32 字节埋在 352 字节的结构体里。Fortran 列主序下 `meshes(x,y)` 沿 x 连续，所以沿 x 遍历的步长是 352 字节 ≈ 5.5 条 64B cache line，**有效带宽利用率约 32/352 ≈ 9%**。

22 万单元 × 352 B ≈ **78 MB**，光几何+状态就超出多数 CPU 的 L3。加上 LU-SGS 工作数组（18 个 double/单元 ≈ 32 MB）与黏性缓存（14 个 double/单元 ≈ 25 MB），工作集约 135 MB。

### 6.2 新布局

**SoA 按分量拆开。** `Fields<4>` 的 4 个分量各占一块连续内存，每块 22 万 × 8 B = 1.77 MB。沿 x 遍历时步长 8 字节，一条 cache line 装 8 个单元。

| 改动 | 效果 |
| --- | --- |
| 分量连续 | 沿 x 的顺序访问，硬件预取器可工作；自动向量化有 4/8 路 |
| 几何量拆成独立数组 | 通量计算只碰 `normal/area`，黏性只碰 `center_rel`，各取所需 |
| `U` 与 `Unew` 不再同结构 | LU-SGS 的 `du` 可直接覆写残差缓冲，省一次全量拷贝 |
| `alignas(64)` | 避免 false sharing（OpenMP 时） |

**索引约定：`idx = y*nx + x`，x 最快。** 与 Fortran 的 `meshes(x,y)` 同向（x 连续），但把"循环该谁在内层"变成一个必须遵守的约定而不是隐含陷阱。现有代码大量 `do x` 外层 / `do y` 内层（例如 [solver_visc.f90:287-317](../src/solver/solver_visc.f90#L287-L317)），在新的索引约定下是**正确的**顺序，迁移时不需要重写循环体，只需保证新代码也这样写。ADR-1 记录这个决定。

### 6.3 内存预算（P4 目标）

| 数组 | 大小 |
| --- | --- |
| `Fields<4> U` | 7.1 MB |
| 几何（center/normal/area/dn/center_rel/minv/h） | ≈ 30 MB |
| 面通量 `flux[4][nface]` | ≈ 12 MB |
| LU-SGS（diag/nu/du/res/spec/visc） | ≈ 35 MB |
| 黏性缓存 | ≈ 25 MB |
| 梯度（4·ncell·Vec2） | ≈ 7 MB |
| **合计** | **≈ 116 MB** |

与现状（135 MB）相当，但热数据的局部性好一个数量级。真正省下来的是**带宽与指令数**，不是容量。

---

## 7. 单步计算流程

```cpp
template <class S>                       // S = Scheme<...>（§5.8）
Result<StepReport> Simulation<S>::advance()
{
    // 0) 收敛监控清零
    monitor_.begin_step();

    // 1) 原始量缓存：每单元只反解一次（现状是十几到二十几次，见 §12.2）
    update_primitives(grid_, U_, thermo_, prim_);

    // 2) 局部时间步长
    compute_local_dt(grid_, prim_, transport_, cfg_.viscous, cfl_, scratch_.dt);

    // 3) 黏性场：mu、k、grad(u,v,T)、tau_tt（由 S::Viscous 提供）
    if (transport_.enabled())
        viscous_.prepare(grid_, vf_, thermo_);

    // 4) 梯度 + 限制器：每单元一次（现状是每个面一次，重复 8 倍）
    compute_cell_gradients(grid_, U_, scratch_.grad);
    limiter_.apply(grid_, U_, scratch_.grad);      // NoLimiter 时内联为空

    // 5) pass 1：面通量（每个内部面只算一次；分派在循环外，§5.8.4）
    assemble_face_fluxes<S>(grid_, U_, scratch_, thermo_, riemann_,
                            recon_, viscous_, &diag_);

    // 6) pass 2：残差 + 源项 + 残差统计
    const Residual res = assemble_residual<S>(grid_, U_, thermo_, scratch_, monitor_);

    // 7) 时间推进（LU-SGS 只是 S::Integrator 的一个实现）
    integrator_.assemble(grid_, U_, prim_, transport_, cfg_.viscous, scratch_, scratch_.flux);
    integrator_.solve();
    integrator_.update(U_);                   // 含正性保护

    // 8) 报告
    StepReport r;
    r.step = ++step_;
    r.cfl  = cfl_;
    auto fin = monitor_.finish_step();
    r.max_res = fin.max; r.l2_res = fin.l2; r.max_pos = fin.pos;
    r.converged = monitor_.converged();
    r.diverged  = !std::isfinite(r.max_res.rho) || !std::isfinite(r.l2_res.rho);

    cfl_ = ramp_.next();
    return r;
}
```

### 7.1 与现有实现的对应关系

| 步骤 | 现有实现 | 说明 |
| --- | --- | --- |
| 1 | 分散在 `step_update_dt` / `lusgs_face_spec` / `visc_prepare` 里各算各的 | 收敛到一次 `update_primitives` |
| 2 | [solver_step.f90:65-84](../src/solver/solver_step.f90#L65-L84) | 公式不变：`dt = cfl·h/(\|V\|+a)`，黏性叠加 `2ν/h²` |
| 3 | [solver_visc.f90:280-318](../src/solver/solver_visc.f90#L280-L318) | `grad_uvT(x,y,3,2)` 拆成 3 个 `Vec2` 数组 |
| 4 | `muscl_lsq_grad` 在 `muscl_interpolat` 里被调 2 次/面 | 改为每单元一次 |
| 5 | [solver_lusgs.f90:86-161](../src/solver/solver_lusgs.f90#L86-L161) 单元基 | 改为面基；公式不变，只是变成 `RiemannFlux` / `ViscousOperator` 的实现 |
| 6 | 同上（在 `lusgs_assemble` 内部） | 拆出来，使残差与线性化解耦 |
| 7 | [solver_lusgs.f90:179-249](../src/solver/solver_lusgs.f90#L179-L249) | 前扫/后扫顺序必须保持一致 |

### 7.2 预期收益（P4 完成后，单线程标量）

| 优化项 | 机制 | 估计 |
| --- | --- | --- |
| 面通量只算一次 | 消除 2× Roe + 2× 重构 | 1.5–1.8× |
| 梯度每单元一次 | 消除约 8× 梯度 | 1.2–1.4× |
| 原始量缓存 | 消除约 15× `prop_prim`（表模式含反查） | 1.3–2.0×（表模式更明显） |
| 索引/布局 | 带宽利用率 9% → 60%+ | 1.2–1.5× |
| **叠加** | | **3–5×** |

再加上 OpenMP（面循环 + 单元循环，无数据竞争），8 核 5–7× 是合理预期。这为后续上更大网格留出空间。

---

## 8. 配置与命令行

### 8.1 TOML schema

```toml
# data/input/solver.toml

[gas]
R  = 409.56
pc = 4.0e6
Tc = 3400.0
pa = 101325.0
L_ref = 1.0

[thermo]
model      = "table"            # "const" | "table"
gamma      = 1.16
gamma_init = 1.16
table_dir  = "./data/input"
mu_table   = "transportData_fr_mu.txt"
cp_table   = "transportData_fr_cp.txt"
gamma_table = "transportData_fr_gamma.txt"
mu_interp  = "loglog"           # "linear" | "loglog"

[viscous]
model            = "sutherland" # "off" | "const" | "sutherland" | "table"
wall             = "noslip"     # "noslip" | "slip"
mu               = 1.0e-4
reynolds         = 1000.0
prandtl          = 0.72
wall_temperature = 0.0

[initial]
wall_tangent       = true
radial_equilibrium = false

[control]
cfl         = 0.5
cfl_max     = 5.0
cfl_ramp    = 0.02
max_steps   = 3000
eps_abs     = 1.0e-3
consecutive = 20
norm        = "l2"              # "max" | "l2"

[scheme]
# 注意：thermo 由 [thermo].model 决定，不在这里重复配置（单一真相来源）
riemann    = "roe"              # "roe" | "hllc"
recon      = "muscl"
limiter    = "bj"               # "none" | "bj" | "venkat"
viscous    = "central2"         # "none" | "central2"
integrator = "lusgs"            # "lusgs" | "rk3"
# 启动时校验 (thermo, riemann, recon, limiter, viscous, integrator) 是否在注册表中；
# 不在则报错并列出 available_schemes()，而不是回退到默认值

[exec]
backend = "openmp"              # "serial" | "openmp"
threads = 0                     # 0 = 用硬件并发数
deterministic_reduction = true  # 研究用：固定归约顺序，保证同线程数可复现

[output]
dir = "./data/output"
vtk = "binary"                  # "binary" | "ascii" | "legacy"
csv = true
```

> `[scheme]` 与 `[exec]` 是新增的两节，对应 §5.8 的方案注册表与 §5.9 的执行上下文。**启动时严格校验**：用户写了 `riemann = "hllc"` 但注册表里没有该组合，应当直接失败并打印可用列表——而不是像现在的 `viscosity sun` 那样静默降级。这是 P6 在配置层的具体落实。

### 8.2 与现有 `solver.conf` 的映射

| 现有键 | 新位置 | 备注 |
| --- | --- | --- |
| `thermo` | `[thermo].model` | |
| `table_dir` / `*_table` | `[thermo].*` | 路径改为相对 CWD 或配置目录，见 ADR-6 |
| `mu_interp` | `[thermo].mu_interp` | |
| `gamma` / `gamma_init` | `[thermo].*` | |
| `viscosity` | `[viscous].model` | 合法值 `off/const/sutherland/table`；`sun` 不是合法值，会静默关闭黏性（见下） |
| `mu` / `Re` / `Pr` | `[viscous].*` | |
| `wall_bc` / `Tw` | `[viscous].wall` / `.wall_temperature` | |
| `cfl` / `cfl_max` / `max_steps` / `eps_abs` / `conv_norm` | `[control].*` | 现有解析写在 `visc_config` 里，位置不合理（§12.2） |
| `pa` | `[gas].pa` | |
| `init_wall_tangent` / `init_radial_equilibrium` | `[initial].*` | |
| —（新增） | `[scheme].*` | 现有格式在代码里写死（Roe / MUSCL / BJ / LU-SGS），无可配键 |
| —（新增） | `[exec].*` | 现有单线程，无对应键 |

> **注意当前工作区的事实**：`viscosity` 一行在已提交版本里是 `table`，工作区被改成了 `sun`。而 `visc_config` 用 `select case (trim(val))` 精确匹配（[solver_visc.f90:82-94](../src/solver/solver_visc.f90#L82-L94)），`sun` 不在 `off/const/sutherland/suth/table` 任何一项里，会走 `case default` 打印 "Unknown viscosity model: sun"，然后 **`visc_model` 保持 `VISC_OFF`，即黏性被静默关掉**。
>
> 这意味着：任何用当前工作区配置跑出来的结果都是**无黏结果**，无论注释怎么写。P0 阶段必须先用 Fortran 跑一遍、从日志确认实际生效的黏性模型，否则黄金数据的物理标签就是错的。这条已列入 §13 P0 检查单。

### 8.3 兼容策略

- 默认只认 TOML。
- 提供 `nozzle2d config migrate -i data/input/solver.conf -o data/input/solver.toml`，一次性转换，**手动确认后**再废弃旧格式（ADR-6）。
- 不建议长期维护双格式解析器——现状已经证明三处解析器会漂移。

---

## 9. 错误处理、日志与可诊断性

### 9.1 规则

| 场景 | 现有做法 | 新做法 |
| --- | --- | --- |
| 网格文件打不开 | `print*, "[Error] Failed to open"` 然后 `return`，继续用未分配数组 | `Result<Grid>` 返回 `Errc::io` |
| 配置键未知 | `print_info("Ignored config key")` | 解析期收集到 `warnings`，可选 `--strict` 变错误 |
| 物性表缺失 | `error stop 1`（[solver_props.f90:181-186](../src/solver/solver_props.f90#L181-L186)） | `Result<TableThermo>` |
| 残差 NaN | 打印后 `exit`，主程序仍返回 0 | `StepReport.diverged`，退出码 2 |
| 未收敛 | 打印后继续保存结果，退出码 0 | 保存结果但退出码 1 |
| 程序结束 | `call sleep(5)`（[solver.f90:163](../src/solver/solver.f90#L163)） | 删除 |

### 9.2 诊断计数器

保留并强化现有的隐式诊断：

```cpp
struct Diagnostics {
    RoeDiagnostics roe;                       // 熵修正触发次数（现有 hh_trig/h_trig 只累加不输出）
    std::uint64_t table_clamps = 0;           // 物性表越界截断次数
    std::uint64_t positivity_limits = 0;      // LU-SGS θ 限制触发次数
    int last_max_cell = 0;                    // 最大残差单元
};
```

`--verbose` 时在每 100 步打印；`--json-summary <path>` 时写机器可读摘要，供 CI 断言。

### 9.3 日志

- `log::info` 只在 `--verbose` 打印；`log::warn/error` 总是打印到 stderr。
- 颜色在非 TTY 时自动关闭。
- 进度行（每 100 步）用 `\r` 覆盖，结束时换行；重定向到文件时不覆盖，直接逐行输出。

---

## 10. 并行与性能：从接口到后端的路线

§5.9 定义了接缝（`Context` / `parallel_for` / `Reducer` / `HaloExchange`），本节是**在这些接缝上填实现**的顺序，以及研究基础设施。

### 10.1 优化三阶段（每阶段都过回归）

**S1 标量面基**（P4-a）：完成 §6、§7 的结构改动，单线程，`ctx.backend == Serial`。保证金标准 `compare_fields` ≤ 1e-12 → 放宽到 1e-10（求和顺序变了，见 §11.4）。

**S2 面并行**（P4-b）：把 §7 的 pass 1 从裸循环换成 `exec::parallel_for`。

```cpp
exec::parallel_for(0, grid_.nface(), ctx_, [&](FaceId f) {
    // 只读 Grid / Fields / Prim，只写 flux_[f]（不相交）
});
```

天然无竞争。`RoeDiagnostics` 用每线程局部计数 + `exchange()` 后汇总，避免缓存行乒乓。

**S3 单元并行**（P4-c）：pass 2 同理。

```cpp
exec::parallel_for(0, grid_.ncell(), ctx_, [&](CellId c) {
    // 只读 flux_，只写 res_[c]（不相交）
});
```

LU-SGS 的 sweep **不能**这样并行（前扫有依赖）。三种处理，按测量结果选：

| 方案 | 做法 | 代价 |
| --- | --- | --- |
| 保持串行 | sweep 单线程，其余并行 | 简单；需实测占比（若 sweep < 10% 就不值得动） |
| 波前并行 | 按 `i+j` 等值线分波次，每波内并行 | 负载不均，ncell 大时波次多 |
| 红黑 / 分块 | 两色棋盘或按块做局部 LU-SGS | 收敛路径改变，需重新验证 |

接口不用改：`TimeIntegrator` 的 `assemble/solve/update` 已经把这三种都容纳了（§5.8.1 concept 5）。

### 10.2 后端路线

| 阶段 | 后端 | 需要动的地方 | 不需要动的地方 |
| --- | --- | --- | --- |
| 现在 | `Serial` | — | — |
| P4 | `OpenMP` | `exec/parallel_for.hpp` 内的一个分支 | 内核、`Grid`、`Simulation`、方案 |
| 研究① | TBB / 自建线程池 | 新增 `exec/backend_tbb.cpp`，CMake 换一行 | 同上 |
| 研究② | MPI 区域分解 | 实现 `HaloExchange` + `DomainView` 真实化 + 残差两级归约 | 同上 |
| 探索 | GPU（CUDA/HIP/SYCL） | `parallel_for` 的 GPU 版本 + 字段 H2D/D2H 拷贝 | **内核函数体**（K1–K5 已保证可移植） |

研究②（MPI）是唯一会牵动 `Grid` 的扩展：需要 `Grid` 能构造"分块 + halo"视图。因此 `DomainView` 这个接缝现在就存在，但**只被 `Simulation` 在主循环里查询一次**，不渗透到内核签名。这是"留接口"和"不过度设计"的分界线：接口存在、使用点唯一、实现为空。

### 10.3 禁止项

- 内层虚函数 / `std::function`（P5）；运行期分派只允许在循环外。
- 任何 `#pragma omp` 出现在 `exec/` 以外的地方（P9）——包括看起来"就这一行"的循环。
- `#pragma omp critical` / 互斥锁出现在任何热循环里。
- 用 `std::vector<std::vector<double>>` 存场（间接寻址 + 不连续）。
- 在 `exec` 之上再造一层"并行策略/任务图/调度器"抽象——`parallel_for` 已经够用，多加一层只会让调参变难。
- 为"以后可能要 MPI/GPU"而改动 `Grid`/`Fields` 的公开接口。真要支持时，`DomainView` 是唯一入口。

### 10.4 研究基础设施：`bench` 子命令与指标定义

并行加速研究最怕"每次实验的基准不一样"。所以把基准做成子命令，输出稳定格式：

```bash
nozzle2d bench --scheme table/roe/muscl/bj/central2/lusgs \
               --case nozzle --grid 1110x199 --threads 1,2,4,8,16 \
               --fixed-dt 1e-8 --steps 200 --repeat 3 \
               --out data/output/bench.csv
```

输出列（每行 = 方案 × 线程数 × 重复次数）：

| 列 | 含义 |
| --- | --- |
| `scheme_id` | 方案标识 |
| `threads` | 线程数 |
| `backend` | `serial` / `openmp` |
| `steps` | 步数 |
| `wall_ms` | 墙钟（`repeat` 取最好一次） |
| `mlups` | 单元更新率 = `ncell × steps / wall_s / 1e6` |
| `speedup` | 相对 `threads = 1` 的加速比 |
| `peak_rss_mb` | 峰值内存 |
| `checksum` | 场校验和（确认没算错，且同线程数可复现） |

三条纪律：

1. **固定 dt、固定步数**（`--fixed-dt`），不用 CFL ramp——否则不同方案的步数与工作量不可比。
2. **`checksum` 必须一致**（同线程数下逐位一致）；加速比才有意义。
3. **报告线程数-加速曲线与串行占比**，而不是只报"8 线程快 5.3 倍"。按 Amdahl，串行 sweep 的占比决定上限，这个数字是后续决定"要不要做波前并行"的唯一依据。

### 10.5 预期收益

单线程标量侧的收益拆解见 §7.2（约 3–5×）。并行的额外收益取决于 S2/S3 覆盖的算力占比；在 sweep 保持串行的前提下，8 核通常落在 4–6×（合计相对 Fortran `-O2` 约 15–25×）。这个数字要用 §10.4 的 `bench` 实测，不要用估计值对外声明。

---

## 11. 测试与验证策略

### 11.1 三层

| 层 | 内容 | 工具 | 时长 |
| --- | --- | --- | --- |
| 单元 | 表插值/反查、`Roe` 通量性质、限制器 TVD、`Mat2` 求逆、`Grid::validate` | Catch2 | < 1 s |
| 集成 | Sod 收敛阶、跨声速熵修正、喷管无黏/黏性小网格 | CTest | < 30 s |
| 回归 | 对 Fortran 黄金数据逐场比较 | `nozzle2d compare` | < 5 min |

### 11.2 单元测试的"必须有的几条"

1. **Roe 通量一致性**：`UL == UR` 时 `roe_flux` 应等于物理通量（到 1e-14）。
2. **Roe 通量反对称性**：交换左右并翻转法向，`F(L,R,n) == -F(R,L,-n)`。
3. **熵修正单调性**：构造跨声速状态，验证修正后 `|λ|` 不小于未修正值且不改变符号。
4. **限制器**：常值场梯度为零；线性场限制器不激活（φ=1，二阶精度保持）；极值单元 φ→0。
5. **表反查往返**：`T(e(T)) == T`（到 1e-12）在表内 200 个采样点。
6. **网格几何**：矩形网格上，面积/法向/`dn`/`h` 有解析解，直接断言。
7. **方案一致性（注册表驱动）**：遍历 `available_schemes()`，对每个方案跑同一组断言——`UL == UR` 时数值通量等于物理通量、通量反对称、限制器在常值/线性场上的行为、更新后 ρ>0 与 p>0。**新增方案自动纳入，不需要写新用例**（这是 §5.8 注册表设计的主要回报）。
8. **并行可复现性**：同一 `threads`、同一 `deterministic_reduction` 下两次运行校验和逐位一致；`threads` 从 1 变到 N 时允许不同，但必须 ≤ 1e-12（否则说明归约顺序没固定好，或存在竞争）。

> 第 1、4 条已经隐含在 `sod1d --selftest` 里（[sod.f90:687](../src/sod/sod.f90#L687)），重写时把它们提升为 C++ 单元测试，并且对 2D 内核同样成立。
>
> 第 7 条依赖"方案可枚举"，第 8 条依赖"归约可固定"——两条都是接口设计换来的可测试性，不是额外工作量。

### 11.3 黄金数据怎么来（P0 的核心产出）

```powershell
# 1) 用 Fortran 版本生成"参考场"，固定步长、关闭 CFL ramp
#    改一处：把 cfl 固定为常数，或用 max_steps 与 eps_abs 强制跑满
.\build\nozzle_2d_solver.exe -i data\output\nozzle_mesh.vtk `
                             -c data\input\solver_inviscid.conf `
                             -o build\golden\nozzle_inviscid.bin

# 2) 保存网格几何量（面积、法向、Minv、h）为二进制，作为 P1 对拍输入
# 3) 对每个算例记录：配置快照、步数、最终残差、场文件 SHA256
```

黄金文件放 `tests/data/`，**只存必要的子集**（例如每 8 个单元抽样 + 全场的 min/max/sum），避免仓库膨胀。完整场放 `data/output/`（已在 .gitignore 外，需确认）。

### 11.4 容差策略

| 阶段 | 容差 | 原因 |
| --- | --- | --- |
| P1 几何 | **逐位**（或 0） | 同一公式同一顺序，应当完全一致 |
| P2/P3 场（单元基 → 单元基） | 1e-13 相对 | 只换了存储布局，运算顺序未变 |
| P4-a 场（单元基 → 面基） | 1e-10 相对 | 残差求和顺序改变 |
| P4-b/c（并行） | 1e-10 相对，且**同线程数下确定** | 归约顺序固定 |

**不要比较收敛历史**（步数、残差曲线）。面基化会改变舍入，导致步数差 1–2 步是正常的。比较的是"固定步数后的场"。

为此 `Simulation` 必须支持 `advance_fixed(int n, std::optional<double> fixed_dt)` —— 回归测试用固定 dt，生产用 CFL ramp。

### 11.5 CI

| 平台 | 编译器 | Preset | 必跑 |
| --- | --- | --- | --- |
| windows-latest | MSVC 2022 | `windows-release` | 单元 + 集成 + 回归 |
| ubuntu-latest | GCC 13 | `linux-release` | 单元 + 集成 + 回归 |
| ubuntu-latest | Clang 17 | `linux-clang` | 单元 + 集成 |
| ubuntu-latest | GCC 13 | `linux-asan` | 单元（`-fsanitize=address,undefined`） |

回归任务只跑一个平台（黄金数据是数值稳定的，跨平台 1e-10 应成立；若不稳，说明用了 `-ffast-math`，需修）。

---

## 12. Fortran → C++ 迁移映射

### 12.1 模块级映射

| Fortran | 行数 | C++ 目标 | 迁移要点 |
| --- | ---: | --- | --- |
| `solver_general.f90` | 196 | `core/*`, `mesh/grid.hpp` | 拆成三部分：常量 → `GasConfig`；`QuadMesh` → `Grid`；打印 → `log`。`load_vtk_mesh_point` 废弃，改 `grid_io` |
| `solver_props.f90` | 630 | `thermo/table.hpp`, `thermo/constant.hpp` | `PropTable` → `Table1D`；`prop_prim` → `prim_from_cons`；`prop_parse_config` 删除（归 config_io） |
| `solver_roe.f90` | 150 | `discretization/riemann.hpp` | 纯函数化；`hh_trig/h_trig` → `RoeDiagnostics` |
| `solver.muscl.f90` | 138 | `discretization/gradient.hpp` + `limiter.hpp` | 梯度与限制器拆开，各自可单测 |
| `solver_bc.f90` | 95 | `discretization/boundary.hpp` | `select case(e)` → `BoundaryPatch.kind` |
| `solver_visc.f90` | 486 | `discretization/viscous.hpp` + `thermo/transport.hpp` | 配置解析部分移出；`visc_flux` 保持公式 |
| `solver_step.f90` | 76 | `solver/*`（dt 计算）+ 删除 `step_explicit_test/commit` | 显式推进路径已死，不移植 |
| `solver_lusgs.f90` | 249 | `solver/lusgs.hpp` | `euler_jac_n` → 自由函数；`update` 的 θ 限制逐项保留 |
| `solver_init.f90` | 143 | `solver/initial_field.hpp` | 一维等熵初场；`area_ratio` → `constexpr` 自由函数 |
| `solver_output.f90` | 28 | `io/csv.hpp` | 量化输出格式；改为可选 |
| `solver_math.f90` | 28 | `core/vec.hpp` | `math_inv_2x2` → `Mat2 inverse` |
| `solver.f90` | 149 | `solver/simulation.hpp` + `apps/nozzle2d.cpp` | 主循环 → `Simulation::advance`；CLI → 子命令 |
| `mesh_general.f90` | 94 | `mesh/grid.hpp` + `mesh/grid_io.hpp` | `mf(:)` 一维数组 + `(i-1)*n_yt+j` 手算索引 → `Grid` 显式二维语义 |
| `mesh_spline3.f90` | 158 | `mesh/generate.hpp`（`Spline1D`） | 三对角 → `std::vector` Thomas；模块数组 `spl_m/spl_h` → 类成员 |
| `mesh_hilgenstock.f90` | 288 | `mesh/generate.hpp` | Gauss-Seidel SOR 保持不变（顺序影响结果）；P/Q 源项 → 局部 `std::vector` |
| `mesh.f90` | 59 | `apps/nozzle2d.cpp`（`mesh` 子命令） | `sleep(5)` 删除；输出改二进制 |
| `sod_general.f90` | 69 | `thermo/constant.hpp` + `core/*` | `prim` → `Prim`；`gam_default` → `ConstantCpThermo(R=1, γ=1.4)` |
| `sod_roe.f90` | 118 | `discretization/riemann.hpp` | **与 2D 版本合并**，`dim` 由 `N` 参数化（3 或 4），剪切波项在 1D 下自然为零 |
| `sod_muscl.f90` | 82 | `discretization/gradient.hpp` + `limiter.hpp` | 合并 |
| `sod_exact.f90` | 166 | `tests/sod_exact.cpp` | 仅测试用，不进库 |
| `sod.f90` | 713 | `apps/nozzle2d.cpp`（`sod` 子命令） | 参数解析 → CLI；自检 → 单元测试 |

**净效果**：21 个 Fortran 文件 → 9 个库 + 1 个 app；1D/2D 的 Roe、MUSCL、限制器、物性从 2 套变 1 套（约 -300 行重复）。

更重要的变化是**文件的角色**。现有"模块"在新设计里变成 concept 的具体实现：

| 现有文件 | 新角色 | concept |
| --- | --- | --- |
| `solver_roe.f90` | `RoeRiemann` | `RiemannFlux` |
| `solver.muscl.f90` 的重构部分 | `MusclRecon` | `Reconstruction` |
| `solver.muscl.f90` 的限制器部分 | `BarthJespersen` | `GradientLimiter` |
| `solver_visc.f90` | `Central2` | `ViscousOperator` |
| `solver_lusgs.f90` | `LuSgs` | `TimeIntegrator` |
| `solver_props.f90` | `ConstantCpThermo` / `TableThermo` | `ThermoModel` |

这个"从模块到策略"的转变就是可插拔性的来源：每个文件都有明确的 concept 归属，新增同类方案时知道该往哪放、该满足什么契约、会被哪组测试自动覆盖。

### 12.2 重复计算与职责错位清单

这些问题在移植时**必须**消除，不能照搬：

| 问题 | 证据 | 新设计如何解决 |
| --- | --- | --- |
| 每个内部面通量算两次 | [solver_lusgs.f90:86-101](../src/solver/solver_lusgs.f90#L86-L101) 按单元×4 边调用 `roe_flux` | 面基 pass 1（§7） |
| 每步每单元 `prop_prim` 调 15–25 次 | `step_update_dt` 1 次 + `lusgs_face_spec` 4–8 次 + `roe_flux` 8 次 + `lusgs_update` 1 次 + `visc_prepare` 1 次 | `update_primitives` 一次（§7 步骤 1） |
| 梯度每面重算 2 次 × 4 面 | [solver.muscl.f90:67-68](../src/solver/solver.muscl.f90#L67-L68) 在 `muscl_interpolat` 内 | 每单元一次（§7 步骤 4） |
| 配置解析分散三处 | `visc_config`（含 `cfl/max_steps`）[solver_visc.f90:107-118](../src/solver/solver_visc.f90#L107-L118)；`prop_parse_config`；`mesh.f90` 的 `nozzle.conf` | 单一 `config_io`（§8） |
| 边界条件按边号硬编码 | [solver_bc.f90:24-92](../src/solver/solver_bc.f90#L24-L92)：`case(4)` 入口、`case(2)` 出口、`case(1)` 轴、`case(3)` 壁 | `BoundaryPatch.kind`（§5.6） |
| 轴/壁/入口/出口语义散落 | `solver_visc.f90` 里再写一遍 `case(e)` | 同上，策略集中在 `boundary.hpp` |
| 几何量每步现算 | [solver_lusgs.f90:93](../src/solver/solver_lusgs.f90#L93) `S = r_edge*edge_len` | `Face::area` 预计算 |
| 节点数/单元数同名 | [solver_general.f90:175-176](../src/solver/solver_general.f90#L175-L176) | `nnode_*` vs `nx()/ny()` |
| 死代码 | `step_explicit_test` / `step_commit` 仅服务于已注释掉的显式路径（[solver.f90:80-90](../src/solver/solver.f90#L80-L90)） | 不移植 |

---

## 13. 分阶段落地计划

### P0 基线冻结（0.5 天）

- [ ] 打 tag `legacy-fortran`；把 Fortran 源码移到 `legacy/`（保留可构建）。
- [ ] **确认配置的真实物理含义**：工作区 `viscosity sun` 是未知值，会打印 "Unknown viscosity model" 并保持 `VISC_OFF`（无黏）；已提交版本是 `viscosity table`。先跑一次 Fortran，从日志确认实际生效的模型。`data/output/` 里现有的 `*.sutherland` 产物无法从名字判断是哪个配置跑出来的。
- [ ] 把 `viscosity` 改成意图值（`sutherland` 或 `table`），重跑，记录日志中的模型行、最终残差与步数。
- [ ] 生成黄金场：`inviscid`、`sutherland`、`table`、`sod(n=50/100/200/400)`。
- [ ] 固定步长导出（关闭 CFL ramp），便于 P4 对比。
- [ ] 记录每个算例的配置快照 + SHA256 + 最终残差。

**验收**：`tests/data/` 下有可复现的黄金文件；`docs/` 里有一张"算例 → 配置 → 期望残差"的表。

### P1 骨架 + 几何对拍（2–3 天）

- [ ] CMake 骨架、9 个库目标（含 `exec`、`scheme` 的空壳）、CTest、CI 空跑。
- [ ] `core`（error/log/vec/types/fields/residual）、`config`。
- [ ] `mesh::Grid::from_nodes` + `validate()`。
- [ ] `mesh::generate`（样条 + 代数 + Hilgenstock）。
- [ ] `grid_io` 二进制读写。
- [ ] `nozzle2d mesh` 子命令。
- [ ] 空内核：`Simulation` 只做 `update_primitives` + 写输出。

**验收**：同一 `nozzle.conf` + `nozzle.csv` 下，C++ 生成的网格与 Fortran 的 `nozzle_mesh.vtk` 在面积、法向、`center`、`Minv`、`h_min` 上**逐位一致**（容差 0）；二进制网格往返无损。

> 这一步是整个计划里性价比最高的：它把最容易错、又最容易被"看起来能跑"掩盖的几何量一次性钉死。历史上 `c724ea9`（喉部拉长）和 `5bb15ed`（双圆弧连接）都是几何问题。

### P2 无黏内核（4–5 天）

- [ ] `thermo::ConstantCpThermo` + `TableThermo` + `Table1D`（含单测）。
- [ ] `discretization/concepts.hpp` 五个 concept —— **先写契约，再写实现**。
- [ ] `RoeRiemann` / `MusclRecon` / `BarthJespersen` / `NoLimiter` / `NoViscous` 按 concept 实现（含单测）。
- [ ] `BoundaryState` + 四个策略（axis / wall / inlet / outlet），逐条对照 `bc_interpolat_face` 的四个分支改写；三个 parity 陷阱按 §5.6.1 显式固定（边界不重构、边界对角全谱半径、残差域 interior）。
- [ ] `exec`：`Context` + `parallel_for`（先只实现 `Serial`）+ `Reducer`。
- [ ] `assemble_face_fluxes` + `assemble_residual`（面基）。
- [ ] `LuSgs` 实现 `TimeIntegrator`。
- [ ] `ConvergenceMonitor` + `CflRamp`。
- [ ] `nozzle2d sod` + `nozzle2d solve`（无黏，直接走 `Scheme` + `Simulation<Scheme>`）。

> **不要"先写自由函数、以后再包装成策略"**。P2 第一天就按 concept 写，`Simulation` 第一天就以 `Scheme` 为模板参数。否则 P4-e 会变成一次全量返工——这正是很多"重写时说要模块化、最后没模块化"的项目栽跟头的地方。

**验收**：
- Sod 的 L1 收敛阶与 `docs/sod_validation.md` 一致（一阶 ~0.89、二阶 ~1.0×，允许 ±0.03）；
- 喷管无黏场对 Fortran 黄金数据 ≤ 1e-10；
- 熵修正计数与 Fortran 同量级（注意：Sod 不触发修正，需要跨声速算例）。

### P3 黏性与表物性（3–4 天）

- [ ] `TransportModel`（const/Sutherland/table）。
- [ ] `prepare_viscous` + `viscous_flux` + `viscous_source`。
- [ ] `TableThermo` 的 `e/h/T(e)/T(h)` 全链路对拍。
- [ ] `nozzle2d validate --case visc`。

**验收**：`results_sutherland` 黄金数据 ≤ 1e-10；表物性算例的 `T` 场对 Fortran ≤ 1e-10。

### P4 优化与接缝落地（5–7 天）

分两半：先做性能（P4-a/b/c），再把接缝补齐到"能放心试验新格式与新后端"的程度。

- [ ] P4-a 面基化收尾（若 P2 已做则跳过）+ 索引/布局审计。
- [ ] P4-b `exec::parallel_for` 接上面循环（OpenMP）。
- [ ] P4-c 接上单元循环 + 残差走 `Reducer`。
- [ ] P4-d `exec::Context` 从配置读（`--threads` / `threads = N`），`Serial` 与 `OpenMP` 两条路径都过回归。
- [ ] P4-e `scheme/registry.hpp` 落地：至少注册 4 个组合（`roe-const`、`roe-table`、`roe-none`、`roe-bj`），`make_stepper` 可用。
- [ ] P4-f `tests/scheme/` 注册表驱动的一致性测试（§11.2 第 7 条）。
- [ ] P4-g `nozzle2d study` 子命令（§5.8.7），把 `run_sod_validation.py` 的方案矩阵搬进来。
- [ ] P4-h `nozzle2d bench` 子命令（§10.4），输出 `bench.csv`。

**验收**：
- 同一算例单线程 ≥ 3×（对 Fortran `-O2`）；8 线程 ≥ 15×；所有回归仍通过（≤ 1e-10）；
- 同线程数下 `bench` 的 `checksum` 逐位可复现；
- **接缝验收**：另一个人在不读 `solver` 源码的前提下，只看 §5.8.5 的 5 步清单，能独立加一个限制器并跑通 `study` —— 这是"模块化是否真的成立"的唯一可信测试。

### P5（可选）研究性扩展（按需）

不属于本次交付，但接口已就位，可按需启动：

| 实验 | 落点 | 预期工作量 |
| --- | --- | --- |
| 加 HLLC / AUSM+ | `discretization/riemann/` + 注册表 | 1–2 天 |
| 加 WENO / 高阶重构 | `discretization/recon/`（concept 已允许大模板） | 3–5 天 |
| 换时间推进（RK3 / 双时间步 / GMRES） | `solver/` 新文件实现 `TimeIntegrator` | 2–4 天 |
| TBB / 自建线程池后端 | `exec/backend_*.cpp` | 2–3 天 |
| LU-SGS 波前并行 | `solver/` 新 `TimeIntegrator` 实现 | 3–5 天 |
| MPI 区域分解 | `HaloExchange` 实现 + `DomainView` 真实化 | 1–2 周 |

### 总计

约 **20–26 人日**（熟悉代码的前提下）。P0/P1 不可压缩；P2–P4 可按人力并行（两人：一人做 thermo+disc+scheme，一人做 mesh+solver+exec）。P4-e~h 这四项是"为后续试验买单"的部分，约 3–4 人日——如果明确不做格式试验与并行研究，可以砍掉，但也就回到了"能跑但不能试"的状态。

---

## 14. 待决策项（ADR）

### ADR-1 索引与存储序：`idx = y*nx + x`，x 最快

- **决定**：分量数组内 x 连续，循环 x 在内层。
- **理由**：与 Fortran 列主序一致，迁移时循环体不用重写；与常见图像/网格约定一致。
- **代价**：与 `std::mdspan` 默认 row-major 的 `(i,j)` 语义需要一次映射（`mdspan<double, dextents<int,2>, layout_left>` 或手动 `extents`）。
- **状态**：已决定。

### ADR-2 Roe 平均密度：采用标准形式，修正文档

**发现**：

- 2D 代码实际使用的是标准形式 `rho_ave = sqrt(rhoL) * sqrt(rhoR)`（[solver_roe.f90:70-72](../src/solver/solver_roe.f90#L70-L72)），并且自首个提交 `2c0106a` 起就是标准形式；项目形式只出现在**注释**里（`git log -L 70,75:src/solver/solver_roe.f90` 可查）。
- 1D Sod 模块把两种形式都实现了，且默认 `ROE_DENSITY_PROJECT`（[sod_roe.f90:19-21](../src/sod/sod_roe.f90#L19-L21)、[sod.f90:40](../src/sod/sod.f90#L40)）。
- 验证文档 §7.3 断言"现有代码：`rho_ave = ((sqrt+sqrt)/2)^2`"（[sod_validation.md:504-510](sod_validation.md#L504-L510)），与 2D 代码不符。

**结论**：文档描述的是 1D 验证程序的默认模式，被误写成"现有代码"。2D 求解器一直是标准形式。

- **决定**：C++ 实现 `RoeDensity::Standard` 作为唯一生产路径；`Project` 仅保留在 `nozzle2d sod` 的研究模式下，供复现 §5.5 的对比表。
- **行动**：修正 `docs/sod_validation.md` §7.3 与 `src/sod/README.md` 的措辞；在 `riemann.hpp` 注释里写清这段历史。
- **影响**：无——2D 数值不变。

### ADR-3 轴线上 `1/r` 源项：按解析极限处理

- **现状**：`p/r`、`v/r`、`tau_tt/r` 一律用 `max(r, 1e-12)` 截断（[solver_lusgs.f90:138](../src/solver/solver_lusgs.f90#L138)、[solver_visc.f90:312-315](../src/solver/solver_visc.f90#L312-L315)）。注释已承认"cfl 超过约 10 后轴线附近容易出现极限环"（[solver.f90:74-76](../src/solver/solver.f90#L74-L76)）。
- **选项**：
  1. 保持截断（等价优先）；
  2. 轴线上用径向动量方程的对称条件 `∂p/∂r = 0`、`v = 0`，源项取单元平均的解析值；
  3. 用 `r_cell` 的第一层有限体积平均而不是中心值。
- **建议**：P2/P3 保持 (1)，P4 之后单独开 ADR 做 (2)+(3)，并用"轴线附近残差随网格加密的收敛性"作为验收。
- **状态**：待定（不阻塞移植）。

### ADR-4 变比热 Roe 的声速闭合

- **现状**：`gam_face = 0.5*(γL+γR)`，`a² = (γ_face−1)(H_ave − |V_ave|²/2)`（[solver_roe.f90:79-81](../src/solver/solver_roe.f90#L79-L81)）。这是近似：左右声速 `al/ar` 与 `a_ave` 不自洽。
- **选项**：
  1. 保持（等价优先）；
  2. 对 `(γ−1)` 做 Roe 平均；
  3. 用 `a_ave = sqrt((γ_face−1)(H_ave − q²/2))` 但 `γ_face` 取 `(cp/cv)` 的 Roe 平均。
- **建议**：P2 保持 (1)；P4 之后用 Sod/跨声速算例量化差异，再决定。
- **状态**：待定。

### ADR-5 配置格式：TOML + 一次性迁移

- **选项**：TOML（toml++，header-only，~3 万行）；自写 key-value（200 行）；JSON。
- **建议**：TOML + `config migrate` 子命令。自写解析器的问题正是现状：三处解析器已经漂移（例如 `viscosity sun` 静默落空）。
- **状态**：待定（P1 前必须定）。

### ADR-6 路径解析基准

- **现状**：`table_dir ./data/input` 相对**当前工作目录**（[solver_props.f90:680-694](../src/solver/solver_props.f90#L680-L694)），所以必须在项目根目录运行；`run_solver.bat` 依赖这一点。
- **建议**：相对配置文件所在目录解析，`--cwd` 保留旧行为。这会让 `run_*.bat` 里的 `cd` 可以去掉。
- **状态**：待定（P1 前定）。

### ADR-7 输出格式

- **现状**：`save_field_data` 写 "SCALARS density double 1" 但每行输出 4 个分量（[solver_general.f90:184-190](../src/solver/solver_general.f90#L184-L190)），**这个文件并不是合法 VTK**；后处理靠 `scripts/make_vtk.py` 二次转换。`data.out` 11.7 MB、`data.out.prim.csv` 33.8 MB 均为 ASCII。
- **建议**：主输出改二进制 `.vtu`（XML，appended raw，可选 zlib）；`csv` 默认关闭，`--csv` 打开。黄金数据用二进制 `fields.bin`（自描述头：ncell、分量数、字节序）。
- **状态**：待定（P1 定，影响 P2 的对比工具）。

### ADR-8 单二进制还是双二进制

- **决定**：单二进制 `nozzle2d` + 子命令。
- **理由**：共享 `Grid` 类型（不再靠 ASCII VTK 传）；`sod`/`validate`/`compare` 都变成子命令；`run_*.bat` 三件套可以删。
- **状态**：已决定。

### ADR-9 方案组合：打包成 `Scheme`，由注册表限定实例化范围

- **背景**：6 个策略参数（物性 / Riemann / 重构 / 限制器 / 黏性 / 时间推进）自由组合会产生 `2×2×2×3×2×2 = 96` 个 `Simulation` 实例，每个实例编译 2–4 s、二进制约 150 KB。
- **选项**：
  1. 六参数全自由：`Simulation<Th, Ri, Rec, Lim, Vis, Ti>`；
  2. 打包成 `Scheme` + 注册表限定组合（推荐）；
  3. 不做模板，每步走虚函数。
- **决定**：(2)。
- **理由**：(1) 编译时间与二进制失控，且"支持哪些方案"这个问题没有单一答案；(3) 每步虚调用本身便宜，但内层循环失去内联与向量化，实测通常损失 20–40%——与"可插拔"并不冲突，因为可插拔只需要在**外层**分派。
- **代价**：新增方案要在 `instantiate.hpp` 显式登记一行。这是特性而非缺陷：注册表就是"当前支持矩阵"的唯一真相，评审时一眼看完。
- **状态**：已决定。

### ADR-10 并行接缝：只做"循环 / 归约 / halo"三级，不做任务图

- **背景**：后续要做并行加速研究，需要能低成本试不同后端（OpenMP、TBB、MPI、GPU）。
- **选项**：
  1. 现在引入 Kokkos / RAJA 这类性能可移植框架；
  2. 自建 4 个窄接缝（`Context` / `parallel_for` / `Reducer` / `HaloExchange`）；
  3. 直接用 `#pragma omp`，不留抽象。
- **决定**：(2)。
- **理由**：(1) 引入大依赖与学习成本，而本项目的数据布局（结构化网格 + 面/单元两级循环）根本用不到那类框架的抽象能力；(3) 换后端要改遍所有循环，正是要避免的。
- **代价**：若将来上 GPU，`parallel_for` 的 GPU 实现需要另写 kernel 启动与 H2D/D2H 拷贝；但 K1–K5（§5.9.2）保证内核函数体可原样复用。
- **状态**：已决定。

### ADR-11 现在是否引入 TBB / Kokkos / Thrust

- **决定**：现在不引入。`exec` 保持 header-only + 可选 OpenMP。
- **复审触发条件**（满足任一即重新评估）：
  1. 需要嵌套并行或任务依赖（`parallel_for` 表达不了）；
  2. 需要 GPU 后端；
  3. OpenMP 的 `schedule` 策略无法满足负载均衡（例如网格极不均匀）。
- **状态**：已决定（含复审条件）。

### ADR-12 物理边界：用边界面状态数组，不引入 ghost cell 环

- **现状（已核实）**：单元容器只有 `total_x × total_y`，无外围层（[solver_general.f90:110](../src/solver/solver_general.f90#L110)）；边界靠索引越界判断（[solver_roe.f90:49-52](../src/solver/solver_roe.f90#L49-L52)）；另一侧状态由 `bc_interpolat_face` 现场合成（[solver_bc.f90:14-99](../src/solver/solver_bc.f90#L14-L99)）。"没有 ghost cell"是事实。
- **选项**：
  1. 保持现状（通量循环里直接合成面状态，内部/边界两套分支）；
  2. 引入真 ghost 环（每方向 +1 层，每步 fill）；
  3. 边界面状态数组 + 统一面循环（推荐）。
- **决定**：(3)。
- **理由**：
  - 边界状态只被它自己那个面消费一次，不进入邻居梯度、不进入限制器 stencil、不参与 LU-SGS 邻接项。存在面上（≈36 KB）比为它加两圈单元（≈1.5 MB 且会被 stencil 扫到）更省也更安全。
  - 面循环统一为"每个面都有左右状态"，`neighbor == kInvalidCell` 只决定右状态来源。
  - 能与 Fortran 保持逐位一致，满足 P2/P3 的 parity 验收。
- **代价**：边界面默认不重构（保持现状一阶）。要二阶需显式开启并重新验证（见 P5）。
- **必须记录的三个 parity 陷阱**（详见 §5.6.1）：边界面不重构、LU-SGS 边界面用全谱半径、残差只统计内部单元。三者都是"换结构就会变"的地方，必须在配置里显式固定。
- **与 MPI 的关系**：物理边界与分区边界是两回事。前者用边界面数组，后者（`HaloExchange` + `DomainView`）才需要单元 halo。**并行本身不需要 ghost 环。**
- **未来换实现的路径**：若要引入 ghost 环（高阶边界处理、重叠网格），只替换 `BoundaryState` 的内部实现，`at(FaceId)` 签名不变，调用方零改动。
- **状态**：已决定。

---

## 15. 风险与对策

| 风险 | 可能性 | 影响 | 对策 |
| --- | --- | --- | --- |
| 移植后"能跑但不等价"，找不到差异点 | 中 | 高 | P1 几何逐位对拍；P2/P3 用固定步数+固定 dt 比较场；先单元后集成 |
| 黄金数据本身是错的（如 `viscosity sun` 静默关闭） | **高** | 高 | P0 必须先跑 Fortran 确认日志与物理配置 |
| 面基化改变舍入，回归全部"失败" | 高 | 中 | 容差分层（§11.4）；P4 前先做 P2 的单元基版本 |
| 边界处理结构改变（面状态数组化）导致 parity 断裂 | 中 | 高 | 三个陷阱显式固定（§5.6.1）；边界二阶重构推到 P5，不在 P2/P3 开启 |
| 重构与移植同时改公式，无法归因 | 中 | 高 | P2/P3 只做等价移植；公式改进全部推到 P4 之后 |
| 模板导致编译时间爆炸 | 中 | 中 | 打包 `Scheme` + 注册表限定实例化（§5.8.6、ADR-9）；`instantiate.hpp` 是唯一实例化点 |
| 网格生成的 Gauss-Seidel 顺序被并行化破坏 | 中 | 中 | `mesh` 不链 `exec`、不并行（生成是一次性的，耗时远小于求解） |
| **接缝无人使用而腐化**（写了 concept/注册表，但一年只加过一个方案，接口长歪） | 中 | 中 | 每个接缝必须在 P4 有真实使用者（`study`/`bench`）；§5.9.4 的接缝预算表逐条给"要/不要"；无使用者的接缝直接删 |
| **并行化后数值不可复现 / 加速比不线性** | 高 | 中 | `Reducer` 固定树归约 + `deterministic_reduction`；`bench` 输出 `checksum`；先测串行占比再决定是否做波前并行（§10.4） |
| 过度设计（为不存在的需求加抽象） | 中 | 中 | §5.9.4 的"不要"清单：不做通用网格接口、不做任务图、不做 GPU 运行时、不做后端热切换 |
| 文档与代码继续漂移（如 ADR-2） | 高 | 中 | 每个 ADR 落地时同步改文档；CI 里加 `docs` 链接检查 |

---

## 16. 附录：术语与参考

### 16.1 现有文档索引

| 文档 | 内容 | 与本文的关系 |
| --- | --- | --- |
| [sod_validation.md](sod_validation.md) | Sod 收敛阶、熵修正、限制器研究 | P2 的验收基准；§7.3 需按 ADR-2 修正 |
| [thermo_tables.md](thermo_tables.md) | 变比热物性表与验证 | P3 的验收基准 |
| [viscous_validation.md](viscous_validation.md) | 黏性算例验证 | P3 的验收基准 |
| [../src/mesh/README.md](../src/mesh/README.md) | 网格生成参数说明 | `GeneratorConfig` 的字段来源 |
| [../src/sod/README.md](../src/sod/README.md) | Sod 程序说明 | `nozzle2d sod` 的 CLI 设计来源 |

### 16.2 关键常量（必须保持一致）

| 量 | 值 | 出处 |
| --- | --- | --- |
| `R` | 409.56 J/(kg·K) | [solver_general.f90:10](../src/solver/solver_general.f90#L10) |
| `pc` | 4.0e6 Pa | 同上 |
| `Tc` | 3400 K | 同上 |
| `pa` | 101325 Pa | 同上 |
| `Ta` | 300 K | 同上（当前未使用） |
| `L_ref` | 1 m | `t_ref = 1/a_ref` 隐含 |
| `rho_ref` | `pc/(R·Tc)` | [solver_general.f90:28](../src/solver/solver_general.f90#L28) |
| `a_ref` | `sqrt(1.4·pc/rho_ref)` | 注意用的是 1.4 而非 γ=1.16，**保留这个不一致**以维持残差量级可比 |
| `U_ref` | `[rho_ref, rho_ref·a_ref, rho_ref·a_ref, pc]` | 同上 |
| 熵修正 | Harten-Hyman（无参数） | [solver_roe.f90:137-158](../src/solver/solver_roe.f90#L137-L158) |

### 16.3 修订记录

| 版本 | 日期 | 变更 |
| --- | --- | --- |
| v0.1 | 2026-12-02 | 初稿：依赖图、接口签名、数据布局、迁移映射、ADR |
| v0.2 | 2026-12-02 | 增加可插拔方案层（§5.8：五个 concept、`Scheme`、注册表、分派提升、新增方案 5 步、实例化预算、`study`）；增加并行接缝（§5.9：`Context`/`parallel_for`/`Reducer`/`HaloExchange`、K1–K5、接缝预算）；重写 §10（后端路线、`bench` 指标、三条研究纪律）；新增 ADR-9~11、P4-d~h 与 P5 扩展表；原则增至 9 条（P8/P9） |
| v0.3 | 2026-12-02 | 明确边界处理设计：`BoundaryState`（边界面数组）+ 统一面循环，替代 `std::function` 版 `BoundaryPolicy`（§5.6.1）；列出三个必须显式固定的 parity 陷阱（边界不重构 / 边界对角全谱半径 / 残差域）；新增 ADR-12 与 P2 检查项；澄清物理边界与 MPI halo 的分工 |
