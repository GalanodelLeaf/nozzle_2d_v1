# 二维喷管热物性表插值与变比热求解

> 新增：`src/solver/solver_props.f90`（物性表加载与插值、热物性接口）、
> `src/solver/solver_output.f90`（原始量 CSV 输出）
>
> 集成：`solver.f90`、`solver_general.f90`、`solver_visc.f90`、`solver_bc.f90`、
> `solver_roe.f90`、`solver_lusgs.f90`、`solver_step.f90`、`solver_init.f90`
>
> 验证：`scripts/test_props.f90`（物性/插值单元测试）、`scripts/build_props_test.ps1`、
> `scripts/plot_thermo_validation.py`（残差收敛对比图）、
> `scripts/test_visc_flux.f90`（黏性通量回归）、`scripts/build_visc_test.ps1`
>
> 配置：`data/input/solver.conf`（默认 `thermo table` + `viscosity table`）

---

## 0. 结论摘要

1. **新增 `solver_props` 模块**：读取组员在 `data/input` 下生成的三张
   温度-物性表（`transportData_fr_mu.txt`、`transportData_fr_cp.txt`、
   `transportData_fr_gamma.txt`），提供二分查找 + 线性/对数插值、超范围截断，
   并统一提供 `mu(T)`、`cp(T)`、`cv(T)`、`gamma(T)`、`e(T)`、`h(T)`、
   `a(T)`、`T(e)`、`T(h)` 以及守恒量到原始量的换算。
2. **求解器支持两种热力学模型**，由 `solver.conf` 的 `thermo` 键切换：
   - `const`：量热完全气体（改造前的模型，作为回归基准）；
   - `table`：变比热（热完全气体），`cp`、`gamma` 由表插值，
     `p = ρRT`、`e = ∫cv dT`（`cv = cp - R`）、`a² = γ(T) R T`。
3. **常数模型的行为保持不变**：同一网格、同一配置下，改造后的程序与
   `git` 中改造前版本的 30 步残差历史相对差 < `1e-5`，400 步残差历史最大
   相对差 `2.9e-4`（中位数 `4.7e-6`），400 步流场 `ρ/p/T/Mach` 相对差
   `~1e-5`，均为浮点舍入放大所致（见 §5.2）。
4. **黏性模型新增 `table`**：`mu` 由 `mu(T)` 表对数插值给出（替代 Sutherland），
   导热系数按 `k = μ cp(T)/Pr` 计算，扩散步长中的 `cv` 也来自物性表。
5. **单元测试全部通过**（10 组）：表读取鲁棒性、节点/中点插值、截断计数、
   `e↔T` 往返、`cp/cv/gamma/h` 一致性、`prop_prim` 恢复、常数模型退化、
   物性单调性。黏性通量测试在改造后仍然通过（相对误差 `2.41e-12`）。
6. **变比热算例稳定收敛**：同一工况下 `table` 与 `const` 的 400 步 `L2` 残差
   处于同一量级（见 §5.3），温度始终落在物性表范围内（无需截断），
   1000 步生产算例（`data/input/solver.conf`）见 §5.4。

---

## 1. 物性表格式与数据

### 1.1 文件格式

三张表都是两列纯文本：第一列温度 `T[K]`（严格单调递增），第二列物性值。
读取器 `table_load` 允许：

- 空行；
- 以 `#`、`!`、`%` 开头的注释行；
- 文本表头（任何前两列不能解析为数字的行都会被跳过并计数上报）；
- 逗号/分号/制表符分隔（内部统一替换为空格），多余列忽略。

加载时会校验：节点数 ≥ 2、温度严格递增；变比热模式下还要求
`cv = cp - R > 0`。校验失败直接 `error stop`，因为物性错误无法靠迭代修正。

### 1.2 数据规模

| 表 | 节点数 | 温度范围 | 数值范围 |
| --- | --- | --- | --- |
| `transportData_fr_mu.txt` | 640 | 280–4000 K | `1.2811e-5` – `1.0957e-4 Pa·s` |
| `transportData_fr_cp.txt` | 640 | 280–4000 K | `1554.2` – `2475.5 J/(kg·K)` |
| `transportData_fr_gamma.txt` | 640 | 280–4000 K | `1.35661` – `1.19766` |

### 1.3 两张表隐含的气体常数

由 `cp`、`gamma` 反推 `R = cp(γ-1)/γ`，三张表在全温区给出一致值
`R ≈ 408.56 J/(kg·K)`，而求解器中 `solver_general` 的 `R = 409.56`，
相差约 **0.245%**（组员生成表时所用气体常数与代码常量略有差异）。

处理方法：

- **能量/焓**用 `cp` 表：`cv = cp - R`，保证 `e`、`h`、`k` 与 `cp` 自洽；
- **声速**用 `gamma` 表：`a² = γ(T) R T`，保证与 `p = ρRT` 的等熵关系自洽；
- 两者各自用在该用的位置，0.245% 的差异对结果影响远小于离散误差；
  如需完全一致，把 `gamma` 表按 `γ = cp/(cp - R)` 重建即可（`solver_props`
  提供了一个内部一致性检查，偏差超过 2% 会在启动时提示）。

### 1.4 温度范围与截断

算例的静温分布约为 1470–3380 K（1000 步生产算例为 1488–3376 K），
完全落在表内，不会触发截断。若越界，
`table_eval` 会按端点值截断（clamp），首次越界时打印一次提示并累计次数；
`prop_clamp_T` 在由温度构造状态时把 `T` 限制到表范围内。

---

## 2. 模块设计：`solver_props`

### 2.1 数据结构

```fortran
type :: PropTable
    integer :: n                     ! 节点数
    real(8), allocatable :: x(:)     ! 节点温度
    real(8), allocatable :: f(:)     ! 节点物性值
    real(8) :: xmin, xmax            ! 自变量范围
    integer :: interp                ! INTERP_LINEAR / INTERP_LOGLOG
    integer :: n_clamp               ! 越界截断次数
    logical :: warned                ! 是否已提示越界
    character(len=64) :: label
end type
```

模块内持有 `mu_tab`、`cp_tab`、`gam_tab`，以及由 `cp` 表构造的
`e_tab`、`h_tab`（节点上的累计值，用于反查温度）。

### 2.2 插值

二分查找定位区间 `[T_i, T_{i+1}]`，然后：

- 线性：`f = f_i + t (f_{i+1} - f_i)`，`t = (T - T_i)/ΔT`；
- 对数-对数（黏度默认）：`ln f = ln f_i + t (ln f_{i+1} - ln f_i)`，
  `t` 由 `ln T` 计算。

对数插值对 `mu(T)` 更贴合 Sutherland 型幂律：在表中点，对数插值与线性
插值之差的相对量级为 `1.8e-7`（表足够密，两种方式差别很小）。若表中出现
非正值，自动退回线性插值。

### 2.3 热力学量

**常数比热（`thermo const`）**

```text
cp = γR/(γ-1)，cv = R/(γ-1)，e = cv T，h = cp T，a² = γRT
```

**变比热（`thermo table`）**

由于 `cp` 在节点间线性，`cv = cp - R` 也线性，因此 `e` 可以解析积分：

```text
e(T) = e_i + cv_i ΔT + ½ s ΔT²，s = (cv_{i+1} - cv_i)/ΔT
e(Tmin) = cv(Tmin) Tmin          ! 与常数模型在表下端取值一致
h(T) = e(T) + R T
p = ρ R T，a² = γ(T) R T
```

由内能反查温度时解二次方程，采用数值稳定的形式：

```text
ΔT = 2 Δe / ( cv_i + sqrt(cv_i² + 2 s Δe) )
```

避免 `s → 0` 时的相消误差。`h → T` 同理（导数换成 `cp`）。

**守恒量 → 原始量**（`prop_prim`，全求解器唯一入口）：

```fortran
call prop_prim(U, rho, u, v, p, T, a, H)
```

内部先算 `e = E/ρ - |V|²/2`，反查 `T`，再给 `p = ρRT`、
`a = a(T)`、`H = (E+p)/ρ`。常数模型下 `T = e/cv`，于是
`p = (γ-1)(E - ρ|V|²/2)`，与改造前逐位一致。

### 2.4 接口一览

| 接口 | 含义 |
| --- | --- |
| `prop_parse_config(key, val, handled)` | 解析热物性配置键（供 `visc_config` 调用） |
| `prop_init(need_mu_table)` | 按配置加载表、构造 `e/h` 表、打印摘要 |
| `prop_mu(T)` | 动力黏度（表模式） |
| `prop_cp(T)` / `prop_cv(T)` | 定压/定容比热 |
| `prop_gam(T)` | 比热比（由 gamma 表，用于声速） |
| `prop_gam_cv(T)` | 比热比（由 `cp/(cp-R)`，用于雅可比/扩散系数） |
| `prop_e(T)` / `prop_h(T)` | 比内能/比焓 |
| `prop_T_from_e(e)` / `prop_T_from_h(h)` | 由内能/焓反查温度 |
| `prop_a(T)` | 声速 |
| `prop_clamp_T(T)` | 把温度限制到物性表范围内 |
| `prop_total_energy(rho,T,u,v)` | 由 `(ρ,T,V)` 组装总能量 |
| `prop_prim(U, ...)` | 守恒量 → 原始量（含总焓 `H`） |
| `prop_p_from_U(U)` | 只取压力 |
| `table_load/table_eval/table_invert` | 通用表读取与插值（单元测试可直接调用） |

### 2.5 模块依赖

```text
solver_general (R、日志、网格、残差统计)
      ↑
solver_props  (物性表与热物性)
      ↑
solver_bc / solver_visc / solver_roe / solver_lusgs / solver_step / solver_init
      ↑
solver_output (原始量 CSV) ← solver_output 同时 use solver_general 与 solver_props
      ↑
solver.f90
```

`solver_props` 只依赖 `solver_general`（气体常数与打印接口），
`solver_general` 不再依赖任何物性模块；原本放在 `solver_general` 的
`save_flow_csv` 需要物性换算，因此移到新的 `solver_output` 模块，避免循环依赖。

---

## 3. 求解器改造

### 3.1 文件级改动

| 文件 | 改动 |
| --- | --- |
| `src/solver/solver_props.f90` | **新增**：表加载/插值/热物性/`prop_prim` |
| `src/solver/solver_output.f90` | **新增**：`save_flow_csv`（用 `prop_prim` 输出 `p,T,mach`） |
| `src/solver/solver_general.f90` | 删除 `QuadMesh%gamma` 与 `sol_solve_basic`，保留 `R` 与外层接口 |
| `src/solver/solver_visc.f90` | 新增 `VISC_TABLE`；`k = μ cp(T)/Pr`；`k`、`α`、`prim` 全部走物性接口；配置文件解析改为手动拆分键值（路径含 `/` 时列表输入会截断） |
| `src/solver/solver_bc.f90` | 入口等熵关系用 `R/cp(T0)` 作指数、总焓差用 `h(T)`；面能量用 `e(T)` |
| `src/solver/solver_roe.f90` | 声速/总焓由 `prop_prim` 给出；`a_ave² = (γ_face-1)(H_ave - |V_ave|²/2)`，`γ_face = (γ_l+γ_r)/2` |
| `src/solver/solver_lusgs.f90` | 谱半径/几何源项用 `prop_prim`；雅可比取局部 `γ = cp/cv`；正性保护中的 `dp` 解析线性化（见 3.3） |
| `src/solver/solver_step.f90` | 时间步长的 `p`、`a` 走物性接口 |
| `src/solver/solver_init.f90` | 一维等熵初场用 `gamma_init`，能量由 `e(T)` 组装，保证初场满足 `p = ρRT` |
| `src/solver/solver.f90` | 调用 `prop_init(need_mu_table = visc_model == VISC_TABLE)`，`save_flow_csv` 改从 `solver_output` 引入 |

### 3.2 关键点：取消 `meshes%gamma` 字段

改造前每个单元缓存一个 `gamma`（初场里硬编码为 1.16），所有压力、声速都由它
反算。这相当于把气体冻结在初场温度对应的比热比上。改造后：

- 守恒量到原始量只走 `prop_prim`，`T` 由 `e` 反查，`p = ρRT`；
- 声速用 `a(T)`；
- 需要“常数 γ 形式的解析式”的地方（LU-SGS 的解析雅可比），
  用局部 `γ = cp/cv`，使 `p = (γ-1)ρe`、`H = γE/ρ - ½(γ-1)|V|²` 精确成立。

### 3.3 LU-SGS 中的压力正性保护

`lusgs_update` 用 `dp` 判断并限制修正量。变比热下由 `p = ρRT`、`T = T(e)`：

```text
dp = R T dρ + (R/cv) [ dE - u d(ρu) - v d(ρv) - (e - |V|²/2) dρ ]
```

常数比热时 `R/cv = γ-1`、`R T = (γ-1)e`，该式化简为原来的

```text
dp = (γ-1) ( dE - u d(ρu) - v d(ρv) + ½|V|² dρ )
```

因此常数模型的行为不变，变比热模型下仍是严格的局部线性化。

### 3.4 Roe 平均

变比热时 Roe 分解没有严格解，沿用标准近似：

- `(ρ, u, v, H)` 仍取 Roe 平均；
- 面声速 `a_ave² = (γ_face - 1)(H_ave - ½|V_ave|²)`，`γ_face` 取左右
  声速对应 `γ(T)` 的算术平均；
- 左右声速 `a_l, a_r` 和熵修正用的波速由各自单元温度给出。

常数比热时 `γ_face = γ_l = γ_r = γ`，与改造前的公式完全相同。

### 3.5 初始场

一维等熵面积-马赫关系仍用常数 `gamma_init`（默认 1.16）作为初场近似，
得到 `p₁、T₁、ρ₁、u₁` 后，能量改用 `E = ρ(e(T₁) + ½|V|²)` 组装。
这样初场在变比热模型下也是热力学一致的（`p = ρRT` 精确成立），
不会因为 `cv` 不同而在前几步产生人为的能量跳变。

---

## 4. 配置与运行

### 4.1 `solver.conf` 新增键

```text
thermo table                 # const / table
table_dir ./data/input       # 表目录
mu_table transportData_fr_mu.txt
cp_table transportData_fr_cp.txt
gamma_table transportData_fr_gamma.txt
mu_interp loglog             # linear / loglog
gamma 1.16                   # 常数模型的比热比
gamma_init 1.16              # 一维等熵初场用的比热比
viscosity table              # off / const / sutherland / table
```

`table_dir` 与 `*_table` 可以写成绝对路径或相对路径；只给相对文件名时按
`table_dir` 拼接。

### 4.2 运行

```text
run_solver.bat                                    # 默认：表物性 + mu 表黏性
fpm run nozzle_2d_solver -- -i ./data/output/nozzle_mesh.vtk ^
    -c ./data/input/solver.conf -o ./data/output/data.out
```

对照算例：

- `solver_sutherland.conf`：Sutherland 黏度 + 常数比热（改造前的基准）；
- `solver_inviscid.conf`：无黏 + 常数比热。

### 4.3 后处理

`*.prim.csv` 由求解器直接按物性模型写出（`p,T,mach` 一致）。
读守恒量 `data.out` 时，后处理脚本需要知道热力学模型：

```text
python scripts/plot_fields.py --thermo auto     # 默认，读 solver.conf 的 thermo 键
python scripts/plot_fields.py --thermo table --table-dir ./data/input
python scripts/make_vtk.py --thermo auto
```

`post_common.read_solution` 在 `thermo="table"` 时按 `e → T` 反查（与 Fortran
相同的解析二次求根），再由 `gamma(T)` 计算声速。

---

## 5. 验证

### 5.1 物性/插值单元测试

`scripts/build_props_test.ps1`（等价命令见文件头）：

| 检查项 | 结果 |
| --- | --- |
| 按默认路径加载三张表 | 640 节点，280–4000 K |
| 注释/表头/逗号/多余列解析 | 3 行有效数据，`xmax = 500` |
| 节点处插值 | 最大相对误差 `0.0` |
| 线性中点插值 | 与两端平均一致 |
| 对-对数中点插值 | 与解析式一致，与线性值差 `1.8e-7` |
| 越界截断 | 返回端点值，计数 = 2 |
| `e ↔ T` 节点往返 | 最大温度误差 `0 K` |
| `e` 与 `cp` 积分 | 中点误差 `< 1e-8` |
| `cp/cv/gamma/h/a` 一致性 | 通过（`gam_cv` 与 `gamma` 表相差 < 1%） |
| `prop_prim` 恢复 `p,T,u,v,a,H` | 最大相对误差 `0.0` |
| 常数模型退化为 `(γ-1)(E-½ρ|V|²)` | 相对差 `1.4e-16` |
| `mu`、`cp` 递增、`gamma` 递减 | 通过 |

### 5.2 常数比热回归：与改造前同网格对比

为确认“改造不改变原有常数模型的行为”，用 `git show` 取出改造前的
`solver` 源码，在同一网格（`data/output/nozzle_mesh.vtk`，370×99 单元）、
同一配置（`viscosity sutherland`、常数比热、CFL ramp 相同）下各跑 400 步：

| 对比项 | 最大相对差 |
| --- | --- |
| 30 步 `res_ρ` | `3.0e-6` |
| 400 步残差历史（全部 4 分量 × 全部行） | `2.9e-4`（中位数 `4.7e-6`） |
| 400 步流场 `ρ` / `p` / `T` / `Mach` | `4.4e-5` / `3.1e-5` / `3.4e-5` / `5.8e-5` |
| 400 步流场 `v` | 绝对差最大 `0.042 m/s`（`v` 量级 `10² m/s`） |
| 400 步流场 `T`、`p` | 绝对差最大 `0.084 K`、`14.8 Pa` |

差异只来自 `T = e/cv` 与 `T = p/(ρR)` 的浮点舍入顺序，在 400 步的非定常
瞬态里被非线性放大到 `1e-5` 量级；两条残差曲线在图上完全重合，属于预期范围。

### 5.3 变比热与常数比热的收敛性对比

同一网格、同一工况（`pc = 4 MPa`、`Tc = 3400 K`、`pa = 101325 Pa`、
`cfl 0.5 → cfl_max 7.5`），400 步后的全局 `L2` 残差与最大残差：

| 量 | `thermo table` + `viscosity table` | `thermo const` + `viscosity sutherland` |
| --- | --- | --- |
| `l2(ρ)` | `8.19e-3` | `5.80e-3` |
| `l2(ρu)` | `1.18e-2` | `9.37e-3` |
| `l2(ρv)` | `1.08e-2` | `8.74e-3` |
| `l2(E)` | `4.33e-2` | `4.37e-2` |
| `max res` | `0.223 / 0.247 / 0.361 / 1.155` | `0.165 / 0.148 / 0.312 / 1.243` |

两者残差同量级、都在单调下降，没有出现振荡或发散；变比热算例的
温度分布 `1469–3378 K`、`Mach 0.27–3.46`，全部落在物性表范围内。

![变比热与常数比热的残差历史对比](figures/thermo_table_residuals.png)

（`scripts/plot_thermo_validation.py` 生成：左为全局 `L2` 残差、右为最大残差，
四条曲线对应四个守恒分量。）

### 5.4 1000 步生产算例

`data/input/solver.conf`（`thermo table` + `viscosity table`，`max_steps 1000`，
370×99 单元）：

```text
steps 1000
res   2.1241E-01   1.9905E-01   3.1538E-01   1.1300E+00
l2    5.8804E-03   4.9035E-03   8.9419E-03   3.0419E-02
```

同一网格、同一工况下改造前程序（常数比热 + Sutherland，1000 步）为：

```text
res   1.7857E-01   1.9800E-01   3.3888E-01   1.3105E+00
l2    4.3565E-03   3.9115E-03   7.1931E-03   3.2166E-02
```

- 两者的残差水平与下降趋势一致（变比热的 `l2_E` 甚至略低），说明物性表的引入
  没有破坏原有离散格式的收敛性；
- 1000 步内都没有达到 `eps_abs = 1e-3`（`conv_norm l2`），这是该算例
  （无滑移壁面 + 轴对称喉部 + CFL 上限 7.5）本身的收敛特性——改造前后的程序
  在这一点上表现相同；
- 终场范围：`T = 1488–3376 K`、`p = 4.18e4–3.82e6 Pa`、
  `ρ = 0.056–2.76 kg/m³`、`Mach 0.259–3.392`（近轴线出口 `Mach 3.39`）；
  温度全部落在物性表 280–4000 K 范围内，日志中**没有**任何截断提示；
- 计算开销：同一网格、同一配置跑 100 步，`table` 约 `35 s`，`const` 约 `24 s`
  （约 1.5 倍）。变比热的额外开销主要来自每步、每个面多次
  `e → T` 反查（二分 + 一次开方），以及 `cp` 表的插值。

![变比热算例流场](figures/thermo_table_fields.png)

（`thermo table` + `viscosity table`，1000 步：Mach、压力、温度、密度、速度
与径向速度云图；`plot_fields.py --thermo auto` 生成。）

### 5.5 黏性通量单元测试回归

`scripts/test_visc_flux.f90` 改用 `solver_props` 构造 `gamma = 1.4` 的线性场后：

```text
face normal n = (-0.283066, 0.959101)
relative error = 2.4099e-12      ! 线性场黏性通量
source relerr  = 1.7623e-16      ! 轴对称 -τ_θθ/r 源项
PASS flux / PASS source
```

---

## 6. 限制与注意事项

1. **Roe 格式在变比热下是近似**：波强度与特征向量仍按常数 γ 形式构造，
   只是把 γ 替换为面平均 γ、声速由 `a_ave² = (γ-1)(H - ½|V|²)` 给出。
   对本算例 `γ` 在 1.20–1.36 之间变化，属于工程上常用的处理；
   若要严格的多组分/真实气体 Roe 格式，需要引入完整的声速导数和
   热力学导数（超出本次改造范围）。
2. **表外温度按端点截断**：会破坏严格的能量守恒（局部），只应在极端
   初值/瞬态下触发；首次越界时会打印提示并累计次数。可扩大表范围或改善
   初场来避免。
3. **两张表隐含的 `R` 相差 0.245%**：见 §1.3。若组员后续统一了 `R`，
   重新生成 `gamma` 表即可；模块会打印一致性提示。
4. **守恒量输出精度**：`data.out` 以 `1pe12.4` 写出，只有约 5 位有效数字，
   用守恒量后处理反算 `T/p` 会有 `~1e-4` 的相对误差；需要精确值时请用
   `*.prim.csv`（18 位）。
5. **常数模型的 `gamma` 由配置控制**：改造前 `solver_init` 里硬编码 1.16，
   现在由 `gamma`/`gamma_init` 键给出（默认仍是 1.16），行为不变。

---

## 7. 文件清单

| 文件 | 说明 |
| --- | --- |
| `src/solver/solver_props.f90` | 新增：物性表加载、插值、热物性与 `prop_prim` |
| `src/solver/solver_output.f90` | 新增：原始量 CSV 输出 |
| `scripts/test_props.f90` | 新增：物性/插值单元测试 |
| `scripts/build_props_test.ps1` | 新增：编译并运行该测试 |
| `scripts/plot_thermo_validation.py` | 新增：绘制不同物性模型的残差收敛对比 |
| `data/input/solver.conf` | 默认改用 `thermo table` + `viscosity table`，新增物性表键 |
| `scripts/post_common.py` | 新增 `load_props_tables`、`resolve_thermo`，`read_solution` 支持 `thermo="table"` |
| `scripts/plot_fields.py`、`scripts/make_vtk.py` | 新增 `--thermo` / `--table-dir`，`--gas-r` 缺省自动选取 |
| `scripts/test_visc_flux.f90`、`scripts/build_visc_test.ps1` | 适配 `solver_props`（不再使用 `meshes%gamma`） |
