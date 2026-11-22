# 一维 Sod 激波管 / 跨声速稀疏波测试程序

用有精确解的一维 Riemann 问题检验现有二维求解器中的两个核心算法：

1. **Roe 近似 Riemann 通量**（含熵修正）——对应 `src/solver/solver_roe.f90`；
2. **MUSCL 重构**（最小二乘梯度 + Barth-Jespersen 限制器）——对应 `src/solver/solver.muscl.f90`。

内置两个算例：

- `--case sod`（默认）：标准 Sod 激波管，检验激波/接触面/稀疏波；
- `--case transonic`：纯左行跨声速稀疏波，声速点固定在 `x=0.5`，专门检验熵修正。
  一阶 + `--entropy none` 会显示明显的膨胀激波，项目熵修正则把它消除。

由于现有模块依赖二维轴对称网格（`meshes(x,y)`、面积/半径加权、四边法向等），
本程序把相同的公式逐项搬到一维 Cartesian 网格上，而不是直接调用二维模块：

| 本程序 | 对应现有实现 | 说明 |
| --- | --- | --- |
| `sod_roe.f90` | `solver_roe.f90` | Roe 平均、三种波、波强度、熵修正公式一致；一维下剪切波波强度为零 |
| `sod_muscl.f90` | `solver.muscl.f90` | 最小二乘梯度、Barth-Jespersen 限制器、面值公式一致；邻居由 4 个减为 2 个 |
| `sod_exact.f90` | — | Toro 精确 Riemann 解，用于误差统计 |

详细的公式、结果和结论见 [`docs/sod_validation.md`](../../docs/sod_validation.md)。

## 编译

在项目根目录任选一种：

```powershell
# 方式 1：gfortran 直接编译（不依赖 BLAS/LAPACK）
.\scripts\build_sod.ps1

# 方式 2：fpm
fpm build
```

## 运行

```powershell
# 默认：200 单元，二阶 MUSCL，SSP-RK3，推进到 t=0.2
.\build\sod\sod1d.exe
# 或
fpm run sod1d
# 或（项目根目录）
.\run_sod.bat

# 一阶 Roe 对照
.\build\sod\sod1d.exe --n 200 --order 1

# 关闭限制器，观察过冲
.\build\sod\sod1d.exe --n 200 --no-limiter

# 用标准 Roe 平均密度 sqrt(rhoL*rhoR) 代替项目写法
.\build\sod\sod1d.exe --n 200 --roe-density standard

# 跨声速稀疏波：一阶、关闭熵修正（观察声速点膨胀激波）
.\build\sod\sod1d.exe --case transonic --n 200 --order 1 --entropy none

# 跨声速稀疏波：一阶、项目熵修正（膨胀激波消失）
.\build\sod\sod1d.exe --case transonic --n 200 --order 1 --entropy project

# 运行内置单元测试
.\build\sod\sod1d.exe --selftest
```

全部选项见 `sod1d --help`。常用选项：

| 选项 | 含义 | 默认 |
| --- | --- | --- |
| `--case` | `sod` 或 `transonic` | `sod` |
| `--n` | 单元数 | `200` |
| `--t` | 结束时刻 | `0.2` |
| `--cfl` | CFL 数 | `0.4` |
| `--p-ratio` | transonic 算例的 `pR/pL` | `0.1` |
| `--order` | `1` 或 `2`（MUSCL） | `2` |
| `--no-limiter` | 关闭 Barth-Jespersen 限制器 | 开启 |
| `--roe-density` | `project` 或 `standard` | `project` |
| `--entropy` | `project`、`harten`、`none` | `project` |
| `--time` | `rk3` 或 `euler` | `rk3` |
| `--out` | 输出目录 | `data/output/sod` |
| `--tag` | 输出文件前缀 | 自动生成 |

## 输出

`data/output/sod/<tag>.csv`：逐单元数值解与精确解
（`x,rho,u,p,e,rho_exact,u_exact,p_exact,e_exact`）。

`data/output/sod/<tag>_exact.csv`：2001 点细网格精确解，供绘图。

`data/output/sod/<tag>_summary.txt`：L1/L2/Linf 误差、总变差、极值、守恒误差、
正性回退次数、熵修正触发次数，以及声速点 `x=0.5` 处的密度/速度/压力误差和
`|x-0.5|≤0.05` 范围内的熵偏差。

## 完整验证

```powershell
python scripts\run_sod_validation.py
# 或（项目根目录）
.\run_sod_validation.bat
```

脚本会跑 N=50/100/200/400 的一阶与 MUSCL 两组网格，以及限制器、Roe 平均密度、
时间推进、CFL、熵修正等对比算例，自动检查：

- Fortran 精确解与独立的 Python 精确解一致（`< 1e-10`）；
- MUSCL 的 L1 误差小于一阶的一半；
- 限制器的总变差小于无限制器；
- Sod 的质量/能量守恒误差在舍入量级（跨声速算例为超音速出流，不检查守恒）；
- 默认算例无正性回退；
- Sod 不触发熵修正，而跨声速算例触发；
- 一阶跨声速算例中，熵修正显著降低 L1 和声速点误差；
- 二阶 MUSCL 下熵修正触发次数显著减少（说明二维喉部残差更可能不是熵修正造成的）。

并生成 `data/output/sod/convergence.csv`、`cases.csv`、`validation_report.md`
和 `docs/figures/*.png`。

## 已知说明

- 现有 `solver_roe.f90` 的 Roe 平均密度写作 `((sqrt(rhoL)+sqrt(rhoR))/2)^2`，
  与教科书的 `sqrt(rhoL*rhoR)` 不同。本程序默认复现项目写法，同时提供
  `--roe-density standard` 对比；Sod 结果差异约 0.3%。
- 标准 Sod 问题的左行波始终满足 `u-a<0`、右行波始终满足 `u+a>0`，
  因此熵修正不会触发（实测 0 次）。要检验熵修正请用 `--case transonic`：
  一阶 + 不修正会出现声速点膨胀激波，项目熵修正能消除它；二阶 MUSCL 下
  熵修正触发次数很少，开关对结果影响约 8.8%。
- MUSCL 与现有实现一样重构守恒量，接触面附近比内能会有约 2% 的过冲；
  密度、速度、压力无此现象。
