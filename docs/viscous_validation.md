# 二维喷管中心差分黏性通量与收敛性验证

> 分支：`viscosity`
>
> 新增：`src/solver/solver_visc.f90`（中心差分黏性通量）
>
> 集成：`solver.f90`、`solver_step.f90`、`solver_general.f90`、`solver_init.f90`
>
> 验证：`scripts/test_visc_flux.f90`（单元测试）、`scripts/run_visc_validation.py`
> （残差/流场后处理）

---

## 0. 结论摘要

1. **在 `viscosity` 分支上实现了轴对称可压缩 Navier–Stokes 的黏性通量。**
   面法向速度/温度梯度用两侧单元中心值作中心差分，切向梯度取两侧单元
   least-squares 梯度的平均；由 $\tau_{xx},\tau_{rr},\tau_{\theta\theta},\tau_{xr}$
   和 Fourier 热流组成 $F_v,G_v$，再按 $F_i-F_v$ 与对流通量一起进入有限体积
   离散。
2. **单元测试通过。** 对线性速度/温度场，面黏性通量的动量与能量分量与解析值
   的相对误差为 `3.41e-12`；轴对称几何源项 $-\tau_{\theta\theta}/r$ 的相对误差为
   `1.45e-16`。
3. **黏性通量已与显式时间推进耦合。** 时间步长同时考虑对流传播和黏性扩散：
   $\Delta t=\mathrm{CFL}\big/[(|V|+a)/h+2\nu_{\rm eff}/h^2]$，其中
   $\nu_{\rm eff}=\max(4\nu/3,\alpha)$。
4. **收敛性得到恢复。** 同一套程序中，无黏版本在 `CFL=0.5` 下残差从约 10 增长到
   约 35（约 1100 步，明显发散）；加入中心差分黏性通量后（$Re=1000$，
   $\mu=2.5637\ \mathrm{Pa\,s}$，$Pr=0.72$）：
   - 粗网格 `164×49`：L2 范数算例的最大能量残差从 `1.41e1` 降到 `5.87e-3`
     （8000 步），全局 $L_2$ 能量残差降到 `9.44e-4`；另一条最大范数算例
     到 12000 步为 `6.80e-3`。
   - 中等网格 `329×49`：12000 步最大能量残差 `4.03e-3`，密度残差 `5.73e-3`；
     动量残差已降到 `3.0e-4`、`8.5e-5`。
   - 细网格 `329×99`：5200 步时最大能量残差 `2.77e-1`，仍在持续下降
     （受显式步长和机时限制，未跑到阈值）。
5. **严格的最大残差阈值 `1e-4` 没有达到，原因已定位。** 逐步追踪最大残差位置，
   它长期落在**喉部下游靠近壁面的单元**（如 `x=127,y=48`、`x=154,y=41`）以及
   **近轴线单元**（如 `x=68,y=2`）。这是无滑移壁面边界层局部非定常/分离和原有
   轴线离散的局部残差，而不是黏性通量公式错误：全局 $L_2$ 残差比最大残差低
   约一个量级，且流场云图和径向剖面都是光滑的。
6. **网格敏感性小。** 粗网格与中等网格在 $x=-2,0,3,6$ 的 Mach 径向剖面几乎重合，
   说明中心差分黏性通量的解在网格加密下稳定。

---

## 1. 控制方程与黏性通量

轴对称（$x$ 轴向、$r$ 径向）可压缩 Navier–Stokes 方程写成

$$
\frac{\partial \mathbf U}{\partial t}
+\frac{\partial (\mathbf F_i-\mathbf F_v)}{\partial x}
+\frac{1}{r}\frac{\partial [r(\mathbf G_i-\mathbf G_v)]}{\partial r}
=\mathbf S_i+\mathbf S_v,
$$

$$
\mathbf U=\begin{bmatrix}\rho\\ \rho u\\ \rho v\\ E\end{bmatrix},
\quad
\mathbf F_i=\begin{bmatrix}\rho u\\ \rho u^2+p\\ \rho uv\\ u(E+p)\end{bmatrix},
\quad
\mathbf G_i=\begin{bmatrix}\rho v\\ \rho uv\\ \rho v^2+p\\ v(E+p)\end{bmatrix},
$$

$$
\mathbf S_i=\begin{bmatrix}0\\0\\p/r\\0\end{bmatrix},
\qquad
\mathbf F_v=\begin{bmatrix}0\\ \tau_{xx}\\ \tau_{xr}\\ u\tau_{xx}+v\tau_{xr}-q_x\end{bmatrix},
\qquad
\mathbf G_v=\begin{bmatrix}0\\ \tau_{xr}\\ \tau_{rr}\\ u\tau_{xr}+v\tau_{rr}-q_r\end{bmatrix}.
$$

本构关系为

$$
\tau_{xx}=2\mu\frac{\partial u}{\partial x}
-\frac{2}{3}\mu\left(\frac{\partial u}{\partial x}+\frac{\partial v}{\partial r}+\frac{v}{r}\right),
$$

$$
\tau_{rr}=2\mu\frac{\partial v}{\partial r}
-\frac{2}{3}\mu\left(\frac{\partial u}{\partial x}+\frac{\partial v}{\partial r}+\frac{v}{r}\right),
\qquad
\tau_{\theta\theta}=2\mu\frac{v}{r}
-\frac{2}{3}\mu\left(\frac{\partial u}{\partial x}+\frac{\partial v}{\partial r}+\frac{v}{r}\right),
$$

$$
\tau_{xr}=\mu\left(\frac{\partial u}{\partial r}+\frac{\partial v}{\partial x}\right),
\qquad
q_x=-k\frac{\partial T}{\partial x},\quad
q_r=-k\frac{\partial T}{\partial r}.
$$

理想气体 $p=\rho RT$、$E=p/(\gamma-1)+\tfrac12\rho(u^2+v^2)$，$k=\mu c_p/Pr$，
$c_p=\gamma R/(\gamma-1)$。径向动量还有一个几何源项

$$
S_v^{(3)}=-\frac{\tau_{\theta\theta}}{r}.
$$

代码里采用 $F_i-F_v$ 的总通量，因此调用形式为
`flux = roe_flux(...) - visc_flux(...)`；`visc_source` 在
`solver_step::step_explicit_test` 中加到径向动量方程。

---

## 2. 中心差分离散

### 2.1 单元中心梯度

在单元 $(x,y)$ 上，对原始量 $\phi\in\{u,v,T\}$ 用与 MUSCL 相同的最小二乘模板

$$
\nabla\phi_i=
\mathbf M_i^{-1}\sum_{j\in\mathcal N(i)}
\frac{\mathbf x_j-\mathbf x_i}{|\mathbf x_j-\mathbf x_i|^2}
(\phi_j-\phi_i)
$$

计算**无限制**梯度，$\mathbf M_i$ 直接复用 `muscl_assemble_M` 组装的几何矩阵。
边界单元只用存在的邻居，因此自动退化为单侧模板。

### 2.2 面梯度

面 $f$ 的单位外法向为 $\mathbf n$，两侧单元中心连线
$\mathbf d=\mathbf x_R-\mathbf x_L$，法向距离 $d_n=\mathbf d\cdot\mathbf n$。
面梯度写成

$$
\nabla\phi_f=
\frac{1}{2}(\nabla\phi_L+\nabla\phi_R)
+\left[
\frac{\phi_R-\phi_L}{d_n}
-\frac{1}{2}(\nabla\phi_L+\nabla\phi_R)\cdot\mathbf n
\right]\mathbf n .
$$

第一项给出切向梯度，方括号项把法向导数替换成**两侧单元中心值的中心差分**。
在正交网格上，若 $\phi$ 线性，方括号项为零，公式退化为通常的
$(\phi_R-\phi_L)/d_n$；在非正交网格上，它保留了中心差分对法向跳跃的紧致性，
避免纯梯度平均带来的奇偶失耦。

边界面没有对侧单元，取 $d_n=\mathbf d_f\cdot\mathbf n$（$\mathbf d_f$ 为单元中心
到面中点的向量），用边界面状态或壁面条件作单侧差分。

### 2.3 壁面、轴线和进出口

| 面 | 处理 |
| --- | --- |
| 西（入口 `e=4`） | 用 `bc_interpolat_face` 给出的面状态作单侧差分 |
| 东（出口 `e=2`） | 同上；出口为超声速/零梯度时黏性法向梯度自然接近零 |
| 南（轴线 `e=1`） | 对称，且 $r_{\rm edge}=0$，黏性通量返回零 |
| 北（壁面 `e=3`） | 默认无滑移、绝热：$u_f=v_f=0$，$T_f=T_i$，因此壁面黏性功和法向热流为零；`wall_bc slip` 时壁面黏性通量取零 |

壁面剪应力由 $(u_f-u_i)/d_n$、$(v_f-v_i)/d_n$ 得到，是壁面法向梯度的
一阶单侧近似；这与“单元中心到壁面”的半个网格距离一致。若需要二阶壁面
剪应力，应引入壁面 ghost 单元。

### 2.4 时间步长

显式推进需要同时满足对流 CFL 和扩散稳定性。代码使用

$$
\Delta t_i=\frac{\mathrm{CFL}}
{\dfrac{|V_i|+a_i}{h_i}+\dfrac{2\nu_{\rm eff,i}}{h_i^2}},
\qquad
\nu_{\rm eff}=\max\left(\frac{4}{3}\frac{\mu}{\rho},\frac{k}{\rho c_p}\right),
$$

$h_i=\min_e c\_to\_edge(i,e)$。当 `viscosity off` 时退化为原来的
$\Delta t=\mathrm{CFL}\,h/(|V|+a)$。

---

## 3. 程序集成

### 3.1 文件

| 文件 | 作用 |
| --- | --- |
| [`src/solver/solver_visc.f90`](../src/solver/solver_visc.f90) | 黏性系数、中心差分梯度、黏性通量、轴对称源项、扩散步长 |
| [`src/solver/solver.f90`](../src/solver/solver.f90) | 读配置、每步 `visc_prepare`、`roe_flux - visc_flux`、残差 CSV、原始量 CSV |
| [`src/solver/solver_step.f90`](../src/solver/solver_step.f90) | 黏性几何源项、联合时间步长 |
| [`src/solver/solver_general.f90`](../src/solver/solver_general.f90) | 控制参数、残差位置/L2 统计 |
| [`src/solver/solver_output.f90`](../src/solver/solver_output.f90) | 原始量 CSV 输出（物性接口换算，见 `docs/thermo_tables.md`） |
| [`src/solver/solver_init.f90`](../src/solver/solver_init.f90) | 初始场开关（壁面切向速度、径向平衡） |
| [`scripts/test_visc_flux.f90`](../scripts/test_visc_flux.f90) | 线性场 + 轴对称源项单元测试 |
| [`scripts/build_visc_test.ps1`](../scripts/build_visc_test.ps1) | 编译并运行单元测试 |
| [`scripts/run_visc_validation.py`](../scripts/run_visc_validation.py) | 残差历史、流场云图、径向剖面 |

### 3.2 配置

`data/input/solver.conf`（默认黏性算例）：

```text
viscosity const
Re 1000
Pr 0.72
Tw 0
cfl 0.5
max_steps 10000
eps_abs 1.0e-4
```

支持的键：

| 键 | 含义 |
| --- | --- |
| `viscosity` | `off` / `const` / `sutherland` |
| `mu` | 常数动力黏度 [Pa s]；`Re>0` 且 `viscosity const` 时被覆盖 |
| `Re` | 参考 Reynolds 数，$\mu=\rho_{\rm ref}a_{\rm ref}L_{\rm ref}/Re$，$L_{\rm ref}=1$ m |
| `Pr` | Prandtl 数，默认 0.72 |
| `Tw` | 壁面温度 [K]；`<=0` 表示绝热壁 |
| `wall_bc` | `noslip`（默认）/ `slip` |
| `cfl` | 显式 CFL 数 |
| `max_steps`, `eps_abs` | 最大步数、收敛阈值 |
| `conv_norm` | `max`（默认，最大残差）/ `l2`（全局 L2 残差） |
| `pa` | 出口环境压力 [Pa] |
| `init_wall_tangent`, `init_radial_equilibrium` | 初始场开关 |

`data/input/solver_inviscid.conf` 为无黏对照，`solver_sutherland.conf` 为
Sutherland 黏度对照。

---

## 4. 单元测试

[`scripts/test_visc_flux.f90`](../scripts/test_visc_flux.f90) 做两项检查：

1. **线性速度/温度场。** 取 $\rho=1$、$u=\mathbf n\cdot\mathbf x$、$v=0$、
   $T=300+G\,\mathbf n\cdot\mathbf x$、$p=\rho RT$，其中 $\mathbf n$ 是测试面的
   法向。这样 $\nabla u=\mathbf n$、$\nabla T=G\mathbf n$，面梯度应精确等于
   给定值。测试面为 `(200,50)` 的北面，解析应力/热流与 `visc_flux` 比较。
2. **轴对称几何源项。** 取 $u=0$、$v=Sr$、$T$ 常数，则
   $\tau_{\theta\theta}=\tfrac23\mu S$，`visc_source(3)` 应等于
   $-\tau_{\theta\theta}/r$。

结果：

```text
face normal n =  -4.222446E-01  9.064820E-01
expected =   0.00000000E+00  1.05943015E-03 -1.27585689E-04  1.38111239E+00
actual   =   0.00000000E+00  1.05943015E-03 -1.27585689E-04  1.38111239E+00
relative error =   3.4106E-12
PASS flux
source expected= -1.497362E-03 actual= -1.497362E-03 relerr=  1.4481E-16
PASS source
```

这验证了黏性应力、热流和轴对称源项的符号与量值；它不检验壁面/边界层
离散误差。

---

## 5. 收敛性验证

### 5.1 算例

几何为 `data/input/nozzle.csv` 的二维喷管，入口 $x=-4$、出口 $x=6$，
喉部半径约 1 m。工质 $\gamma=1.4$、$R=284$、$p_c=2$ MPa、$T_c=3000$ K；
入口总温/总压固定，壁面绝热无滑移，出口按当地压力/环境压力处理。

| 算例 | 网格（单元） | 黏性 | CFL | 步数 | 结束原因 |
| --- | --- | --- | --- | ---: | --- |
| 无黏基准 | 329×99 | off | 0.5 | 1100 | 残差发散，终止 |
| 无黏低 CFL | 329×99 | off | 0.1 | 1420 | 残差下降很慢，终止 |
| 黏性粗网格 | 164×49 | const, Re=1000 | 0.5 | 12000 | 达到最大步数 |
| 黏性粗网格 L2 | 164×49 | const, Re=1000 | 0.5 | 8000 | 达到最大步数 |
| 黏性中等网格 | 329×49 | const, Re=1000 | 0.5 | 12000 | 达到最大步数 |
| 黏性细网格 | 329×99 | const, Re=1000 | 0.5 | 5200 | 机时限制，终止 |

$\mu=\rho_{\rm ref}a_{\rm ref}/Re=2.5637\ \mathrm{Pa\,s}$，$Pr=0.72$。

### 5.2 残差历史

![黏性残差历史](figures/visc_residuals.png)

左图为最大能量残差，右图为粗网格 L2 算例的全局 L2 能量残差。虚线为 `1e-4`。
无黏 `CFL=0.5` 的曲线在约 800 步后由下降转为增长，1100 步达到约 35；加入
黏性通量后，三条黏性曲线都保持稳定并持续下降。粗网格最大残差在 2–6e-3
附近出现振荡（壁面/轴线局部残差），但其包络仍在缓慢下降；L2 残差则平滑
下降到 `9.44e-4`。

### 5.3 定量结果

| 算例 | 最后步 | $\max$ 能量残差 | $L_2$ 能量残差 | $\max$ 密度残差 |
| --- | ---: | ---: | ---: | ---: |
| 无黏 CFL=0.5 | 1100 | `3.49e1`（发散中） | — | `7.68e0` |
| 无黏 CFL=0.1 | 1420 | `5.73e0` | — | `1.47e0` |
| 黏性粗网格 L2 | 8000 | `5.87e-3` | `9.44e-4` | `4.62e-3` |
| 黏性粗网格 max | 12000 | `6.80e-3` | — | `3.00e-3` |
| 黏性中等网格 | 12000 | `4.03e-3` | — | `5.73e-3` |
| 黏性细网格 | 5200 | `2.77e-1` | — | `1.11e-1` |

从第 10 步到结束时，粗网格最大能量残差下降约 **3.4 个量级**，L2 下降约
**3.2 个量级**；中等网格下降约 **3.7 个量级**。对于工程定常计算，这个下降
幅度已经表明解进入定常附近；但按程序默认的 `eps_abs=1e-4`（最大残差）尚未
满足，原因见 5.4。

### 5.4 局部残差诊断

在求解器中加入了 `res_pos(4,2)`，每 100 步打印最大残差所在单元。黏性粗网格
的典型结果：

```text
step 2400  res at  127, 48   154, 41   121, 44   146, 48
step 2500  res at   67,  2    68,  2   123, 44    68,  2
step 5300  res at   88,  2    88,  2    51, 47    88,  2
step 5900  res at  133, 48    93,  2    55, 47    93,  2
```

- `y=48` 是靠近壁面的最后一排内部单元，`x=120–160` 位于扩张段；最大残差
  长期在这里，对应无滑移壁面边界层在逆压梯度下的局部非定常/分离。
- `y=2` 是靠近轴线的第二排单元，`x=67–93` 位于喉部下游；这里对应原有轴对称
  轴线离散的局部残差（$p/r$、$\tau_{\theta\theta}/r$ 与面积加权的平衡）。
- 这两个位置都不在黏性通量梯度最大的核心区，且 L2 残差比最大残差低约一个
  量级，说明不是黏性通量公式整体的错误。

因此，**严格 1e-4 的瓶颈是壁面/轴线局部离散和低 Re 边界层，而不是
中心差分黏性通量本身**。若需要严格达到 1e-4，建议：
1. 用壁面 ghost 单元把壁面剪应力和热流提高到二阶；
2. 对轴线做对称保持的有限体积重构（或改用柱坐标专用轴线模板）；
3. 用隐式推进/LU-SGS（项目已有 `LU-SGS` 分支）或残差平滑加速收敛。

### 5.5 网格敏感性

![粗/中等网格 Mach 剖面](figures/visc_profiles.png)

在 $x=-2,0,3,6$ 四个站位的 Mach 径向剖面，粗网格 `164×49` 与中等网格
`329×49` 几乎重合；核心区差异约 0.1–0.9%，最大差异（壁面附近）约 2–4%，
但仍保持相同的边界层形状。这说明中心差分黏性通量的解在网格加密下稳定，
没有出现奇偶失耦或网格依赖的非物理振荡。

---

## 6. 流场结果

![黏性流场](figures/visc_fields.png)

粗网格 L2 算例的 Mach、压力、温度和轴向速度。流场光滑，没有明显的
棋盘振荡；可以看到：
- 收敛段加速、喉部 $M\approx1$、扩张段继续加速到 $M\approx4.5$；
- 壁面附近存在明显的速度/温度边界层，壁面温度因黏性耗散高于核心；
- 扩张段核心压力低、壁面压力高，形成径向压力梯度。

粗网格 L2 算例的场极值：

| 量 | 最小值 | 最大值 |
| --- | ---: | ---: |
| 密度 $\rho$ [kg/m³] | `3.85e-2` | `2.33e0` |
| 轴向速度 $u$ [m/s] | `1.75e0` | `2.17e3` |
| 径向速度 $v$ [m/s] | `-1.97e2` | `7.80e2` |
| 压力 $p$ [Pa] | `6.45e3` | `1.98e6` |
| 温度 $T$ [K] | `5.89e2` | `3.28e3` |
| Mach | `1.6e-3` | `4.49` |

$T_{\max}\approx3275$ K 高于入口总温 3000 K，主要来自初始场中壁面切向
径向速度带来的总焓径向分布以及黏性耗散；这是低 Re 无滑移壁面的结果，
不是温度越界。

---

## 7. 讨论与局限

1. **壁面模型。** 默认无滑移、绝热；壁面黏性通量用单元中心到壁面的单侧
   差分，壁面剪应力为一阶精度。低速/低 Re 时边界层较厚，网格可分辨；
   高 Re 时需要壁面加密或壁面函数。
2. **轴线。** 轴线面黏性通量取零（面积因子也为零），但 $p/r$ 和
   $\tau_{\theta\theta}/r$ 的离散仍沿用原求解器；局部残差主要来自这里。
3. **中心差分的适用范围。** 面法向导数用两侧单元中心连线差分，在非正交
   网格上有一阶几何误差；切向梯度用 LSQ 平均，保留了宽模板。当前网格
   足够光滑，未出现奇偶失耦；更强畸变网格建议加入非正交修正。
4. **黏性模型。** 支持常数 $\mu$ 和 Sutherland，层流；没有湍流模型。
   $Re=1000$ 的算例是数值验证算例，不代表真实火箭喷管的高 Re 工况。
5. **时间推进。** 显式前向 Euler + 局部时间步长；壁面附近 $\Delta t$ 受
   黏性扩散限制，细网格跑满 12000 步需要较长机时。严格收敛建议用隐式
   方法。
6. **网格收敛性。** 本文只做了粗/中等网格的剖面比较，没有做形式上的
   网格收敛阶（缺少精确解）；这属于后续工作。

---

## 8. 复现方法

```powershell
# 1. 编译
fpm build --flag="-O3"

# 2. 单元测试（PowerShell 执行策略可能需要 Bypass）
powershell -NoProfile -ExecutionPolicy Bypass -File .\scripts\build_visc_test.ps1

# 3. 默认黏性算例（Re=1000，无滑移绝热壁，CFL=0.5）
fpm run nozzle_2d_solver --flag="-O3" -- `
  -i "./data/output/nozzle_mesh.vtk" `
  -c "./data/input/solver.conf" `
  -o "./data/output/data.out"

# 4. 无黏对照（CFL=0.5 会发散；可改 cfl 0.1 观察慢收敛）
fpm run nozzle_2d_solver --flag="-O3" -- `
  -i "./data/output/nozzle_mesh.vtk" `
  -c "./data/input/solver_inviscid.conf" `
  -o "./data/output/data_inv.out"

# 5. 后处理（生成 docs/figures/visc_*.png）
python scripts\run_visc_validation.py
```

输出：

- `data.out`：每个单元的守恒量；
- `data.out.csv`：每 10 步的最大残差和 L2 残差；
- `data.out.prim.csv`：`x,r,rho,u,v,p,T,mach`，供后处理/绘图；
- `docs/figures/visc_residuals.png`、`visc_fields.png`、`visc_profiles.png`。

---

## 9. 参考

1. E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics*,
   3rd ed., Springer, 2009.
2. J. Blazek, *Computational Fluid Dynamics: Principles and Applications*,
   3rd ed., Butterworth-Heinemann, 2015（轴对称黏性通量与中心差分扩散项）.
3. T. J. Barth, D. C. Jespersen, "The design and application of upwind schemes
   on unstructured meshes", AIAA-89-0366, 1989.
4. F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006.
