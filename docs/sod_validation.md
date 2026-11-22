# 一维激波管与跨声速稀疏波验证：Roe 格式、MUSCL 与熵修正

> 验证对象：`src/solver/solver_roe.f90`（Roe 通量 + 熵修正）与
> `src/solver/solver.muscl.f90`（最小二乘梯度 + Barth-Jespersen 限制器）。
>
> 验证方式：把上述算法逐项降到一维 Cartesian 网格，计算两类有精确解的问题：
> 标准 Sod 激波管，以及专门触发熵修正的跨声速稀疏波；与 Toro 精确 Riemann 解
> 逐单元比较，统计误差、收敛阶、总变差、守恒性、等熵性和声速点行为。
>
> 全部结果由 `python scripts/run_sod_validation.py` 自动复现。

---

## 0. 结论摘要

1. **现有 Roe + MUSCL 算法通过 Sod 验证。** N=200 时，MUSCL 的密度 L1 误差为
   `3.05e-3`，一阶 Roe 为 `1.31e-2`，MUSCL 把误差降低到约 **1/4.3**。
2. **波系位置正确。** N=200 时激波位置误差约 `0.09 Δx`，接触面位置误差约
   `0.10 Δx`（用密度跳跃中点定位）。
3. **带限制器的格式无过冲/欠冲。** 密度始终落在 `[0.125, 1.0]` 内，总变差
   `0.8888`（精确值 `0.8750`，仅高 1.6%）。
4. **关闭限制器会振荡。** 密度最大 `1.0137`、最小 `0.1153`，总变差升到 `1.0207`，
   并有 7 次重构状态非物理（已自动退化为一阶）的记录。
5. **守恒性达到舍入量级。** N=200 时质量、能量相对守恒误差分别为 `3.36e-15`、
   `3.39e-15`。
6. **两个实现细节被量化：**
   - 现有 Roe 平均密度 `((√ρL+√ρR)/2)²` 与标准 `√(ρLρR)` 不同，但对 Sod 的 L1
     影响仅约 **0.3%**（`3.0513e-3` vs `3.0431e-3`）。
   - 标准 Sod 问题的左右声波都不跨声速（`u-a<0`、`u+a>0`），**熵修正不会触发**
     （实测触发次数 0）。为此新增 `--case transonic` 跨声速稀疏波算例：
     * **一阶 Roe**：不修正时在声速点出现明显的**膨胀激波**（密度从约 0.52 跳到
       0.26，熵偏差跳到 `2.8e-2`）；项目熵修正把 L1 从 `1.87e-2` 降到 `8.9e-3`，
       声速点密度误差从 `4.4e-3` 降到 `5.6e-4`，膨胀激波消失。
     * **二阶 MUSCL**：项目修正全程只触发 **11 次**（一阶为 762 次），开关对 L1
       的影响约 8.8%，二阶重构本身已把声速点解析开。对二维 MUSCL 求解器的喉部
       残差而言，这提示“熵修正公式”很可能不是主因（见 7.5 节）。

---

## 1. 目的、范围与文件

### 1.1 目的

用有精确解的问题回答四个问题：

1. Roe 通量能否给出正确的激波、接触面和稀疏波；
2. MUSCL + 限制器是否显著优于一阶，且不产生非物理振荡；
3. 现有实现中的非标准细节（Roe 平均密度）对结果有多大影响；
4. 熵修正在声波跨零（`u-a` 变号）时是否起作用，以及它对喉部跨声速残差意味着什么。

### 1.2 范围

本测试是**算法级**验证：一维 Euler、Cartesian 均匀网格、理想气体 `γ=1.4`、
透射边界。包含两个算例：

- `--case sod`：标准 Sod 激波管；
- `--case transonic`：纯左行跨声速稀疏波，声速点固定在 `x=0.5`，专门触发熵修正。

它不检验二维轴对称几何源项、壁面/入口/出口边界和网格生成器；这些部分仍应使用
原来的二维程序单独验证。

### 1.3 新增文件

| 文件 | 作用 |
| --- | --- |
| [`src/sod/sod_general.f90`](../src/sod/sod_general.f90) | 一维守恒量/原始量换算、日志 |
| [`src/sod/sod_exact.f90`](../src/sod/sod_exact.f90) | Toro 精确 Riemann 解 |
| [`src/sod/sod_muscl.f90`](../src/sod/sod_muscl.f90) | 一维 MUSCL：最小二乘梯度 + BJ 限制器 |
| [`src/sod/sod_roe.f90`](../src/sod/sod_roe.f90) | 一维 Roe 通量 + 熵修正 |
| [`src/sod/sod.f90`](../src/sod/sod.f90) | 主程序、时间推进、误差统计、内置自检 |
| [`src/sod/README.md`](../src/sod/README.md) | 使用说明 |
| [`scripts/sod_exact.py`](../scripts/sod_exact.py) | 独立的 Python 精确解（交叉校验/绘图） |
| [`scripts/run_sod_validation.py`](../scripts/run_sod_validation.py) | 批量算例、误差统计、绘图、自动判据 |
| [`scripts/build_sod.ps1`](../scripts/build_sod.ps1) | gfortran 编译脚本 |

---

## 2. 控制方程与数值方法

### 2.1 一维 Euler 方程

$$
\frac{\partial \mathbf U}{\partial t}+\frac{\partial \mathbf F}{\partial x}=0,
\qquad
\mathbf U=\begin{bmatrix}\rho\\ \rho u\\ E\end{bmatrix},
\qquad
\mathbf F=\begin{bmatrix}\rho u\\ \rho u^2+p\\ u(E+p)\end{bmatrix},
$$

$$
p=(\gamma-1)\left(E-\tfrac12\rho u^2\right),\qquad
a=\sqrt{\gamma p/\rho}.
$$

### 2.2 Roe 通量

面左右状态为 $\mathbf U_L,\mathbf U_R$。Roe 平均量为

$$
\tilde u=\frac{\sqrt{\rho_L}u_L+\sqrt{\rho_R}u_R}{\sqrt{\rho_L}+\sqrt{\rho_R}},
\qquad
\tilde H=\frac{\sqrt{\rho_L}H_L+\sqrt{\rho_R}H_R}{\sqrt{\rho_L}+\sqrt{\rho_R}},
\qquad
\tilde a=\sqrt{(\gamma-1)\left(\tilde H-\tfrac12\tilde u^2\right)}.
$$

现有代码的 Roe 平均密度写作

$$
\tilde\rho_{\text{project}}=\left(\frac{\sqrt{\rho_L}+\sqrt{\rho_R}}{2}\right)^2,
$$

而教科书 Roe 平均为 $\tilde\rho_{\text{std}}=\sqrt{\rho_L\rho_R}$。本程序默认复现
项目写法，并提供 `--roe-density standard` 做对比。

三种波的波强度与右特征向量为

$$
\alpha_1=\frac{\Delta p-\tilde\rho\tilde a\,\Delta u}{2\tilde a^2},\quad
\alpha_2=\Delta\rho-\frac{\Delta p}{\tilde a^2},\quad
\alpha_3=\frac{\Delta p+\tilde\rho\tilde a\,\Delta u}{2\tilde a^2},
$$

$$
\mathbf K_1=\begin{bmatrix}1\\ \tilde u-\tilde a\\ \tilde H-\tilde u\tilde a\end{bmatrix},\quad
\mathbf K_2=\begin{bmatrix}1\\ \tilde u\\ \tfrac12\tilde u^2\end{bmatrix},\quad
\mathbf K_3=\begin{bmatrix}1\\ \tilde u+\tilde a\\ \tilde H+\tilde u\tilde a\end{bmatrix}.
$$

Roe 通量为

$$
\mathbf F_{1/2}=\tfrac12(\mathbf F_L+\mathbf F_R)
-\tfrac12\sum_{k=1}^{3}|\tilde\lambda_k|\,\alpha_k\,\mathbf K_k,
\qquad
\tilde\lambda_1=\tilde u-\tilde a,\;
\tilde\lambda_2=\tilde u,\;
\tilde\lambda_3=\tilde u+\tilde a.
$$

**熵修正。** 现有代码对左右声波采用如下修正（`roe_entropy_fix`）：

$$
\text{若 } \lambda_L<0<\lambda_R:\quad
\tilde\lambda_1=\lambda_{1,L}\frac{\lambda_{1,R}-\tilde\lambda_1}{\lambda_{1,R}-\lambda_{1,L}},
$$

右声波对称地取
$\tilde\lambda_3=\lambda_{3,R}(\tilde\lambda_3-\lambda_{3,L})/(\lambda_{3,R}-\lambda_{3,L})$。

这是 Harten-Hyman 型熵修正：当左右声波特征值跨零时，把 Roe 特征值线性映射到
$[\lambda_{1,L},0]$（左波）或 $[0,\lambda_{3,R}]$（右波），使声速点附近的
$|\tilde\lambda|$ 不趋于零，从而抑制 Roe 格式允许的**膨胀激波**（expansion shock）。
本程序完整复现该公式，并另提供 Harten 修正
$|\lambda|<\delta\Rightarrow \lambda=\frac12(\lambda^2/\delta+\delta)$（$\delta=0.1\max(a_L,a_R)$）
与不修正两种对照。标准 Sod 的左右声波都不跨零，只有跨声速稀疏波算例会触发该条件。

### 2.3 MUSCL 重构与 Barth-Jespersen 限制器

单元 $i$ 的守恒量梯度用最小二乘估计：

$$
\nabla U_i=
\frac{\sum_{j\in\mathcal N(i)}(U_j-U_i)(x_j-x_i)/|x_j-x_i|^2}
{\sum_{j\in\mathcal N(i)}1},
$$

一维均匀网格上即中心差分；非均匀网格上自动带权。$\mathcal N(i)$ 为左右相邻单元。

限制器逐守恒量分量计算缩放因子：

$$
\phi_i=\min_{f\in\{-,+\}}\begin{cases}
\dfrac{U_{\max}-U_i}{U_{f}-U_i}, & U_f>U_i,\\[2mm]
\dfrac{U_{\min}-U_i}{U_{f}-U_i}, & U_f<U_i,\\[2mm]
1, & U_f=U_i,
\end{cases}
\qquad
\phi_i\leftarrow\max(0,\min(1,\phi_i)),
$$

其中 $U_{\max},U_{\min}$ 取本单元及左右邻居的最大/最小值，$U_f=U_i+\nabla U_i\cdot
(\mathbf x_f-\mathbf x_i)$ 为无限制重构面值。最后令 $\nabla U_i\leftarrow\phi_i\nabla U_i$。

面左右状态为

$$
\mathbf U_L=\mathbf U_i+\nabla U_i\cdot(\mathbf x_f-\mathbf x_i),\qquad
\mathbf U_R=\mathbf U_j+\nabla U_j\cdot(\mathbf x_f-\mathbf x_j).
$$

### 2.4 时间推进与边界

- 默认 SSP-RK3（Shu-Osher），也提供与现有二维程序一致的前向 Euler（`--time euler`）。
- 步长按 CFL 自适应：$\Delta t=\mathrm{CFL}\,\Delta x/\max_i(|u_i|+a_i)$，默认
  `CFL=0.4`，最后一步截断到 `t=0.2`。
- 左右各 2 层鬼单元，零梯度外推（透射边界）。标准 Sod 在 `t=0.2` 时波系位于
  `[0.263, 0.850]`，尚未到达边界，因此边界条件不影响误差统计。
- 若重构面状态出现 `ρ≤0` 或 `p≤0`，该面自动退化为一阶并计数；默认算例计数为 0。

### 2.5 与现有二维实现的逐项对应

| 现有实现 | 位置 | 本程序 |
| --- | --- | --- |
| 守恒量反解原始量 | [`solver_general.f90` L178-L186](../src/solver/solver_general.f90#L178-L186) | `sod_general::cons_to_prim` |
| Roe 平均速度/总焓/声速 | [`solver_roe.f90` L60-L70](../src/solver/solver_roe.f90#L60-L70) | `sod_roe::roe_flux` |
| 波强度 | [`solver_roe.f90` L82-L86](../src/solver/solver_roe.f90#L82-L86) | 同上（剪切波项为一维零） |
| 特征向量与通量 | [`solver_roe.f90` L96-L121](../src/solver/solver_roe.f90#L96-L121) | 同上 |
| 熵修正 | [`solver_roe.f90` L124-L137](../src/solver/solver_roe.f90#L124-L137) | 同上，`ENTROPY_PROJECT` |
| 最小二乘梯度 | [`solver.muscl.f90` L79-L107](../src/solver/solver.muscl.f90#L79-L107) | `sod_muscl::muscl_gradients` |
| Barth-Jespersen 限制器 | [`solver.muscl.f90` L109-L150](../src/solver/solver.muscl.f90#L109-L150) | 同上 |
| 面左右状态 | [`solver.muscl.f90` L43-L75](../src/solver/solver.muscl.f90#L43-L75) | `sod_muscl::muscl_face` |
| 前向 Euler 推进 | [`solver_step.f90` L21-L44](../src/solver/solver_step.f90#L21-L44) | `--time euler` |

二维版本比一维多出：v 动量方程、剪切波（$\alpha_3$）、r 加权通量与 `p/r` 源项、
四边法向/面积。这些属于轴对称几何，不是 Roe/MUSCL 的核心，未包含在本测试中。

---

## 3. 精确参考解

采用 Toro 的精确 Riemann 解。星区压力 $p^*$ 由

$$
f(p)=f_L(p)+f_R(p)+u_R-u_L=0
$$

二分求解，其中激波分支

$$
f_K(p)=(p-p_K)\sqrt{\frac{2}{(\gamma+1)\rho_K\left(p+\frac{\gamma-1}{\gamma+1}p_K\right)}},
$$

稀疏波分支

$$
f_K(p)=\frac{2a_K}{\gamma-1}\left[\left(\frac{p}{p_K}\right)^{(\gamma-1)/(2\gamma)}-1\right].
$$

然后
$u^*=\frac12(u_L+u_R)+\frac12[f_R(p^*)-f_L(p^*)]$，并按 $(x-x_0)/t$ 在五个区域
（左态、左稀疏波扇、星区左、星区右、右态）采样。

Sod 标准初值（$\rho_L=1,u_L=0,p_L=1$；$\rho_R=0.125,u_R=0,p_R=0.1$，
$\gamma=1.4$）的参考值：

| 量 | 数值 |
| --- | ---: |
| $p^*$ | `0.303130178050647` |
| $u^*$ | `0.927452620048950` |
| $\rho^*_L$ | `0.426319428178495` |
| $\rho^*_R$ | `0.265573711705307` |
| 稀疏波头 | `0.2633568` |
| 稀疏波尾 | `0.4859454` |
| 接触面 | `0.6854905` |
| 激波 | `0.8504311` |

Fortran 与 Python 两套独立实现逐点比较，最大偏差 `1.78e-15`；内置
`--selftest` 还检查了 $p^*$、$u^*$、$\rho^*_{L,R}$、$f(p^*)=0$、Roe 通量一致性
（$\mathbf U_L=\mathbf U_R$ 时退化为物理通量）和 MUSCL 对线性场的精确重构。

---

## 4. 算例设置

两个算例共用：计算域 $x\in[0,1]$、间断在 $x_0=0.5$、理想气体 $\gamma=1.4$、
结束时刻 $t=0.2$、均匀网格、SSP-RK3 时间推进、CFL=0.4（另做 0.1/0.8 检查）。

| 算例 | 左状态 | 右状态 | 波系 |
| --- | --- | --- | --- |
| `sod` | $\rho=1,u=0,p=1$ | $\rho=0.125,u=0,p=0.1$ | 左稀疏波 + 接触面 + 右激波 |
| `transonic` | $\rho=1,u=0,p=1$ | $\rho=0.19307,u=1.65836,p=0.1$ | 纯左行跨声速稀疏波 |

`transonic` 的右状态取同一等熵线上的下游状态：

$$
\frac{p_R}{p_L}=0.1,\qquad
\rho_R=\rho_L\left(\frac{p_R}{p_L}\right)^{1/\gamma},\qquad
u_R=u_L+\frac{2(a_L-a_R)}{\gamma-1}.
$$

这样稀疏波扇覆盖 $u-a\in[-1.1832,\,0.8074]$，在 $x_0$ 处 $u-a=0$，即
**声速点固定在 $x=0.5$**。$t=0.2$ 时扇区位于 $x\in[0.263,0.661]$，精确的声速点状态为

$$
\rho=0.40188,\qquad u=0.98601,\qquad p=0.27908.
$$

该算例是等熵的（$p/\rho^\gamma=1$），因此可以直接用 $s=p/\rho^\gamma$ 相对 1 的
偏差衡量 Roe 格式的熵违背/膨胀激波。注意右状态是超音速出流（$u_R=1.658$），
质量和能量会从右边界流出，所以本算例不检查守恒误差；逐单元 L1 误差仍然有效。

误差范数（对原始量 $q\in\{\rho,u,p\}$）：

$$
L_1=\Delta x\sum_i|q_i-q_i^{\text{exact}}|,\quad
L_2=\sqrt{\Delta x\sum_i(q_i-q_i^{\text{exact}})^2},\quad
L_\infty=\max_i|q_i-q_i^{\text{exact}}|.
$$

另外定义声速点诊断量：

- `sonic_rho_abs_error`：把数值解线性插值到 $x=0.5$ 后与精确声速点状态之差；
- `l1_rho_sonic`：$|x-0.5|\le0.05$ 范围内的密度 L1 误差；
- `max_entropy_error_sonic`：同一范围内 $\max|p/\rho^\gamma - (p/\rho^\gamma)_{\text{exact}}|$；
- `entropy_fix_count`：整个计算过程中熵修正被触发的总次数（用于确认算例确实触发）。

---

## 5. 结果

### 5.1 波系与剖面

![Sod 剖面](figures/sod_profiles.png)

N=200、MUSCL + BJ 的密度、速度、压力与比内能。黑色为精确解，红色为 MUSCL，
蓝色虚线为一阶 Roe。四条灰色点线从左到右依次为稀疏波头、稀疏波尾、接触面、激波。
可以看到：

- 激波和接触面分别被抹平在约 2 个和 5 个单元内（按 10%–90% 跃变宽度计），位置正确；
- 稀疏波扇区的斜率与精确解一致；
- 一阶格式的抹平明显更宽（激波约 7 个单元、接触面约 16 个单元）；
- 压力在接触面两侧保持常值（正确），密度和速度在接触面跳跃（正确）；
- 比内能在接触面右侧有约 1.8% 的过冲（见 7.4 节）。

![局部放大](figures/sod_zoom.png)

左：稀疏波尾与接触面；右：激波。MUSCL 的激波过渡约 2 个单元、接触面约
5 个单元（10%–90% 跃变宽度），一阶分别约为 7 个和 16 个单元。

### 5.2 定量误差与收敛阶

N=200 时：

| 格式 | $L_1(\rho)$ | $L_1(u)$ | $L_1(p)$ | $L_2(\rho)$ | $L_\infty(\rho)$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 一阶 Roe | `1.3086e-2` | `2.3264e-2` | `1.1295e-2` | `2.1757e-2` | `8.6206e-2` |
| MUSCL + BJ | `3.0513e-3` | `5.2799e-3` | `2.2787e-3` | `9.0827e-3` | `6.3822e-2` |

MUSCL 的密度 L1 误差是一阶的 **1/4.29**，速度 1/4.41，压力 1/4.96。

网格收敛表（`order_observed` 为相邻网格的实测阶）：

| 格式 | N | $L_1(\rho)$ | 实测阶 |
| --- | ---: | ---: | ---: |
| 一阶 | 50 | `2.9892e-2` | — |
| 一阶 | 100 | `2.0480e-2` | 0.546 |
| 一阶 | 200 | `1.3086e-2` | 0.646 |
| 一阶 | 400 | `8.3094e-3` | 0.655 |
| MUSCL | 50 | `1.1196e-2` | — |
| MUSCL | 100 | `5.9756e-3` | 0.906 |
| MUSCL | 200 | `3.0513e-3` | 0.970 |
| MUSCL | 400 | `1.6547e-3` | 0.883 |

![收敛曲线](figures/sod_convergence.png)

**关于收敛阶的说明。** 这是一个含两个间断（接触面、激波）和两个稀疏波角点的
问题，L1 误差由间断处的抹平宽度主导：

- 一阶格式在固定时刻的数值扩散宽度约为 $O(\sqrt{\Delta x})$，因此 L1 阶约
  $0.5\text{–}0.65$，与实测 0.55–0.66 一致；
- MUSCL + TVD 限制器在间断处的过渡宽度为 $O(\Delta x)$，因此 L1 阶约 1，
  与实测 0.88–0.97 一致。

所以这里**不应**期望测得 2 阶；二阶重构的精度体现在光滑单调区。内置自检中，
线性场的梯度与面值被精确重构（误差 `1e-16`），说明重构本身是二阶的。
若要测量光滑问题的 2 阶收敛，需要另设光滑初值（如密度正弦波）并避免间断。

### 5.3 波系位置

用密度跳跃中点定位（N=200）：

| 波 | 数值位置 | 精确位置 | 误差 | 以 $\Delta x$ 计 |
| --- | ---: | ---: | ---: | ---: |
| 激波 | `0.85000` | `0.85043` | `-0.00043` | `-0.09 Δx` |
| 接触面 | `0.68500` | `0.68549` | `-0.00049` | `-0.10 Δx` |

N=400 时接触面误差降到 `-0.04 Δx`，说明波速随网格加密收敛。

### 5.4 限制器的作用

![限制器对比](figures/sod_scheme_study.png)

| 算例（N=200） | $L_1(\rho)$ | 总变差 $TV(\rho)$ | $\max\rho$ | $\min\rho$ | 正性回退 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 精确解 | — | `0.8750` | `1.0` | `0.125` | — |
| MUSCL + BJ | `3.0513e-3` | `0.8888` | `1.0000` | `0.1250` | 0 |
| MUSCL 无限制器 | `3.8638e-3` | `1.0207` | `1.0137` | `0.1153` | 7 |

关闭限制器后：

- 稀疏波头出现约 **1.4%** 的密度过冲（`1.0137`，位置 $x\approx0.2375$）；
- 激波脚出现约 **7.8%** 的密度欠冲（`0.1153`，位置 $x\approx0.8625$）；
- 总变差比精确值高 **17%**，说明产生了新的极值；
- 有 7 次重构面状态压力/密度非正，被自动退化为一阶。

BJ 限制器把总变差压到只比精确值高 1.6%，且不再产生新的极值。这直接验证了
限制器的作用。无限制器的 L1 反而略大（`3.86e-3` vs `3.05e-3`），说明过冲/欠冲
带来的误差超过了它减少抹平的收益。

### 5.5 Roe 平均密度（Sod）

N=200、MUSCL + BJ：

| 变体 | $L_1(\rho)$ | $TV(\rho)$ | 说明 |
| --- | ---: | ---: | --- |
| 项目 Roe 平均密度 + 项目熵修正（默认） | `3.0513e-3` | `0.8888` | — |
| 标准 Roe 平均密度 $\sqrt{\rho_L\rho_R}$ | `3.0431e-3` | `0.8892` | L1 低 0.27% |
| Harten 熵修正 | `3.0517e-3` | `0.8885` | 差异 <0.02% |
| 不做熵修正 | `3.0513e-3` | `0.8888` | 与默认逐位相同 |

结论：

1. **Roe 平均密度的写法对 Sod 影响很小（0.3%）**，不是当前误差的主要来源。
   但项目写法与教科书不一致，建议在后续工作中统一为标准形式，以免在强激波/
   强膨胀问题上放大差异。
2. **Sod 不触发熵修正**。左声波在左右状态都满足 $u-a<0$，右声波都满足
   $u+a>0$，项目熵修正的条件 $\lambda_L<0<\lambda_R$ 永远不成立；所以
   “不修正”与“项目修正”结果完全相同。熵修正需要专门的跨声速算例，
   见 5.7 节。

### 5.6 时间推进与 CFL 敏感性

固定 N=200、MUSCL + BJ，只改 CFL：

| CFL | $L_1(\rho)$ | 步数 |
| ---: | ---: | ---: |
| 0.1 | `3.0401e-3` | 876 |
| 0.4（默认） | `3.0513e-3` | 219 |
| 0.8 | `3.0640e-3` | 109 |

三者相对默认 CFL=0.4 的差异均小于 0.5%（0.1 与 0.8 之间最大相差约 0.8%），
说明在 CFL=0.4 下时间离散误差远小于空间误差，网格收敛表反映的
是空间格式的性质。前向 Euler（CFL=0.4）的 L1 为 `2.9863e-3`，与 RK3 相差约 2%，
但总变差 `0.9509` 明显大于 RK3 的 `0.8888`；默认仍采用 RK3。

### 5.7 熵修正检验：跨声速稀疏波

标准 Sod 的两个声波都不跨零，熵修正触发次数为 **0**，所以 Sod 无法检验熵修正。
新增的 `--case transonic` 让左行稀疏波的 $u-a$ 在扇区内由 `-1.183` 变到 `+0.807`，
在 $x=0.5$ 处正好跨零，从而真正触发 `λ_L<0<λ_R` 条件。

![熵修正对比](figures/sod_entropy_fix.png)

| 阶 | 熵修正 | $L_1(\rho)$ | 声速点 $\lvert\Delta\rho\rvert$ | $L_1(\rho)$ near sonic | $\max\lvert s-1\rvert$ | 触发次数 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 一阶 | 项目公式 | `8.9147e-3` | `5.58e-4` | `1.18e-3` | `9.02e-3` | 762 |
| 一阶 | Harten | `1.1327e-2` | `2.06e-3` | `3.02e-3` | `8.96e-3` | 704 |
| 一阶 | 不修正 | `1.8670e-2` | `4.40e-3` | `8.84e-3` | `2.84e-2` | 0 |
| 二阶 | 项目公式 | `1.7963e-3` | `3.84e-3` | `3.55e-4` | `2.90e-4` | 11 |
| 二阶 | Harten | `1.6518e-3` | `3.33e-3` | `2.88e-4` | `2.94e-4` | 2783 |
| 二阶 | 不修正 | `1.6515e-3` | `3.26e-3` | `2.88e-4` | `2.93e-4` | 0 |

关键现象：

1. **一阶 + 不修正会出现膨胀激波。** 图 (a) 中橙色点线在 $x=0.5$ 从约 `0.52`
   跳到 `0.26`，而精确解是光滑的 `0.402`；图 (b) 中熵偏差从 `1e-3` 量级跳到
   `2.8e-2`。这是 Roe 格式在声速点耗散消失导致的典型熵违背。
2. **项目熵修正消除了膨胀激波。** 密度曲线变光滑，L1 从 `1.87e-2` 降到
   `8.9e-3`（约 1/2.1），声速点密度误差从 `4.4e-3` 降到 `5.6e-4`（约 1/7.9），
   熵偏差降到 `9e-3`。说明现有公式是有效的，且在本算例上比 Harten 修正更准确
   （Harten 的 `δ=0.1a` 固定阈值耗散偏大）。
3. **二阶 MUSCL 下熵修正几乎不触发。** 项目公式全程只触发 11 次（一阶为 762 次），
   因为二阶重构已经把声速点解析到多个单元内，左右状态很少再“跨零”。
   此时修正开关对 L1 的影响约 8.8%，不修正甚至略低（`1.65e-3` vs `1.80e-3`），
   但熵偏差反而略高（`2.93e-4` vs `2.90e-4`），差异都在局部截断误差量级。
   二阶格式本身已足够光滑，膨胀激波不再出现。

   注意二阶的“声速点密度误差”（`3.8e-3`）并不比一阶修正后的 `5.6e-4` 小：
   二阶解在声速点有一个很浅的熵偏差凹陷（图 d），使插值到 `x=0.5` 的密度略偏；
   这是局部误差，不代表全局精度退化——阶跃问题上的全局 L1 已从一阶的
   `8.9e-3` 降到 `1.8e-3`。

---

## 6. 守恒性与正性

- N=200 默认算例：质量相对守恒误差 `3.36e-15`，能量相对守恒误差 `3.39e-15`，
  均为双精度舍入量级。
- N=50 一阶算例的质量误差为 `5.9e-6`，明显大于其它网格。原因是粗网格上激波
  抹平宽度较大、尾部已接近右边界，透射边界产生了微小质量泄漏；N=100 时降到
  `4.2e-10`，N≥200 后为 `1e-14` 量级。这是边界效应，不是格式不守恒。
- 默认算例没有出现非正密度/压力，正性回退次数为 0；无限制器算例为 7 次。
- `transonic` 算例的右边界是超音速出流，质量和能量会流出计算域，因此不参与
  守恒性判据；它的误差统计是逐单元的 L1/声速点指标。

---

## 7. 讨论

### 7.1 现有 Roe + MUSCL 是否通过验证？

**通过。** 数值解在密度、速度、压力三个量上都与精确解吻合，波系位置误差
<0.1Δx，MUSCL 的 L1 误差约为一阶的 1/4.3，限制器有效抑制振荡，守恒性达到
舍入量级。这证明 `solver_roe.f90` 的通量公式和 `solver.muscl.f90` 的重构/限制器
逻辑是正确的（至少在一维 Cartesian 极限下）。

### 7.2 为什么整体收敛阶只有约 1？

见 5.2 节。含间断问题的 L1 误差由间断抹平宽度主导，TVD 限制器格式的阶约为 1；
一阶格式的扩散宽度随 $\sqrt{\Delta x}$ 增长，阶约为 0.5。实测值与理论一致。
二阶精度应在光滑问题中测量；本测试通过线性场自检确认了重构的二阶性质。

### 7.3 非标准 Roe 平均密度

现有代码：

```fortran
rho_ave = ((sqrt(Wl(1)) + sqrt(Wr(1))) / 2d0 ) ** 2
```

标准 Roe 平均是 `sqrt(rhoL*rhoR)`。在初始间断处（ρ=1 与 0.125），两者分别为
`0.4579` 与 `0.3536`，相差 30%，但只影响初始瞬态；对 t=0.2 的 L1 误差影响约
0.3%。建议改成标准形式，动机是：

- 与文献/教科书一致，便于审查；
- 在强激波、强膨胀等状态下差异可能放大；
- 不增加任何计算量。

### 7.4 守恒量重构导致的比内能过冲

MUSCL 与现有实现一样重构**守恒量** $[\rho,\rho u,E]$，而不是原始量
$[\rho,u,p]$。在接触面附近，密度和能量各自被限制在邻居极值内，但
$e=p/((\gamma-1)\rho)$ 是非线性组合，仍可能出现约 **1.8%** 的过冲
（数值最大 `2.9049`，当地精确值 `2.8535`）。密度、速度、压力没有过冲。

这不是 Roe/MUSCL 公式的错误，而是“守恒量重构 + 逐分量限制”的已知局限。
若需要严格单调的原始量，可改为重构 $[\rho,u,p]$，并在限制器中直接保证
$p>0$；代价是需要额外的一致性处理。当前二维程序也采用守恒量重构，因此
这一现象同样可能存在。

### 7.5 熵修正的检验结果与二维喉部残差

**结论：现有熵修正公式本身是有效的；在二阶 MUSCL 下它几乎不触发，因此二维喉部
近壁残差很可能不是熵修正公式造成的。**

依据：

1. **一阶跨声速稀疏波**是最能暴露熵修正问题的算例。不修正时 Roe 在声速点产生
   明显的膨胀激波（密度跳变、熵偏差 `2.8e-2`）；项目公式把它消除，并把声速点
   密度误差降低约 8 倍。说明 `roe_entropy_fix` 的公式和触发条件在这个标准算例上
   是正确的。
2. **二阶 MUSCL** 下，项目公式在 N=200 的整个推进过程中只触发 11 次（一阶为 762 次）。
   二阶重构把声速点解析到若干单元内，左右状态很少满足 `λ_L<0<λ_R`，修正的
   开/关对全局 L1 的影响只有 8.8%。二维求解器用的正是二阶 MUSCL，所以即使残差
   峰值在跨声速的喉部近壁，也很难由“熵修正公式错误”来解释。

建议在二维代码中做三个直接诊断：

1. **给 `roe_flux` 加计数器**（与 `src/sod/sod_roe.f90` 的 `entropy_fix_count` 相同），
   统计每步/每个面熵修正触发的次数和位置；如果喉部近壁面的计数长期为 0 或极小，
   可直接排除熵修正。
2. **临时关闭熵修正**（把 `roe_entropy_fix` 的调用注释掉或加开关），比较喉部
   残差随步数的变化；若残差曲线基本不变，说明不是它。
3. **检查近壁面的法向马赫数**：熵修正条件用的是面法向速度 `vn` 和声速，
   不是轴向速度。喉部近壁面的法向是斜的，`vn` 可能始终小于 `a`，
   即使轴向已经超音速也不会触发 `λ_{1,L}<0<λ_{1,R}`。打印 `vnl-al`、`vnr-ar` 就能确认。

另外，前一轮诊断报告指出，二维残差里有一个 `6.42e-5` 的常量项来自**径向动量
方程缺少 `p/r` 源项**（位置在近轴处，与熵修正无关）。在怀疑熵修正之前，应先确认
该源项和壁面/轴线边界处理已经修正，否则残差分析会被这个已知项掩盖。

### 7.6 局限

- 只验证一维 Cartesian 极限，不含二维轴对称几何、`p/r` 源项和真实边界条件；
- 跨声速算例是**瞬态 Riemann 问题**，不是定常喷管喉部；它检验的是局部法向
  Riemann 问题，不能替代 quasi-1D 喷管的定常收敛性测试；
- 只验证中等强度稀疏波；更强的近真空膨胀（如 Toro 123 问题）会暴露正性保护
  问题，当前 `--p-ratio 0.001` 会因强膨胀出现负压终止；
- 精确解假设理想气体、$\gamma=1.4$、无粘；
- 误差统计只针对原始量 $\rho,u,p$；熵指标只用于等熵的 transonic 算例。

---

## 8. 复现方法

```powershell
# 1. 编译（任选其一）
.\scripts\build_sod.ps1
# 或
fpm build

# 2. 单元自检
.\build\sod\sod1d.exe --selftest

# 3. 单个算例
.\build\sod\sod1d.exe --n 200 --order 2
# 跨声速稀疏波：一阶、关闭熵修正（应看到膨胀激波）
.\build\sod\sod1d.exe --case transonic --n 200 --order 1 --entropy none
# 跨声速稀疏波：一阶、项目熵修正（膨胀激波应消失）
.\build\sod\sod1d.exe --case transonic --n 200 --order 1 --entropy project

# 4. 完整验证（跑全部算例、交叉校验、生成图表、自动判据）
python scripts\run_sod_validation.py
```

完整验证的输出：

- `data/output/sod/convergence.csv`：网格收敛表；
- `data/output/sod/cases.csv`：所有算例的完整指标；
- `data/output/sod/validation_report.md`：自动生成的简表；
- `docs/figures/sod_profiles.png`、`sod_zoom.png`、`sod_convergence.png`、
  `sod_scheme_study.png`、`sod_entropy_fix.png`：本报告中的图。

自动判据（全部通过时脚本返回 0）：

```
[PASS] 精确解交叉校验: max|Δ| = 1.78e-15 < 1e-10
[PASS] MUSCL 精度: L1(rho) = 3.05e-03 < 1e-2
[PASS] MUSCL 优于一阶: 3.05e-03 < 0.5 × 1.31e-02
[PASS] 限制器抑制振荡: 无限制器 TV=1.0207 > 0.8888
[PASS] 质量守恒: 3.36e-15
[PASS] 能量守恒: 3.39e-15
[PASS] 正性保持: fallbacks = 0
[PASS] Sod 不触发熵修正: entropy fix count = 0
[PASS] 跨声速算例触发熵修正: 一阶触发 762 次
[PASS] 一阶：熵修正降低 L1: 8.91e-03 < 0.6 × 1.87e-02
[PASS] 一阶：熵修正降低声速点误差: 5.58e-04 < 0.5 × 4.40e-03
[PASS] 二阶：熵修正触发次数显著减少: 11 < 0.05 × 762
[PASS] 二阶：修正开关对 L1 影响 <20%: |ΔL1|/L1 = 8.8%
```

---

## 9. 参考

1. E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics*,
   3rd ed., Springer, 2009, Chapter 4.
2. R. J. LeVeque, *Finite Volume Methods for Hyperbolic Problems*,
   Cambridge University Press, 2002.
3. T. J. Barth, D. C. Jespersen, "The design and application of upwind schemes
   on unstructured meshes", AIAA-89-0366, 1989.
4. A. Harten, "High resolution schemes for hyperbolic conservation laws",
   *Journal of Computational Physics*, 49(3):357–393, 1983.
