"""Sod 激波管问题的精确 Riemann 解（Python 独立实现）。

与 Fortran 版本 (src/sod/sod_exact.f90) 使用相同的数学公式，但完全独立编写，
用于：
  1. 交叉校验 Fortran 输出的 *_exact.csv；
  2. 在绘图时生成光滑的参考曲线。

参考：E. F. Toro, Riemann Solvers and Numerical Methods for Fluid Dynamics,
      3rd ed., Chapter 4.
"""

from __future__ import annotations

import math

GAMMA = 1.4

# Sod 问题标准初值
LEFT = (1.0, 0.0, 1.0)     # rho, u, p
RIGHT = (0.125, 0.0, 0.1)
X0 = 0.5


def pressure_function(p: float, state: tuple[float, float, float], gamma: float = GAMMA) -> float:
    """Toro 的压力函数 f(p)。"""
    rho, u, p0 = state
    a = math.sqrt(gamma * p0 / rho)
    if p > p0:
        aa = 2.0 / ((gamma + 1.0) * rho)
        bb = (gamma - 1.0) / (gamma + 1.0) * p0
        return (p - p0) * math.sqrt(aa / (p + bb))
    pr = max(p / p0, 1.0e-300)
    return 2.0 * a / (gamma - 1.0) * (pr ** ((gamma - 1.0) / (2.0 * gamma)) - 1.0)


def solve_star(
    left: tuple[float, float, float] = LEFT,
    right: tuple[float, float, float] = RIGHT,
    gamma: float = GAMMA,
) -> tuple[float, float]:
    """求星区压力 p* 和接触面速度 u*（二分法）。"""
    def f(p: float) -> float:
        return pressure_function(p, left, gamma) + pressure_function(p, right, gamma) + right[1] - left[1]

    lo = 1.0e-12
    if f(lo) > 0.0:
        raise ValueError("真空状态，不存在星区解")
    hi = max(left[2], right[2])
    while f(hi) <= 0.0:
        hi *= 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    ps = 0.5 * (lo + hi)
    us = 0.5 * (left[1] + right[1]) + 0.5 * (
        pressure_function(ps, right, gamma) - pressure_function(ps, left, gamma)
    )
    return ps, us


def star_states(
    left: tuple[float, float, float] = LEFT,
    right: tuple[float, float, float] = RIGHT,
    gamma: float = GAMMA,
) -> tuple[float, float, float, float]:
    """返回 p*, u*, rho*_L, rho*_R。"""
    ps, us = solve_star(left, right, gamma)
    rho_l, u_l, p_l = left
    rho_r, u_r, p_r = right

    def shock_density(rho: float, p0: float) -> float:
        ratio = ps / p0
        return rho * (ratio + (gamma - 1.0) / (gamma + 1.0)) / (
            (gamma - 1.0) / (gamma + 1.0) * ratio + 1.0
        )

    rho_sl = shock_density(rho_l, p_l) if ps > p_l else rho_l * (ps / p_l) ** (1.0 / gamma)
    rho_sr = shock_density(rho_r, p_r) if ps > p_r else rho_r * (ps / p_r) ** (1.0 / gamma)
    return ps, us, rho_sl, rho_sr


def sample(
    x,
    t: float,
    left: tuple[float, float, float] = LEFT,
    right: tuple[float, float, float] = RIGHT,
    gamma: float = GAMMA,
):
    """在位置 x、时刻 t 采样精确解，返回 (rho, u, p) 三个数组。"""
    import numpy as np

    x = np.asarray(x, dtype=float)
    rho_l, u_l, p_l = left
    rho_r, u_r, p_r = right
    ps, us = solve_star(left, right, gamma)

    rho = np.empty_like(x)
    u = np.empty_like(x)
    p = np.empty_like(x)

    if t <= 0.0:
        mask = x < X0
        rho[mask], u[mask], p[mask] = rho_l, u_l, p_l
        rho[~mask], u[~mask], p[~mask] = rho_r, u_r, p_r
        return rho, u, p

    s = (x - X0) / t
    left_mask = s <= us

    # ---- 接触面左侧 ----
    idx = np.where(left_mask)[0]
    if idx.size:
        ss = s[idx]
        if ps > p_l:
            ratio = ps / p_l
            rstar = rho_l * (ratio + (gamma - 1.0) / (gamma + 1.0)) / (
                (gamma - 1.0) / (gamma + 1.0) * ratio + 1.0
            )
            a_l = math.sqrt(gamma * p_l / rho_l)
            shock_speed = u_l - a_l * math.sqrt(
                0.5 * (gamma + 1.0) / gamma * ratio + 0.5 * (gamma - 1.0) / gamma
            )
            left_state = ss < shock_speed
            rho[idx[left_state]], u[idx[left_state]], p[idx[left_state]] = rho_l, u_l, p_l
            rho[idx[~left_state]], u[idx[~left_state]], p[idx[~left_state]] = rstar, us, ps
        else:
            a_l = math.sqrt(gamma * p_l / rho_l)
            rstar = rho_l * (ps / p_l) ** (1.0 / gamma)
            a_star = math.sqrt(gamma * ps / rstar)
            pre = ss < u_l - a_l
            post = ss > us - a_star
            fan = ~(pre | post)
            rho[idx[pre]], u[idx[pre]], p[idx[pre]] = rho_l, u_l, p_l
            rho[idx[post]], u[idx[post]], p[idx[post]] = rstar, us, ps
            a = 2.0 / (gamma + 1.0) * (a_l + 0.5 * (gamma - 1.0) * (u_l - ss[fan]))
            rho[idx[fan]] = rho_l * (a / a_l) ** (2.0 / (gamma - 1.0))
            u[idx[fan]] = ss[fan] + a
            p[idx[fan]] = p_l * (a / a_l) ** (2.0 * gamma / (gamma - 1.0))

    # ---- 接触面右侧 ----
    idx = np.where(~left_mask)[0]
    if idx.size:
        ss = s[idx]
        if ps > p_r:
            ratio = ps / p_r
            rstar = rho_r * (ratio + (gamma - 1.0) / (gamma + 1.0)) / (
                (gamma - 1.0) / (gamma + 1.0) * ratio + 1.0
            )
            a_r = math.sqrt(gamma * p_r / rho_r)
            shock_speed = u_r + a_r * math.sqrt(
                0.5 * (gamma + 1.0) / gamma * ratio + 0.5 * (gamma - 1.0) / gamma
            )
            right_state = ss > shock_speed
            rho[idx[right_state]], u[idx[right_state]], p[idx[right_state]] = rho_r, u_r, p_r
            rho[idx[~right_state]], u[idx[~right_state]], p[idx[~right_state]] = rstar, us, ps
        else:
            a_r = math.sqrt(gamma * p_r / rho_r)
            rstar = rho_r * (ps / p_r) ** (1.0 / gamma)
            a_star = math.sqrt(gamma * ps / rstar)
            pre = ss > u_r + a_r
            post = ss < us + a_star
            fan = ~(pre | post)
            rho[idx[pre]], u[idx[pre]], p[idx[pre]] = rho_r, u_r, p_r
            rho[idx[post]], u[idx[post]], p[idx[post]] = rstar, us, ps
            a = 2.0 / (gamma + 1.0) * (a_r + 0.5 * (gamma - 1.0) * (ss[fan] - u_r))
            rho[idx[fan]] = rho_r * (a / a_r) ** (2.0 / (gamma - 1.0))
            u[idx[fan]] = ss[fan] - a
            p[idx[fan]] = p_r * (a / a_r) ** (2.0 * gamma / (gamma - 1.0))

    return rho, u, p


def transonic_states(p_ratio: float = 0.1, gamma: float = GAMMA):
    """跨声速稀疏波算例的左右状态（与 Fortran 的 --case transonic 一致）。

    右状态取同一等熵线上的下游状态，使 u_R - a_R > 0；这样 u-a 在
    稀疏波扇内由负变正，x=0.5 处正好是声速点。
    """
    left = (1.0, 0.0, 1.0)
    rho_l, u_l, p_l = left
    rho_r = rho_l * p_ratio ** (1.0 / gamma)
    a_l = math.sqrt(gamma * p_l / rho_l)
    a_r = math.sqrt(gamma * p_ratio * p_l / rho_r)
    u_r = u_l + 2.0 * (a_l - a_r) / (gamma - 1.0)
    return left, (rho_r, u_r, p_ratio * p_l)


def wave_positions(t: float, left=LEFT, right=RIGHT, gamma: float = GAMMA) -> dict[str, float]:
    """返回 t 时刻各波的位置：稀疏波头、稀疏波尾、接触面、激波。"""
    ps, us, rho_sl, _ = star_states(left, right, gamma)
    rho_l, u_l, p_l = left
    rho_r, u_r, p_r = right
    a_l = math.sqrt(gamma * p_l / rho_l)
    a_r = math.sqrt(gamma * p_r / rho_r)
    a_sl = math.sqrt(gamma * ps / rho_sl)
    ratio = ps / p_r
    shock_speed = u_r + a_r * math.sqrt(
        0.5 * (gamma + 1.0) / gamma * ratio + 0.5 * (gamma - 1.0) / gamma
    )
    return {
        "rarefaction_head": X0 + (u_l - a_l) * t,
        "rarefaction_tail": X0 + (us - a_sl) * t,
        "contact": X0 + us * t,
        "shock": X0 + shock_speed * t,
    }


if __name__ == "__main__":
    ps, us, rho_sl, rho_sr = star_states()
    print(f"p*     = {ps:.15f}")
    print(f"u*     = {us:.15f}")
    print(f"rho*_L = {rho_sl:.15f}")
    print(f"rho*_R = {rho_sr:.15f}")
    print("wave positions at t=0.2:")
    for name, value in wave_positions(0.2).items():
        print(f"  {name:18s} = {value:.10f}")
