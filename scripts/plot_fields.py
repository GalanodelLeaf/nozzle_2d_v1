"""直接读取求解器输出并绘制喷管流场图（不需要 ParaView）。

用法（项目根目录）::

    python scripts/plot_fields.py
    python scripts/plot_fields.py --data data/output/data.out \\
        --outdir docs/figures --prefix nozzle
    python scripts/plot_fields.py --profile-x "-2,0,3,6,10"

输出（``--outdir`` 目录下的 ``<prefix>_*.png``）：

* ``<prefix>_fields.png``      Mach、静压、静温、密度、速度、径向速度云图
* ``<prefix>_centerline.png``  近轴线上的静压、静温、Mach、u 分布
* ``<prefix>_wall.png``        壁面半径、壁面静压、壁面 Mach 分布
* ``<prefix>_profiles.png``    若干轴向位置的径向剖面（Mach、静压）
* ``<prefix>_residuals.png``   收敛历史（需要 ``data.out.csv``）

流场文件既可以是原始量 ``data.out.prim.csv``，也可以是守恒量
``data.out``；残差历史默认与流场文件同名（``data.out.csv``）。

图中压力、温度都是**当地静压、静温**，不是总压、总温。
"""

from __future__ import annotations

import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from post_common import (
    DEFAULT_TABLE_DIR,
    GAMMA,
    GAS_R,
    guess_residual_path,
    load_props_tables,
    pick_default_data,
    read_mesh,
    read_residuals,
    read_solution,
    read_solver_conf,
    resolve_thermo,
)


def wall_lines(mesh, sol):
    """返回壁面与轴线的坐标。

    优先使用网格节点（壁面就是最后一排节点，r=0 是轴线）；
    没有网格时退化为流场最外侧单元中心。
    """
    if mesh is not None:
        return mesh["x"][-1].copy(), mesh["y"][-1].copy()
    return sol["x"][-1].copy(), sol["r"][-1].copy()


def throat_location(wall_x, wall_r):
    """喉部位置：壁面半径最小处。

    Plot3D 网格的坐标只有 3 位小数，喉部附近会出现多个相同的最小半径，
    因此对最小半径平台取 x 的平均值，避免标记落在平台的一端。
    """
    r_min = float(wall_r.min())
    span = float(wall_r.max() - r_min)
    mask = wall_r <= r_min + 1e-6 * max(span, 1e-12)
    return float(np.mean(wall_x[mask])), r_min


def _save(fig, outdir, prefix, name, dpi):
    path = os.path.join(outdir, "%s_%s.png" % (prefix, name))
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print("[info] 已保存 %s" % path)
    return path


def plot_fields(sol, wall_x, wall_r, outdir, prefix, dpi):
    """Mach、压力、温度、密度、速度、径向速度云图。"""
    x, r = sol["x"], sol["r"]
    panels = [
        (sol["mach"], "Mach number", "viridis", False),
        (sol["p"] / 1e5, "static pressure [bar]", "plasma", False),
        (sol["T"] / 1e3, "static temperature [kK]", "inferno", False),
        (sol["rho"], r"density [kg/m$^3$]", "cividis", False),
        (sol["velmag"] / 1e3, r"speed $|V|$ [km/s]", "turbo", False),
        (sol["v"], r"radial velocity $v$ [m/s]", "coolwarm", True),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(15.0, 3.9), layout="constrained")
    for ax, (val, label, cmap, symmetric) in zip(axes.ravel(), panels):
        if symmetric:
            limit = float(np.max(np.abs(val))) or 1.0
            sc = ax.pcolormesh(
                x, r, val, shading="auto", cmap=cmap,
                vmin=-limit, vmax=limit,
            )
        else:
            sc = ax.pcolormesh(x, r, val, shading="auto", cmap=cmap)
        ax.plot(wall_x, wall_r, color="k", lw=1.0)
        ax.plot(wall_x, np.zeros_like(wall_x), color="k", lw=0.6, ls="--")
        ax.set_aspect("equal")
        ax.set_xlabel("x")
        ax.set_ylabel("r")
        ax.set_title(label)
        fig.colorbar(sc, ax=ax, shrink=0.9, pad=0.02)
    fig.suptitle("nozzle 2D flow field")
    return _save(fig, outdir, prefix, "fields", dpi)


def plot_centerline(sol, x_throat, outdir, prefix, dpi):
    """近轴线（第一排单元）沿 x 的分布。"""
    x = sol["x"][0]
    series = [
        (sol["p"][0] / 1e5, "static pressure [bar]", "static pressure"),
        (sol["T"][0], "static temperature [K]", "static temperature"),
        (sol["mach"][0], "Mach number", "mach"),
        (sol["u"][0] / 1e3, "axial velocity u [km/s]", "axial velocity"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 6.2))
    for ax, (val, ylabel, title) in zip(axes.ravel(), series):
        ax.plot(x, val, lw=1.4)
        ax.axvline(x_throat, color="k", ls=":", lw=0.8, label="throat")
        ax.set_xlabel("x")
        ax.set_ylabel(ylabel)
        ax.set_title("axis: %s" % title)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    fig.tight_layout()
    return _save(fig, outdir, prefix, "centerline", dpi)


def plot_wall(sol, wall_x, wall_r, x_throat, outdir, prefix, dpi):
    """壁面半径、壁面静压、壁面 Mach 沿 x 的分布。"""
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 3.8))
    axes[0].plot(wall_x, wall_r, color="C0", lw=1.4)
    axes[0].set_ylabel("wall radius R(x)")
    axes[0].set_title("nozzle contour")

    axes[1].plot(sol["x"][-1], sol["p"][-1] / 1e5, color="C3", lw=1.4)
    axes[1].set_ylabel("wall static pressure [bar]")
    axes[1].set_title("wall static pressure")

    axes[2].plot(sol["x"][-1], sol["mach"][-1], color="C2", lw=1.4)
    axes[2].set_ylabel("wall Mach")
    axes[2].set_title("wall Mach")

    for ax in axes:
        ax.axvline(x_throat, color="k", ls=":", lw=0.8)
        ax.set_xlabel("x")
        ax.grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, outdir, prefix, "wall", dpi)


def plot_profiles(sol, targets, outdir, prefix, dpi):
    """给定轴向位置的径向剖面：Mach 与静压。"""
    x_axis = sol["x"][0]
    n = len(targets)
    fig, axes = plt.subplots(2, n, figsize=(3.4 * n, 6.0), squeeze=False)
    for col, x0 in enumerate(targets):
        i = int(np.argmin(np.abs(x_axis - x0)))
        x_found = float(x_axis[i])
        axes[0, col].plot(sol["r"][:, i], sol["mach"][:, i], ".-", ms=2.5, lw=1.0)
        axes[0, col].set_ylabel("Mach")
        axes[1, col].plot(sol["r"][:, i], sol["p"][:, i] / 1e5, ".-", ms=2.5, lw=1.0)
        axes[1, col].set_ylabel("static pressure [bar]")
        axes[0, col].set_title("x = %.3f" % x_found)
        for row in range(2):
            axes[row, col].set_xlabel("r")
            axes[row, col].grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, outdir, prefix, "profiles", dpi)


def plot_residuals(res, eps, outdir, prefix, dpi):
    """收敛历史：最大残差与全局 L2 残差。"""
    step = res["step"]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2))
    panels = [(axes[0], res["max"], "maximum residual"),
              (axes[1], res["l2"], "global L2 residual")]
    for ax, data, title in panels:
        if data is None:
            ax.set_visible(False)
            continue
        for k, label in enumerate(res["labels"]):
            ax.semilogy(step, np.maximum(data[:, k], 1e-300), lw=1.2, label=label)
        if eps is not None:
            ax.axhline(eps, color="k", ls=":", lw=0.9,
                       label=r"$\varepsilon_{abs}$ = %.1e" % eps)
        ax.set_xlabel("iteration step")
        ax.set_ylabel(r"residual")
        ax.set_title(title)
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(fontsize=8, loc="best")
    fig.tight_layout()
    return _save(fig, outdir, prefix, "residuals", dpi)


def parse_args():
    gamma_src, gas_r_src = solver_gas_properties()
    parser = argparse.ArgumentParser(
        description="直接读取求解器输出并绘制流场图",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--mesh", default="data/output/nozzle_mesh.vtk",
        help="结构化网格文件（.vtk 或 .xyz）",
    )
    parser.add_argument(
        "--data", default=None,
        help="流场文件；缺省时自动选择 data/output/data.out.prim.csv 或 data.out",
    )
    parser.add_argument(
        "--residual", default=None,
        help="残差历史文件；缺省时按流场文件名推断（data.out.csv）",
    )
    parser.add_argument(
        "--outdir", default="data/output/figures", help="图片输出目录",
    )
    parser.add_argument("--prefix", default="nozzle", help="图片文件名前缀")
    parser.add_argument("--dpi", type=int, default=150, help="图片分辨率")
    parser.add_argument(
        "--gas-r", type=float, default=None,
        help="气体常数 [J/(kg K)]；缺省时按热力学模型自动选取",
    )
    parser.add_argument(
        "--thermo", choices=("auto", "const", "table"), default="auto",
        help="热力学模型：auto 时读取 solver.conf 的 thermo 键",
    )
    parser.add_argument(
        "--table-dir", default=None,
        help="热物性表目录；缺省时读取 solver.conf 的 table_dir（否则 data/input）",
    )
    parser.add_argument(
        "--profile-x", default="-2.0,0.0,3.0,6.0",
        help="径向剖面所在的 x 坐标，逗号分隔",
    )
    parser.add_argument(
        "--conf", default="data/input/solver.conf",
        help="solver.conf，用于读取收敛阈值 eps_abs",
    )
    parser.add_argument(
        "--eps", type=float, default=None,
        help="残差图上的收敛阈值；缺省时从 --conf 读取 eps_abs",
    )
    return parser.parse_args()


def parse_targets(text):
    targets = []
    for item in text.split(","):
        item = item.strip()
        if item:
            targets.append(float(item))
    return targets or [0.0]


def run(args):
    data_path = args.data or pick_default_data()
    mesh = read_mesh(args.mesh)
    conf = read_solver_conf(args.conf)
    thermo = resolve_thermo(args.thermo, conf)
    props = None
    if thermo == "table":
        table_dir = args.table_dir or conf.get("table_dir", DEFAULT_TABLE_DIR)
        props = load_props_tables(table_dir)
    sol = read_solution(
        data_path, mesh["nx"] - 1, mesh["ny"] - 1,
        mesh=mesh, gamma=args.gamma, gas_r=args.gas_r,
        thermo=thermo, props=props,
    )
    if sol["x"] is None or sol["r"] is None:
        raise ValueError(
            "流场文件不含坐标，且无法从网格补齐；请用 --mesh 指定网格。"
        )
    for key in ("rho", "u", "v", "p", "T", "mach"):
        if not np.all(np.isfinite(sol[key])):
            raise ValueError("流场 %s 含有 NaN/Inf，计算可能已经发散" % key)

    os.makedirs(args.outdir, exist_ok=True)
    wall_x, wall_r = wall_lines(mesh, sol)
    x_throat, r_throat = throat_location(wall_x, wall_r)

    figures = [
        plot_fields(sol, wall_x, wall_r, args.outdir, args.prefix, args.dpi),
        plot_centerline(sol, x_throat, args.outdir, args.prefix, args.dpi),
        plot_wall(sol, wall_x, wall_r, x_throat, args.outdir, args.prefix, args.dpi),
        plot_profiles(sol, parse_targets(args.profile_x), args.outdir,
                      args.prefix, args.dpi),
    ]

    residual_path = args.residual or guess_residual_path(data_path)
    eps = args.eps
    if eps is None:
        eps = conf.get("eps_abs")
        eps = float(eps) if eps is not None else None
    if os.path.isfile(residual_path):
        figures.append(
            plot_residuals(read_residuals(residual_path), eps, args.outdir,
                           args.prefix, args.dpi)
        )
    else:
        print("[info] 未找到残差文件 %s，跳过收敛历史图。" % residual_path)

    print("[info] 网格: %s（%d x %d 节点）"
          % (args.mesh, mesh["nx"], mesh["ny"]))
    print("[info] 流场: %s（%s）" % (data_path, sol["source"]))
    print("[info] 热力学模型: %s"
          % ("变比热（cp/gamma 表插值）" if thermo == "table" else "量热完全气体"))
    print("[info] 喉部: x = %.4f, R = %.4f" % (x_throat, r_throat))
    print("[info] 近轴线出口 Mach = %.3f，出口静压 = %.3f bar"
          % (sol["mach"][0, -1], sol["p"][0, -1] / 1e5))
    print("[info] 图中压力/温度均为当地静参数（非总压/总温）。")
    print("[info] 共生成 %d 张图，目录: %s" % (len(figures), args.outdir))


def main():
    args = parse_args()
    try:
        run(args)
    except (ValueError, FileNotFoundError) as exc:
        print("[error] %s" % exc)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
