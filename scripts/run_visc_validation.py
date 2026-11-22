"""二维喷管黏性算例后处理：残差历史、流场云图、径向剖面。

用法（项目根目录）：
    python scripts/run_visc_validation.py

默认读取 build/visc 下由验证算例生成的文件；若文件不存在则跳过对应曲线/图。
"""

import argparse
import os
import re
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ANSI = re.compile(r"\x1b\[[0-9;]*m")


def read_conv(path):
    """读取 solver 输出的残差 CSV，返回 (step, max数组, l2数组或None)。"""
    if not os.path.exists(path):
        return None
    with open(path) as f:
        header = f.readline().strip().split(",")
        rows = [line.strip().split(",") for line in f if line.strip()]
    if not rows:
        return None
    arr = np.array([[float(v) for v in row] for row in rows])
    step = arr[:, 0].astype(int)
    names = [h.strip() for h in header]
    idx = [names.index(k) for k in ("res_rho", "res_rhou", "res_rhov", "res_E")]
    mx = arr[:, idx]
    l2 = None
    if "l2_E" in names:
        idx2 = [names.index(k) for k in ("l2_rho", "l2_rhou", "l2_rhov", "l2_E")]
        l2 = arr[:, idx2]
    return step, mx, l2


def read_log(path):
    """读取老版本 stdout 日志中的 steps / res / l2 行。"""
    if not os.path.exists(path):
        return None
    steps, mx, l2 = [], [], []
    cur = None
    cur_l2 = None
    for raw in open(path, errors="ignore"):
        line = ANSI.sub("", raw).replace("\x00", "")
        m = re.search(r"steps\s+(\d+)", line)
        if m:
            cur = int(m.group(1))
        m = re.search(r"\]\s*res\s+([0-9.Ee+\-]+)\s+([0-9.Ee+\-]+)\s+([0-9.Ee+\-]+)\s+([0-9.Ee+\-]+)", line)
        if m:
            steps.append(cur)
            mx.append([float(x) for x in m.groups()])
        m = re.search(r"\]\s*l2\s+([0-9.Ee+\-]+)\s+([0-9.Ee+\-]+)\s+([0-9.Ee+\-]+)\s+([0-9.Ee+\-]+)", line)
        if m:
            cur_l2 = [float(x) for x in m.groups()]
            if len(l2) < len(steps):
                l2.append(cur_l2)
    if not steps:
        return None
    return np.array(steps), np.array(mx), (np.array(l2) if l2 else None)


def read_prim(path, nx, ny):
    """读取 save_flow_csv 输出；兼容逗号和空白分隔。"""
    if not os.path.exists(path):
        return None
    with open(path) as f:
        f.readline()
        first = f.readline()
    if "," in first:
        arr = np.loadtxt(path, delimiter=",", skiprows=1)
    else:
        arr = np.loadtxt(path, skiprows=1)
    if arr.shape[0] != nx * ny:
        raise ValueError(f"{path}: expected {nx*ny} rows, got {arr.shape[0]}")
    return arr.reshape(ny, nx, arr.shape[1])


def plot_residuals(ax_mx, ax_l2, series):
    for s in series:
        data = s["data"]
        if data is None:
            continue
        step, mx, l2 = data
        ax_mx.semilogy(step, mx[:, 3], s.get("ls", "-"), lw=s.get("lw", 1.3),
                       label=s["label"], color=s.get("color"))
        if l2 is not None:
            ax_l2.semilogy(step, l2[:, 3], s.get("ls", "-"), lw=s.get("lw", 1.3),
                           label=s["label"], color=s.get("color"))
    for ax in (ax_mx, ax_l2):
        ax.axhline(1e-4, color="k", lw=0.7, ls=":")
        ax.set_xlabel("iteration step")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(fontsize=8, loc="best")
    ax_mx.set_ylabel(r"$\max|\Delta U/\Delta t|$ (energy)")
    ax_l2.set_ylabel(r"$L_2$ residual (energy)")
    ax_mx.set_title("maximum residual")
    ax_l2.set_title("global L2 residual")


def plot_fields(fig, prim, title):
    x = prim[:, :, 0]
    r = prim[:, :, 1]
    rho = prim[:, :, 2]
    u = prim[:, :, 3]
    v = prim[:, :, 4]
    p = prim[:, :, 5]
    T = prim[:, :, 6]
    mach = prim[:, :, 7]
    fields = [
        (mach, "Mach", "viridis"),
        (p / 1e5, "p [bar]", "plasma"),
        (T / 1000.0, "T [kK]", "inferno"),
        (u / 1000.0, "u [km/s]", "cividis"),
    ]
    axes = fig.subplots(2, 2)
    for ax, (val, label, cmap) in zip(axes.ravel(), fields):
        sc = ax.pcolormesh(x, r, val, shading="auto", cmap=cmap)
        ax.set_aspect("equal")
        ax.set_xlabel("x")
        ax.set_ylabel("r")
        ax.set_title(f"{title}: {label}")
        fig.colorbar(sc, ax=ax, shrink=0.9)
    fig.tight_layout()


def plot_profiles(fig, cases, x_targets=(-2.0, 0.0, 3.0, 6.0)):
    axes = fig.subplots(1, len(x_targets))
    for x0, ax in zip(x_targets, axes):
        for case in cases:
            prim = case["prim"]
            if prim is None:
                continue
            x = prim[:, :, 0]
            r = prim[:, :, 1]
            mach = prim[:, :, 7]
            i = int(np.argmin(np.abs(x[0, :] - x0)))
            ax.plot(r[:, i], mach[:, i], ".-", ms=2.5, lw=1.0,
                    label=case["label"], color=case.get("color"))
        ax.set_xlabel("r")
        ax.set_ylabel("Mach")
        ax.set_title(f"x = {x0:g}")
        ax.grid(alpha=0.25)
    axes[0].legend(fontsize=8)
    fig.tight_layout()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--outdir", default="docs/figures")
    parser.add_argument("--coarse-nx", type=int, default=164)
    parser.add_argument("--coarse-ny", type=int, default=49)
    parser.add_argument("--medium-nx", type=int, default=329)
    parser.add_argument("--medium-ny", type=int, default=49)
    parser.add_argument("--fine-nx", type=int, default=329)
    parser.add_argument("--fine-ny", type=int, default=99)
    args = parser.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    coarse_l2_conv = "build/visc/coarse_l2.dat.csv"
    coarse_l2_prim = "build/visc/coarse_l2.dat.prim.csv"
    coarse_conv = "build/visc/coarse_re1000.dat.csv"
    coarse_prim = "build/visc/coarse_re1000.dat.prim.csv"
    medium_conv = "build/visc/medium_re1000.dat.csv"
    medium_prim = "build/visc/medium_re1000.dat.prim.csv"
    full_log = "build/visc/re1000_full.log"
    inv_log = "build/visc/baseline.log"
    inv01_conv = "data/output/inv_cfl01.dat.csv"

    series = [
        {"label": "viscous coarse, L2 norm", "data": read_conv(coarse_l2_conv),
         "color": "C3", "lw": 1.6},
        {"label": "viscous coarse, max norm", "data": read_conv(coarse_conv),
         "color": "C2", "ls": "--"},
        {"label": "viscous medium (330x50)", "data": read_conv(medium_conv),
         "color": "C0"},
        {"label": "viscous fine (330x100), max", "data": read_log(full_log),
         "color": "C1", "ls": "-."},
        {"label": "inviscid CFL=0.5", "data": read_log(inv_log),
         "color": "k", "ls": ":"},
        {"label": "inviscid CFL=0.1", "data": read_conv(inv01_conv),
         "color": "gray", "ls": ":"},
    ]

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    plot_residuals(axes[0], axes[1], series)
    fig.tight_layout()
    fig.savefig(os.path.join(args.outdir, "visc_residuals.png"), dpi=140)
    plt.close(fig)

    cprim = read_prim(coarse_l2_prim, args.coarse_nx, args.coarse_ny)
    mprim = read_prim(medium_prim, args.medium_nx, args.medium_ny)
    if cprim is not None:
        fig = plt.figure(figsize=(12, 8))
        plot_fields(fig, cprim, "coarse L2 case")
        fig.savefig(os.path.join(args.outdir, "visc_fields.png"), dpi=140)
        plt.close(fig)

    cases = [
        {"label": "coarse 164x49", "prim": cprim, "color": "C3"},
        {"label": "medium 329x49", "prim": mprim, "color": "C0"},
    ]
    if any(c["prim"] is not None for c in cases):
        fig = plt.figure(figsize=(14, 3.8))
        plot_profiles(fig, cases)
        fig.savefig(os.path.join(args.outdir, "visc_profiles.png"), dpi=140)
        plt.close(fig)

    # 文本摘要
    print("=== viscous validation summary ===")
    for name, data in [("coarse L2", read_conv(coarse_l2_conv)),
                       ("coarse max", read_conv(coarse_conv)),
                       ("medium max", read_conv(medium_conv))]:
        if data is None:
            continue
        step, mx, l2 = data
        print(f"{name}: last step={step[-1]}, max_E={mx[-1,3]:.3e}", end="")
        if l2 is not None:
            print(f", L2_E={l2[-1,3]:.3e}", end="")
            below = np.where(l2[:, 3] < 1e-4)[0]
            if below.size:
                print(f", L2<1e-4 from step {step[below[0]]}", end="")
        print()


if __name__ == "__main__":
    main()
