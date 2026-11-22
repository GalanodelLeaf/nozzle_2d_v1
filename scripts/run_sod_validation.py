"""Sod 激波管验证驱动脚本。

功能：
  1. 调用 Fortran 测试程序 (build/sod/sod1d.exe) 跑一系列网格和格式组合；
  2. 用独立的 Python 精确解交叉校验 Fortran 输出的参考解；
  3. 统计 L1/L2/Linf 误差、收敛阶、总变差、守恒误差；
  4. 生成对比图、收敛图和格式对比图，并写出 CSV/Markdown 结果。

用法（在项目根目录）：
    python scripts/build_sod.py        # 或 .\\scripts\\build_sod.ps1
    python scripts/run_sod_validation.py
    python scripts/run_sod_validation.py --quick   # 只跑较少网格
"""

from __future__ import annotations

import argparse
import math
import subprocess
import sys
from pathlib import Path

import numpy as np

import sod_exact

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_EXE = ROOT / "build" / "sod" / "sod1d.exe"
OUTDIR = ROOT / "data" / "output" / "sod"
FIGDIR = ROOT / "docs" / "figures"

COLORS = {
    "exact": "#111111",
    "muscl": "#d62728",
    "first": "#1f77b4",
    "nolim": "#ff7f0e",
    "extra": "#2ca02c",
}


def setup_matplotlib():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["figure.dpi"] = 120
    plt.rcParams["savefig.dpi"] = 160
    plt.rcParams["axes.grid"] = True
    plt.rcParams["grid.alpha"] = 0.3
    plt.rcParams["font.size"] = 10
    return plt


def run_case(exe: Path, n: int, order: int, tag: str, extra: list[str] | None = None) -> dict:
    """运行一个算例并读取 summary。"""
    cmd = [str(exe), "--n", str(n), "--order", str(order), "--out", str(OUTDIR), "--tag", tag, "--quiet"]
    if extra:
        cmd.extend(extra)
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        sys.stderr.write(proc.stdout + "\n" + proc.stderr + "\n")
        raise RuntimeError(f"case {tag} failed with exit code {proc.returncode}")

    summary_path = OUTDIR / f"{tag}_summary.txt"
    data = {}
    for line in summary_path.read_text(encoding="utf-8").splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            data[key.strip()] = value.strip()
    data["tag"] = tag
    data["n"] = int(data["n"])
    data["order"] = int(data["order"])
    data["steps"] = int(data["steps"])
    data["positivity_fallbacks"] = int(data["positivity_fallbacks"])
    data["entropy_fix_count"] = int(data["entropy_fix_count"])
    for key in (
        "l1_rho", "l1_u", "l1_p", "l2_rho", "linf_rho",
        "tv_rho_num", "tv_rho_exact", "max_rho", "min_rho",
        "mass_rel_error", "energy_rel_error", "cfl",
        "sonic_rho_num", "sonic_rho_exact", "sonic_rho_abs_error",
        "l1_rho_sonic", "max_entropy_error_sonic",
    ):
        data[key] = float(data[key])
    return data


def load_profile(tag: str):
    path = OUTDIR / f"{tag}.csv"
    return np.genfromtxt(path, delimiter=",", names=True)


def exact_curve(n: int = 4001, left=None, right=None):
    x = np.linspace(0.0, 1.0, n)
    left = sod_exact.LEFT if left is None else left
    right = sod_exact.RIGHT if right is None else right
    rho, u, p = sod_exact.sample(x, 0.2, left, right)
    e = p / ((sod_exact.GAMMA - 1.0) * rho)
    return x, rho, u, p, e


def check_fortran_exact(profile, case_name: str) -> float:
    """把 Fortran 的精确解列与 Python 独立精确解逐点比较。"""
    x = profile["x"]
    left, right = sod_exact.LEFT, sod_exact.RIGHT
    if case_name == "transonic":
        left, right = sod_exact.transonic_states()
    rho, u, p = sod_exact.sample(x, 0.2, left, right)
    e = p / ((sod_exact.GAMMA - 1.0) * rho)
    err = max(
        float(np.max(np.abs(profile["rho_exact"] - rho))),
        float(np.max(np.abs(profile["u_exact"] - u))),
        float(np.max(np.abs(profile["p_exact"] - p))),
        float(np.max(np.abs(profile["e_exact"] - e))),
    )
    return err


def observed_order(n_prev: int, n_cur: int, err_prev: float, err_cur: float) -> float:
    return math.log(err_prev / err_cur) / math.log(n_cur / n_prev)


def write_csv(path: Path, rows: list[dict], fields: list[str]):
    import csv

    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fields})


def plot_profiles(plt, cases: dict):
    x_ex, rho_ex, u_ex, p_ex, e_ex = exact_curve()
    prof_m = load_profile(cases["muscl"]["tag"])
    prof_1 = load_profile(cases["first"]["tag"])

    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.6))
    panels = [
        ("rho", rho_ex, "密度 $\\rho$", prof_m["rho"], prof_1["rho"]),
        ("u", u_ex, "速度 $u$", prof_m["u"], prof_1["u"]),
        ("p", p_ex, "压力 $p$", prof_m["p"], prof_1["p"]),
        ("e", e_ex, "比内能 $e$", prof_m["e"], prof_1["e"]),
    ]
    waves = sod_exact.wave_positions(0.2)
    for ax, (_, exact, ylabel, muscl, first) in zip(axes.ravel(), panels):
        ax.plot(x_ex, exact, color=COLORS["exact"], lw=2.2, label="精确解")
        ax.plot(prof_m["x"], muscl, color=COLORS["muscl"], lw=1.3, ls="-", label="MUSCL + Roe（二阶）")
        ax.plot(prof_1["x"], first, color=COLORS["first"], lw=1.2, ls="--", label="一阶 Roe")
        for value in waves.values():
            ax.axvline(value, color="0.55", lw=0.7, ls=":")
        ax.set_xlabel("$x$")
        ax.set_ylabel(ylabel)
        ax.set_xlim(0.0, 1.0)
        ax.legend(loc="best", fontsize=8, framealpha=0.9)
    axes[0, 0].set_title("Sod 激波管：$t = 0.2$，$N = 200$", fontsize=12)
    axes[0, 0].annotate("稀疏波", xy=(0.37, 0.62), fontsize=8, color="0.35")
    axes[0, 0].annotate("接触面", xy=(0.70, 0.55), fontsize=8, color="0.35")
    axes[0, 0].annotate("激波", xy=(0.79, 0.21), fontsize=8, color="0.35")
    fig.tight_layout()
    fig.savefig(FIGDIR / "sod_profiles.png", bbox_inches="tight")
    plt.close(fig)


def plot_zoom(plt, cases: dict):
    x_ex, rho_ex, _, _, _ = exact_curve()
    prof_m = load_profile(cases["muscl"]["tag"])
    prof_1 = load_profile(cases["first"]["tag"])

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 3.9))
    ax = axes[0]
    ax.plot(x_ex, rho_ex, color=COLORS["exact"], lw=2.2, label="精确解")
    ax.plot(prof_m["x"], prof_m["rho"], color=COLORS["muscl"], lw=1.5, label="MUSCL")
    ax.plot(prof_1["x"], prof_1["rho"], color=COLORS["first"], lw=1.3, ls="--", label="一阶 Roe")
    ax.set_xlim(0.44, 0.74)
    ax.set_title("(a) 稀疏波尾与接触面附近", fontsize=10)
    ax.set_xlabel("$x$")
    ax.set_ylabel("密度 $\\rho$")
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.plot(x_ex, rho_ex, color=COLORS["exact"], lw=2.2, label="精确解")
    ax.plot(prof_m["x"], prof_m["rho"], color=COLORS["muscl"], lw=1.5, label="MUSCL")
    ax.plot(prof_1["x"], prof_1["rho"], color=COLORS["first"], lw=1.3, ls="--", label="一阶 Roe")
    ax.set_xlim(0.78, 0.92)
    ax.set_title("(b) 激波附近", fontsize=10)
    ax.set_xlabel("$x$")
    ax.set_ylabel("密度 $\\rho$")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGDIR / "sod_zoom.png", bbox_inches="tight")
    plt.close(fig)


def plot_convergence(plt, conv_rows: list[dict]):
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    nref = np.array([50.0, 400.0])
    ax.loglog(nref, 2.0e-2 * (nref / 50.0) ** (-0.5), color="0.6", lw=0.9, ls=":",
              label="参考斜率 $-1/2$")
    ax.loglog(nref, 1.0e-2 * (nref / 50.0) ** (-1.0), color="0.45", lw=0.9, ls="--",
              label="参考斜率 $-1$")
    for order, color, marker, label in [
        (1, COLORS["first"], "s", "一阶 Roe"),
        (2, COLORS["muscl"], "o", "MUSCL + Roe"),
    ]:
        rows = [r for r in conv_rows if r["order"] == order]
        ns = np.array([r["n"] for r in rows], dtype=float)
        errs = np.array([r["l1_rho"] for r in rows], dtype=float)
        orders = [r["order_observed"] for r in rows if r["order_observed"]]
        ax.loglog(ns, errs, color=color, marker=marker, lw=1.6, ms=5,
                  label=f"{label}（实测阶 ≈ {np.mean(orders):.2f}）")
    ax.set_xlabel("单元数 $N$")
    ax.set_ylabel("密度 $L_1$ 误差")
    ax.set_title("网格收敛性（$t = 0.2$）", fontsize=11)
    ax.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(FIGDIR / "sod_convergence.png", bbox_inches="tight")
    plt.close(fig)


def plot_scheme_study(plt, cases: dict):
    x_ex, rho_ex, _, _, _ = exact_curve()
    prof_base = load_profile(cases["muscl"]["tag"])
    prof_nolim = load_profile(cases["nolim"]["tag"])

    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.2))

    ax = axes[0, 0]
    ax.plot(x_ex, rho_ex, color=COLORS["exact"], lw=2.2, label="精确解")
    ax.plot(prof_base["x"], prof_base["rho"], color=COLORS["muscl"], lw=1.5, label="BJ 限制器")
    ax.plot(prof_nolim["x"], prof_nolim["rho"], color=COLORS["nolim"], lw=1.3, label="无限制器")
    ax.set_xlim(0.20, 0.30)
    ax.set_ylim(0.995, 1.018)
    ax.set_xlabel("$x$")
    ax.set_ylabel("密度 $\\rho$")
    ax.set_title("(a) 稀疏波头的过冲", fontsize=10)
    ax.legend(fontsize=8, loc="upper right")

    ax = axes[0, 1]
    ax.plot(x_ex, rho_ex, color=COLORS["exact"], lw=2.2, label="精确解")
    ax.plot(prof_base["x"], prof_base["rho"], color=COLORS["muscl"], lw=1.5, label="BJ 限制器")
    ax.plot(prof_nolim["x"], prof_nolim["rho"], color=COLORS["nolim"], lw=1.3, label="无限制器")
    ax.set_xlim(0.83, 0.89)
    ax.set_ylim(0.105, 0.30)
    ax.set_xlabel("$x$")
    ax.set_ylabel("密度 $\\rho$")
    ax.set_title("(b) 激波脚下的欠冲", fontsize=10)
    ax.legend(fontsize=8, loc="upper right")

    ax = axes[1, 0]
    labels = ["精确解", "BJ 限制器", "无限制器"]
    values = [
        cases["muscl"]["tv_rho_exact"],
        cases["muscl"]["tv_rho_num"],
        cases["nolim"]["tv_rho_num"],
    ]
    bars = ax.bar(labels, values, color=["0.55", COLORS["muscl"], COLORS["nolim"]], width=0.6)
    ax.set_ylabel("密度总变差 $TV$")
    ax.set_title("(c) 总变差（振荡指示）", fontsize=10)
    ax.set_ylim(0.80, max(values) * 1.04)
    for bar, value in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width() / 2, value, f"{value:.4f}",
                ha="center", va="bottom", fontsize=8)

    ax = axes[1, 1]
    order_labels = ["BJ 限制器", "无限制器", "标准 Roe 平均", "前向 Euler"]
    order_values = [
        cases["muscl"]["l1_rho"],
        cases["nolim"]["l1_rho"],
        cases["std"]["l1_rho"],
        cases["euler"]["l1_rho"],
    ]
    bars = ax.bar(order_labels, order_values,
                  color=[COLORS["muscl"], COLORS["nolim"], COLORS["extra"], "#9467bd"], width=0.6)
    ax.set_ylabel("密度 $L_1$ 误差")
    ax.set_title("(d) 不同格式的 $L_1$ 误差", fontsize=10)
    ax.set_ylim(0, max(order_values) * 1.25)
    for bar, value in zip(bars, order_values):
        ax.text(bar.get_x() + bar.get_width() / 2, value, f"{value:.2e}",
                ha="center", va="bottom", fontsize=7.5)
    ax.tick_params(axis="x", labelsize=7.5)
    fig.tight_layout()
    fig.savefig(FIGDIR / "sod_scheme_study.png", bbox_inches="tight")
    plt.close(fig)


def plot_entropy_fix(plt, ent: dict):
    """跨声速稀疏波：一阶/二阶下三种熵修正的声速点行为。"""
    left, right = sod_exact.transonic_states()
    x_ex, rho_ex, _, _, _ = exact_curve(left=left, right=right)
    styles = {
        "project": (COLORS["muscl"], "-", "项目熵修正"),
        "harten": (COLORS["extra"], "--", "Harten 熵修正"),
        "none": (COLORS["nolim"], ":", "不修正"),
    }

    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.2))
    for row, order in enumerate((1, 2)):
        ax = axes[row, 0]
        ax.plot(x_ex, rho_ex, color=COLORS["exact"], lw=2.2, label="精确解")
        for mode, (color, ls, label) in styles.items():
            c = ent[f"o{order}_{mode}"]
            prof = load_profile(c["tag"])
            ax.plot(prof["x"], prof["rho"], color=color, ls=ls, lw=1.4,
                    label=f"{label}（L1={c['l1_rho']:.2e}）")
        ax.set_xlim(0.38, 0.62)
        ax.axvline(0.5, color="0.6", lw=0.6, ls="--")
        ax.set_xlabel("$x$")
        ax.set_ylabel("密度 $\\rho$")
        ax.set_title(f"({'ac'[row]}) {'一阶' if order == 1 else '二阶'}：声速点附近密度", fontsize=10)
        ax.legend(fontsize=7.5, loc="upper right")

        ax = axes[row, 1]
        for mode, (color, ls, label) in styles.items():
            c = ent[f"o{order}_{mode}"]
            prof = load_profile(c["tag"])
            s_num = prof["p"] / prof["rho"] ** sod_exact.GAMMA
            ax.semilogy(prof["x"], np.maximum(np.abs(s_num - 1.0), 1.0e-14),
                        color=color, ls=ls, lw=1.4,
                        label=f"{label}（{c['entropy_fix_count']} 次）")
        ax.set_xlim(0.38, 0.62)
        ax.axvline(0.5, color="0.6", lw=0.6, ls="--")
        ax.set_ylim(1.0e-8, 1.0e-1)
        ax.set_xlabel("$x$")
        ax.set_ylabel("$|s - 1|$，$s=p/\\rho^\\gamma$")
        ax.set_title(f"({'bd'[row]}) {'一阶' if order == 1 else '二阶'}：等熵性偏差", fontsize=10)
        ax.legend(fontsize=7.5, loc="lower right")

    fig.suptitle("跨声速稀疏波：熵修正的作用（$t=0.2$，$N=200$）", fontsize=12)
    fig.tight_layout()
    fig.savefig(FIGDIR / "sod_entropy_fix.png", bbox_inches="tight")
    plt.close(fig)


def write_markdown(conv_rows: list[dict], cases: dict, ent: dict, cross_err: float):
    lines = [
        "# 一维 Riemann 验证结果（自动生成）",
        "",
        "精确解由 Python 独立 Riemann 求解器给出；数值解来自 `src/sod`。",
        "",
        "## 网格收敛性（密度 L1 误差）",
        "",
        "| 格式 | N | L1(rho) | L1(u) | L1(p) | 实测阶 |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in conv_rows:
        order_text = f"{row['order_observed']:.2f}" if row["order_observed"] else "—"
        name = "一阶" if row["order"] == 1 else "MUSCL"
        lines.append(
            f"| {name} | {row['n']} | {row['l1_rho']:.4e} | {row['l1_u']:.4e} | "
            f"{row['l1_p']:.4e} | {order_text} |"
        )
    lines += [
        "",
        "## 格式对比（N = 200）",
        "",
        "| 算例 | L1(rho) | TV(rho) | max rho | min rho | 正性回退次数 |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    labels = {
        "muscl": "MUSCL + BJ",
        "nolim": "MUSCL 无限制器",
        "std": "标准 Roe 平均密度",
        "euler": "前向 Euler",
        "harten": "Harten 熵修正",
        "none": "无熵修正",
        "cfl01": "CFL = 0.1",
        "cfl08": "CFL = 0.8",
    }
    for key, label in labels.items():
        c = cases[key]
        lines.append(
            f"| {label} | {c['l1_rho']:.4e} | {c['tv_rho_num']:.4f} | {c['max_rho']:.6f} | "
            f"{c['min_rho']:.6f} | {c['positivity_fallbacks']} |"
        )
    lines += [
        "",
        "## 熵修正检验（跨声速稀疏波，N = 200）",
        "",
        "| 阶 | 熵修正 | L1(rho) | 声速点误差 | L1 near sonic | max abs(s-1) | 触发次数 |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    mode_labels = {"project": "项目公式", "harten": "Harten", "none": "不修正"}
    for order in (1, 2):
        for mode in ("project", "harten", "none"):
            c = ent[f"o{order}_{mode}"]
            lines.append(
                f"| {order} | {mode_labels[mode]} | {c['l1_rho']:.4e} | "
                f"{c['sonic_rho_abs_error']:.3e} | {c['l1_rho_sonic']:.3e} | "
                f"{c['max_entropy_error_sonic']:.3e} | {c['entropy_fix_count']} |"
            )
    lines += [
        "",
        f"Fortran 精确解列与 Python 独立解的最大偏差：`{cross_err:.3e}`。",
        "",
        "## 图",
        "",
        "![profiles](../../../docs/figures/sod_profiles.png)",
        "",
        "![zoom](../../../docs/figures/sod_zoom.png)",
        "",
        "![convergence](../../../docs/figures/sod_convergence.png)",
        "",
        "![scheme](../../../docs/figures/sod_scheme_study.png)",
        "",
        "![entropy](../../../docs/figures/sod_entropy_fix.png)",
        "",
    ]
    (OUTDIR / "validation_report.md").write_text("\n".join(lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description="Sod shock tube validation driver")
    parser.add_argument("--exe", type=Path, default=DEFAULT_EXE, help="path to sod1d executable")
    parser.add_argument("--quick", action="store_true", help="run a smaller case matrix")
    parser.add_argument("--no-plots", action="store_true", help="skip figure generation")
    args = parser.parse_args()

    exe = args.exe
    if not exe.exists():
        sys.exit(f"找不到可执行文件 {exe}，请先运行 scripts/build_sod.ps1 或 fpm build")

    OUTDIR.mkdir(parents=True, exist_ok=True)
    FIGDIR.mkdir(parents=True, exist_ok=True)

    ns = [50, 100, 200] if args.quick else [50, 100, 200, 400]

    print("=" * 78)
    print("一维 Riemann 验证：Sod 激波管 + 跨声速稀疏波（Roe + MUSCL）")
    print("=" * 78)

    # ---- 1. 网格收敛矩阵 ----
    conv_rows = []
    for order in (1, 2):
        prev = None
        for n in ns:
            tag = f"conv_o{order}_n{n}"
            print(f"  运行 {tag:18s} ...", end="", flush=True)
            case = run_case(exe, n, order, tag)
            case["order_observed"] = (
                observed_order(prev["n"], n, prev["l1_rho"], case["l1_rho"]) if prev else None
            )
            conv_rows.append(case)
            prev = case
            print(f" L1(rho)={case['l1_rho']:.4e}")

    cases = {}
    cases["muscl"] = next(r for r in conv_rows if r["order"] == 2 and r["n"] == 200)
    cases["first"] = next(r for r in conv_rows if r["order"] == 1 and r["n"] == 200)

    # ---- 2. 格式对比（N=200） ----
    variants = [
        ("nolim", ["--no-limiter"]),
        ("std", ["--roe-density", "standard"]),
        ("euler", ["--time", "euler"]),
        ("harten", ["--entropy", "harten"]),
        ("none", ["--entropy", "none"]),
        ("cfl01", ["--cfl", "0.1"]),
        ("cfl08", ["--cfl", "0.8"]),
    ]
    for key, extra in variants:
        tag = f"var_{key}"
        print(f"  运行 {tag:18s} ...", end="", flush=True)
        cases[key] = run_case(exe, 200, 2, tag, extra)
        print(f" L1(rho)={cases[key]['l1_rho']:.4e}")

    # ---- 2b. 熵修正检验：跨声速稀疏波（x=0.5 处 u-a 跨零） ----
    ent_cases = {}
    for order in (1, 2):
        for mode in ("project", "harten", "none"):
            tag = f"ent_o{order}_{mode}"
            print(f"  运行 {tag:18s} ...", end="", flush=True)
            ent_cases[f"o{order}_{mode}"] = run_case(
                exe, 200, order, tag,
                ["--case", "transonic", "--entropy", mode],
            )
            c = ent_cases[f"o{order}_{mode}"]
            print(f" L1(rho)={c['l1_rho']:.4e}, sonic|err|={c['sonic_rho_abs_error']:.2e}, "
                  f"fix={c['entropy_fix_count']}")

    # ---- 3. 精确解交叉校验 ----
    cross_err = 0.0
    for case in (conv_rows
                 + [cases[k] for k in ("nolim", "std", "euler", "harten", "none", "cfl01", "cfl08")]
                 + list(ent_cases.values())):
        cross_err = max(cross_err, check_fortran_exact(load_profile(case["tag"]), case["case"]))
    print(f"\n  Fortran/Python 精确解最大偏差 = {cross_err:.3e}")

    # ---- 4. 写 CSV ----
    conv_fields = ["order", "n", "l1_rho", "l1_u", "l1_p", "l2_rho", "linf_rho",
                   "tv_rho_num", "order_observed", "steps"]
    write_csv(OUTDIR / "convergence.csv", conv_rows, conv_fields)

    case_fields = ["tag", "case", "order", "limiter", "roe_density", "entropy", "time", "n", "cfl",
                   "steps", "l1_rho", "l1_u", "l1_p", "l2_rho", "linf_rho",
                   "tv_rho_num", "tv_rho_exact", "max_rho", "min_rho",
                   "mass_rel_error", "energy_rel_error", "positivity_fallbacks",
                   "entropy_fix_count", "sonic_rho_abs_error", "l1_rho_sonic",
                   "max_entropy_error_sonic"]
    all_cases = (conv_rows
                 + [cases[k] for k in ("nolim", "std", "euler", "harten", "none", "cfl01", "cfl08")]
                 + list(ent_cases.values()))
    write_csv(OUTDIR / "cases.csv", all_cases, case_fields)
    write_markdown(conv_rows, cases, ent_cases, cross_err)

    # ---- 5. 绘图 ----
    if not args.no_plots:
        plt = setup_matplotlib()
        plot_profiles(plt, cases)
        plot_zoom(plt, cases)
        plot_convergence(plt, conv_rows)
        plot_scheme_study(plt, cases)
        plot_entropy_fix(plt, ent_cases)
        print(f"  图已写入 {FIGDIR}")

    # ---- 6. 自动判据 ----
    print("\n" + "-" * 78)
    ok = True

    def check(name, condition, detail):
        nonlocal ok
        status = "PASS" if condition else "FAIL"
        if not condition:
            ok = False
        print(f"  [{status}] {name}: {detail}")

    check("精确解交叉校验", cross_err < 1.0e-10, f"max|Δ| = {cross_err:.2e} < 1e-10")
    check("MUSCL 精度", cases["muscl"]["l1_rho"] < 0.01,
          f"L1(rho) = {cases['muscl']['l1_rho']:.2e} < 1e-2")
    check("MUSCL 优于一阶", cases["muscl"]["l1_rho"] < 0.5 * cases["first"]["l1_rho"],
          f"{cases['muscl']['l1_rho']:.2e} < 0.5 × {cases['first']['l1_rho']:.2e}")
    check("限制器抑制振荡", cases["nolim"]["tv_rho_num"] > cases["muscl"]["tv_rho_num"],
          f"无限制器 TV={cases['nolim']['tv_rho_num']:.4f} > {cases['muscl']['tv_rho_num']:.4f}")
    check("质量守恒", cases["muscl"]["mass_rel_error"] < 1.0e-12,
          f"{cases['muscl']['mass_rel_error']:.2e}")
    check("能量守恒", cases["muscl"]["energy_rel_error"] < 1.0e-12,
          f"{cases['muscl']['energy_rel_error']:.2e}")
    check("正性保持", cases["muscl"]["positivity_fallbacks"] == 0,
          f"fallbacks = {cases['muscl']['positivity_fallbacks']}")

    sod_count = cases["muscl"]["entropy_fix_count"]
    tr1p = ent_cases["o1_project"]
    tr1n = ent_cases["o1_none"]
    tr2p = ent_cases["o2_project"]
    tr2n = ent_cases["o2_none"]
    check("Sod 不触发熵修正", sod_count == 0,
          f"entropy fix count = {sod_count}（标准 Sod 左右声波均不跨声速）")
    check("跨声速算例触发熵修正", tr1p["entropy_fix_count"] > 0,
          f"一阶触发 {tr1p['entropy_fix_count']} 次")
    check("一阶：熵修正降低 L1", tr1p["l1_rho"] < 0.6 * tr1n["l1_rho"],
          f"{tr1p['l1_rho']:.2e} < 0.6 × {tr1n['l1_rho']:.2e}")
    check("一阶：熵修正降低声速点误差",
          tr1p["sonic_rho_abs_error"] < 0.5 * tr1n["sonic_rho_abs_error"],
          f"{tr1p['sonic_rho_abs_error']:.2e} < 0.5 × {tr1n['sonic_rho_abs_error']:.2e}")
    check("二阶：熵修正触发次数显著减少",
          tr2p["entropy_fix_count"] < 0.05 * tr1p["entropy_fix_count"],
          f"{tr2p['entropy_fix_count']} < 0.05 × {tr1p['entropy_fix_count']}")
    check("二阶：修正开关对 L1 影响 <20%",
          abs(tr2p["l1_rho"] - tr2n["l1_rho"]) / tr2n["l1_rho"] < 0.2,
          f"|ΔL1|/L1 = {abs(tr2p['l1_rho'] - tr2n['l1_rho']) / tr2n['l1_rho']:.1%}")

    print("-" * 78)
    if ok:
        print("全部验证通过。结果已写入", OUTDIR)
    else:
        print("验证未全部通过，请检查上面的 FAIL 项。")
        sys.exit(1)


if __name__ == "__main__":
    main()
