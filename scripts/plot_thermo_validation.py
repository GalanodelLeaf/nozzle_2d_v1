#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""对比不同热力学/黏性模型的残差历史（收敛性验证图）。

用法（项目根目录）：

    python scripts/plot_thermo_validation.py \
        --run "table:build/check_table_long.dat.csv" \
        --run "const:build/check_const_long.dat.csv" \
        --out docs/figures/thermo_table_residuals.png

每个 ``--run`` 为 ``标签:残差CSV路径``。CSV 由求解器输出
（``*.dat.csv``，列为 step,res_*,l2_*）。
"""

from __future__ import annotations

import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from post_common import read_residuals


def parse_args():
    parser = argparse.ArgumentParser(
        description="对比不同模型算例的残差收敛曲线",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--run", action="append", default=[],
        help="算例：标签:残差CSV路径，可重复",
    )
    parser.add_argument(
        "--out", default="docs/figures/thermo_table_residuals.png",
        help="输出图片路径",
    )
    parser.add_argument("--dpi", type=int, default=150)
    return parser.parse_args()


def run(args):
    runs = []
    for item in args.run:
        label, sep, path = item.partition(":")
        if not sep:
            raise ValueError("--run 需要写成 标签:路径，实际为 %r" % item)
        if not os.path.isfile(path):
            raise FileNotFoundError("找不到残差文件: %s" % path)
        runs.append((label.strip(), read_residuals(path)))
    if not runs:
        raise ValueError("至少需要一个 --run")

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.0))
    for label, res in runs:
        step = res["step"]
        # l2 / max 均为 (n, 4) 的矩阵；同一算例只给第一条曲线加图例
        for k in range(res["l2"].shape[1]):
            axes[0].semilogy(step, res["l2"][:, k], lw=1.3,
                             label=label if k == 0 else None)
        for k in range(res["max"].shape[1]):
            axes[1].semilogy(step, res["max"][:, k], lw=1.3,
                             label=label if k == 0 else None)
    for ax, title in zip(axes, ("global L2 residual", "max residual")):
        ax.set_xlabel("iteration step")
        ax.set_ylabel("residual (normalised)")
        ax.set_title(title)
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=8)
    fig.suptitle("thermo table vs calorically perfect gas")
    fig.tight_layout()
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    fig.savefig(args.out, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)
    print("[info] 已保存 %s" % args.out)
    return 0


def main():
    args = parse_args()
    try:
        return run(args)
    except (ValueError, FileNotFoundError) as exc:
        print("[error] %s" % exc)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
