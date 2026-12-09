"""把网格与求解器输出整合为 ParaView 可读的 legacy VTK 文件。

用法（项目根目录）::

    python scripts/make_vtk.py
    python scripts/make_vtk.py --data data/output/data.out.prim.csv
    python scripts/make_vtk.py --data-location point    # 单元值平均到节点

输入：``--mesh`` 指定的结构化网格（``nozzle_mesh.vtk`` 或
``nozzle_mesh.xyz``）与 ``--data`` 指定的流场（守恒量 ``data.out`` 或
原始量 ``data.out.prim.csv``，按文件内容自动识别）。

输出：一个 ``STRUCTURED_GRID`` 类型的 legacy VTK 文件，在 x-r 平面内
（z=0）包含 density、static_pressure、static_temperature、mach、
velocity、velocity_magnitude、sound_speed、total_energy_density 等场量，
可直接用 ParaView 打开。

其中压力和温度都是**当地静压、静温**（不是总压、总温）；若输入是
``data.out.prim.csv``，直接采用求解器写出的 p、T、mach，避免物性常数
不一致带来的误差。``total_energy_density`` 是单位体积总能量（内能+动能），
与总压、总温无关。

默认场量写在单元中心（CELL_DATA，与求解器离散一致）；加
``--data-location point`` 则把单元值平均到节点（POINT_DATA），
云图更平滑，但边界节点上的值带有半单元的插值近似。
"""

from __future__ import annotations

import argparse
import os

import numpy as np

from post_common import (
    DEFAULT_TABLE_DIR,
    GAMMA,
    GAS_R,
    check_alignment,
    load_props_tables,
    pick_default_data,
    read_mesh,
    read_solution,
    read_solver_conf,
    resolve_thermo,
)


def build_scalars(sol):
    """整理要写入 VTK 的标量场，返回有序 dict。"""
    return {
        "density": sol["rho"],
        "static_pressure": sol["p"],
        "static_temperature": sol["T"],
        "mach": sol["mach"],
        "velocity_magnitude": sol["velmag"],
        "sound_speed": sol["a"],
        "total_energy_density": sol["E"],
    }


def cell_to_point(field):
    """把单元中心场量平均到节点（边界用边缘复制）。"""
    pad = np.pad(field, ((1, 1), (1, 1)), mode="edge")
    return 0.25 * (pad[:-1, :-1] + pad[:-1, 1:] + pad[1:, :-1] + pad[1:, 1:])


def cell_to_point_vector(vec):
    """逐分量把单元矢量平均到节点。"""
    return np.stack(
        [cell_to_point(vec[:, :, k]) for k in range(vec.shape[2])], axis=-1
    )


def write_legacy_vtk(path, mesh, sol, data_location="cell"):
    """写出 legacy VTK STRUCTURED_GRID。

    节点与单元顺序均沿用求解器约定：i（轴向）快、j（径向）慢，
    与 ``data.out`` 的行顺序一致，因此不需要任何重排。
    """
    nx, ny = mesh["nx"], mesh["ny"]
    nxc, nyc = nx - 1, ny - 1
    n_points = nx * ny
    n_cells = nxc * nyc

    # 节点坐标：(ny, nx) -> 按 j 慢、i 快拉平
    zeros = np.zeros_like(mesh["x"])
    points = np.stack([mesh["x"], mesh["y"], zeros], axis=-1).reshape(-1, 3)

    scalars = build_scalars(sol)
    velocity = np.stack([sol["u"], sol["v"], np.zeros_like(sol["u"])], axis=-1)

    if data_location == "point":
        scalars = {name: cell_to_point(arr) for name, arr in scalars.items()}
        velocity = cell_to_point_vector(velocity)

    for name, arr in scalars.items():
        if not np.all(np.isfinite(arr)):
            raise ValueError("场量 %s 含有 NaN/Inf，计算可能已经发散" % name)
    if not np.all(np.isfinite(velocity)):
        raise ValueError("速度场含有 NaN/Inf，计算可能已经发散")

    title = "nozzle_2d | mesh=%s | data=%s" % (
        os.path.basename(mesh["path"]),
        os.path.basename(sol["path"]),
    )

    out_dir = os.path.dirname(os.path.abspath(path))
    os.makedirs(out_dir, exist_ok=True)
    with open(path, "w", newline="\n") as f:
        f.write("# vtk DataFile Version 3.0\n")
        f.write(title[:255] + "\n")
        f.write("ASCII\n")
        f.write("DATASET STRUCTURED_GRID\n")
        f.write("DIMENSIONS %d %d 1\n" % (nx, ny))
        f.write("POINTS %d float\n" % n_points)
        np.savetxt(f, points, fmt="%.9g")

        if data_location == "point":
            f.write("POINT_DATA %d\n" % n_points)
        else:
            f.write("CELL_DATA %d\n" % n_cells)

        for name, arr in scalars.items():
            f.write("SCALARS %s float 1\n" % name)
            f.write("LOOKUP_TABLE default\n")
            np.savetxt(f, arr.ravel(), fmt="%.6e")

        f.write("VECTORS velocity float\n")
        np.savetxt(f, velocity.reshape(-1, 3), fmt="%.6e")

    return n_points, n_cells


def parse_args():
    gamma_src, gas_r_src = solver_gas_properties()
    parser = argparse.ArgumentParser(
        description="把网格和流场整合为 ParaView 可读的 VTK 文件",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--mesh", default="data/output/nozzle_mesh.vtk",
        help="结构化网格文件（.vtk 或 Plot3D .xyz）",
    )
    parser.add_argument(
        "--data", default=None,
        help="流场文件；缺省时自动选择 data/output/data.out.prim.csv 或 data.out",
    )
    parser.add_argument(
        "--out", default="data/output/nozzle_solution.vtk",
        help="输出 VTK 文件路径",
    )
    parser.add_argument(
        "--data-location", choices=("cell", "point"), default="cell",
        help="场量写在单元中心 (cell) 或插值到节点 (point)",
    )
    parser.add_argument(
        "--gas-r", type=float, default=None,
        help="气体常数 [J/(kg K)]；缺省时按热力学模型自动选取",
    )
    parser.add_argument(
        "--thermo", choices=("auto", "const", "table"), default="auto",
        help="热力学模型：auto 时读取 solver.conf 的 thermo 键",
    )
    parser.add_argument(
        "--conf", default="data/input/solver.conf",
        help="solver.conf，用于判断 thermo 与 table_dir",
    )
    parser.add_argument(
        "--table-dir", default=None,
        help="热物性表目录；缺省时读取 solver.conf 的 table_dir（否则 data/input）",
    )
    return parser.parse_args()


def run(args):
    data_path = args.data or pick_default_data()

    conf = read_solver_conf(args.conf)
    thermo = resolve_thermo(args.thermo, conf)
    props = None
    if thermo == "table":
        table_dir = args.table_dir or conf.get("table_dir", DEFAULT_TABLE_DIR)
        props = load_props_tables(table_dir)

    mesh = read_mesh(args.mesh)
    nxc, nyc = mesh["nx"] - 1, mesh["ny"] - 1
    sol = read_solution(
        data_path, nxc, nyc, mesh=mesh, gamma=args.gamma, gas_r=args.gas_r,
        thermo=thermo, props=props,
    )
    check_alignment(mesh, sol)

    n_points, n_cells = write_legacy_vtk(
        args.out, mesh, sol, data_location=args.data_location
    )

    print("[info] 网格: %s（%d x %d 节点，%d x %d 单元，%s）"
          % (args.mesh, mesh["nx"], mesh["ny"], nxc, nyc, mesh["format"]))
    print("[info] 流场: %s（%s）" % (data_path, sol["source"]))
    print("[info] 物性: gamma = %.4g, R = %.6g J/(kg K)（由守恒量换算静参数时使用）"
          % (args.gamma, args.gas_r))
    print("[info] 场量范围: 静压 %.3g .. %.3g bar | 静温 %.1f .. %.1f K | "
          "Mach %.3g .. %.3g"
          % (sol["p"].min() / 1e5, sol["p"].max() / 1e5,
             sol["T"].min(), sol["T"].max(),
             sol["mach"].min(), sol["mach"].max()))
    print("[info] 压力/温度均为当地静参数（非总压/总温）。")
    if np.any(sol["p"] <= 0.0):
        print("[警告] 存在非正压力单元，计算可能尚未收敛。")
    print("[info] 已写出 %s（%d 节点，%d 单元，%s 数据，%.1f MB）"
          % (args.out, n_points, n_cells,
             "节点" if args.data_location == "point" else "单元中心",
             os.path.getsize(args.out) / 1024.0 ** 2))
    print("[info] ParaView: File -> Open -> %s" % args.out)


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
