"""二维喷管算例的后处理公共工具。

本模块集中实现网格、流场、残差文件的读取和场量计算，供
``scripts/make_vtk.py``（导出 ParaView 用的 VTK）与
``scripts/plot_fields.py``（直接用 matplotlib 画图）共用。

文件格式约定（与 src/mesh、src/solver 的实现保持一致）：

* 网格 legacy VTK（``mesh_output_vtk3``）::

      DATASET STRUCTURED_GRID
      DIMENSIONS nx ny 1
      POINTS nx*ny float

  节点顺序为 j 慢、i 快：i 沿轴向，j 沿径向，坐标为 (x, r, 0)。

* 网格 Plot3D（``mesh_output_plot3d``）：第一行 ``nx ny nz``，之后依次是
  x、y、z 三个数组，节点顺序同样是 i 快、j 慢。

* 流场守恒量 ``data.out``：前两行是 ``SCALARS`` / ``LOOKUP_TABLE`` 头，
  之后每个单元一行 ``rho rho*u rho*v E``，单元顺序 i 快、j 慢。
  ``E`` 是单位体积总能量；由它反算的是**静压**，再由状态方程得到**静温**。

* 流场原始量 ``data.out.prim.csv``：表头 ``x,r,rho,u,v,p,T,mach``，
  其中的 ``p``、``T``、``mach`` 都是求解器按当地（静）参数算出的
  **静压、静温**和当地马赫数，行顺序与 ``data.out`` 相同。

* 残差历史 ``data.out.csv``：表头 ``step,res_*``（最大残差）与
  ``l2_*``（全局 L2 残差）。

所有二维数组统一使用 ``(ny, nx)`` 形状：行对应径向 j，列对应轴向 i。
"""

from __future__ import annotations

import os
import re

import numpy as np

# 内置兜底值；实际运行时优先从 src/solver 源码读取，见 solver_gas_properties
GAMMA = 1.16         # 比热比，对应 src/solver/solver_init.f90 的 gam
GAS_R = 409.56       # 气体常数 [J/(kg K)]，对应 src/solver/solver_general.f90 的 R

# solver 默认输出；后处理未显式给 --data 时按顺序查找。
# 优先用 .prim.csv：其中 p、T、mach 是求解器直接输出的静参数，
# 不依赖后处理脚本里的比热比/气体常数。
DEFAULT_DATA_CANDIDATES = (
    "data/output/data.out.prim.csv",
    "data/output/data.out",
)


def pick_default_data():
    """返回默认流场文件路径：优先原始量 data.out.prim.csv，其次守恒量 data.out。"""
    for path in DEFAULT_DATA_CANDIDATES:
        if os.path.isfile(path):
            return path
    return DEFAULT_DATA_CANDIDATES[0]


def solver_gas_properties(root="."):
    """从 src/solver 源码读取求解器当前使用的比热比与气体常数。

    求解器把 gamma 写在 solver_init.f90、R 写在 solver_general.f90。
    后处理若用错物性，由守恒量 E 反算的静压、静温会整体偏离，
    所以这里默认跟随求解器源码，而不是写死一份副本。
    返回 ``(gamma, gas_r)``，读不到的分量返回 None。
    """
    gamma = _read_number(
        os.path.join(root, "src", "solver", "solver_init.f90"),
        r"^\s*gam\s*=\s*([-+0-9.eEdD]+)",
    )
    gas_r = _read_number(
        os.path.join(root, "src", "solver", "solver_general.f90"),
        r"^\s*real\(8\),\s*parameter\s*::\s*R\s*=\s*([-+0-9.eEdD]+)",
    )
    return gamma, gas_r


def _read_number(path, pattern):
    """从文本文件中提取第一个匹配的数字（支持 Fortran 的 1.0d0 写法）。"""
    if not os.path.isfile(path):
        return None
    with open(path, "r", errors="ignore") as f:
        match = re.search(pattern, f.read(), re.I | re.M)
    if match is None:
        return None
    return float(match.group(1).replace("d", "e").replace("D", "e"))


def guess_residual_path(data_path):
    """由流场文件路径推断残差历史文件名。

    ``data.out`` -> ``data.out.csv``；
    ``data.out.prim.csv`` -> ``data.out.csv``。
    """
    path = data_path
    if path.endswith(".prim.csv"):
        path = path[: -len(".prim.csv")]
    elif path.endswith(".csv"):
        path = path[: -len(".csv")]
    return path + ".csv"


# ---------------------------------------------------------------------------
# 网格
# ---------------------------------------------------------------------------
def read_mesh(path):
    """读取二维结构化网格。

    返回 dict：``nx``、``ny``（节点数），``x``、``y``、``z``（(ny, nx) 数组），
    ``path``、``format``。
    """
    if not os.path.isfile(path):
        raise FileNotFoundError("找不到网格文件: %s" % path)
    ext = os.path.splitext(path)[1].lower()
    if ext == ".vtk":
        mesh = _read_legacy_vtk(path)
    elif ext == ".xyz":
        mesh = _read_plot3d(path)
    else:
        raise ValueError(
            "不支持的网格格式 %r（只支持 legacy .vtk 或 Plot3D .xyz）" % ext
        )
    mesh["path"] = path
    return mesh


def _read_legacy_vtk(path):
    """解析 ``mesh_output_vtk3`` 写出的 legacy VTK 结构化网格。"""
    with open(path, "r", errors="ignore") as f:
        text = f.read()
    if not re.search(r"^\s*ASCII\s*$", text, re.M):
        raise ValueError("只支持 ASCII 格式的 legacy VTK 网格: %s" % path)

    match = re.search(
        r"^\s*DIMENSIONS\s+(\d+)\s+(\d+)\s+(\d+)\s*$", text, re.I | re.M
    )
    if match is None:
        raise ValueError("VTK 网格缺少 DIMENSIONS 行: %s" % path)
    nx, ny, nz = (int(v) for v in match.groups())
    if nz != 1:
        raise ValueError("只支持二维网格（DIMENSIONS 第三个数为 1）: %s" % path)

    match = re.search(r"^\s*POINTS\s+(\d+)\s+\w+", text, re.I | re.M)
    if match is None:
        raise ValueError("VTK 网格缺少 POINTS 行: %s" % path)
    n_points = int(match.group(1))
    if n_points != nx * ny:
        raise ValueError(
            "VTK 网格点数 %d 与 DIMENSIONS %d x %d 不一致: %s"
            % (n_points, nx, ny, path)
        )

    tokens = text[match.end():].split()
    need = 3 * n_points
    if len(tokens) < need:
        raise ValueError("VTK 网格坐标数据不完整: %s" % path)
    coords = np.array(tokens[:need], dtype=float).reshape((ny, nx, 3))
    return {
        "nx": nx,
        "ny": ny,
        "x": coords[:, :, 0],
        "y": coords[:, :, 1],
        "z": coords[:, :, 2],
        "format": "legacy VTK",
    }


def _read_plot3d(path):
    """解析 ``mesh_output_plot3d`` 写出的 ASCII Plot3D 网格。"""
    with open(path, "r", errors="ignore") as f:
        header = f.readline().split()
        rest = f.read().split()
    if len(header) < 2:
        raise ValueError("Plot3D 网格文件头无效: %s" % path)
    nx, ny = int(header[0]), int(header[1])
    nz = int(header[2]) if len(header) > 2 else 1
    if nz != 1:
        raise ValueError("只支持单层 (nz=1) 的二维网格: %s" % path)

    n = nx * ny
    vals = np.array(rest, dtype=float)
    if vals.size not in (2 * n, 3 * n):
        raise ValueError(
            "Plot3D 网格数据量 %d 与 %d x %d 不符: %s"
            % (vals.size, nx, ny, path)
        )
    x = vals[0:n].reshape((ny, nx))
    y = vals[n:2 * n].reshape((ny, nx))
    z = vals[2 * n:3 * n].reshape((ny, nx)) if vals.size == 3 * n else np.zeros_like(x)
    return {"nx": nx, "ny": ny, "x": x, "y": y, "z": z, "format": "Plot3D"}


def cell_centers(mesh):
    """由网格节点求单元中心（四节点平均）。

    返回 ``(xc, yc)``，形状均为 ``(ny-1, nx-1)``。
    """
    x, y = mesh["x"], mesh["y"]
    xc = 0.25 * (x[:-1, :-1] + x[1:, :-1] + x[:-1, 1:] + x[1:, 1:])
    yc = 0.25 * (y[:-1, :-1] + y[1:, :-1] + y[:-1, 1:] + y[1:, 1:])
    return xc, yc


# ---------------------------------------------------------------------------
# 流场
# ---------------------------------------------------------------------------
def read_solution(path, nx_cells, ny_cells, mesh=None, gamma=GAMMA, gas_r=GAS_R):
    """读取流场并统一为原始量。

    支持守恒量 ``data.out`` 与原始量 ``data.out.prim.csv``（按内容自动识别）。

    参数
    ----
    path : str
        流场文件路径。
    nx_cells, ny_cells : int
        网格的轴向、径向单元数。
    mesh : dict, optional
        已读入的网格；用于在流场文件不含坐标时补齐单元中心，并检查对齐。
    gamma, gas_r : float
        比热比与气体常数；仅在由守恒量反算静参数时使用。

    返回 dict，包含 (ny_cells, nx_cells) 数组：
    ``rho``、``u``、``v``、``p``（静压）、``T``（静温）、``a``（静声速）、
    ``mach``、``velmag``、``E``（单位体积总能量），以及单元中心坐标
    ``x``、``r``（若无法确定则为 None）和来源信息。

    注意：``p``、``T`` 都是当地静参数，不是总压、总温。若输入是
    ``data.out.prim.csv``，其中的 p、T、mach 直接采用求解器写出的值。
    """
    if not os.path.isfile(path):
        raise FileNotFoundError("找不到流场文件: %s" % path)
    nx_cells = int(nx_cells)
    ny_cells = int(ny_cells)
    shape = (ny_cells, nx_cells)
    n_cells = nx_cells * ny_cells

    with open(path, "r", errors="ignore") as f:
        header = f.readline().strip()
    if not header:
        raise ValueError("流场文件为空: %s" % path)

    x = r = None
    T_file = mach_file = None
    source = ""

    if header.upper().startswith("SCALARS"):
        arr = _load_numeric(path, skiprows=2)
        if arr.shape[1] != 4:
            raise ValueError(
                "守恒量文件应每行 4 个数（rho, rho*u, rho*v, E），实际 %d 列: %s"
                % (arr.shape[1], path)
            )
        rho, u, v, p = _conserved_to_primitive(arr, gamma)
        source = "守恒量 (rho, rho*u, rho*v, E)"
    else:
        delim = "," if "," in header else None
        names = [
            s.strip().lower()
            for s in (header.split(",") if delim else header.split())
        ]
        if names and names[0] == "step":
            raise ValueError(
                "这是残差历史文件而不是流场文件: %s\n"
                "请用 --data 指定 data.out 或 data.out.prim.csv" % path
            )
        if _is_number(names[0]):
            # 没有表头：按列数猜测
            arr = _load_numeric(path)
            if arr.shape[1] == 4:
                rho, u, v, p = _conserved_to_primitive(arr, gamma)
                source = "守恒量 (rho, rho*u, rho*v, E)"
            elif arr.shape[1] >= 8:
                x, r, rho, u, v, p, T_file, mach_file = (
                    arr[:, k] for k in range(8)
                )
                source = "原始量 (假定列序 x,r,rho,u,v,p,T,mach)"
            else:
                raise ValueError(
                    "无法识别的流场文件（每行 %d 列）: %s" % (arr.shape[1], path)
                )
        else:
            needed = {"rho", "u", "v", "p"}
            if not needed <= set(names):
                raise ValueError(
                    "无法识别的流场表头 %r\n需要至少包含 %s 列: %s"
                    % (header, sorted(needed), path)
                )
            arr = _load_numeric(path, skiprows=1, delimiter=delim)
            col = {name: i for i, name in enumerate(names)}
            if "x" in col:
                x = arr[:, col["x"]]
            if "r" in col:
                r = arr[:, col["r"]]
            if "t" in col:
                T_file = arr[:, col["t"]]
            if "mach" in col:
                mach_file = arr[:, col["mach"]]
            rho = arr[:, col["rho"]]
            u = arr[:, col["u"]]
            v = arr[:, col["v"]]
            p = arr[:, col["p"]]
            source = "原始量 (CSV，按表头取列)"

    if x is not None and x.size != n_cells:
        raise ValueError(
            "流场文件 %s 有 %d 个单元，但网格是 %d x %d = %d 个单元。\n"
            "请确认网格与流场来自同一次计算。"
            % (path, x.size, nx_cells, ny_cells, n_cells)
        )

    def to2d(arr, name):
        if arr is None:
            return None
        arr = np.asarray(arr, dtype=float)
        if arr.size != n_cells:
            raise ValueError(
                "流场文件 %s 的 %s 数据量 %d 与网格单元数 %d 不一致"
                % (path, name, arr.size, n_cells)
            )
        return arr.reshape(shape)

    rho = to2d(rho, "rho")
    u = to2d(u, "u")
    v = to2d(v, "v")
    p = to2d(p, "p")

    if np.any(~np.isfinite(rho)) or np.any(~np.isfinite(p)):
        raise ValueError("流场 %s 含有 NaN/Inf，计算可能已经发散" % path)
    if np.any(rho <= 0.0):
        raise ValueError("流场 %s 存在非正密度，计算可能已经发散" % path)

    x = to2d(x, "x")
    r = to2d(r, "r")
    if (x is None or r is None) and mesh is not None:
        if mesh["nx"] - 1 != nx_cells or mesh["ny"] - 1 != ny_cells:
            raise ValueError(
                "网格单元数 %d x %d 与流场 %d x %d 不一致"
                % (mesh["nx"] - 1, mesh["ny"] - 1, nx_cells, ny_cells)
            )
        x, r = cell_centers(mesh)

    velmag = np.sqrt(u * u + v * v)

    # p 已经是由守恒量内能（或 prim 文件的 p 列）得到的静压。
    # prim 文件里的 T、mach 本身就是求解器的当地静参数，直接采用；
    # 只有缺列时才用状态方程和静声速补算。
    a = np.sqrt(np.maximum(gamma * p / rho, 1.0e-30))
    if mach_file is not None:
        mach = to2d(mach_file, "mach")
        a = np.where(
            mach > 1.0e-12, velmag / np.maximum(mach, 1.0e-12), a
        )
    else:
        mach = velmag / a
    T = to2d(T_file, "T") if T_file is not None else p / (rho * gas_r)
    E = p / (gamma - 1.0) + 0.5 * rho * velmag * velmag
    if not np.all(np.isfinite(T)) or not np.all(np.isfinite(mach)):
        raise ValueError("流场 %s 的静温/马赫数含有 NaN/Inf" % path)

    return {
        "path": path,
        "source": source,
        "nx": nx_cells,
        "ny": ny_cells,
        "x": x,
        "r": r,
        "rho": rho,
        "u": u,
        "v": v,
        "p": p,
        "T": T,
        "a": a,
        "mach": mach,
        "velmag": velmag,
        "E": E,
    }


def _conserved_to_primitive(arr, gamma):
    """守恒量 U=[rho, rho*u, rho*v, E] -> rho, u, v, p（静压）。"""
    rho = arr[:, 0]
    u = arr[:, 1] / rho
    v = arr[:, 2] / rho
    E = arr[:, 3]
    p = (gamma - 1.0) * (E - 0.5 * rho * (u * u + v * v))
    return rho, u, v, p


def _load_numeric(path, skiprows=0, delimiter=None):
    try:
        arr = np.loadtxt(path, skiprows=skiprows, delimiter=delimiter, ndmin=2)
    except Exception as exc:  # noqa: BLE001 - 转成带文件名的可读错误
        raise ValueError("读取文件失败: %s (%s)" % (path, exc))
    return arr


def _is_number(token):
    try:
        float(token)
        return True
    except ValueError:
        return False


def check_alignment(mesh, sol):
    """检查流场单元中心与网格单元中心是否一致。

    坐标不一致通常意味着网格和流场不是同一次计算的结果。返回
    ``(max|dx|, max|dr|)``，并在偏差超过单元尺度 25% 时给出警告。
    """
    if sol.get("x") is None or sol.get("r") is None or mesh is None:
        return None
    xc, yc = cell_centers(mesh)
    if xc.shape != sol["x"].shape:
        return None
    dx = float(np.max(np.abs(sol["x"] - xc)))
    dr = float(np.max(np.abs(sol["r"] - yc)))
    dx_cell = float(np.median(np.abs(np.diff(mesh["x"], axis=1))))
    dr_cell = float(np.median(np.abs(np.diff(mesh["y"], axis=0))))
    scale = min(dx_cell, dr_cell)
    if scale > 0.0 and max(dx, dr) > 0.25 * scale:
        print(
            "[警告] 流场坐标与网格坐标偏差较大：max|dx|=%.3e, max|dr|=%.3e"
            "（单元尺度 %.3e），请确认两者来自同一次计算。"
            % (dx, dr, scale)
        )
    return dx, dr


# ---------------------------------------------------------------------------
# 残差历史
# ---------------------------------------------------------------------------
def read_residuals(path):
    """读取 ``data.out.csv`` 残差历史。

    返回 dict：``step``（一维）、``max``（n x 4）、``l2``（n x 4 或 None）、
    ``labels``（4 个分量的标签）。
    """
    if not os.path.isfile(path):
        raise FileNotFoundError("找不到残差文件: %s" % path)
    with open(path, "r", errors="ignore") as f:
        header = f.readline().strip()
        if not header:
            raise ValueError("残差文件为空: %s" % path)
    names = [s.strip().lower() for s in header.split(",")]
    arr = _load_numeric(path, skiprows=1, delimiter=",")
    if "step" not in names:
        raise ValueError("残差文件缺少 step 列: %s" % path)

    step = arr[:, names.index("step")]
    labels = (r"$\rho$", r"$\rho u$", r"$\rho v$", "E")

    def columns(prefix):
        # 表头已统一转小写，因此这里的 E 分量要写成 "e"
        keys = [prefix + "rho", prefix + "rhou", prefix + "rhov", prefix + "e"]
        if not all(k in names for k in keys):
            return None
        return arr[:, [names.index(k) for k in keys]]

    mx = columns("res_")
    l2 = columns("l2_")
    if mx is None:
        raise ValueError("残差文件缺少 res_* 列: %s" % path)
    return {"step": step, "max": mx, "l2": l2, "labels": labels}


# ---------------------------------------------------------------------------
# 配置
# ---------------------------------------------------------------------------
def read_solver_conf(path):
    """读取 solver.conf（``key value`` 形式，``#`` 开头为注释）。"""
    conf = {}
    if not os.path.isfile(path):
        return conf
    with open(path, "r", errors="ignore") as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if not line:
                continue
            parts = line.replace("=", " ").split()
            if len(parts) >= 2:
                conf[parts[0].lower()] = parts[1]
    return conf
