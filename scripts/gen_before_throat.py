# 生成喉部之前的设计点，采用双圆弧法，采用国际单位制
#
# 输出约定（与 src/mesh 的网格生成器一致）：
#   * 收敛段设计点数 nL 包含喉部点（喉部是最后一个收敛段点，网格里 x=0 就是它）
#   * 扩张段设计点数 nR 是喉部之后（不含喉部）的点数
#   * nL + nR 必须等于 nozzle.csv 的总点数

import csv
import math

rt = 0.03545      # 喉部半径
rc = 0.050      # 扩张段入口半径（收敛段圆弧半径）
r1 = 2.5 * rt
L  = math.sqrt((r1+rc)**2 - (r1+rt)**2)      # 扩张段长度
Lh = 0.010      # 水平入口段长度

xt = -0.00583581      # 喉部x坐标

n = 90          # 收敛段分段数
n_in = 10       # 水平入口段点数

LL = xt - L

nY = 250
ni = 0
limit = 16.0
omega = 0.8
sigma = 1.0

x = []
y = []

expansion_path = "data/input/expansion.csv"
output_path = "data/input/nozzle.csv"
config_path = "data/input/nozzle.conf"

# 打开 CSV 文件并逐行读取
with open(expansion_path, mode='r', encoding='utf-8') as file:
    csv_reader = csv.reader(file)

    # 喉部上游圆弧半径
    # r1 = (rt**2 - rc**2 + L**2) / 2.0 / (rc - rt)
    # 上游圆弧和收敛段圆弧的转角
    theta = math.atan(L / (r1 + rt))
    dtheta = theta / n * 2.0
    # 直线段
    dx = Lh / n_in
    for i in range(n_in):
        x.append(xt - L - Lh + i * dx)
        y.append(rc)
    # 收敛段圆弧：0..n/2，末点正好是两段圆弧的理论切点
    for i in range(n // 2 + 1):
        x.append(xt - L + rc * math.sin(i * dtheta))
        y.append(rc * math.cos(i * dtheta))
    # 喉部上游圆弧：1..n/2（i=0 与上一段末点重合，跳过），末点正好是喉部 (xt, rt)
    for i in range(1, n // 2 + 1):
        x.append(xt - r1 * math.sin(theta - i * dtheta))
        y.append(rt + r1 - r1 * math.cos(theta - i * dtheta))

    # 到喉部为止的收敛段点数（含喉部点）
    nL = len(x)
    x_throat, y_throat = x[-1], y[-1]

    # 合并扩张段数据；扩张段文件的第一行通常就是喉部，与本脚本生成的喉部点重合，跳过
    started = False
    for row in csv_reader:
        if len(row) < 2:
            continue
        xr, yr = float(row[0]), float(row[1])
        if not started and abs(xr - x_throat) < 1e-9 and abs(yr - y_throat) < 1e-9:
            continue
        started = True
        x.append(xr)
        y.append(yr)
    # 扩张段点数不含喉部
    nR = len(x) - nL
    LR = x[-1] - xt

if nR <= 0:
    raise SystemExit("[error] 扩张段没有读到任何设计点，请检查 %s" % expansion_path)

# 写入数据
with open(output_path, mode='w', encoding='utf-8') as file:
    file.write('x,y\n')
    for i in range(len(x)):
        file.write(str(x[i] / rt) + "," + str(y[i] / rt) + "\n")

# 写入配置文件
with open(config_path, mode='w', encoding='utf-8') as file:
    file.write("LL " + str(abs(LL) / rt) + "\n")
    file.write("LR " + str(abs(LR) / rt) + "\n")
    file.write("omega " + str(omega) + "\n")
    file.write("sigma " + str(sigma) + "\n")
    file.write("nL " + str(nL) + "\n")
    file.write("nR " + str(nR) + "\n")
    file.write("nY " + str(nY) + "\n")
    file.write("ni " + str(ni) + "\n")
    file.write("limit " + str(limit) + "\n")

print("设计点共 %d 个：nL = %d（含喉部），nR = %d" % (len(x), nL, nR))
print("喉部点 (%.8f, %.8f)，最后一点 x = %.8f，LR = %.6f rt" % (x_throat, y_throat, x[-1], LR / rt))
