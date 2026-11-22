# 用于生成示例喷管型面，实际型面远比此复杂

import csv

# 平直段：尝试解决不收敛问题，-4.0到-3.0等间隔
n_in = 30
x_in = [-4.0 + i / n_in for i in range(n_in)]
y_in = [2.0 for i in range(n_in)]

# 收敛段：x 从 -3 到 0 等间隔
n_c = 100
x_c = [-3.0 + i * 3.0 / (n_c - 1) for i in range(n_c)]
y_c = []
for x in x_c:
    t = -x / 3.0          # x=-3 -> t=1, x=0 -> t=0
    y = 1.0 + 1.0 * t**2
    y_c.append(y)

# 扩张段：x 从 0 到 12 等间隔，跳过喉部点避免出现重合点
n_d = 400
x_d = [12.0 / n_d + i * 12.0 / (n_d - 1) for i in range(n_d)]
y_d = []
for x in x_d:
    s = x / 12.0          # x=0 -> s=0, x=12 -> s=1
    y = 1.0 + 2.875 * s**2
    y_d.append(y)

# 写入 CSV
with open('nozzle.csv', 'w', newline='') as f:
    writer = csv.writer(f)
    writer.writerow(['section', 'x', 'y'])
    for x, y in zip(x_in, y_in):
        writer.writerow([f'{x:.6f}', f'{y:.6f}'])
    for x, y in zip(x_c, y_c):
        writer.writerow([f'{x:.6f}', f'{y:.6f}'])
    for x, y in zip(x_d, y_d):
        writer.writerow([f'{x:.6f}', f'{y:.6f}'])

print("nozzle_contour.csv 已生成")