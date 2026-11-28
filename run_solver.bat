@REM 默认：常数黏度 + Re=1000（见 data/input/solver.conf）
fpm run nozzle_2d_solver --flag="-O3" -- -i "./data/output/nozzle_mesh.vtk" -c "./data/input/solver.conf" -o "./data/output/data.out"
@REM 无黏对照：把 -c 换成 "./data/input/solver_inviscid.conf"
@REM Sutherland 黏度：把 -c 换成 "./data/input/solver_sutherland.conf"
@REM 输出：data.out 为守恒量；data.out.csv 为残差历史；data.out.prim.csv 为原始量
@REM 后处理（在项目根目录执行）：
@REM   python scripts\make_vtk.py     -> data/output/nozzle_solution.vtk，可直接用 ParaView 打开
@REM   python scripts\plot_fields.py  -> data/output/figures/*.png，直接查看云图/剖面/残差
