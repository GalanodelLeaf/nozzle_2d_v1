@REM 默认：常数黏度 + Re=1000（见 data/input/solver.conf）
fpm run nozzle_2d_solver --flag="-O3" -- -i "./data/output/nozzle_mesh.vtk" -c "./data/input/solver.conf" -o "./data/output/data.out"
@REM 无黏对照：把 -c 换成 "./data/input/solver_inviscid.conf"
@REM Sutherland 黏度：把 -c 换成 "./data/input/solver_sutherland.conf"
@REM 输出：data.out 为守恒量；data.out.csv 为残差历史；data.out.prim.csv 为原始量
@REM  cd data\output
@REM  copy /b nozzle_mesh.vtk+data.out nozzle_final.vtk
