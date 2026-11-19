fpm run nozzle_2d_solver --flag="-O3" -- -i "./data/output/nozzle_mesh.vtk" -c "./data/input/solver.conf" -o "./data/output/data.out"
@REM  cd data\output
@REM  copy /b nozzle_mesh.vtk+data.out nozzle_final.vtk
