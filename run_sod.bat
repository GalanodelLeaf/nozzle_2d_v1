@echo off
REM Run the 1D Sod shock tube test (default: 200 cells, MUSCL, RK3)
REM Example: run_sod.bat --n 100 --order 1
fpm run sod1d -- %*
