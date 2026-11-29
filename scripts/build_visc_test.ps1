# 编译并运行黏性通量单元测试（线性场 + 轴对称几何源项）
#
# 用法（项目根目录）：
#   .\scripts\build_visc_test.ps1
#
# 测试从 data/output/nozzle_mesh.vtk 读取网格，因此需先运行网格生成
# （run_mesh_gen.bat）或确保该文件存在。

$ErrorActionPreference = "Stop"

$root = Split-Path -Parent $PSScriptRoot
$out = Join-Path $root "build\visc_test"
$mods = Join-Path $out "mods"
New-Item -ItemType Directory -Force -Path $mods | Out-Null

$files = @(
    "solver_general.f90",
    "solver_props.f90",
    "solver_bc.f90",
    "solver_math.f90",
    "solver.muscl.f90",
    "solver_visc.f90"
) | ForEach-Object { Join-Path $root "src\solver\$_" }

$test = Join-Path $root "scripts\test_visc_flux.f90"
$exe = Join-Path $out "test_visc_flux.exe"

Push-Location $root
try {
    & gfortran -O2 -Wall -Wextra -Wno-maybe-uninitialized -Wno-unused-dummy-argument `
        -ffree-line-length-none -J $mods -I $mods @files $test -o $exe
    if ($LASTEXITCODE -ne 0) { throw "gfortran failed with exit code $LASTEXITCODE" }
    & $exe
    if ($LASTEXITCODE -ne 0) { throw "viscous flux test failed" }
} finally {
    Pop-Location
}
