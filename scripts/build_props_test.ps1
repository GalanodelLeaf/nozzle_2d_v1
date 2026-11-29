# 编译并运行热物性表/插值单元测试
#
# 用法（项目根目录）：
#   .\scripts\build_props_test.ps1
#
# 测试按默认路径读取 data/input/transportData_fr_*.txt，因此在项目根目录运行。

$ErrorActionPreference = "Stop"

$root = Split-Path -Parent $PSScriptRoot
$out = Join-Path $root "build\props_test"
$mods = Join-Path $out "mods"
New-Item -ItemType Directory -Force -Path $mods | Out-Null

$files = @(
    "solver_general.f90",
    "solver_props.f90"
) | ForEach-Object { Join-Path $root "src\solver\$_" }

$test = Join-Path $root "scripts\test_props.f90"
$exe = Join-Path $out "test_props.exe"

Push-Location $root
try {
    & gfortran -O2 -Wall -Wextra -Wno-maybe-uninitialized `
        -ffree-line-length-none -J $mods -I $mods @files $test -o $exe
    if ($LASTEXITCODE -ne 0) { throw "gfortran failed with exit code $LASTEXITCODE" }
    & $exe
    if ($LASTEXITCODE -ne 0) { throw "property table test failed" }
} finally {
    Pop-Location
}
