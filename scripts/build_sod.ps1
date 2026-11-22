# 编译一维 Sod 激波管测试程序（gfortran）
#
# 用法（项目根目录）：
#   .\scripts\build_sod.ps1
#   .\scripts\build_sod.ps1 -Debug     # 打开数组越界/浮点检查
#
# 也可以直接使用 fpm：
#   fpm run sod1d -- --n 200

param(
    [switch]$Debug
)

$ErrorActionPreference = "Stop"

$root = Split-Path -Parent $PSScriptRoot
$src = Join-Path $root "src\sod"
$out = Join-Path $root "build\sod"
$mods = Join-Path $out "mods"

New-Item -ItemType Directory -Force -Path $mods | Out-Null

$files = @(
    "sod_general.f90",
    "sod_exact.f90",
    "sod_muscl.f90",
    "sod_roe.f90",
    "sod.f90"
) | ForEach-Object { Join-Path $src $_ }

$flags = @("-O2", "-Wall", "-Wextra", "-ffree-line-length-none")
if ($Debug) { $flags += @("-g", "-fcheck=all", "-ffpe-trap=invalid,zero,overflow") }

$exe = Join-Path $out "sod1d.exe"
Write-Host "[build] gfortran $($flags -join ' ')" -ForegroundColor Cyan
Write-Host "[build] source: $src"

& gfortran @flags -J $mods -I $mods @files -o $exe
if ($LASTEXITCODE -ne 0) {
    throw "gfortran failed with exit code $LASTEXITCODE"
}

Write-Host "[build] executable -> $exe" -ForegroundColor Green
Write-Host "[build] running self-tests ..."
& $exe --selftest
if ($LASTEXITCODE -ne 0) {
    throw "self-test failed"
}
