<#
Engine tests: the C engine on the host (Zig, UBSan, signed and unsigned char) against the
Python oracle in gen_cases.py. Quiet: one summary line plus failures; -Verbose prints all.

  run.ps1 [-OutDir <dir>] [-Zig <zig.exe>] [-Python <python.exe>] [-Verbose]
#>
param(
    [string]$Zig = 'C:\Users\jstra\AppData\Local\Temp\cg50zig\zig-windows-x86_64-0.13.0\zig.exe',
    [string]$Python = 'C:\Users\jstra\AppData\Roaming\uv\python\cpython-3.15.2-windows-x86_64-none\python.exe',
    [string]$OutDir = (Join-Path $env:TEMP 'cg50-engine'),
    [switch]$Verbose
)
$ErrorActionPreference = 'Stop'
$root = (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$cache = Join-Path (Split-Path $Zig) 'cache'
if ($null -eq $env:ZIG_GLOBAL_CACHE_DIR) { $env:ZIG_GLOBAL_CACHE_DIR = $cache }
if ($null -eq $env:ZIG_LOCAL_CACHE_DIR) { $env:ZIG_LOCAL_CACHE_DIR = $cache }
New-Item -ItemType Directory -Force $OutDir | Out-Null

$cases = Join-Path $OutDir 'cases.txt'
& $Python -I -B (Join-Path $PSScriptRoot 'gen_cases.py') | Set-Content -Encoding ascii $cases
if ($LASTEXITCODE -ne 0) { throw 'engine: oracle failed' }
$ecases = Join-Path $OutDir 'expr_cases.txt'
& $Python -I -B (Join-Path $PSScriptRoot 'gen_expr.py') | Set-Content -Encoding ascii $ecases
if ($LASTEXITCODE -ne 0) { throw 'engine: expr oracle failed' }
& $Python -I -B (Join-Path $PSScriptRoot 'gen_integ.py') | Add-Content -Encoding ascii $ecases
if ($LASTEXITCODE -ne 0) { throw 'engine: integ oracle failed' }
& $Python -I -B (Join-Path $PSScriptRoot 'gen_algebra.py') | Add-Content -Encoding ascii $ecases
$mcases = Join-Path $OutDir 'matrix_cases.txt'
& $Python -I -B (Join-Path $PSScriptRoot 'gen_matrix.py') | Set-Content -Encoding ascii $mcases
if ($LASTEXITCODE -ne 0) { throw 'engine: algebra oracle failed' }

# Engine modules only (no device headers): everything the engine tests link.
$mods = @('ident', 'mathx', 'expr', 'parse', 'exprint', 'poly', 'integ', 'algebra', 'solve', 'matrix') | ForEach-Object { "$root\src\$_.c" }
$mods += @('calc', 'rational', 'bigint') | ForEach-Object { "$root\src\$_.c" }
$calcCases = Join-Path $PSScriptRoot 'calc_cases.txt'
foreach ($sign in 'signed', 'unsigned') {
    foreach ($t in @(@('engine_test', $cases), @('expr_test', $ecases), @('calc_test', $calcCases), @('fuzz_test', $calcCases), @('solve_test', (Join-Path $PSScriptRoot 'solve_cases.txt')), @('matrix_test', $mcases))) {
        $exe = Join-Path $OutDir "$($t[0])_$sign.exe"
        $ErrorActionPreference = 'Continue'
        $build = & $Zig cc -target x86-windows-gnu -std=c99 -ffp-contract=off -O1 -g -Wall -Wextra -Werror `
            '-fsanitize=undefined,float-cast-overflow' '-fsanitize-trap=undefined,float-cast-overflow' `
            "-f$sign-char" "-I$root\src" "$PSScriptRoot\$($t[0]).c" @mods -o $exe 2>&1
        $code = $LASTEXITCODE
        $ErrorActionPreference = 'Stop'
        if ($code -ne 0) { $build | ForEach-Object { Write-Host $_ }; throw "engine: build failed ($($t[0]), $sign char)" }
        $ErrorActionPreference = 'Continue'
        $out = Get-Content $t[1] | & $exe
        $code = $LASTEXITCODE
        $ErrorActionPreference = 'Stop'
        if ($code -ne 0) { $out | Select-Object -First 40 | ForEach-Object { Write-Host "$sign $_" }; throw "engine: failures ($($t[0]), $sign char)" }
        if ($Verbose) { $out | ForEach-Object { Write-Host "$sign $_" } } else { Write-Host "$sign $($out | Select-Object -Last 1)" }
    }
}
