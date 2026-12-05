<#
Builds the real UI (every src/*.c) against the host mock with UBSan, once with signed and
once with unsigned char, and runs every script in tests/mock/scripts. Screenshots go to
-OutDir\shots, never into the project. Exits non-zero (throws) on any failure.

Quiet by default: one summary line, plus the lines of any failing run. -Verbose prints
every run's output.

  run.ps1 [-OutDir <dir>] [-Zig <zig.exe>] [-Verbose]
#>
param(
    [string]$Zig = 'C:\Users\jstra\AppData\Local\Temp\cg50zig\zig-windows-x86_64-0.13.0\zig.exe',
    [string]$OutDir = (Join-Path $env:TEMP 'cg50-mock'),
    [switch]$Verbose
)

$ErrorActionPreference = 'Stop'
$root = (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$cache = Join-Path (Split-Path $Zig) 'cache'
if ($null -eq $env:ZIG_GLOBAL_CACHE_DIR) { $env:ZIG_GLOBAL_CACHE_DIR = $cache }
if ($null -eq $env:ZIG_LOCAL_CACHE_DIR) { $env:ZIG_LOCAL_CACHE_DIR = $cache }

$shots = Join-Path $OutDir 'shots'
New-Item -ItemType Directory -Force $shots | Out-Null

$sources = @(Get-ChildItem -LiteralPath "$root\src" -Filter '*.c' | ForEach-Object { $_.FullName })
$sources += "$root\tests\mock\mock.c"

$failed = 0
$runs = 0
foreach ($sign in 'signed', 'unsigned') {
    $exe = Join-Path $OutDir "ui_host_$sign.exe"
    $ErrorActionPreference = 'Continue'
    $build = & $Zig cc -target x86-windows-gnu -std=c99 -D_GNU_SOURCE -ffp-contract=off -O1 -g -Wall -Wextra -Werror `
        '-fsanitize=undefined,float-cast-overflow' '-fsanitize-trap=undefined,float-cast-overflow' `
        "-f$sign-char" -Dmain=device_main `
        "-I$root\tests\mock" "-I$root\src" @sources -o $exe 2>&1
    $code = $LASTEXITCODE
    $ErrorActionPreference = 'Stop'
    if ($code -ne 0) { $build | ForEach-Object { Write-Host $_ }; throw "mock: host build failed ($sign char)" }

    foreach ($script in Get-ChildItem -LiteralPath "$root\tests\mock\scripts" -Filter '*.txt' | Sort-Object Name) {
        $out = & $exe $script.FullName $shots
        $runs++
        if ($LASTEXITCODE -ne 0) {
            $failed++
            $out | ForEach-Object { Write-Host "$sign $($script.Name): $_" }
        } elseif ($Verbose) {
            $out | ForEach-Object { Write-Host "$sign $($script.Name): $_" }
        }
    }
}

if ($failed -ne 0) { throw "mock: $failed of $runs script run(s) failed." }
Write-Host "mock: all $runs script runs passed (shots in $shots)"
