<#
Checks what no host test can: the add-in as the SDK really compiles and links it, with the
SDK's own libgcc. Host builds use another ABI, so they cannot show an ABI fault.

  1. Makefile: CFLAGS has -mnomacsave.
  2. check_mac.py: no object reads MAC after a call without a new multiply.
  3. check_g3a.py: <TARGET>.g3a's header as the calculator reads it (menu name, internal
     name, version from the Makefile; checksums) and both icons pixel for pixel against
     assets/*.bmp. The icons are also written to -OutDir as PNG.
  4. Sizes: .data + .bss of the linked add-in under 48 KB and no libc member linked (from
     the link map), and the largest stack frames of every source (-fstack-usage).
  5. tests/device/sh4emu.c, a small SH-4A interpreter, runs the linked image on the key runs
     in scenes.txt, with only the OS calls stubbed. No run may fault, every frame must match
     the host build of the same sources pixel for pixel (by hash), the deepest stack must
     stay under 64 KB, and results must be kept: a results key or MENU trip after a
     calculation must cost a small part of it. Instructions and the deepest stack are
     reported for each kind of key (the {tags} of scenes.txt), with times at 118 MHz. The
     times are lower bounds (no memory waits, no LCD copy, stub OS calls).

Objects come from build.ps1, which also rewrites the .g3a from the same sources, or from
-ObjDir if given (with the link map in it). Everything else goes to -OutDir; the device's
picture after each scene's costliest key is -OutDir\device_<scene>.png. Not a test of
real hardware.

Quiet by default: one summary line, plus every FAIL line. -Verbose prints the sizes,
stack frames and the cost per kind of key too.

  run_device_tests.ps1 [-OutDir <dir>] [-ObjDir <dir>] [-Zig <zig.exe>] [-Python <python.exe>] [-Verbose]
#>
param(
    [string]$Zig = 'C:\Users\jstra\AppData\Local\Temp\cg50zig\zig-windows-x86_64-0.13.0\zig.exe',
    [string]$Python = 'C:\Users\jstra\AppData\Roaming\uv\python\cpython-3.15.2-windows-x86_64-none\python.exe',
    [string]$OutDir = (Join-Path $env:TEMP 'cg50-device'),
    [string]$ObjDir = '',
    [switch]$Verbose
)

$ErrorActionPreference = 'Stop'
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$dev = Join-Path $root 'tests\device'
$sdk = Join-Path $root 'sdk\PrizmSDK-win-0.6'
$cache = Join-Path (Split-Path $Zig) 'cache'
if ($null -eq $env:ZIG_GLOBAL_CACHE_DIR) { $env:ZIG_GLOBAL_CACHE_DIR = $cache }
if ($null -eq $env:ZIG_LOCAL_CACHE_DIR) { $env:ZIG_LOCAL_CACHE_DIR = $cache }
New-Item -ItemType Directory -Force $OutDir | Out-Null

$makefile = Join-Path $root 'Makefile'
function MakeVar($name) {
    $m = Select-String -LiteralPath $makefile -Pattern "^$name\s*:=\s*(\S+)"
    if ($null -eq $m) { throw "no $name := line in the Makefile" }
    return $m.Matches[0].Groups[1].Value
}
$target = MakeVar 'TARGET'
$internal = MakeVar 'INTERNAL'
$version = MakeVar 'VERSION'

$failed = 0
$mhz = 118.0
$dataBssLimit = 48 * 1024
$stackLimit = 64 * 1024

function Note($line) { if ($Verbose) { Write-Host $line } }
function Fail($line) { Write-Host "FAIL: $line"; $script:failed++ }
# Runs a native command quietly: its output only with -Verbose or when it fails.
function Quiet($what, [scriptblock]$cmd) {
    $ErrorActionPreference = 'Continue'
    $out = & $cmd 2>&1
    $code = $LASTEXITCODE
    $ErrorActionPreference = 'Stop'
    if ($Verbose -or $code -ne 0) { $out | ForEach-Object { Write-Host "  $_" } }
    if ($code -ne 0) { Fail "$what (exit $code)" }
    return $code
}

# 1. The flag.
if (-not (Select-String -LiteralPath $makefile -Pattern '^CFLAGS.*-mnomacsave' -Quiet)) {
    Fail 'the Makefile''s CFLAGS do not have -mnomacsave'
}

# The real objects.
if ($ObjDir -eq '') {
    $ObjDir = Join-Path $OutDir 'obj'
    if (Test-Path -LiteralPath $ObjDir) { Remove-Item -Recurse -Force -LiteralPath $ObjDir }
    # build.ps1 prints make's output itself if make fails; its "Built" line only with -Verbose.
    $built = & (Join-Path $root 'build.ps1') -KeepBuildTo $ObjDir 6>&1
    $built | ForEach-Object { Note "$_" }
}

# 2. The compiled code.
Quiet 'check_mac' { & $Python -I -B (Join-Path $dev 'check_mac.py') (Join-Path $sdk 'bin\sh3eb-elf-objdump.exe') $ObjDir } | Out-Null

# 3. The add-in file.
Quiet 'check_g3a' { & $Python -I -B (Join-Path $dev 'check_g3a.py') (Join-Path $root "$target.g3a") (Join-Path $root 'assets') $target $internal $version $OutDir } | Out-Null

# 4. Sizes. The linker script puts .data then .bss in RAM from _sdata to _ebss.
$ram = -1
$map = Join-Path $ObjDir "$target.map"
if (Test-Path -LiteralPath $map) {
    $syms = @{}
    foreach ($line in Get-Content -LiteralPath $map) {
        if ($line -match '^\s+0x([0-9a-f]+)\s+_(sdata|edata|bbss|ebss) = \.') { $syms[$Matches[2]] = [Convert]::ToInt64($Matches[1], 16) }
    }
    $ram = $syms['ebss'] - $syms['sdata']
    Note ('sizes: .data {0} B + .bss {1} B = {2} B of RAM (limit {3} B)' -f ($syms['edata'] - $syms['sdata']), ($syms['ebss'] - $syms['bbss']), $ram, $dataBssLimit)
    if ($ram -ge $dataBssLimit) { Fail ".data + .bss is $ram B, not under 48 KB" }
    # Nothing from libc: a member such as string.o (memmove) drags in malloc, printf,
    # stdio and syscall stubs for files and the serial port.
    $libc = @(Select-String -LiteralPath $map -Pattern '^\S*libc\.a\((\S+)\)' | ForEach-Object { $_.Matches[0].Groups[1].Value })
    if ($libc.Count -ne 0) { Fail ('the map links libc members: ' + ($libc -join ', ')) }
} else {
    Fail "no link map $target.map in $ObjDir"
}

$su = Join-Path $OutDir 'stack_usage'
New-Item -ItemType Directory -Force $su | Out-Null
$savedPath = $env:PATH
$env:PATH = (Join-Path $sdk 'bin') + ';' + $savedPath
$gcc = Join-Path $sdk 'bin\sh3eb-elf-gcc.exe'
try {
    Push-Location -LiteralPath $su
    try {
        $frames = @()
        foreach ($src in Get-ChildItem -LiteralPath (Join-Path $root 'src') -Filter '*.c') {
            $code = Quiet "stack-usage compile of $($src.Name)" { & $gcc -Os -Wall -Wextra -mb -m4a-nofpu -mhitachi -nostdlib -mnomacsave "-I$sdk\include" `
                -ffunction-sections -fdata-sections -fstack-usage -c $src.FullName -o ($src.BaseName + '.o') }
            if ($code -ne 0) { continue }
            foreach ($line in Get-Content -LiteralPath ($src.BaseName + '.su')) {
                $f = $line -split "`t"
                $frames += [pscustomobject]@{ Bytes = [int]$f[1]; Function = (($f[0] -split ':')[-1]) + ' (' + $src.Name + ')' }
            }
        }
        Note 'largest stack frames (-fstack-usage):'
        $frames | Sort-Object Bytes -Descending | Select-Object -First 10 |
            ForEach-Object { Note ('  {0,6} B  {1}' -f $_.Bytes, $_.Function) }
    } finally {
        Pop-Location
    }

    # 5. The linked image, with the stubs first so that they win over libfxcg.
    Push-Location -LiteralPath $OutDir
    try {
        $stubs = Join-Path $OutDir 'syscalls.o'
        Quiet 'stubs build' { & $gcc -Os -mb -m4a-nofpu -mhitachi -mnomacsave -nostdlib "-I$sdk\include" -c (Join-Path $dev 'syscalls.c') -o $stubs } | Out-Null
        $objs = @(Get-ChildItem -LiteralPath $ObjDir -Filter '*.o' | ForEach-Object { $_.FullName })
        $image = Join-Path $OutDir 'image.bin'
        Quiet 'image link' { & $gcc -mb -m4a-nofpu -mhitachi -nostdlib "-T$sdk\toolchain\prizm.x" '-Wl,-static' '-Wl,-gc-sections' `
            -o $image $stubs @objs "-L$sdk\lib" -lc -lfxcg -lgcc } | Out-Null
    } finally {
        Pop-Location
    }
} finally {
    $env:PATH = $savedPath
}
if ($failed -ne 0) { throw "device: $failed check(s) failed before emulation." }

$emu = Join-Path $OutDir 'sh4emu.exe'
Quiet 'emulator build' { & $Zig cc -target x86-windows-gnu -std=c99 -D_GNU_SOURCE -O2 -o $emu (Join-Path $dev 'sh4emu.c') } | Out-Null

# The host build of every source but main.c, with the same stubs for the OS.
$host_exe = Join-Path $OutDir 'host_frames.exe'
$sources = @(Get-ChildItem -LiteralPath "$root\src" -Filter '*.c' | Where-Object { $_.Name -ne 'main.c' } | ForEach-Object { $_.FullName })
Quiet 'host build' { & $Zig cc -target x86-windows-gnu -std=c99 -D_GNU_SOURCE -O1 -ffp-contract=off -DHOST "-I$root\tests\mock" "-I$root\src" `
    -o $host_exe (Join-Path $dev 'syscalls.c') @sources } | Out-Null

$scenes = Join-Path $OutDir 'scenes'
New-Item -ItemType Directory -Force $scenes | Out-Null
Quiet 'key files' { & $Python -I -B (Join-Path $dev 'keys.py') (Join-Path $dev 'scenes.txt') $scenes } | Out-Null
if ($failed -ne 0) { throw "device: $failed check(s) failed before emulation." }

$frames = 0
$sceneCount = 0
$byTag = @{}
$peakStack = 0
foreach ($keys in Get-ChildItem -LiteralPath $scenes -Filter '*.txt') {
    $name = $keys.BaseName
    $sceneCount++
    $elog = Join-Path $scenes "$name.emu"
    $hlog = Join-Path $scenes "$name.host"
    $tags = @(Get-Content -LiteralPath (Join-Path $scenes "$name.tags"))
    $codes = @((Get-Content -LiteralPath $keys.FullName) -split ' ' | Where-Object { $_ -ne '' })
    $ErrorActionPreference = 'Continue'
    & $emu (Join-Path $OutDir 'image.bin') $keys.FullName $elog 2>&1 | Out-Null
    $code = $LASTEXITCODE
    $ErrorActionPreference = 'Stop'
    if ($code -ne 0) {
        Fail "$name faulted on the emulated device:"
        Get-Content -LiteralPath $elog | Where-Object { $_ -match 'FAULT' } | ForEach-Object { Write-Host "  $_" }
    }
    & $host_exe $keys.FullName $hlog
    if ($LASTEXITCODE -ne 0) { Fail "host run of $name"; continue }

    # An emulator row is: index key instructions stack writes reads hash.
    $emu_rows = @{}
    foreach ($line in Get-Content -LiteralPath $elog) {
        $f = $line -split ' '
        if ($f.Count -eq 7 -and $f[0] -match '^-?\d+$') { $emu_rows[[int]$f[0]] = $f }
    }
    $differ = 0
    $first = $null
    $hostCount = 0
    foreach ($line in Get-Content -LiteralPath $hlog) {
        $f = $line -split ' '
        $i = [int]$f[0]
        $hostCount++
        if ($emu_rows.ContainsKey($i)) {
            $frames++
            if ($emu_rows[$i][6] -ne $f[1]) {
                $differ++
                if ($null -eq $first) { $first = $i }
            }
        }
    }
    if ($differ -ne 0) { Fail "$name has $differ frames unlike the host's, first after key index $first" }
    if ($emu_rows.Count -ne $codes.Count + 1 -or $hostCount -ne $codes.Count + 1) {
        Fail "$name logged $($emu_rows.Count) device and $hostCount host frames for $($codes.Count) keys"
    }

    # Costs by tag, the deepest stack, and results kept: a key on a result screen (res)
    # must cost under a quarter of the calculation before it.
    $lastCalc = $null
    foreach ($i in ($emu_rows.Keys | Sort-Object)) {
        $row = $emu_rows[$i]
        $n = [long]$row[2]
        $stack = [int]$row[3]
        if ($stack -gt $peakStack) { $peakStack = $stack }
        $tag = if ($i -lt 0) { 'start' } else { $tags[$i] }
        if (-not $byTag.ContainsKey($tag)) { $byTag[$tag] = [pscustomobject]@{ Keys = 0; Max = 0L; Sum = 0L; Stack = 0; Where = '' } }
        $t = $byTag[$tag]
        $t.Keys++
        $t.Sum += $n
        if ($n -gt $t.Max) { $t.Max = $n; $t.Where = "$name key $i" }
        if ($stack -gt $t.Stack) { $t.Stack = $stack }
        if ($tag -eq 'calc') { $lastCalc = $n }
        if ($tag -eq 'res' -and $null -ne $lastCalc -and $n * 4 -gt $lastCalc -and $n -gt 2000000) {
            Fail "$name key $i on a result screen costs $n instructions after a calculation of $lastCalc"
        }
    }
    # The device's own picture after the scene's costliest key, to look at if needed.
    $top = $emu_rows.Values | Where-Object { [int]$_[0] -ge 0 } | Sort-Object { [long]$_[2] } -Descending | Select-Object -First 1
    if ($null -ne $top) {
        $ppm = Join-Path $scenes "$name.ppm"
        & $emu (Join-Path $OutDir 'image.bin') $keys.FullName (Join-Path $scenes "$name.emu2") $top[0] $ppm 2>&1 | Out-Null
        Quiet "device picture of $name" { & $Python -I -B (Join-Path $dev 'ppm2png.py') $ppm (Join-Path $OutDir "device_$name.png") } | Out-Null
    }
    Note ("device: {0,-9} {1,5} keys, {2,5} frames compared" -f $name, $codes.Count, $emu_rows.Count)
}

Note 'Cost per kind of key on the emulated SH-4A (instructions; time at 118 MHz, a lower bound):'
foreach ($tag in 'start', 'list', 'nav', 'calc', 'res', 'other') {
    if (-not $byTag.ContainsKey($tag)) { continue }
    $t = $byTag[$tag]
    Note ('  {0,-6} {1,5} keys  mean {2,12:N0} ({3,7:N1} ms)  max {4,12:N0} ({5,7:N1} ms, {6})  stack {7} B' -f `
        $tag, $t.Keys, ($t.Sum / $t.Keys), ($t.Sum / $t.Keys / ($mhz * 1000)), $t.Max, ($t.Max / ($mhz * 1000)), $t.Where, $t.Stack)
}
if ($peakStack -ge $stackLimit) { Fail "the stack reached $peakStack B, not under 64 KB" }

$summary = "device: $sceneCount scene(s), $frames frames matched, RAM $ram B of $dataBssLimit, peak stack $peakStack B of $stackLimit, $failed failure(s)"
if ($failed -ne 0) { Write-Host $summary; throw "$failed device check(s) failed." }
Write-Host $summary
