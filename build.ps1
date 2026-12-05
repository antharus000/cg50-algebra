<#
Builds <TARGET>.g3a (TARGET from the Makefile) into the project root. Nothing is installed or changed outside
this folder. The SDK's make cannot handle spaces in a path, so the project is
mapped to a free temporary drive letter for the build and always unmapped after.

  powershell -ExecutionPolicy Bypass -File build.ps1
  -KeepBuildTo <dir>  copy the objects and the link map there before cleaning up
  -Verbose            show make's output even when it succeeds
#>
param([string]$KeepBuildTo = '', [switch]$Verbose)

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$target = ((Select-String -LiteralPath (Join-Path $root 'Makefile') -Pattern '^TARGET\s*:=\s*(\S+)').Matches[0].Groups[1].Value)

$used = (Get-PSDrive -PSProvider FileSystem | ForEach-Object { $_.Name }) +
        ([System.IO.DriveInfo]::GetDrives() | ForEach-Object { $_.Name.Substring(0, 1) })
$letter = $null
foreach ($candidate in 'Z','Y','X','W','V','U','T','S','R','Q','P','O','N','M') {
    if ($used -notcontains $candidate) { $letter = $candidate; break }
}
if ($null -eq $letter) { throw 'No free drive letter for the temporary build drive.' }

$savedPath = $env:PATH
$savedSdk = $env:FXCGSDK
$mapped = $false
$status = 1
try {
    & subst "${letter}:" "$root"
    if ($LASTEXITCODE -ne 0) { throw "subst ${letter}: failed." }
    $mapped = $true

    $sdk = "${letter}:/sdk/PrizmSDK-win-0.6"
    $env:FXCGSDK = $sdk
    # prizm_rules joins PATH with ':', which Windows cannot use, so add bin here too.
    $env:PATH = "${letter}:\sdk\PrizmSDK-win-0.6\bin;$savedPath"

    Push-Location "${letter}:\"
    try {
        if (Test-Path 'build') { Remove-Item -Recurse -Force 'build' }
        # make writes to stderr; under Stop, PowerShell 5.1 would treat that as an error.
        $ErrorActionPreference = 'Continue'
        $makeOut = & "${letter}:\sdk\PrizmSDK-win-0.6\bin\make.exe" --no-print-directory 2>&1
        $status = $LASTEXITCODE
        $ErrorActionPreference = 'Stop'
        # Quiet unless asked: make's output only with -Verbose or on failure.
        if ($Verbose -or $status -ne 0) { $makeOut | ForEach-Object { Write-Host $_ } }
        if ($status -eq 0) {
            Copy-Item -Force "build\$target.g3a" "$target.g3a"
            if ($KeepBuildTo -ne '') {
                New-Item -ItemType Directory -Force $KeepBuildTo | Out-Null
                Copy-Item -Force 'build\*' $KeepBuildTo
            }
        }
        if (Test-Path 'build') { Remove-Item -Recurse -Force 'build' }
    } finally {
        Pop-Location
    }
} finally {
    if ($mapped) { & subst "${letter}:" /D | Out-Null }
    $env:PATH = $savedPath
    $env:FXCGSDK = $savedSdk
}

if ($status -ne 0) { throw "make failed with exit code $status." }
$size = (Get-Item -LiteralPath (Join-Path $root "$target.g3a")).Length
Write-Host "Built $target.g3a ($size bytes)"
