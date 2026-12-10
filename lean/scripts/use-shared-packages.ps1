<#
.SYNOPSIS
Point this Lean project at the machine's shared package store, without links and
without machine paths in the repository.

.DESCRIPTION
The repository keeps Lake's defaults: lakefile.toml sets no packagesDir, and
lake-manifest.json pins every package's git revision. The heavy files (each
package's git checkout and build files) live once per machine in

    $PORTABLE_ROOT\lean\packages\<mathlib version>\<package name>

where <mathlib version> is the `inputRev` of the manifest's `mathlib` entry
(for example v4.32.2). This script writes .lake/package-overrides.json, which is
git-ignored and which Lake reads on every load, mapping each package in the
manifest to its folder in the store. Lake applies the overrides after it checks
the manifest, so no "manifest out of date" warning appears.

Lake does not check the commit of a package given by a folder, so this script
checks it: every store checkout must exist and sit on the revision the manifest
pins. On a problem it writes nothing and fails.

`lake update` ignores the overrides file; never run it with only this wiring in
place (see ThermoMapper's lean/README.md, "Build notes").

.PARAMETER Check
Verify the store and that the overrides file is current; write nothing.

.PARAMETER Quiet
Print nothing on success.
#>
param(
    [string]$ProjectDir = (Split-Path -Parent $PSScriptRoot),
    [switch]$Check,
    [switch]$Quiet
)

$ErrorActionPreference = 'Stop'

$portableRoot = "$env:PORTABLE_ROOT".Trim()
if ([string]::IsNullOrWhiteSpace($portableRoot)) {
    throw 'PORTABLE_ROOT is not set, so the shared package store cannot be found.'
}

$manifestPath = Join-Path $ProjectDir 'lake-manifest.json'
$manifest = Get-Content -Raw -LiteralPath $manifestPath | ConvertFrom-Json
$mathlib = @($manifest.packages | Where-Object name -EQ 'mathlib')
if ($mathlib.Count -ne 1 -or [string]::IsNullOrWhiteSpace($mathlib[0].inputRev)) {
    throw "$manifestPath has no single mathlib entry with an inputRev."
}
$version = $mathlib[0].inputRev

$versionDir = [IO.Path]::GetFullPath((Join-Path $portableRoot (Join-Path 'lean\packages' $version)))
if ($versionDir -match '^[a-z]:') { $versionDir = $versionDir.Substring(0, 1).ToUpper() + $versionDir.Substring(1) }
if (-not (Test-Path -LiteralPath $versionDir -PathType Container)) {
    throw "The store has no folder for Mathlib $version ($versionDir)."
}

$problems = [Collections.Generic.List[string]]::new()
$entries = foreach ($p in $manifest.packages) {
    if ($p.type -ne 'git') {
        $problems.Add("$($p.name): manifest entry type '$($p.type)'; only git entries are mapped")
        continue
    }
    $dir = Join-Path $versionDir $p.name
    if (-not [string]::IsNullOrWhiteSpace($p.subDir)) { $dir = Join-Path $dir $p.subDir }
    if (-not (Test-Path -LiteralPath $dir -PathType Container)) {
        $problems.Add("$($p.name): missing $dir")
        continue
    }
    $head = (git -C $dir rev-parse HEAD 2>$null)
    if ("$head".Trim() -ne $p.rev) {
        $problems.Add("$($p.name): $dir is at '$head', the manifest pins $($p.rev)")
        continue
    }
    [ordered]@{
        type         = 'path'
        name         = $p.name
        scope        = $p.scope
        configFile   = $p.configFile
        manifestFile = $p.manifestFile
        inherited    = $p.inherited
        dir          = $dir.Replace('\', '/')
    }
}
if ($problems.Count -gt 0) {
    throw "Shared package store not usable for this manifest:`n  $($problems -join "`n  ")"
}

$json = ([ordered]@{ schemaVersion = $manifest.version; packages = @($entries) } |
        ConvertTo-Json -Depth 5).Replace("`r`n", "`n") + "`n"
$overridesPath = Join-Path $ProjectDir '.lake\package-overrides.json'
$current = if (Test-Path -LiteralPath $overridesPath) { [IO.File]::ReadAllText($overridesPath) } else { $null }

if ($Check) {
    if ($current -ne $json) { throw "$overridesPath is missing or stale; run $PSCommandPath." }
    if (-not $Quiet) { "use-shared-packages: $overridesPath is current (Mathlib $version)." }
    return
}
if ($current -ne $json) {
    New-Item -ItemType Directory -Force -Path (Split-Path -Parent $overridesPath) | Out-Null
    [IO.File]::WriteAllText($overridesPath, $json, [Text.UTF8Encoding]::new($false))
    if (-not $Quiet) { "use-shared-packages: wrote $overridesPath ($(@($entries).Count) packages, Mathlib $version)." }
}
elseif (-not $Quiet) { "use-shared-packages: $overridesPath already current (Mathlib $version)." }
