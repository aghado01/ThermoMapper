<#
.SYNOPSIS
Move a Lean project to a new Mathlib release in the machine's shared package
store, keeping machine paths out of the repository.

.DESCRIPTION
Upgrade, in the project that moves first (normally ThermoMapper/lean):

  pwsh lean/scripts/upgrade-mathlib.ps1 -Version v4.36.0           # 1. prepare (offline)
  pwsh lean/scripts/upgrade-mathlib.ps1 -Version v4.36.0 -Update   # 2. lake update (downloads)

1. Prepare, offline: creates the store folder
   $PORTABLE_ROOT\lean\packages\<Version>, sets lean-toolchain and the mathlib
   `rev` in lakefile.toml, and points `packagesDir` at the new folder in both
   lakefile.toml and lake-manifest.json for the update only. Both must name it:
   if only the lakefile did, `lake update` would rename the folder the manifest
   names, taking it from every project still on that version. It removes
   .lake/package-overrides.json, which `lake update` ignores, and stops.
2. -Update, downloads: runs `lake update` (output on screen and in
   .lake/upgrade-mathlib.log). elan installs the new toolchain if it is
   missing, Lake clones every package into the new folder, and Mathlib's
   post-update hook runs `lake exe cache get`, which downloads the packed build
   files into MATHLIB_CACHE_DIR and unpacks them. Then it finishes as -Finish.
3. -Finish, offline, after a `lake update` you ran yourself: restores both
   `packagesDir` values to Lake's default, cuts Mathlib's git history in the
   store to the pinned commit (Lake only needs the checkout; a full clone
   carries about 500 MB of history), and runs use-shared-packages.ps1.

Then run `lake build` and scripts/meta-ci.ps1, fix what the new Mathlib broke,
and commit lean-toolchain, lakefile.toml and lake-manifest.json.

Follow, offline, for a project moving to a version another project already
uses (normally prime-lm/lean after ThermoMapper/lean):

  pwsh <first>/lean/scripts/upgrade-mathlib.ps1 -ProjectDir <other>/lean -From <first>/lean

It copies lean-toolchain and the manifest from -From, keeping the follower's
own package name, sets the follower's mathlib `rev`, and runs
use-shared-packages.ps1 there. The follower never runs `lake update`.

Delete a version folder once no project's manifest pins it; then
`lake exe cache clean`, run from a project on the newest version, drops the old
version's packed files.
#>
param(
    [string]$Version,
    [string]$Toolchain,
    [string]$ProjectDir = (Split-Path -Parent $PSScriptRoot),
    [string]$From,
    [switch]$Update,
    [switch]$Finish
)

$ErrorActionPreference = 'Stop'
$ProjectDir = (Resolve-Path -LiteralPath $ProjectDir).Path
$wire = Join-Path $PSScriptRoot 'use-shared-packages.ps1'
$lakefilePath = Join-Path $ProjectDir 'lakefile.toml'
$manifestPath = Join-Path $ProjectDir 'lake-manifest.json'
$toolchainPath = Join-Path $ProjectDir 'lean-toolchain'
$overridesPath = Join-Path $ProjectDir '.lake\package-overrides.json'
$tempMarker = '# TEMPORARY (upgrade-mathlib.ps1 -Finish removes this line)'

function Read-Text([string]$Path) { [IO.File]::ReadAllText($Path) }
function Write-Text([string]$Path, [string]$Text) { [IO.File]::WriteAllText($Path, $Text, [Text.UTF8Encoding]::new($false)) }
function Get-Newline([string]$Text) { if ($Text.Contains("`r`n")) { "`r`n" } else { "`n" } }

function Get-VersionDir([string]$Tag) {
    $root = "$env:PORTABLE_ROOT".Trim()
    if ([string]::IsNullOrWhiteSpace($root)) { throw 'PORTABLE_ROOT is not set, so the shared package store cannot be found.' }
    $dir = [IO.Path]::GetFullPath((Join-Path $root (Join-Path 'lean\packages' $Tag)))
    if ($dir -match '^[a-z]:') { $dir = $dir.Substring(0, 1).ToUpper() + $dir.Substring(1) }
    return $dir
}

function Get-MathlibEntry([string]$Path) {
    $m = @((Get-Content -Raw -LiteralPath $Path | ConvertFrom-Json).packages | Where-Object name -EQ 'mathlib')
    if ($m.Count -ne 1) { throw "$Path has no single mathlib entry." }
    return $m[0]
}

# Replace the mathlib `rev = "<old>"` line of lakefile.toml; exactly one must match.
function Set-LakefileRev([string]$Old, [string]$New) {
    $text = Read-Text $lakefilePath
    $pattern = '(?m)^(\s*rev\s*=\s*)"' + [regex]::Escape($Old) + '"'
    $hits = [regex]::Matches($text, $pattern).Count
    if ($hits -ne 1) { throw "lakefile.toml has $hits lines rev = `"$Old`"; expected one (the mathlib require)." }
    Write-Text $lakefilePath ([regex]::Replace($text, $pattern, ('${1}"' + $New + '"')))
}

function Set-ManifestPackagesDir([string]$Value) {
    $text = Read-Text $manifestPath
    $pattern = '"packagesDir":\s*"[^"]*"'
    if ([regex]::Matches($text, $pattern).Count -ne 1) { throw 'lake-manifest.json has no single packagesDir field.' }
    Write-Text $manifestPath ([regex]::Replace($text, $pattern, ('"packagesDir": "' + $Value + '"')))
}

function Remove-TemporaryPackagesDir {
    $text = Read-Text $lakefilePath
    $nl = Get-Newline $text
    $lines = $text -split '\r?\n'
    $kept = @($lines | Where-Object { -not ($_ -match '^\s*packagesDir\s*=' -and $_.Contains($tempMarker)) })
    if (@($kept | Where-Object { $_ -match '^\s*packagesDir\s*=' }).Count -gt 0) {
        throw 'lakefile.toml sets a packagesDir this script did not add; remove it by hand.'
    }
    Write-Text $lakefilePath ($kept -join $nl)
}

function Resolve-Lake {
    $portable = Join-Path "$env:PORTABLE_ROOT".Trim() 'elan\bin\lake.exe'
    if (Test-Path -LiteralPath $portable -PathType Leaf) { return $portable }
    $cmd = Get-Command lake -CommandType Application -ErrorAction SilentlyContinue | Select-Object -First 1
    if ($null -eq $cmd) { throw 'Lake is not available on PATH or under PORTABLE_ROOT\elan\bin.' }
    return $cmd.Source
}

# Keep only the pinned commit of the store's Mathlib checkout, fetched from the
# full clone on disk (no network); the working tree is not touched.
function Compress-MathlibHistory([string]$VersionDir, $Entry) {
    $m = Join-Path $VersionDir 'mathlib'
    if (-not (Test-Path -LiteralPath (Join-Path $m '.git'))) { throw "$m is not a git checkout; run lake update first." }
    if ((git -C $m rev-parse --is-shallow-repository) -eq 'true') { return }
    if ((git -C $m rev-parse HEAD) -ne $Entry.rev) { throw "$m is not at the pinned revision $($Entry.rev)." }
    $full = Join-Path $VersionDir '.mathlib-git-full'
    if (Test-Path -LiteralPath $full) { throw "$full exists from an earlier run; inspect and remove it first." }
    Move-Item -LiteralPath (Join-Path $m '.git') -Destination $full
    git -C $m init -q
    git -C $m remote add origin ('file:///' + $full.Replace('\', '/'))
    git -C $m fetch -q --depth 1 --no-tags origin $Entry.rev
    if ($LASTEXITCODE -ne 0) { throw "fetching $($Entry.rev) from $full failed; the full history is kept there." }
    git -C $m update-ref --no-deref HEAD $Entry.rev
    git -C $m reset -q
    git -C $m remote set-url origin $Entry.url
    if (git -C $m status --porcelain) { throw "$m does not match commit $($Entry.rev) after compaction; the full history is kept in $full." }
    Remove-Item -LiteralPath $full -Recurse -Force
    "upgrade-mathlib: Mathlib's git history in $m cut to commit $($Entry.rev.Substring(0, 9))."
}

function Complete-Upgrade {
    Remove-TemporaryPackagesDir
    Set-ManifestPackagesDir '.lake/packages'
    $entry = Get-MathlibEntry $manifestPath
    Compress-MathlibHistory (Get-VersionDir $entry.inputRev) $entry
    & $wire -ProjectDir $ProjectDir
    "upgrade-mathlib: done. Next: lake build, scripts/meta-ci.ps1, then commit lean-toolchain, lakefile.toml and lake-manifest.json."
}

# --- Follow -------------------------------------------------------------------
if ($From) {
    if ($Version -or $Update -or $Finish) { throw '-From cannot be combined with -Version, -Update or -Finish.' }
    $From = (Resolve-Path -LiteralPath $From).Path
    $fromManifestText = Read-Text (Join-Path $From 'lake-manifest.json')
    $fromManifest = $fromManifestText | ConvertFrom-Json
    if ($fromManifest.packagesDir -ne '.lake/packages') { throw "$From is mid-upgrade (its manifest packagesDir is $($fromManifest.packagesDir)); finish it first." }
    $own = Get-Content -Raw -LiteralPath $manifestPath | ConvertFrom-Json
    $namePattern = '"name":\s*"' + [regex]::Escape($fromManifest.name) + '"(\s*,\s*"lakeDir")'
    if ([regex]::Matches($fromManifestText, $namePattern).Count -ne 1) { throw "cannot find the root package name in $From's manifest." }
    $oldRev = (Get-MathlibEntry $manifestPath).inputRev
    $newRev = (Get-MathlibEntry (Join-Path $From 'lake-manifest.json')).inputRev
    Write-Text $manifestPath ([regex]::Replace($fromManifestText, $namePattern, ('"name": "' + $own.name + '"${1}')))
    Copy-Item -LiteralPath (Join-Path $From 'lean-toolchain') -Destination $toolchainPath
    if ($oldRev -ne $newRev) { Set-LakefileRev $oldRev $newRev }
    & $wire -ProjectDir $ProjectDir
    "upgrade-mathlib: $ProjectDir now pins Mathlib $newRev like $From. Next: lake build, scripts/meta-ci.ps1, commit."
    return
}

# --- Finish only ----------------------------------------------------------------
if ($Finish -and -not $Update) {
    Complete-Upgrade
    return
}

# --- Prepare --------------------------------------------------------------------
if ([string]::IsNullOrWhiteSpace($Version)) { throw 'Give -Version (a Mathlib tag such as v4.36.0), -Finish, or -From.' }
if ($Version -notmatch '^v\d+\.\d+\.\d+(-rc\d+)?$') { throw "'$Version' does not look like a Mathlib release tag (v4.36.0, v4.37.0-rc1)." }
if ([string]::IsNullOrWhiteSpace($Toolchain)) { $Toolchain = "leanprover/lean4:$Version" }

$versionDir = Get-VersionDir $Version
$current = Get-MathlibEntry $manifestPath
$lakefileText = Read-Text $lakefilePath
$prepared = $lakefileText.Contains($tempMarker)
if (-not $prepared) {
    if ($current.inputRev -eq $Version) { throw "the manifest already pins Mathlib $Version." }
    if (@($lakefileText -split '\r?\n' | Where-Object { $_ -match '^\s*packagesDir\s*=' }).Count -gt 0) {
        throw 'lakefile.toml already sets packagesDir; this script expects Lake''s default.'
    }
    if ((Test-Path -LiteralPath $versionDir) -and @(Get-ChildItem -LiteralPath $versionDir -Force).Count -gt 0) {
        throw "$versionDir already holds packages: another project is on $Version, so follow it with -From instead."
    }
    New-Item -ItemType Directory -Force -Path $versionDir | Out-Null
    $nl = Get-Newline $lakefileText
    $dirForLake = $versionDir.Replace('\', '/')
    Write-Text $lakefilePath ("packagesDir = `"$dirForLake`" $tempMarker$nl" + $lakefileText)
    Set-ManifestPackagesDir $dirForLake
    Set-LakefileRev $current.inputRev $Version
    Write-Text $toolchainPath "$Toolchain`n"
    if (Test-Path -LiteralPath $overridesPath) { Remove-Item -LiteralPath $overridesPath }
    "upgrade-mathlib: prepared $ProjectDir for Mathlib $Version in $versionDir (nothing downloaded)."
}
else { "upgrade-mathlib: $ProjectDir is already prepared; lakefile.toml carries the temporary packagesDir." }

if (-not $Update) {
    "Next: rerun with -Update to run lake update (downloads the packages and Mathlib's packed build files), or run lake update yourself and then rerun with -Finish. To abandon, restore lean-toolchain, lakefile.toml and lake-manifest.json from git."
    return
}

# --- Update ---------------------------------------------------------------------
$lake = Resolve-Lake
$log = Join-Path $ProjectDir '.lake\upgrade-mathlib.log'
Push-Location -LiteralPath $ProjectDir
try {
    & $lake update *>&1 | ForEach-Object { "$_" } | Tee-Object -FilePath $log
    $code = $LASTEXITCODE
}
finally { Pop-Location }
if ($code -ne 0) {
    throw "lake update failed (exit $code); see $log. The project still points at ${versionDir}: fix and rerun with -Update, or restore the three files from git."
}
Complete-Upgrade
