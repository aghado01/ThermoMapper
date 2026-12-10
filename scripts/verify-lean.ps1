# Verify a Lean slice from a clean archive of <Commit>'s lean/: the checks script, the module build,
# #print axioms, and meta-ci -NoBuild.
#
#   pwsh -NoProfile -File scripts/verify-lean.ps1 -Commit 4383916 -AxiomsFile axioms.lean
#
# The axioms file is `import <Module>` followed by one `#print axioms <name>` per new result.
# The snapshot builds against the machine's shared package store, so Mathlib is not rebuilt and no
# link is made: the live lean/scripts/use-shared-packages.ps1 writes the snapshot's git-ignored
# .lake/package-overrides.json from the snapshot's own lake-manifest.json. It stops before building
# if the store holds no checkout at a revision the snapshot pins.
# Receipts land in artifacts/verify-lean-<Commit>/receipts/ next to a copy of the axioms file.
# -NoRun prepares and cleans up only; -Keep leaves the snapshot.
# A relative -AxiomsFile is read from the directory the script is called from. -NoChecks skips the checks
# script, to rerun a build that failed for a reason outside the commit. -Python defaults to the python
# on PATH, so activate the venv you want or pass its interpreter.
param(
  [Parameter(Mandatory)][string]$Commit,
  [string]$Module = 'Enthymemata.ConformalValidity',
  [string]$Checks = 'Protolemmata\Conformal\conformal-checks.py',
  [string]$AxiomsFile,
  [string]$RepoRoot = (Split-Path $PSScriptRoot),
  [string]$Python = 'python',
  [switch]$NoRun,
  [switch]$NoChecks,
  [switch]$Keep
)
$ErrorActionPreference = 'Continue'
# Resolved before anything is written, so a bad path leaves no snapshot behind.
if ($AxiomsFile) { $AxiomsFile = (Resolve-Path -LiteralPath $AxiomsFile -ErrorAction Stop).Path }
[System.Diagnostics.Process]::GetCurrentProcess().PriorityClass = 'BelowNormal'
Set-Location -LiteralPath $RepoRoot

$snap = Join-Path $RepoRoot "artifacts\verify-lean-$Commit"
$lean = Join-Path $snap 'lean'
$out = Join-Path $snap 'receipts'
$wire = Join-Path $RepoRoot 'lean\scripts\use-shared-packages.ps1'
if (-not (Test-Path -LiteralPath $wire -PathType Leaf)) { throw "$wire is missing" }
if (Test-Path -LiteralPath $lean) {
  throw "$lean exists: remove it first (a snapshot made before 2026-12-10 may hold a .lake\packages junction; remove that with cmd /c rmdir before deleting the folder)"
}
New-Item -ItemType Directory -Force -Path $snap, $out | Out-Null

$tarball = Join-Path $snap 'lean.tar'
git archive --output $tarball $Commit lean
& (Join-Path $env:SystemRoot 'System32\tar.exe') -xf $tarball -C $snap
Remove-Item -LiteralPath $tarball
$summary = Join-Path $out 'summary.txt'
"commit $Commit; packages from the shared store" | Out-File $summary

try {
  try { & $wire -ProjectDir $lean -Quiet }
  catch {
    "shared packages unusable: $($_.Exception.Message)" | Out-File -Append $summary
    throw
  }

  if (-not $NoRun) {
    $sw = [Diagnostics.Stopwatch]::StartNew()
    if ($NoChecks) { 'checks skipped (-NoChecks)' | Out-File -Append $summary }
    else {
      & $Python -I -X utf8 (Join-Path $lean $Checks) *> (Join-Path $out 'checks.txt')
      "checks exit $LASTEXITCODE in $([int]$sw.Elapsed.TotalSeconds) s" | Out-File -Append $summary
    }
    Push-Location -LiteralPath $lean
    try {
      $sw.Restart()
      & lake build $Module *> (Join-Path $out 'build.txt')
      "build exit $LASTEXITCODE in $([int]$sw.Elapsed.TotalSeconds) s" | Out-File -Append $summary
      if ($AxiomsFile) {
        Copy-Item -LiteralPath $AxiomsFile -Destination (Join-Path $snap 'axioms.lean')
        & lake env lean (Join-Path $snap 'axioms.lean') *> (Join-Path $out 'axioms.txt')
        "axioms exit $LASTEXITCODE" | Out-File -Append $summary
      }
    } finally { Pop-Location }
    & pwsh -NoProfile -File (Join-Path $lean 'scripts\meta-ci.ps1') -NoBuild *> (Join-Path $out 'meta-ci.txt')
    "meta-ci exit $LASTEXITCODE" | Out-File -Append $summary
  }
} finally {
  if (-not $Keep) { Remove-Item -LiteralPath $lean -Recurse -Force }
  Get-Content -LiteralPath $summary
}
