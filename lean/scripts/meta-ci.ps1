<#
.SYNOPSIS
meta-ci.ps1 — taxonomy gate for the Lean rigor harness.

.DESCRIPTION
Active path: Protolemmata/ (markdown briefs) -> Enthymemata/ (statements
compile, proofs may still apologize) -> Lemmas/ (verified reusable results),
with optional promotion to Theorems/ for consequential verified deliverables.
Archeion/ is the non-building side exit for superseded material.

Invariants enforced:
  1. `lake build` is green — every active formal stage must compile; an enthymema owes
     proofs, never statements.
  2. Each aggregate module's recursive import closure reaches every Lean file
     in its active stage; no file can silently evade the build.
  3. Active Lean source uses scoped Mathlib modules; the `import Mathlib`
     umbrella is forbidden.
  4. The Lemmas and Theorems stages never apologize: no `sorry` token and no
     `axiom` declaration in their Lean files, and no `import Enthymemata.*`
     (which could launder a sorried dependency). Lemmas also cannot import
     upward from Theorems. An axiom is the apology the `sorry` grep misses:
     it compiles, and only `#print axioms` shows it.
  5. Enthymema ledger, per file:
       unstated         — no declarations yet (a prelemma in costume)
       apologizing(...) — sorries and axioms outstanding: apologizing(2),
                          apologizing(axioms: 3), apologizing(1, axioms: 3)
       PROOF-CLOSED     — declarations present, no sorry and no axiom: review
                          the statement and dependencies for promotion to Lemmas/.

Exit 1 on any invariant violation or red build. With -Validate, ledger
notices (unstated / proof-closed) also fail — taxonomy drift is an error
in strict mode. -NoBuild skips the compile gate (for use after lean-action
has already built, e.g. in CI). -AuditAxioms queries the Lean kernel's
exported axiom table across all compiled Lemmas, Theorems, and Enthymemata
declarations and fails if any verified or PROOF-CLOSED module depends
(directly or transitively) on anything outside {propext, Classical.choice,
Quot.sound}.

Before any lake call, scripts/use-shared-packages.ps1 points Lake at the
machine's shared package store when PORTABLE_ROOT is set.
#>
param(
    [switch]$Validate,
    [switch]$NoBuild,
    [switch]$AuditAxioms
)

$ErrorActionPreference = 'Stop'
$leanRoot = Split-Path -Parent $PSScriptRoot

function Resolve-LakeExecutable {
    $portableRootPath = "$env:PORTABLE_ROOT".Trim().Replace('/', '\')
    if (-not [string]::IsNullOrWhiteSpace($portableRootPath)) {
        $portableElanHome = Join-Path $portableRootPath 'elan'
        $portableLake = Join-Path $portableElanHome 'bin\lake.exe'
        if (Test-Path -LiteralPath $portableLake -PathType Leaf) {
            if ([string]::IsNullOrWhiteSpace($env:ELAN_HOME)) {
                $env:ELAN_HOME = $portableElanHome
            }
            return $portableLake
        }
    }

    $lakeCommand = Get-Command lake -CommandType Application -ErrorAction SilentlyContinue |
        Select-Object -First 1
    if ($null -ne $lakeCommand) {
        return $lakeCommand.Source
    }

    throw 'Lake is not available on PATH or under PORTABLE_ROOT\elan\bin.'
}

# Point Lake at the machine's shared package store through the git-ignored
# .lake/package-overrides.json (scripts/use-shared-packages.ps1). Without
# PORTABLE_ROOT Lake keeps its default .lake/packages.
function Connect-SharedPackages {
    if ([string]::IsNullOrWhiteSpace($env:PORTABLE_ROOT)) { return }
    try { & (Join-Path $PSScriptRoot 'use-shared-packages.ps1') -Quiet }
    catch {
        Write-Host "meta-ci: FAIL — shared packages: $($_.Exception.Message)" -ForegroundColor Red
        exit 1
    }
}

if (-not $NoBuild) {
    $lakeExecutable = Resolve-LakeExecutable
    Connect-SharedPackages
    Push-Location -LiteralPath $leanRoot
    try {
        & $lakeExecutable build
        if ($LASTEXITCODE -ne 0) {
            Write-Host 'meta-ci: FAIL — build is red.' -ForegroundColor Red
            exit 1
        }
    }
    finally { Pop-Location }
}

$violations = @()
$notices    = @()

# --- Lean comment stripper (preserves 1-based line numbers) -----------------
# Strips `-- ...` line comments and nested `/- ... -/` block/doc comments while
# respecting `"..."` strings and `«...»` escaped identifiers so docstring prose
# (e.g. a wrapped line starting with "axiom ...") cannot trigger false matches.
if (-not ('LeanSourceScanner' -as [type])) {
    Add-Type -TypeDefinition @'
using System.Collections.Generic;
using System.Text;
using System.Text.RegularExpressions;

public static class LeanSourceScanner
{
    public static int[] MatchLineNumbers(string[] lines, string pattern, bool caseSensitive)
    {
        var opts = RegexOptions.CultureInvariant | (caseSensitive ? RegexOptions.None : RegexOptions.IgnoreCase);
        var rx = new Regex(pattern, opts);
        var hits = new List<int>();
        for (int i = 0; i < lines.Length; i++)
        {
            if (rx.IsMatch(lines[i])) hits.Add(i + 1);
        }
        return hits.ToArray();
    }

    public static string StripComments(string source)
    {
        if (string.IsNullOrEmpty(source)) return string.Empty;
        var sb = new StringBuilder(source.Length);
        int i = 0;
        int n = source.Length;
        int blockDepth = 0;
        bool inLineComment = false;
        bool inString = false;
        bool inGuillemet = false;

        while (i < n)
        {
            char c = source[i];

            if (inLineComment)
            {
                if (c == '\n')
                {
                    inLineComment = false;
                    sb.Append('\n');
                }
                i++;
                continue;
            }

            if (blockDepth > 0)
            {
                if (c == '/' && i + 1 < n && source[i + 1] == '-')
                {
                    blockDepth++;
                    i += 2;
                    continue;
                }
                if (c == '-' && i + 1 < n && source[i + 1] == '/')
                {
                    blockDepth--;
                    sb.Append(' ');
                    i += 2;
                    continue;
                }
                if (c == '\n') sb.Append('\n');
                i++;
                continue;
            }

            if (inString)
            {
                sb.Append(c);
                if (c == '\\' && i + 1 < n)
                {
                    sb.Append(source[i + 1]);
                    i += 2;
                    continue;
                }
                if (c == '"') inString = false;
                i++;
                continue;
            }

            if (inGuillemet)
            {
                sb.Append(c);
                if (c == '\u00BB') inGuillemet = false;
                i++;
                continue;
            }

            if (c == '"')
            {
                inString = true;
                sb.Append(c);
                i++;
                continue;
            }

            if (c == '\u00AB')
            {
                inGuillemet = true;
                sb.Append(c);
                i++;
                continue;
            }

            if (c == '-' && i + 1 < n && source[i + 1] == '-')
            {
                inLineComment = true;
                i += 2;
                continue;
            }

            if (c == '/' && i + 1 < n && source[i + 1] == '-')
            {
                blockDepth = 1;
                sb.Append(' ');
                i += 2;
                continue;
            }

            sb.Append(c);
            i++;
        }

        return sb.ToString();
    }
}
'@
}

$codeLinesCache = @{}
function Get-LeanCodeLines([string]$file) {
    if (-not $codeLinesCache.ContainsKey($file)) {
        $raw = Get-Content -LiteralPath $file -Raw
        $stripped = [LeanSourceScanner]::StripComments($raw)
        $codeLinesCache[$file] = @($stripped -split "`r?`n")
    }
    return $codeLinesCache[$file]
}

function Find-LineMatches([string[]]$lines, [string]$pattern, [switch]$CaseSensitive) {
    foreach ($ln in [LeanSourceScanner]::MatchLineNumbers($lines, $pattern, [bool]$CaseSensitive)) {
        [pscustomobject]@{ LineNumber = $ln; Line = $lines[$ln - 1] }
    }
}

# --- Invariant 2: aggregate import closures cover every active Lean file ----
function Get-LeanImports([string]$file) {
    @(
        Get-LeanCodeLines $file | ForEach-Object {
            if ($_ -match '^\s*import\s+(\S+)') { $Matches[1] }
        }
    )
}

foreach ($tier in @('Lemmas', 'Theorems', 'Enthymemata')) {
    $tierRoot = Join-Path $leanRoot $tier
    $aggregatePath = Join-Path $leanRoot "$tier.lean"
    $moduleFiles = @{}

    foreach ($f in Get-ChildItem -LiteralPath $tierRoot -Filter *.lean -Recurse) {
        $relative = [IO.Path]::GetRelativePath($tierRoot, $f.FullName)
        $moduleSuffix = ($relative -replace '\.lean$', '') -replace '[\\/]', '.'
        $moduleName = "$tier.$moduleSuffix"
        $moduleFiles[$moduleName] = $f.FullName
    }

    $reachable = [Collections.Generic.HashSet[string]]::new(
        [StringComparer]::Ordinal)
    $pending = [Collections.Generic.Stack[string]]::new()
    foreach ($import in Get-LeanImports $aggregatePath) {
        $pending.Push($import)
    }

    while ($pending.Count -gt 0) {
        $moduleName = $pending.Pop()
        if (-not $reachable.Add($moduleName)) { continue }
        if (-not $moduleFiles.ContainsKey($moduleName)) { continue }

        foreach ($import in Get-LeanImports $moduleFiles[$moduleName]) {
            $pending.Push($import)
        }
    }

    foreach ($moduleName in $moduleFiles.Keys) {
        if (-not $reachable.Contains($moduleName)) {
            $violations += "$tier aggregate import closure omits active module: $moduleName"
        }
    }
}

# --- Invariant 3: active source uses scoped Mathlib imports -----------------
foreach ($tier in @('Lemmas', 'Theorems', 'Enthymemata')) {
    $activeFiles = @(
        Get-ChildItem -LiteralPath (Join-Path $leanRoot $tier) -Filter *.lean -Recurse
        Get-Item -LiteralPath (Join-Path $leanRoot "$tier.lean")
    )
    foreach ($f in $activeFiles) {
        $codeLines = Get-LeanCodeLines $f.FullName
        foreach ($m in @(Find-LineMatches $codeLines '^\s*import\s+Mathlib(?:\s|$)')) {
            $violations += "$tier uses the Mathlib umbrella: $($f.Name):$($m.LineNumber)"
        }
    }
}

# --- Invariant 4: verified stages don't apologize ---------------------------
# An `axiom` declaration, with its attributes and modifiers on the same line,
# matched on comment-stripped source so docstring prose cannot false-positive.
$axiomPattern = '^\s*(@\[[^\]]*\]\s*)?((private|protected|noncomputable|unsafe)\s+)*axiom\b'
foreach ($tier in @('Lemmas', 'Theorems')) {
    $verifiedFiles = @(Get-ChildItem -LiteralPath (Join-Path $leanRoot $tier) -Filter *.lean -Recurse) +
                     @(Get-Item -LiteralPath (Join-Path $leanRoot "$tier.lean"))
    foreach ($f in $verifiedFiles) {
        $codeLines = Get-LeanCodeLines $f.FullName
        foreach ($m in @(Select-String -LiteralPath $f.FullName -Pattern '\bsorry\b')) {
            $violations += "$tier tier apologizes: $($f.Name):$($m.LineNumber)"
        }
        foreach ($m in @(Find-LineMatches $codeLines $axiomPattern -CaseSensitive)) {
            $violations += "$tier tier postulates an axiom: $($f.Name):$($m.LineNumber)"
        }
        foreach ($m in @(Find-LineMatches $codeLines '^\s*import\s+Enthymemata')) {
            $violations += "$tier tier imports Enthymemata: $($f.Name):$($m.LineNumber)"
        }
        if ($tier -eq 'Lemmas') {
            foreach ($m in @(Find-LineMatches $codeLines '^\s*import\s+Theorems')) {
                $violations += "Lemmas tier imports upward from Theorems: $($f.Name):$($m.LineNumber)"
            }
        }
    }
}

# --- Invariant 5: enthymema ledger ------------------------------------------
$declPattern = '^\s*(@\[[^\]]*\]\s*)?((private|protected|noncomputable|unsafe)\s+)*(theorem|lemma|def|abbrev|instance|structure|inductive|axiom|opaque)\b'
$enthRoot = Join-Path $leanRoot 'Enthymemata'
$ledger = foreach ($f in Get-ChildItem -LiteralPath $enthRoot -Filter *.lean -Recurse) {
    $codeLines = Get-LeanCodeLines $f.FullName
    $sorries = @(Find-LineMatches $codeLines '\bsorry\b').Count
    $axioms  = @(Find-LineMatches $codeLines $axiomPattern -CaseSensitive).Count
    $decls   = @(Find-LineMatches $codeLines $declPattern -CaseSensitive).Count
    $imports = @(Find-LineMatches $codeLines '^\s*import\s+\S+').Count
    $siblingModuleDirectory = Join-Path $f.DirectoryName $f.BaseName
    $isBarrel = $decls -eq 0 -and $imports -gt 0 -and
                (Test-Path -LiteralPath $siblingModuleDirectory -PathType Container)
    if ($isBarrel) { continue }
    $relFile = ([IO.Path]::GetRelativePath($enthRoot, $f.FullName)) -replace '\\', '/'
    $owed    = @(if ($sorries -gt 0) { "$sorries" }) + @(if ($axioms -gt 0) { "axioms: $axioms" })
    $state   = if ($decls -eq 0) { 'unstated' }
               elseif ($owed.Count -eq 0) { 'PROOF-CLOSED' }
               else { "apologizing($($owed -join ', '))" }
    [pscustomobject]@{ File = $relFile; Decls = $decls; Sorries = $sorries; Axioms = $axioms; State = $state }
}

$ledger | Format-Table -AutoSize | Out-String -Width 120 | Write-Host

foreach ($row in $ledger) {
    if ($row.State -eq 'PROOF-CLOSED') {
        $notices += "$($row.File) is proof-closed — review it for promotion to Lemmas/."
    }
    elseif ($row.State -eq 'unstated') {
        $notices += "$($row.File) has no statements yet — still a protolemma in costume."
    }
}

# --- Optional Invariant 6: Lean kernel axiom audit --------------------------
if ($AuditAxioms) {
    $lakeExecutable = Resolve-LakeExecutable
    Connect-SharedPackages
    $apologizingModules = [Collections.Generic.HashSet[string]]::new([StringComparer]::Ordinal)
    foreach ($row in $ledger) {
        if ($row.State -like 'apologizing*') {
            $modSuffix = ($row.File -replace '\.lean$', '') -replace '[\\/]', '.'
            [void]$apologizingModules.Add("Enthymemata.$modSuffix")
        }
    }

    $auditLean = @'
import Lean.Util.CollectAxioms
import Lemmas
import Theorems
import Enthymemata

open Lean

private def standardAxioms : Array Name :=
  #[``propext, ``Classical.choice, ``Quot.sound]

#eval show CoreM Unit from do
  let env ← getEnv
  let header := env.header
  let mut lemDecls := 0
  let mut enthDecls := 0
  let mut badByMod : Std.HashMap Name (Array (Name × Array Name)) := {}
  for idx in [:header.moduleNames.size] do
    let modName := header.moduleNames[idx]!
    let root := modName.getRoot
    if root == `Lemmas || root == `Theorems || root == `Enthymemata then
      let modData := header.moduleData[idx]!
      for cName in modData.constNames do
        let some cinfo := env.find? cName | continue
        if cinfo.isUnsafe then
          badByMod := badByMod.alter modName fun cur => some ((cur.getD #[]).push (cName, #[`unsafe]))
          continue
        match cinfo with
        | .thmInfo _ | .defnInfo _ | .axiomInfo _ | .opaqueInfo _ =>
          if root == `Enthymemata then enthDecls := enthDecls + 1 else lemDecls := lemDecls + 1
          let axs ← Lean.collectAxioms cName
          let nonStd := axs.filter (fun a => !standardAxioms.contains a)
          if !nonStd.isEmpty then
            badByMod := badByMod.alter modName fun cur => some ((cur.getD #[]).push (cName, nonStd))
        | _ => pure ()
  IO.println s!"AUDIT_SUMMARY {lemDecls} {enthDecls} {badByMod.size}"
  let sorted := badByMod.toArray.qsort (fun a b => a.1.toString < b.1.toString)
  for (modName, items) in sorted do
    let mut axSet : NameSet := {}
    for (_, axs) in items do
      for a in axs do axSet := axSet.insert a
    let axList := (axSet.toArray.map (·.toString)).qsort (· < ·)
    IO.println s!"AUDIT_BAD {modName} {items.size} {String.intercalate "," axList.toList}"
'@

    Write-Host 'meta-ci: running Lean kernel axiom audit...' -ForegroundColor Cyan
    Push-Location -LiteralPath $leanRoot
    try {
        $auditOut = @($auditLean | & $lakeExecutable env lean --stdin 2>&1)
        $auditExit = $LASTEXITCODE
    }
    finally { Pop-Location }

    if ($auditExit -ne 0) {
        foreach ($line in $auditOut) { Write-Host $line -ForegroundColor Red }
        $violations += "Kernel axiom audit failed (exit $auditExit) — ensure 'lake build' is up to date."
    }
    else {
        $sawSummary = $false
        foreach ($line in $auditOut) {
            $text = $line.ToString()
            if ($text -match '^AUDIT_SUMMARY\s+(\d+)\s+(\d+)\s+(\d+)$') {
                $sawSummary = $true
                Write-Host "axiom-audit: checked $($Matches[1]) Lemmas/Theorems decls and $($Matches[2]) Enthymemata decls; $($Matches[3]) modules use non-standard axioms." -ForegroundColor Cyan
            }
            elseif ($text -match '^AUDIT_BAD\s+(\S+)\s+(\d+)\s+(.+)$') {
                $modName = $Matches[1]
                $declCount = $Matches[2]
                $axList = $Matches[3]
                if ($modName -like 'Lemmas*' -or $modName -like 'Theorems*') {
                    $violations += "Kernel axiom audit: verified module $modName has $declCount decls using non-standard axioms [$axList]"
                }
                elseif (-not $apologizingModules.Contains($modName)) {
                    $violations += "Kernel axiom audit: non-apologizing Enthymema $modName has $declCount decls using non-standard axioms [$axList]"
                }
                else {
                    Write-Host "  apologizing: $modName ($declCount decls) -> [$axList]" -ForegroundColor DarkYellow
                }
            }
        }
        if (-not $sawSummary) {
            $violations += 'Kernel axiom audit produced no AUDIT_SUMMARY line.'
        }
    }
}

foreach ($n in $notices)    { Write-Host "notice: $n" -ForegroundColor Yellow }
foreach ($v in $violations) { Write-Host "VIOLATION: $v" -ForegroundColor Red }

if ($violations.Count -gt 0) {
    Write-Host 'meta-ci: FAIL' -ForegroundColor Red
    exit 1
}
if ($Validate -and $notices.Count -gt 0) {
    Write-Host 'meta-ci: FAIL (strict — ledger notices are errors under -Validate)' -ForegroundColor Red
    exit 1
}
Write-Host 'meta-ci: PASS — lemmas and theorems prove; enthymemata may apologize.' -ForegroundColor Green
exit 0
