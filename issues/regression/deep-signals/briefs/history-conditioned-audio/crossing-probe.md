# Masked crossing probe

Prespecified settings are 64 samples per block, unit harmonic amplitude, $c=u=v=ρ=η=m=1$, diffusion time $1/4$, and a gap of two block periods from the final history block to the crossing. Score the signed 18-minus-14 band contrast only after predicting from blocks −3 through 0. Check both orientations, intact and misleading histories of equal energy, and removal of both historical harmonics. The rectangular DFT uses a fixed absolute power tie tolerance of $10^{-12}$ for floating-point roundoff. The Lean rule uses exact real comparisons. The matrix probe independently computes 18 Taylor terms beyond the identity and directly solves the two-anchor system. Gates in the executable check bin choices, waveform controls, the certified GP interval and both orderings of paired losses. There is no sampling or fitted parameter.

From the repository root, extract the Python block below to `artifacts/history-conditioned-audio/crossing_probe.py` and run it with the project Python. Standard output is a JSON receipt. The following PowerShell command reproduces both artifacts.

```powershell
$dir = 'artifacts/history-conditioned-audio'
[void][IO.Directory]::CreateDirectory((Join-Path (Get-Location) $dir))
$doc = Get-Content -Raw -LiteralPath 'issues/regression/deep-signals/briefs/history-conditioned-audio/crossing-probe.md'
$code = [regex]::Match($doc, '(?ms)^\x60{3}python\r?\n(.*?)^\x60{3}').Groups[1].Value
Set-Content -LiteralPath "$dir/crossing_probe.py" -Value $code -Encoding utf8
$runtime = "$env:PORTABLE_ROOT/PyenvPython/pyenv-win/versions/3.12.6/python.exe"
if (-not (Test-Path -LiteralPath "$dir/.venv/Scripts/python.exe")) {
    & $runtime -m venv --without-pip "$dir/.venv"
    if ($LASTEXITCODE -ne 0) { throw 'Could not create probe environment' }
}
& "$dir/.venv/Scripts/python.exe" "$dir/crossing_probe.py" > "$dir/receipt.json"
if ($LASTEXITCODE -ne 0) { throw 'Crossing probe failed' }
```

```python
from cmath import exp
from math import cos, isclose, pi
import json

N, GAMMA = 64, 1.0
C, U, V, RHO, ETA, TAU = 1., 1., 1., 1., 1., .25
TOL = 1e-12

def tone(k, n):
    return cos(2*pi*k*n/N)

def block(j, sign, harmonic=True):
    return tuple(tone(8+j, n) + tone(8-j, n) +
                 (GAMMA*tone(2*(8+sign*j), n) if harmonic and j != -1 else 0.)
                 for n in range(N))

def power(x, k):
    return abs(2*sum(v*exp(-2j*pi*k*n/N) for n,v in enumerate(x))/N)**2

def winner(x, lo, hi):
    a, b = power(x, lo), power(x, hi)
    return None if abs(a-b) <= TOL else (lo if a>b else hi)

def graph(available):
    old, prev, before, now = available
    a, b = winner(old,10,22), winner(prev,12,20)
    if (a is None or b is None or b+2*(b-a) != 16 or
        min(power(before,7),power(before,9),power(now,8)) <= TOL):
        return None
    slope = (b-a)/2
    return next((8-k for k in (7,9) if 8-k == slope), None)

def multiply(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

def predictions(edge):
    extra = RHO*U*V/(U+V)
    p, n = C+(extra if edge == 1 else 0), C+(extra if edge == -1 else 0)
    lap = [[p+n,-p,-n],[-p,p,0],[-n,0,n]]
    term = [[float(i==j) for j in range(3)] for i in range(3)]
    kernel = [row[:] for row in term]
    for degree in range(1,19):
        term = [[-TAU*x/degree for x in row] for row in multiply(term,lap)]
        kernel = [[x+y for x,y in zip(row,update)] for row,update in zip(kernel,term)]
    a, b, d = kernel[1][1]+ETA, kernel[1][2], kernel[2][2]+ETA
    gp = (kernel[0][1]*(d+b)-kernel[0][2]*(a+b))/(a*d-b*b)
    return (p-n)/(p+n), gp

def check(x, y):
    assert isclose(x,y,rel_tol=0,abs_tol=TOL), (x,y)

rows = []
for s in (1,-1):
    for control, r, intact in (("intact",s,True),("misleading",-s,True),("erased",s,False)):
        observed = (block(-3,r,intact),block(-2,r,intact),block(-1,r),block(0,r))
        assert observed[2:] == (block(-1,-r),block(0,-r))
        for j,x in zip((-3,-2),observed):
            check(sum(t*t for t in x)/N, 1+intact*GAMMA**2/2)
            check(power(x,8+j),1)
            check(power(x,8-j),1)
        edge = graph(observed)
        assert edge == (r if intact else None)
        harmonic, heat = predictions(edge)
        check(harmonic, (edge or 0)/5)
        if edge:
            assert .0436 < edge*heat < .0438
        else:
            check(heat,0)
        future = block(1,s)
        y = (power(future,18)-power(future,14))/GAMMA**2
        check(y,s)
        rows.append(dict(target=y, control=control, historical_bins=[
            winner(observed[0],10,22),winner(observed[1],12,20)], edge=edge,
            harmonic=harmonic, gp=heat, harmonic_gain=y*y-(y-harmonic)**2,
            gp_gain=y*y-(y-heat)**2))

gains = {}
for p in (1.,13/25):
    gains[p] = {head: sum(row[head+"_gain"]*(p if row["control"]=="intact" else 1-p)/2
                          for row in rows if row["control"]!="erased") for head in ("harmonic","gp")}
check(gains[1.]["harmonic"],9/25)
check(gains[13/25]["harmonic"],-3/125)
assert 0 < gains[1.]["gp"] < gains[1.]["harmonic"]
assert gains[13/25]["harmonic"] < 0 < gains[13/25]["gp"]
print(json.dumps(dict(masked_block=1,history=[-3,-2],present=[-1,0],
                      rows=rows,population_gains=gains),indent=2))
```
