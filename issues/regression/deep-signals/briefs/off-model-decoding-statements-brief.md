# Off-model decoding statements: a Lean brief

Date: 2026-11-22. Status: **posed at the user's request on 2026-11-22** ("then pose corrected chapter 2 lemma and the sign-bit identity posed as a small Lean briefs and send them to lean chip's queue"). Drafted by the coordinating session. Sibling posed with it: [one-bit innovation statements](one-bit-innovation-statements-brief.md). Both queue behind S23–S33.

## Why

`residual_error` in `MeasuredStability` bounds how far apart two members of a model C can be when both explain one observation, from the lower constant of the measurement map on C. Every signal we meet lies off any model we write down. Blumensath's chapter in Carmi 2014 (chapter 2, Lemma 3) gives the off-model version of that bound. As printed it is false: its proof reuses a step that holds only when the signal is in the model. The corrected bound holds, and it carries the point the chapter set out to make: the price of model error is its image under the measurement map, and the map's constants on the model say nothing about that image.

The user's rule for source errata applies (2026-11-22: "if we correct them, we can port. what matters is the correct results if they are relevant"). This brief ports the corrected lemma.

The correction, the counterexample and the two sharpness statements are the coordinating session's. A seeded random check (120,166 instances with nonlinear maps and slack) found no violation of the corrected bound, and the witnesses below are exact rational arithmetic. Nothing is formal. A statement found false as posed is a result: record the counterexample and the corrected form.

## Sources

- **The harness's rules:** [lean/README.md](../../../../lean/README.md).
- **The module this extends.** Write in its symbols.
  - [lean/Enthymemata/TimeFrequency/MeasuredStability.lean](../../../../lean/Enthymemata/TimeFrequency/MeasuredStability.lean): `residual_error`, `ratios`, `lowerConstant`.
  - [lean/Enthymemata/TimeFrequency/WeightedSignCut.lean](../../../../lean/Enthymemata/TimeFrequency/WeightedSignCut.lean): `l2` and `distance`, where `distance x y = min (l2 (x - y)) (l2 (x + y))`. Signals are compared up to a global sign.
- **Carmi 2014,** `D:\aghado01\bibliotecha\codices\Carmi2014\carmi_ch02_the_geometry_of_compressed_sensing.md`:
  - §2.3.1.4: the lower-constant condition (2.16) and Lemma 2 with (2.17), the in-model bound that `residual_error` already covers.
  - §2.3.1.5, lines 378–390: Lemma 3 with (2.18), the statement corrected here. The faulty step bounds ‖y − y_S‖ by ‖e‖. Off the model the nearest-point property gives only ‖y − y_S‖ ≤ ‖y − Φ(x_S)‖, which is ‖e + Φ(x) − Φ(x_S)‖.

## The statement

Numbering continues from S33. The posing is the coordinating session's. Sharpen hypotheses and conventions as Lean requires, and say what changed.

**Conventions.** As in `residual_error`: M maps signals to measurements, C is a set of signals, and k > 0 satisfies k·`distance` x y ≤ `l2` (M x − M y) for all x and y in C. In addition:

- x is any signal, in C or not;
- c is any member of C;
- z is an observation with `l2` (M x − z) ≤ η;
- x̃ is a member of C that fits z within δ ≥ 0 of c's fit: `l2` (M x̃ − z) ≤ `l2` (M c − z) + δ. A decoder that returns a member whose image is nearest to z has δ = 0 against every c.

**S34. Decoding a signal that lies off the model.**
- *The triangle inequality for `distance`,* if the module lacks it: `distance` x y ≤ `distance` x w + `distance` w y.
- *The bound.* `distance` x x̃ ≤ `distance` x c + (2·(η + `l2` (M x − M c)) + δ)/k.
  - It holds for every c in C, so the model error enters through the smallest value over C of `distance` x c + (2/k)·`l2` (M x − M c).
  - With x in C, c = x and δ = 0 it is `residual_error`'s 2η/k.
- *With a constant for M off the model.* If also `l2` (M x − M c) ≤ K·`distance` x c, then `distance` x x̃ ≤ (1 + 2K/k)·`distance` x c + (2η + δ)/k. The ratio K/k multiplies the model error, and K is a property of M at x, outside C.
- *The printed bound fails.* The printed form has (1/k)·`l2` (M x − M c) where the corrected form has (2/k)·`l2` (M x − M c), with c a member nearest to x and δ = 0. A witness on two samples and one measurement:
  - C = {(0, 0), (1, 0)} and M (u, v) = u + 9·v, so k = 1 serves.
  - x = (0, 3/50), z = M x = 27/50 and η = 0.
  - The member nearest to x is c = (0, 0), at distance 3/50.
  - The member whose image is nearest to z is x̃ = (1, 0), since |27/50 − 1| < |27/50 − 0|.
  - Then `distance` x x̃ = √(2509/2500) ≥ 1. The printed bound is 27/50 + 3/50 = 3/5. The corrected bound is 57/50.
- *The constant 2 is the best one.* For every κ < 2 there is an instance with η = δ = 0, c nearest to x and x̃ a nearest-image member, in which `distance` x x̃ > `distance` x c + (κ/k)·`l2` (M x − M c). For 0 ≤ κ < 2 a family: the same C, x = (0, t) with 0 < t < (1 − κ/2)/(κ + 1), and M (u, v) = u + ((1/2 + t)/t)·v. Then M x = 1/2 + t, the decoder returns (1, 0), and the distance is at least 1 > κ·(1/2 + t) + t.
- *The constants of M on the model do not bound the error.* For every A there are M and x, with the same C and with `l2` (M c − M c′) = `distance` c c′ on C, such that η = δ = 0 and `distance` x x̃ > A·`distance` x c for c the member nearest to x. A family: M (u, v) = u + m·v and x = (0, 27/(50·m)) with m > 27·A/50 and m ≥ 1. Then `distance` x c = 27/(50·m), M x = 27/50, x̃ = (1, 0) and the distance is at least 1.

## Scope and order

- **Order:** after S23–S33 and the two fixes already queued for S25 and S26. The six bullets are required.
- **A witness for every statement** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability; the printed-bound witness also instantiates the corrected bound (√(2509/2500) ≤ 57/50).
- **Placement.** Extend `MeasuredStability` or add a sibling that imports it, in its namespace and symbols. Read the module's obstruction results first (`no_positive_bound_on_ray`, `blind_edge`, `dc_extraction_obstruction`), and say in the report where a statement here repeats or extends one already there.
- **For a later brief:** whether the model-error terms in chapter 2's convergence theorems ((2.42)–(2.43) and (2.81)) carry the right constants, and a probabilistic form with random noise.
- **Left alone:** `src/`, `tests/`, `docs/`.

## Done

- S34 proved without `sorry`, with its witnesses, or returned with a counterexample and the corrected form proved.
- A report appended to this brief: the module, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proof concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

## Working rules

- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads, and the committed sources are the ones built: rebuild after the last edit.
- A sharpness or impossibility statement is checked against its own trivial cases before it is reported (for example a step count of zero, or unbounded starts).
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.
