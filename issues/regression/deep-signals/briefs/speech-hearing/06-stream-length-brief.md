# Slice 6 — two streams over a long sequence

**Question.** [Slice 3](03-alternating-tone-streams-brief.md) found a temperature window in which the cut graph of n alternating tones has the two streams as its components. That window asks for a separation that grows with log(n − 1), because it rests on the cut bound of S30, an upper bound on connection across all n − 1 cross links at once. Does the separation that two streams need really grow with the number of tones?

**Answer posed for proof.** It rises from two tones to three and then stays bounded. A tone leaks into the other stream only through a cross link at a tone of its own stream that it has already reached, and reaching a tone m places along the stream costs a factor per place. So the leak is at most the reach along the stream times the cross weight per tone, whatever the length of the sequence.

**Source.** The open point of slice 3's report. The argument is the coordinating session's, checked by exhaustive enumeration before posing (see the README of this folder).

**Conventions.** Those of [RandomCluster.lean](../../../../../lean/Lemmas/RandomCluster.lean) and its siblings: `Config`, `IsEdgeParameter p`, `rcProb hp q`, `Conn`, `edgeParam`, `linkValue`, `sideGraph`, and slice 3's `toneCoupling`, `evens` and `parity_components`. q ≥ 1 throughout unless a part says otherwise. Write ρ_e = `linkValue (edgeParam hp e) q`. For the tones, p_x = 1 − e^(−β·J_x) and p_s = 1 − e^(−β·J_s) are the parameters of `pe (toneCoupling n J_x J_s) β` on pairs one and two steps apart.

1. **One pair against an event that does not read it.** Let e be a pair that is not diagonal, and let B be an event that does not depend on e: a configuration is in B exactly when the configuration with e opened is. Then ρ_e·P(B) ≤ P(B and e open) ≤ p_e·P(B). This is the open-pair form of `rcProb_inter_closed_ge`, from `rcWeight_openPair_le` and `rcWeight_openPair_ge`.
2. **Open sets.** For a finite set F of pairs, none diagonal, ∏_{e ∈ F} ρ_e ≤ P(every pair of F open) ≤ ∏_{e ∈ F} p_e. This is the sibling of `rcProb_closedOn_ge`, by induction on F with part 1.
3. **First exit.** Let S be a set of vertices and u ∈ S. Write "u reaches a inside S" for reachability in ω ⊓ `sideGraph S`.
   - For every q > 0: P(u is joined to some vertex outside S) ≤ Σ_{a ∈ S} Σ_{b ∉ S} P(u reaches a inside S, and the pair {a, b} is open). An open walk from u to the outside has a first step that leaves S; before it the walk stays inside S.
   - For q ≥ 1 each term is at most P(u reaches a inside S)·p_ab, by part 1, since reaching a inside S does not read a pair with an end outside S.
   - Remark for the report: bounding every inside probability by 1 returns Σ over the cut pairs of p, the union form of S30's cut bound. The gain is the weight on each cut pair, the probability of reaching it.
4. **The tones.** On n tones with `toneCoupling`, for every tone u and every β ≥ 0:
   - u reaches a tone m places along its own stream, inside that stream, with probability at most p_s^m, because the m pairs between them must all be open (part 2; pairs of parameter zero are open with probability zero).
   - Hence P(u is joined to some tone of the other parity) ≤ 2·p_x·(1 + p_s)/(1 − p_s) = 2·(1 − e^(−β·J_x))·(2·e^(β·J_s) − 1). The bound does not contain n.
5. **A window that does not depend on n.** Let θ ∈ (0, 1), E = 1 + q·θ/(1 − θ), so that `linkThreshold q θ` = log E, and let n ≥ 3, J_x ≥ 0, J_s > 0.
   - For every β with log E/J_s ≤ β and 2·(1 − e^(−β·J_x))·(2·e^(β·J_s) − 1) < θ, the graph `connCutGraph` joins every pair two steps apart and no pair of opposite parity, so its components are exactly the even tones and the odd tones.
   - That set of β contains log E/J_s whenever J_s/J_x > 2·(2E − 1)·log E/θ. In the stimulus: a separation s > log(2·(2E − 1)·log E/θ) gives two streams for every number of tones.
   - With slice 3, the separation needed is at most the smaller of log(n − 1) + log(log E/(−log(1 − θ))) and log(2·(2E − 1)·log E/θ).
   - Check value at q = 2, θ = 1/2: E = 3 and the constant is 20·log 3, in (21.9, 22.0). The cut bound's (n − 1)·log 3/log 2 passes it between 14 and 15 tones.
6. **It does rise at first.**
   - Two tones: P(joined) = ρ(p_x, q), by `rcProb_one_edge`.
   - Three or more: for tones i, i + 1, i + 2, P(i joined to i + 1) ≥ ρ_x + (1 − p_x)·ρ_s·ρ_x, with ρ_x = ρ(p_x, q) and ρ_s = ρ(p_s, q). The direct pair is open, or it is closed while the two pairs through i + 2 are open; use part 1 for the closed pair and part 2 for the open ones.
   - So for 0 < p_x, p_s the connection across the streams is strictly larger with three tones than with two.

**Acceptance.** Parts 1 to 3 proved on any finite vertex type, with part 3's first bullet for every q > 0. Parts 4 to 6 proved for every n ≥ 3, with the check value as an interval. Read each hypothesis set for satisfiability and give an instance; slice 3's four-tone witness law serves. Check the trivial cases: at p_x = 0 the leak bound is 0 and the streams are never joined; at S the whole vertex set part 3's sum is empty; at F empty part 2 reads 1 ≤ 1 ≤ 1.

**For the report.** Say plainly what this settles and what it leaves. It settles that the separation needed stays bounded in the number of tones, so in this model streams remain apart over long sequences without couplings that decay with age. It leaves the constant: at q = 2, θ = 1/2 and ratio 22 the enumerated connection across streams of eight tones is below 0.07, far under θ, so the bound is far from sharp.

**Suggested modules.** Parts 1 to 3 beside [RandomClusterCut.lean](../../../../../lean/Lemmas/RandomClusterCut.lean), for example `RandomClusterExit.lean`. Parts 4 to 6 in or beside [AlternatingToneStreams.lean](../../../../../lean/Enthymemata/TimeFrequency/AlternatingToneStreams.lean).

**For a later brief.** The connection across streams is nondecreasing in n and so has a limit; this needs monotonicity of the law in its parameters for q ≥ 1, for which Mathlib's `fkg` is the likely tool. A lower bound that matches part 4 up to a constant, which would fix the true threshold. Couplings at every range, where the exit sum runs over all odd distances. The first-exit bound for other groups: a harmonic stack, a co-modulated band.

## Report (Lean chip, 2026-11-25)

**Status: proved.** Every part is proved without `sorry`. Parts 1 to 3 hold on any finite vertex type, with part 3's first bullet for every q > 0. Parts 4 to 6 hold for every number of tones, n ≥ 3 included, and the check value is proved as an interval. No statement failed as posed. Two things go slightly beyond the brief:
- The slice 3 branch of part 5's third bullet is proved for every n ≥ 3, through new bounds J_x ≤ W ≤ (n − 1)·J_x on the even tones' cut weight. Slice 3 had W only at n = 3, 4 and 6.
- Parts 4 and 5 need no lower bound on n.

**Modules.**
- `Lemmas/RandomClusterExit.lean`, parts 1 to 3, beside RandomClusterCut and in the Lemmas barrel. It imports only `Lemmas.RandomClusterCut`.
- `Enthymemata/TimeFrequency/StreamLength.lean`, parts 4 to 6, beside AlternatingToneStreams and in the TimeFrequency barrel.
- Both end with a `#print axioms` line for every theorem.

**Checks.**
- `lake build Lemmas Enthymemata.TimeFrequency` succeeds (3861 jobs). The two new modules give 0 warnings. The build shows one warning elsewhere, a long line in `Lemmas/Spline.lean`, last committed in 9cf612b9 and not touched here.
- Meta-CI passes. It marks StreamLength `PROOF-CLOSED`, and RandomClusterExit passes the verified-stage checks: no sorry, no axiom, no import from Enthymemata.

**Axioms, as printed.** All 51 declarations were printed with `#print axioms`. None uses `sorryAx` or any axiom outside the standard three.
- **2 print that they depend on no axioms:**
  - RandomClusterExit: `Leaves`.
  - StreamLength: `places`.
- **49 print `[propext, Classical.choice, Quot.sound]`:**
  - RandomClusterExit: `rcProb_inter_open_bounds`, `OpenOn`, `openOn_openPair_iff`, `linkValue_nonneg`, `rcProb_openOn_bounds`, `rcProb_openOn_empty`, `ReachIn`, `exists_exit`, `rcProb_le_sum`, `rcProb_leaves_le`, `openPair_inf_sideGraph`, `rcProb_reachIn_adj_le`, `rcProb_leaves_le_exit`, `rcProb_leaves_le_cut`, `exit_sum_univ`, `rcProb_leaves_witness`, `param_ne_zero_of_adj`, `rcProb_le_of_weight`, `rcProb_union_of_disjoint`.
  - StreamLength: `tones_isEdgeParameter`, `pe_tone_one`, `pe_tone_two`, `tone_near_of_pe_ne_zero`, `stream`, `mem_stream`, `stream_eq`, `rcProb_reach_le`, `rcProb_reach_le_places`, `sum_ite_le_of_unique`, `sum_cross_le`, `sum_places_le`, `rcProb_leak_le`, `rcProb_leak_zero`, `conn_subset_leaves`, `window_streams`, `window_components`, `streams_at_threshold`, `streams_of_separation`, `cutWeight_evens_le`, `cutWeight_evens_ge`, `streams_of_separation_min`, `log_three_bounds`, `check_values`, `long_sequence_witness`, `two_tones`, `three_tones_lower`, `linkValue_pos`, `connection_rises`, `connection_rises_witness`.

**Instances for the hypothesis sets.**
- **Parts 1 to 3.** `rcProb_leaves_witness`: on two vertices with S = {0} and q = 1, the first-exit bound reads P(0 leaves S) ≤ p₀₁.
- **Trivial cases.**
  - `rcProb_openOn_empty`: at F empty the bounds of part 2 read 1 ≤ 1 ≤ 1.
  - `exit_sum_univ`: at S the whole vertex set the exit sum is empty.
  - `rcProb_leak_zero`: at J_x = 0, so p_x = 0, the leak is exactly 0 and the streams are never joined.
- **Part 4.** The hypotheses J_x, J_s, β ≥ 0 and q ≥ 1 hold at slice 3's four-tone law, J_x = 1, J_s = 8, β = log 3/8, q = 2.
- **Part 5.** `long_sequence_witness`: at q = 2, θ = 1/2, J_x = 1, J_s = 22 and β = log 3/22, the components of the cut graph are the even and the odd tones, for every number of tones. The ratio 22 clears 20·log 3 < 22 (`check_values`).
- **Part 6.** `connection_rises_witness`: slice 3's four-tone law. Tones 0 and 1 of four are joined strictly more often than two tones alone.

**Results by part.**
- **Part 1.** `rcProb_inter_open_bounds`: ρ_e·P(B) ≤ P(B ∩ {e open}) ≤ p_e·P(B), for q ≥ 1 and B not reading e.
- **Part 2.**
  - `OpenOn F`: the event that every pair of F is open.
  - `openOn_openPair_iff`: it does not read pairs outside F.
  - `rcProb_openOn_bounds`: ∏ ρ_e ≤ P(OpenOn F) ≤ ∏ p_e.
- **Part 3.**
  - `ReachIn S u a`: reachability in ω ⊓ `sideGraph S`. `Leaves S u`: u is joined to a vertex outside S.
  - `exists_exit`: the first exit along a walk.
  - `rcProb_le_sum`: the union bound.
  - `rcProb_leaves_le`: the first bullet, for every q > 0.
  - `openPair_inf_sideGraph`: opening a pair with an end outside S leaves ω ⊓ `sideGraph S` unchanged.
  - `rcProb_reachIn_adj_le`: each exit term, q ≥ 1.
  - `rcProb_leaves_le_exit`: the second bullet.
  - `rcProb_leaves_le_cut`: the remark, the union form of the cut bound.
  - Helpers:
    - `param_ne_zero_of_adj`: a configuration of positive weight opens only pairs of positive parameter.
    - `rcProb_le_of_weight`: events compared on configurations of positive weight.
    - `rcProb_union_of_disjoint`: disjoint events add.
- **Part 4.**
  - `stream u`: the tones of u's parity.
  - `rcProb_reach_le`: reaching y = x + 2m inside the stream has probability ≤ p_s^m.
  - `rcProb_reach_le_places`: the same in either direction.
  - `sum_cross_le`: a tone has at most two cross partners, each of parameter p_x.
  - `sum_places_le`: Σ_{a ∈ stream} r^(places) ≤ (1 + r)/(1 − r).
  - `rcProb_leak_le`: P(u joined to the other parity) ≤ 2·(1 − e^(−βJ_x))·(2e^(βJ_s) − 1).
- **Part 5.**
  - `window_streams` and `window_components`: the first bullet.
  - `streams_at_threshold`: the second bullet at β = log E/J_s.
  - `streams_of_separation`: the stimulus form.
  - `cutWeight_evens_le` and `cutWeight_evens_ge`: J_x ≤ W ≤ (n − 1)·J_x.
  - `streams_of_separation_min`: the third bullet.
  - `log_three_bounds` and `check_values`: the check value.
- **Part 6.** `two_tones`, `three_tones_lower`, `connection_rises`.

**Changes from the posed form.**
1. Part 1 assumes invariance only on configurations where e is closed. This weakens the hypothesis, so the result is stronger. The pair is written as {x, y} with x ≠ y.
2. Part 3 takes the group S as a `Finset`, so the sums run over S and its complement. The leak event is `Leaves S u`, "joined to some vertex outside S".
3. Part 4's first bullet is proved for any two tones of one stream at distance 2m, in either direction. The proof goes through first exit, not through the open set of part 2: reaching y = x + 2(m + 1) inside the stream forces, on configurations of positive weight, reaching y − 2 inside the stream truncated at y − 2, together with the pair {y − 2, y} open.
4. Parts 4 and 5 hold for every n. The hypothesis n ≥ 3 is used only where slice 3's window enters, in `streams_of_separation_min`.
5. Part 5's third bullet is the combination. A separation above the smaller of the two quantities gives some β with two streams. The slice 3 quantity uses c = n − 1 with the new bound W ≤ (n − 1)·J_x.
6. The check value is proved as 21.9 < 20·log 3 < 22, from 23/21 < log 3 < 11/10. The crossing reads: (14 − 1)·log 3/log 2 < 20·log 3 < (15 − 1)·log 3/log 2.
7. Part 6's three-tone bound is stated for any tones i, j = i + 1, k = i + 2 of an n-tone sequence. "Strictly larger" is stated against the two-tone law with the same J_x, J_s and β, for J_x, J_s, β > 0.

**What this settles.**
- The separation that two streams need stays bounded in the number of tones. At β = log E/J_s every sequence splits into its two streams once J_s/J_x > 2(2E − 1)·log E/θ. In the stimulus, that is a separation above log(2(2E − 1)·log E/θ). At q = 2, θ = 1/2 the ratio constant is 20·log 3 ≈ 21.97, so the separation needed is at most log(20·log 3) ≈ 3.09. Slice 3's cut-bound route asks for a separation that grows like log(n − 1), and it is the smaller of the two up to 14 tones. So in this model streams stay apart over long sequences without couplings that decay with age.
- The leak bound 2·(1 − e^(−βJ_x))·(2e^(βJ_s) − 1) holds for every tone and every n. At p_x = 0 the streams are never joined.
- The separation does rise at first: three tones connect across the streams strictly more than two.
- The first-exit bound holds on any finite graph, for every q > 0 before the conditioning step and for q ≥ 1 after it. Each cut pair is weighted by the probability of reaching it from inside, and bounding that probability by 1 gives back the union form of the cut bound.

**What it leaves.**
- The constant. The enumerated connection across the streams at q = 2, θ = 1/2 and ratio 22 is below 0.07 on eight tones, far under θ, so the bound is far from sharp.
- The limit of the connection as n grows, which needs monotonicity of the law in its parameters.
- A matching lower bound.
- Couplings at every range.

**Methods.**

*One pair, open sets (parts 1 and 2).*
- The configurations pair off as ω, with {x, y} closed, against ω + {x, y}. On B both or neither are present, and B ∩ {open} keeps only ω + {x, y}.
- The open-pair inequalities of the opening module, for q ≥ 1, bracket the weight ratio W(ω + xy)/W(ω):
  - (1 − p)·W(ω + xy) ≤ p·W(ω), which gives the upper bound p_xy·P(B);
  - p·W(ω) ≤ q(1 − p)·W(ω + xy), which with ρ = p/(p + q(1 − p)) gives the lower bound ρ·P(B).
- Part 2 is induction on F. OpenOn(F ∪ {e}) = OpenOn F ∩ {e open}, OpenOn F does not read e, and both bounds multiply by nonnegative factors.

*First exit (part 3).*
- Induct on an open walk from u ∈ S to some b ∉ S, carrying the invariant that u reaches the current vertex v ∈ S inside S. At each step, either the next vertex is in S and the inside walk extends, or the step {v, next} is the exit.
- The union bound over S × Sᶜ is pointwise on the nonnegative masses.
- For q ≥ 1, opening a pair {a, b} with b ∉ S leaves ω ⊓ `sideGraph S` unchanged, so reaching a inside S does not read the pair. Part 1's upper bound then applies to each term.

*Reach along a stream (part 4).*
- A configuration of positive weight opens only pairs of positive parameter, since an open pair of parameter 0 puts a factor 0 in the weight. On the tones those are pairs one or two steps apart, and two steps within a stream.
- Induct on m. Apply the first exit to the walk inside the stream from x to y = x + 2(m + 1), with T the stream truncated at x + 2m. The exit pair {a, b} has b ∉ T in the stream and positive parameter, so a = x + 2m and b = y.
- So the event lies, up to configurations of weight 0, in "x reaches x + 2m inside T, and {x + 2m, y} open". Part 3's per-term bound gives a factor p_s.
- Reaching inside T implies reaching inside the stream, which closes the induction. The other direction follows by symmetry of reachability.

*The leak (part 4).*
- Part 3 with S = the stream of u.
- The cross pairs from a stream tone a have parameter p_x at a ± 1 and 0 otherwise. Two steps would keep the parity. So Σ_b p_ab ≤ 2p_x, by counting the at most one b with b = a + 1 and the one with b + 1 = a.
- The reach probabilities sum to at most Σ_{m ≥ 0} p_s^m + Σ_{m ≥ 1} p_s^m = (1 + p_s)/(1 − p_s):
  - the places a ↦ (a − u)/2 and a ↦ (u − a)/2 are injective on the two sides of u;
  - `geom_sum_Ico_le_of_lt_one` bounds each side.
- With p_s = 1 − e^(−βJ_s), (1 + p_s)/(1 − p_s) = 2e^(βJ_s) − 1.

*The window (part 5).*
- Pairs two apart: ρ(p_s, q) ≤ P(connect) by the opening module, and ρ = `tempLink`(βJ_s) ≥ θ exactly when βJ_s ≥ log E.
- Pairs of opposite parity: Conn ⊆ Leaves, and the leak bound is below θ.
- `parity_components` of slice 3 turns these into the components.
- At β = log E/J_s: e^(βJ_s) = E, and 1 − e^(−βJ_x) ≤ βJ_x by `add_one_le_exp`. So the leak bound is at most 2(2E − 1)·log E·J_x/J_s.
- Stimulus form: `same_div_cross` turns J_s/J_x into e^s.
- Slice 3 combination:
  - The cut pairs of the even tones have coupling J_x if neighbours and 0 otherwise, two steps keeping the parity.
  - Neighbouring pairs inject into {0, …, n − 2} through their smaller end, so W ≤ (n − 1)·J_x.
  - The pair {0, 1} gives W ≥ J_x.
  - slice 3's `window_nonempty_iff_separation` with c = n − 1 gives a β below −log(1 − θ)/((n − 1)·J_x) ≤ −log(1 − θ)/W, and `streams_of_window` applies.

*Check value.*
- 3^21 > e^23, from e < 2.7182818286: 2.7182818286^23 ≈ 9.745·10⁹ < 1.046·10¹⁰ = 3^21. And e^11 > 3^10, from e > 2.7182818283: 2.7182818283^11 ≈ 59874 > 59049.
- Hence 23/21 < log 3 < 11/10 and 21.9 < 20·log 3 < 22.
- The crossing of the cut bound reduces to 13 < 20·log 2 < 14, from Mathlib's nine-digit bounds on log 2.

*The rise (part 6).*
- Two tones: Grimmett's one-edge formula `rcProb_one_edge`.
- Three or more:
  - The event {i–j open} is disjoint from {i–j closed, i–k and j–k open}, and their union lies in the connection.
  - The first has probability at least ρ_x, by the opening module.
  - The second has probability at least (1 − p_x)·P(i–k, j–k open) ≥ (1 − p_x)·ρ_s·ρ_x, by the closed-pair inequality of S30 and part 2.
- Strictness follows from 0 < p_x, p_s < 1.
