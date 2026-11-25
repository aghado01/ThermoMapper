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
