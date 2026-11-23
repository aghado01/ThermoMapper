# Slice 3 — when synthetic latent coverage transfers to real audio

**Question.** Ground truth for the latent Z is available in simulation. What assumption on real audio permits a set calibrated with those labels to cover real Z? Use a latent with the same definition in both domains. A relative sign across a gap is one example. Choose a single deployment unit as in [slice 1](01-conversation-band-brief.md) and let X contain the observations available for that unit.

1. **Change of law.** Write the synthetic joint law as Pₓ(dx) K(x,dz) and the real joint law as Qₓ(dx) K(x,dz), with a common conditional law K. Assume Qₓ is absolutely continuous with respect to Pₓ and give its true nonnegative density w, integrating to one under Pₓ. Prove the joint change-of-measure formula E_real[f(X,Z)] = E_synthetic[w(X) f(X,Z)] for bounded measurable f. Finite sums give an exact control case.
2. **Weighted coverage.** Given a fixed fit, take G independent synthetic calibration pairs and an independent real test pair. Express their pooled law as the product of G+1 synthetic laws tilted by the test coordinate's w(X). Average over candidate positions and apply `coverage_weighted` to the equivariant conformity scores. Include the test candidate's weight in the normalization, allow ties and zero calibration weights, and prove the denominator is positive almost surely under the target experiment. Conclude target miscoverage at most α for Z. The weighting unit is the entire ranked object.
3. **Counterexample with no input shift.** Reuse the collision from [slice 2](02-ambiguity-and-set-size-brief.md). Give all source mass to (1,0,1) and all target mass to (1,0,−1). Use the short views for X and the relative sign for Z. Prove the input laws coincide and the singleton {+1} covers with probability one in the source and zero in the target. The input weights are identically one. This isolates failure of the conditional-latent-law premise even when the input density ratio is known perfectly.

**Acceptance.** Verify the joint tilt, the weighted coverage corollary and the failed transfer under equal input laws. Distinguish exact weighting from any empirical ratio estimate, and keep the common conditional law explicit in the public theorem. It is an assumption about the simulator and deployment population.

[Weighted rank theorem](../../../../../lean/Enthymemata/ConformalValidity.lean) · [Runtime weight contract](../../../../../src/maths/regression/conformal/WeightedConformal.cs) · [Conformal Prediction Under Covariate Shift](https://arxiv.org/abs/1904.06019v3)

## Report (Lean chip, 2026-11-23)

All three parts are proved without `sorry`, each with a witness. No posing was false.

**Module.** `lean/Enthymemata/TimeFrequency/LatentTransport.lean`, namespace `TimeFrequency.ConformalAudio`. It imports:
- `ConversationBand` (slice 1), for the averaging lift;
- `AmbiguitySetSize` (slice 2), for the colliding waveforms and their short views;
- Mathlib's measure composition-product, for `⊗ₘ`;
- `ConformalValidity`, through slice 1, for `coverage_weighted` and `weightLe`.

The TimeFrequency barrel imports it.

**Checks.** All 10 results print `[propext, Classical.choice, Quot.sound]`. The module builds with 0 warnings, and meta-CI marks it `PROOF-CLOSED`.

### Per part
- **The unit.** The ranked object is the whole unit: its observations X and its latent Z. The weight w(X) attaches to the unit.
- **Part 1, the change of law.**
  - `compProd_tilt`: (ρ·Pₓ) ⊗ K = (Pₓ ⊗ K) tilted by ρ(x), for any measurable ρ ≥ 0, any s-finite Pₓ and any s-finite kernel K.
  - `change_of_law`: if the real input law is Qₓ = w·Pₓ with w the true density, and the conditional law K is common to both, then E_real[f(X, Z)] = E_synthetic[w(X)·f(X, Z)] for every f.
  - Both sides use the Bochner convention, so the identity also holds when f is not integrable. Bounded measurable f are a special case.
  - Absolute continuity of Qₓ with respect to Pₓ is encoded by giving Qₓ as w·Pₓ. Since Qₓ is a probability law, w integrates to one under Pₓ.
  - `change_of_law_finite`: the finite-sum control, Σₓ w(x)p(x) Σ_z k(x, z) f(x, z) = Σₓ p(x) Σ_z k(x, z) w(x) f(x, z).
- **Part 2, weighted coverage on the target.**
  - `pooled_tilt`: with independent units, synthetic everywhere except the test coordinate t, which is real, the pooled law is the product of G + 1 synthetic laws tilted by the test unit's weight ρ(z_t).
  - `refuses` is the weighted rule's refusal event. The normalized weight of the units scoring at most the test unit, itself included, is at most α. The weights are w(zⱼ)/Σᵢ w(zᵢ), with the test candidate's weight in the total.
  - `weighted_target_coverage` takes any equivariant conformity score (a fixed fit is part of the score) and a measurable refusal event. The weighted rule then refuses the real test unit with probability at most α under the target experiment.
  - Ties count for the test unit, and zero weights are allowed.
  - `denominator_pos_ae`: the normalizing total is positive almost surely under the target experiment.
  - `latent_transfer_coverage` is the public form, with Pₓ, Qₓ, the common kernel K and the true density w all explicit. The units are Pₓ ⊗ K and the test unit is Qₓ ⊗ K. The target miscoverage of the latent's set is at most α.
  - The weight is the exact density. An estimated ratio ŵ is outside this theorem, and its error enters the coverage separately.
  - `transfer_witness` takes a fair synthetic input and the weight 2 on `true` and 0 on `false`, so a zero weight is included. The real input law w·Pₓ is then a probability law, always `true`. With two units and a score reading the latent, every premise holds for any Markov kernel K.
- **Part 3, equal input laws, different latent laws.**
  - `equal_inputs_fail` puts all source mass on (1, 0, 1) and all target mass on (1, 0, −1). X is slice 2's short view and Z is the relative sign x₀·x₂.
  - The input laws coincide, so the input weight is identically one.
  - The singleton {+1} covers Z with probability one in the source and zero in the target.
  - `no_common_kernel`: no conditional law K reproduces both joint laws from the common input law. The failure is in the common-conditional premise. The input density ratio is known exactly, and it is 1.
- **Scope.** The common conditional law is an assumption about the simulator and the deployment population, and the theorem keeps it explicit. Part 3 shows it is not implied by matching input laws.
- **Trivial cases.**
  - At α = 0, the test unit's own normalized weight is positive almost surely, so it is never refused, consistent with the bound 0.
  - At α ≥ 1, every unit is refused and the bound is vacuous.
  - With w ≡ 1 and Qₓ = Pₓ, the rule is CB-1 at k = ⌊α|C|⌋ (`Conformal.weighted_eq_cb1`).

### Methods

**The tilt.**
- For a measurable set s, both sides are integrals over x.
- On the left: ∫ K(x, sₓ) d(ρ·Pₓ) = ∫ ρ(x) K(x, sₓ) dPₓ.
- On the right: ∫∫ 1_s(x, z) ρ(x) K(x, dz) Pₓ(dx), and the inner integral is ρ(x) K(x, sₓ).
- The expectation identity is the integral against a density, `integral_withDensity_eq_integral_smul`.

**The pooled law.**
- On a box ∏ sⱼ, the tilted product restricted to the box is the product of the restricted laws.
- Its push-forward to coordinate t is (∏_{j≠t} P(sⱼ))·P|_{s_t}.
- Integrating ρ against it gives (∏_{j≠t} P(sⱼ))·(ρ·P)(s_t), which is the product law of the mixed coordinates evaluated on the box.

**Coverage.**
- Under the target law, P(refuse) = ∫ w(z_t)·1{z refused} dP^{⊗(G+1)}.
- `Conformal.coverage_weighted` holds at every data set. Over the orderings, the refused test candidate's weights total at most α times the weights of all candidates: Σ_σ w(z_{σt})·1{refused at z∘σ} ≤ α·Σ_σ w(z_{σt}). Its proof uses the weighted quantile lemma: the refused units carry normalized weight at most α.
- Slice 1's lift in its two-function form, with P^{⊗(G+1)} invariant under permutations, turns that inequality into ∫ w(z_t)·1{refused} ≤ α·∫ w(z_t) = α.
- The last step uses ∫ w dP = 1.
- The total of the normalized weights is unchanged by reordering.
- Integrability comes from w ∈ L¹(P). w can be unbounded, which is why the lift is stated for integrable functions.

**The denominator.** Under the target law, w(z_t) = 0 has probability ∫_{w=0} w dP = 0, and Σᵢ w(zᵢ) ≥ w(z_t).

**Part 3.**
- Both short views equal slice 2's common short view.
- The relative sign is 1·1 = 1 in the source and 1·(−1) = −1 in the target.
- A common K would make the two joint laws equal, but they give {Z = 1} the masses 1 and 0.
