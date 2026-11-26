import Enthymemata.TimeFrequency.MixtureLawRoots
import Enthymemata.TimeFrequency.MixtureLawMeasures

/-! # One channel with single talk: compound laws

When a stretch of a mixed channel carries one talker with weight `λ` and two with weight `μ`,
independently of what is said, and both talkers have law `p`, the channel has the compound law
`λ·p + μ·p ∗ p`.

* On every commutative group, `2μ ≤ λ` with `λ > 0` fixes `p`: at a point where `|p − q|` is
  largest, `λ(p − q) = −μ (p + q) ∗ (p − q)` cannot hold unless `p = q`; at `λ = 2μ` it forces
  the translates of `p − q` by the support of `p + q` to flip its sign, which the point `0` cannot
  do. On `ZMod 2` the threshold is exact.
* Completing the square turns a compound law into the square-root question for `p + λ/(2μ)·δ_0`.
  Over unique sums there is no threshold, and over two unique sums the weights are fixed too.
* A compound law with `λ + μ = 1` is a law, so the channel cannot tell whether overlap occurs.
* For laws on `E` the same holds with `2b ≤ a`, through the characteristic functions.
* Two talkers with different laws pose a factorization question, and on `ZMod 2` it has two
  different answers. -/

open AddMonoidAlgebra Finset MeasureTheory ProbabilityTheory TimeFrequency.MixtureLawRoots

open scoped AddMonoidAlgebra NNReal

namespace TimeFrequency.CompoundMixtureLaws

section Group

variable {G : Type*} [AddCommGroup G]

/-- The compound law `λ·p + μ·p ∗ p`. -/
noncomputable def compound (lam mu : ℝ) (p : ℝ[G]) : ℝ[G] := lam • p + mu • (p * p)

theorem coeff_compound (lam mu : ℝ) (p : ℝ[G]) (g : G) :
    (compound lam mu p).coeff g = lam * p.coeff g + mu * (p * p).coeff g := by
  rw [compound, coeff_add, Finsupp.add_apply, coeff_smul, coeff_smul, Finsupp.smul_apply,
    Finsupp.smul_apply, smul_eq_mul, smul_eq_mul]

theorem coeff_smul_add_smul_mul (lam mu : ℝ) (d s : ℝ[G]) (x : G) :
    (lam • d + mu • (s * d)).coeff x =
      lam * d.coeff x + mu * ∑ a ∈ s.coeff.support, s.coeff a * d.coeff (-a + x) := by
  rw [coeff_add, Finsupp.add_apply, coeff_smul, coeff_smul, Finsupp.smul_apply,
    Finsupp.smul_apply, smul_eq_mul, smul_eq_mul, coeff_mul_apply_left, Finsupp.sum]

theorem exists_max_abs (d : ℝ[G]) : ∃ x, ∀ y, |d.coeff y| ≤ |d.coeff x| := by
  rcases d.coeff.support.eq_empty_or_nonempty with h | h
  · refine ⟨0, fun y => ?_⟩
    have hy : d.coeff y = 0 := Finsupp.notMem_support_iff.1 (by rw [h]; exact Finset.notMem_empty y)
    rw [hy, abs_zero]
    exact abs_nonneg _
  · obtain ⟨x, -, hx⟩ := Finset.exists_max_image d.coeff.support (fun y => |d.coeff y|) h
    refine ⟨x, fun y => ?_⟩
    by_cases hy : y ∈ d.coeff.support
    · exact hx y hy
    · rw [Finsupp.notMem_support_iff.1 hy, abs_zero]
      exact abs_nonneg _

/-- **At a point where `|d|` is largest**: if `λ d + μ (s ∗ d) = 0` with `s ≥ 0` of mass `2`, then
`(λ − 2μ)·d(x)² ≤ 0`, and at `λ = 2μ > 0` every translate of `d` by a point of the support of `s`
takes the value `−d(x)` at `x`. -/
theorem max_point {d s : ℝ[G]} {lam mu : ℝ} (hmu : 0 ≤ mu) (hs : ∀ g, 0 ≤ s.coeff g)
    (hsm : mass s = 2) (h : lam • d + mu • (s * d) = 0) {x : G}
    (hx : ∀ y, |d.coeff y| ≤ |d.coeff x|) :
    (lam - 2 * mu) * d.coeff x ^ 2 ≤ 0 ∧
      (lam = 2 * mu → 0 < mu → ∀ a ∈ s.coeff.support, d.coeff (-a + x) = -d.coeff x) := by
  set v := d.coeff x with hv
  have heq : lam * v + mu * ∑ a ∈ s.coeff.support, s.coeff a * d.coeff (-a + x) = 0 := by
    rw [← coeff_smul_add_smul_mul, h]
    rfl
  have hsum : ∑ a ∈ s.coeff.support, s.coeff a = 2 := by
    rw [← hsm, mass_apply, Finsupp.sum]
  have hterm : ∀ a, 0 ≤ s.coeff a * (v * d.coeff (-a + x) + v ^ 2) := by
    intro a
    refine mul_nonneg (hs a) ?_
    have h1 : |v * d.coeff (-a + x)| ≤ v ^ 2 := by
      rw [abs_mul, sq, ← abs_mul_abs_self v]
      exact mul_le_mul_of_nonneg_left (hx _) (abs_nonneg _)
    linarith [neg_abs_le (v * d.coeff (-a + x))]
  have hT : ∑ a ∈ s.coeff.support, s.coeff a * (v * d.coeff (-a + x) + v ^ 2) =
      v * ∑ a ∈ s.coeff.support, s.coeff a * d.coeff (-a + x) + 2 * v ^ 2 := by
    rw [← hsum, Finset.mul_sum, Finset.sum_mul, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun a _ => by ring
  have hT0 : 0 ≤ ∑ a ∈ s.coeff.support, s.coeff a * (v * d.coeff (-a + x) + v ^ 2) :=
    Finset.sum_nonneg fun a _ => hterm a
  have hmv : mu * (v * ∑ a ∈ s.coeff.support, s.coeff a * d.coeff (-a + x)) = -(lam * v ^ 2) := by
    linear_combination v * heq
  refine ⟨?_, fun hl hmu0 a ha => ?_⟩
  · nlinarith [mul_nonneg hmu hT0]
  · have hzero : ∑ a ∈ s.coeff.support, s.coeff a * (v * d.coeff (-a + x) + v ^ 2) = 0 := by
      have : mu * (v * ∑ a ∈ s.coeff.support, s.coeff a * d.coeff (-a + x) + 2 * v ^ 2) = 0 := by
        rw [mul_add, hmv, hl]; ring
      rw [hT]
      exact (mul_eq_zero.1 this).resolve_left hmu0.ne'
    have h1 := (Finset.sum_eq_zero_iff_of_nonneg fun a _ => hterm a).1 hzero a ha
    have h2 : v * (d.coeff (-a + x) + v) = 0 := by
      have := (mul_eq_zero.1 h1).resolve_left (Finsupp.mem_support_iff.1 ha)
      linear_combination this
    rcases mul_eq_zero.1 h2 with h3 | h3
    · have := hx (-a + x)
      rw [h3, abs_zero] at this
      rw [h3, neg_zero]
      exact abs_nonpos_iff.1 this
    · linear_combination h3

/-- **The key step**: `λ d + μ (s ∗ d) = 0` with `0 ≤ 2μ ≤ λ`, `λ > 0`, `s ≥ 0` of mass `2` and the
support of `d` inside that of `s` forces `d = 0`. -/
theorem eq_zero_of_smul_add_smul_mul {d s : ℝ[G]} {lam mu : ℝ} (hmu : 0 ≤ mu)
    (hlam : 2 * mu ≤ lam) (hlam0 : 0 < lam) (hs : ∀ g, 0 ≤ s.coeff g) (hsm : mass s = 2)
    (hsupp : ∀ g, d.coeff g ≠ 0 → s.coeff g ≠ 0) (h : lam • d + mu • (s * d) = 0) : d = 0 := by
  obtain ⟨x, hx⟩ := exists_max_abs d
  suffices hv : d.coeff x = 0 by
    refine ext_coeff fun y => ?_
    have := hx y
    rw [hv, abs_zero] at this
    rw [abs_nonpos_iff.1 this]
    rfl
  rcases lt_or_eq_of_le hlam with hlt | heq
  · have h1 := (max_point hmu hs hsm h hx).1
    have h2 : d.coeff x ^ 2 ≤ 0 := by
      by_contra hc
      push Not at hc
      nlinarith
    exact pow_eq_zero_iff two_ne_zero |>.1 (le_antisymm h2 (sq_nonneg _))
  · have hmu0 : 0 < mu := by linarith
    have rel := (max_point hmu hs hsm h hx).2 heq.symm hmu0
    by_contra hv
    have h0 := rel x (Finsupp.mem_support_iff.2 (hsupp x hv))
    rw [neg_add_cancel] at h0
    have hx0 : ∀ y, |d.coeff y| ≤ |d.coeff 0| := fun y => by rw [h0, abs_neg]; exact hx y
    have rel0 := (max_point hmu hs hsm h hx0).2 heq.symm hmu0
    have h0s : (0 : G) ∈ s.coeff.support :=
      Finsupp.mem_support_iff.2 (hsupp 0 (by rw [h0]; exact neg_ne_zero.2 hv))
    have h00 := rel0 0 h0s
    rw [neg_zero, add_zero] at h00
    apply hv
    linarith

theorem smul_add_smul_mul_of_compound_eq {p q : ℝ[G]} {lam mu : ℝ}
    (h : compound lam mu p = compound lam mu q) :
    lam • (p - q) + mu • ((p + q) * (p - q)) = 0 := by
  have h' := h
  simp only [compound, Algebra.smul_def] at h' ⊢
  linear_combination h'

/-- **Compound laws with `0 ≤ 2μ ≤ λ`, `λ > 0`, fix the law on every commutative group.** -/
theorem eq_of_compound_eq_of_le {p q : ℝ[G]} {lam mu : ℝ} (hmu : 0 ≤ mu) (hlam : 2 * mu ≤ lam)
    (hlam0 : 0 < lam) (hp : IsLaw p) (hq : IsLaw q) (h : compound lam mu p = compound lam mu q) :
    p = q := by
  refine sub_eq_zero.1 (eq_zero_of_smul_add_smul_mul hmu hlam hlam0 (s := p + q) (fun g => ?_)
    ?_ (fun g hg => ?_) (smul_add_smul_mul_of_compound_eq h))
  · rw [coeff_add, Finsupp.add_apply]
    exact add_nonneg (hp.1 g) (hq.1 g)
  · rw [map_add, hp.2, hq.2]
    norm_num
  · rw [coeff_add, Finsupp.add_apply]
    rw [coeff_sub, Finsupp.sub_apply] at hg
    intro hs
    have h1 := hp.1 g
    have h2 := hq.1 g
    exact hg (by linarith)

/-- **Single talk more than twice as frequent as overlap fixes the talker's law**, on every
commutative group: `2μ < λ`, `μ ≥ 0`. -/
theorem eq_of_compound_eq {p q : ℝ[G]} {lam mu : ℝ} (hmu : 0 ≤ mu) (hlam : 2 * mu < lam)
    (hp : IsLaw p) (hq : IsLaw q) (h : compound lam mu p = compound lam mu q) : p = q :=
  eq_of_compound_eq_of_le hmu hlam.le (by linarith) hp hq h

/-- **Instance: `λ = 3`, `μ = 1`.** -/
theorem determined_three_one {p q : ℝ[G]} (hp : IsLaw p) (hq : IsLaw q)
    (h : compound 3 1 p = compound 3 1 q) : p = q :=
  eq_of_compound_eq zero_le_one (by norm_num) hp hq h

/-- **The equality case `λ = 2μ > 0`** (attempt): the law is still fixed. -/
theorem eq_of_compound_eq_of_eq {p q : ℝ[G]} {lam mu : ℝ} (hmu : 0 < mu) (hlam : lam = 2 * mu)
    (hp : IsLaw p) (hq : IsLaw q) (h : compound lam mu p = compound lam mu q) : p = q :=
  eq_of_compound_eq_of_le hmu.le hlam.ge (by linarith) hp hq h

/-- **Completing the square**: for `μ ≠ 0` and `c = λ/(2μ)`,
`λ·p + μ·p ∗ p = μ·((p + c·δ_0) ∗ (p + c·δ_0) − c²·δ_0)`. -/
theorem compound_eq_square (lam : ℝ) {mu : ℝ} (hmu : mu ≠ 0) (p : ℝ[G]) :
    compound lam mu p = mu • ((p + algebraMap ℝ ℝ[G] (lam / (2 * mu))) *
      (p + algebraMap ℝ ℝ[G] (lam / (2 * mu))) - algebraMap ℝ ℝ[G] ((lam / (2 * mu)) ^ 2)) := by
  have h1 : algebraMap ℝ ℝ[G] mu * algebraMap ℝ ℝ[G] (lam / (2 * mu)) * 2 =
      algebraMap ℝ ℝ[G] lam := by
    rw [← map_mul, ← map_ofNat (algebraMap ℝ ℝ[G]) 2, ← map_mul]
    congr 1
    field_simp
  simp only [compound, Algebra.smul_def, map_pow]
  linear_combination (-p) * h1

/-- **A compound law with `λ + μ = 1` is a law.** -/
theorem isLaw_compound {p : ℝ[G]} {lam mu : ℝ} (hlam : 0 ≤ lam) (hmu : 0 ≤ mu)
    (hsum : lam + mu = 1) (hp : IsLaw p) : IsLaw (compound lam mu p) := by
  refine ⟨fun g => ?_, ?_⟩
  · rw [coeff_compound, coeff_mul_apply_left, Finsupp.sum]
    exact add_nonneg (mul_nonneg hlam (hp.1 g)) (mul_nonneg hmu
      (Finset.sum_nonneg fun a _ => mul_nonneg (hp.1 a) (hp.1 _)))
  · simp only [compound, map_add, map_smul, map_mul, hp.2, smul_eq_mul]
    linarith

/-- **The channel cannot tell whether overlap occurs**: the compound law is itself a law, and it
is the compound law of that law with no overlap, `λ = 1`, `μ = 0`. -/
theorem overlap_not_determined {p : ℝ[G]} {lam mu : ℝ} (hlam : 0 ≤ lam) (hmu : 0 ≤ mu)
    (hsum : lam + mu = 1) (hp : IsLaw p) :
    IsLaw (compound lam mu p) ∧ compound 1 0 (compound lam mu p) = compound lam mu p := by
  refine ⟨isLaw_compound hlam hmu hsum hp, ?_⟩
  simp only [compound, one_smul, zero_smul, add_zero]

/-- **Over unique sums there is no threshold**: elements of mass one with one compound law are
equal whenever `λ + 2μ ≠ 0`. -/
theorem eq_of_compound_eq_uniqueSums [UniqueSums G] {p q : ℝ[G]} {lam mu : ℝ}
    (hne : lam + 2 * mu ≠ 0) (hp : mass p = 1) (hq : mass q = 1)
    (h : compound lam mu p = compound lam mu q) : p = q := by
  have hfac : (p - q) * (algebraMap ℝ ℝ[G] lam + algebraMap ℝ ℝ[G] mu * (p + q)) = 0 := by
    have h' := smul_add_smul_mul_of_compound_eq h
    simp only [Algebra.smul_def] at h'
    linear_combination h'
  rcases mul_eq_zero.1 hfac with h1 | h1
  · exact sub_eq_zero.1 h1
  · exfalso
    have := congrArg mass h1
    simp only [map_add, map_mul, AlgHom.commutes, Algebra.algebraMap_self, RingHom.id_apply, hp,
      hq, map_zero] at this
    apply hne
    linarith

/-- **Two talkers with different laws pose a factorization question**: for `μ ≠ 0`,
`λ₁p₁ + λ₂p₂ + μ p₁ ∗ p₂ + (λ₁λ₂/μ)δ_0 = μ (p₁ + (λ₂/μ)δ_0) ∗ (p₂ + (λ₁/μ)δ_0)`. -/
theorem two_laws_factor (lam₁ lam₂ : ℝ) {mu : ℝ} (hmu : mu ≠ 0) (p₁ p₂ : ℝ[G]) :
    lam₁ • p₁ + lam₂ • p₂ + mu • (p₁ * p₂) + algebraMap ℝ ℝ[G] (lam₁ * lam₂ / mu) =
      mu • ((p₁ + algebraMap ℝ ℝ[G] (lam₂ / mu)) * (p₂ + algebraMap ℝ ℝ[G] (lam₁ / mu))) := by
  have h1 : algebraMap ℝ ℝ[G] mu * algebraMap ℝ ℝ[G] (lam₂ / mu) = algebraMap ℝ ℝ[G] lam₂ := by
    rw [← map_mul]; congr 1; field_simp
  have h2 : algebraMap ℝ ℝ[G] mu * algebraMap ℝ ℝ[G] (lam₁ / mu) = algebraMap ℝ ℝ[G] lam₁ := by
    rw [← map_mul]; congr 1; field_simp
  have h3 : algebraMap ℝ ℝ[G] mu * algebraMap ℝ ℝ[G] (lam₂ / mu) * algebraMap ℝ ℝ[G] (lam₁ / mu) =
      algebraMap ℝ ℝ[G] (lam₁ * lam₂ / mu) := by
    rw [← map_mul, ← map_mul]; congr 1; field_simp
  simp only [Algebra.smul_def]
  linear_combination (-p₁) * h2 + (-p₂) * h1 - h3

end Group

/-! ### Unknown weights over two unique sums (attempt) -/

section UnknownWeights

variable {G : Type*} [AddCommGroup G]

/-- **Over two unique sums, a product equal to a nonzero multiple of `δ_0` has a one-point first
factor.** -/
theorem eq_single_of_mul_eq [TwoUniqueSums G] {f g : ℝ[G]} {K : ℝ} (hK : K ≠ 0)
    (h : f * g = algebraMap ℝ ℝ[G] K) : ∃ x a, a ≠ 0 ∧ f = single x a := by
  classical
  have hC : (algebraMap ℝ ℝ[G] K).coeff = Finsupp.single 0 K := by
    rw [AddMonoidAlgebra.coe_algebraMap, Function.comp_apply, Algebra.algebraMap_self,
      RingHom.id_apply, coeff_single]
  have hf0 : f ≠ 0 := by
    rintro rfl
    rw [zero_mul] at h
    have := congrArg (fun x => x.coeff 0) h
    simp only [coeff_zero, Finsupp.coe_zero, Pi.zero_apply, hC, Finsupp.single_eq_same] at this
    exact hK this.symm
  have hg0 : g ≠ 0 := by
    rintro rfl
    rw [mul_zero] at h
    have := congrArg (fun x => x.coeff 0) h
    simp only [coeff_zero, Finsupp.coe_zero, Pi.zero_apply, hC, Finsupp.single_eq_same] at this
    exact hK this.symm
  have hA : f.coeff.support.Nonempty :=
    Finsupp.support_nonempty_iff.2 fun h0 => hf0 (coeff_injective (by rw [h0]; rfl))
  have hB : g.coeff.support.Nonempty :=
    Finsupp.support_nonempty_iff.2 fun h0 => hg0 (coeff_injective (by rw [h0]; rfl))
  have hsupp : ∀ z, (f * g).coeff z ≠ 0 → z = 0 := fun z hz => by
    rw [h, hC] at hz
    by_contra hz0
    exact hz (Finsupp.single_eq_of_ne hz0)
  have hcard : f.coeff.support.card = 1 := by
    by_contra hne
    have h1 : 1 < f.coeff.support.card * g.coeff.support.card := by
      have := hA.card_pos
      have := hB.card_pos
      have : 2 ≤ f.coeff.support.card := by omega
      nlinarith
    obtain ⟨p1, hp1, p2, hp2, hne12, hu1, hu2⟩ := TwoUniqueSums.uniqueAdd_of_one_lt_card h1
    rw [Finset.mem_product] at hp1 hp2
    have hz1 := hsupp _ (by
      rw [coeff_mul_add_of_uniqueAdd hu1]
      exact mul_ne_zero (Finsupp.mem_support_iff.1 hp1.1) (Finsupp.mem_support_iff.1 hp1.2))
    have hz2 := hsupp _ (by
      rw [coeff_mul_add_of_uniqueAdd hu2]
      exact mul_ne_zero (Finsupp.mem_support_iff.1 hp2.1) (Finsupp.mem_support_iff.1 hp2.2))
    have := hu1 hp2.1 hp2.2 (hz2.trans hz1.symm)
    exact hne12 (Prod.ext this.1.symm this.2.symm)
  obtain ⟨x, hx⟩ := Finset.card_eq_one.1 hcard
  refine ⟨x, f.coeff x, Finsupp.mem_support_iff.1 (by rw [hx]; exact Finset.mem_singleton_self x),
    coeff_injective ?_⟩
  rw [coeff_single]
  exact Finsupp.eq_single_iff.2 ⟨hx.le, rfl⟩

/-- **Unknown weights over two unique sums** (attempt): if `λ + μ = λ′ + μ′ = 1` with all four
positive, `p ≠ δ_0` and `λ·p + μ·p ∗ p = λ′·q + μ′·q ∗ q` for laws `p`, `q`, then `λ = λ′` and
`p = q`. -/
theorem weights_of_compound_eq [TwoUniqueSums G] {p q : ℝ[G]} {lam mu lam' mu' : ℝ}
    (hl : 0 < lam) (hm : 0 < mu) (hl' : 0 < lam') (hm' : 0 < mu') (hs : lam + mu = 1)
    (hs' : lam' + mu' = 1) (hp : IsLaw p) (hp0 : p ≠ pt 0) (hq : IsLaw q)
    (h : compound lam mu p = compound lam' mu' q) : lam = lam' ∧ p = q := by
  have hsq := compound_eq_square lam hm.ne' p
  have hsq' := compound_eq_square lam' hm'.ne' q
  rw [h, hsq'] at hsq
  have hc0 : 0 < lam / (2 * mu) := by positivity
  have hc'0 : 0 < lam' / (2 * mu') := by positivity
  have hmP : mass (p + algebraMap ℝ ℝ[G] (lam / (2 * mu))) = 1 + lam / (2 * mu) := by
    rw [map_add, hp.2, AlgHom.commutes, Algebra.algebraMap_self, RingHom.id_apply]
  have hmQ : mass (q + algebraMap ℝ ℝ[G] (lam' / (2 * mu'))) = 1 + lam' / (2 * mu') := by
    rw [map_add, hq.2, AlgHom.commutes, Algebra.algebraMap_self, RingHom.id_apply]
  have hP0 : 0 < (p + algebraMap ℝ ℝ[G] (lam / (2 * mu))).coeff 0 := by
    rw [coeff_add, Finsupp.add_apply, AddMonoidAlgebra.coe_algebraMap, Function.comp_apply,
      Algebra.algebraMap_self, RingHom.id_apply, coeff_single, Finsupp.single_eq_same]
    linarith [hp.1 0]
  generalize hP : p + algebraMap ℝ ℝ[G] (lam / (2 * mu)) = P at hsq hmP hP0
  generalize hQ : q + algebraMap ℝ ℝ[G] (lam' / (2 * mu')) = Q at hsq hmQ
  generalize hc : lam / (2 * mu) = c at hsq hmP hc0 hP
  generalize hc' : lam' / (2 * mu') = c' at hsq hmQ hc'0 hQ
  simp only [Algebra.smul_def] at hsq
  obtain ⟨α, hα⟩ : ∃ α, α = √mu := ⟨_, rfl⟩
  obtain ⟨β, hβ⟩ : ∃ β, β = √mu' := ⟨_, rfl⟩
  have hα2 : α ^ 2 = mu := by rw [hα]; exact Real.sq_sqrt hm.le
  have hβ2 : β ^ 2 = mu' := by rw [hβ]; exact Real.sq_sqrt hm'.le
  have hα0 : 0 < α := by rw [hα]; exact Real.sqrt_pos.2 hm
  have hβ0 : 0 < β := by rw [hβ]; exact Real.sqrt_pos.2 hm'
  have hα1 : α < 1 := by rw [hα, Real.sqrt_lt' one_pos]; linarith
  have hβ1 : β < 1 := by rw [hβ, Real.sqrt_lt' one_pos]; linarith
  have e1 : algebraMap ℝ ℝ[G] α * algebraMap ℝ ℝ[G] α = algebraMap ℝ ℝ[G] mu := by
    rw [← map_mul, ← sq, hα2]
  have e2 : algebraMap ℝ ℝ[G] β * algebraMap ℝ ℝ[G] β = algebraMap ℝ ℝ[G] mu' := by
    rw [← map_mul, ← sq, hβ2]
  have e3 : algebraMap ℝ ℝ[G] (mu * c ^ 2 - mu' * c' ^ 2) =
      algebraMap ℝ ℝ[G] mu * algebraMap ℝ ℝ[G] (c ^ 2) -
        algebraMap ℝ ℝ[G] mu' * algebraMap ℝ ℝ[G] (c' ^ 2) := by
    rw [map_sub, map_mul, map_mul]
  have hkey : (algebraMap ℝ ℝ[G] α * P - algebraMap ℝ ℝ[G] β * Q) *
      (algebraMap ℝ ℝ[G] α * P + algebraMap ℝ ℝ[G] β * Q) =
        algebraMap ℝ ℝ[G] (mu * c ^ 2 - mu' * c' ^ 2) := by
    linear_combination (P * P) * e1 - (Q * Q) * e2 - e3 - hsq
  have hcα : α * (1 + c) = (1 + α ^ 2) / (2 * α) := by
    rw [← hc, ← hα2, show lam = 1 - α ^ 2 by rw [hα2]; linarith]
    field_simp
    ring
  have hcβ : β * (1 + c') = (1 + β ^ 2) / (2 * β) := by
    rw [← hc', ← hβ2, show lam' = 1 - β ^ 2 by rw [hβ2]; linarith]
    field_simp
    ring
  by_cases hK : mu * c ^ 2 - mu' * c' ^ 2 = 0
  · rw [hK, map_zero] at hkey
    rcases mul_eq_zero.1 hkey with h1 | h1
    · have hm1 := congrArg mass (sub_eq_zero.1 h1)
      simp only [map_mul, AlgHom.commutes, Algebra.algebraMap_self, RingHom.id_apply, hmP,
        hmQ] at hm1
      rw [hcα, hcβ, div_eq_div_iff (by positivity) (by positivity)] at hm1
      have hab : α = β := by
        have : (α - β) * (α * β - 1) = 0 := by linear_combination hm1 / 2
        rcases mul_eq_zero.1 this with h2 | h2
        · linarith
        · nlinarith [mul_lt_mul'' hα1 hβ1 hα0.le hβ0.le]
      have hmu : mu = mu' := by rw [← hα2, ← hβ2, hab]
      have hlam : lam = lam' := by linarith
      refine ⟨hlam, ?_⟩
      rw [← hlam, ← hmu] at h
      exact eq_of_compound_eq_uniqueSums (by linarith) hp.2 hq.2 h
    · exfalso
      have hm1 := congrArg mass h1
      simp only [map_add, map_mul, map_zero, AlgHom.commutes, Algebra.algebraMap_self,
        RingHom.id_apply, hmP, hmQ] at hm1
      nlinarith [mul_pos hα0 (by linarith : (0 : ℝ) < 1 + c),
        mul_pos hβ0 (by linarith : (0 : ℝ) < 1 + c')]
  · exfalso
    obtain ⟨x, a, ha, hfx⟩ := eq_single_of_mul_eq hK hkey
    have hu : single (-x) a⁻¹ * single x a = (1 : ℝ[G]) := by
      rw [single_mul_single, neg_add_cancel, inv_mul_cancel₀ ha]
      rfl
    have hg : algebraMap ℝ ℝ[G] α * P + algebraMap ℝ ℝ[G] β * Q =
        single (-x) (a⁻¹ * (mu * c ^ 2 - mu' * c' ^ 2)) := by
      calc algebraMap ℝ ℝ[G] α * P + algebraMap ℝ ℝ[G] β * Q
          = single (-x) a⁻¹ * single x a *
              (algebraMap ℝ ℝ[G] α * P + algebraMap ℝ ℝ[G] β * Q) := by rw [hu, one_mul]
        _ = single (-x) a⁻¹ * algebraMap ℝ ℝ[G] (mu * c ^ 2 - mu' * c' ^ 2) := by
            rw [mul_assoc, ← hfx, hkey]
        _ = _ := by
            rw [AddMonoidAlgebra.coe_algebraMap, Function.comp_apply, Algebra.algebraMap_self,
              RingHom.id_apply, single_mul_single, add_zero]
    have h2P : (2 * α) • P = single x a + single (-x) (a⁻¹ * (mu * c ^ 2 - mu' * c' ^ 2)) := by
      rw [← hfx, ← hg, Algebra.smul_def, map_mul, map_ofNat]
      ring
    have hx0 : x = 0 := by
      by_contra hx
      have := congrArg (fun y => y.coeff 0) h2P
      simp only [coeff_smul, Finsupp.smul_apply, smul_eq_mul, coeff_add, Finsupp.add_apply,
        coeff_single, Finsupp.single_eq_of_ne' hx, Finsupp.single_eq_of_ne' (neg_ne_zero.2 hx),
        add_zero] at this
      nlinarith
    subst hx0
    apply hp0
    set r := a + a⁻¹ * (mu * c ^ 2 - mu' * c' ^ 2)
    have hPc : P = algebraMap ℝ ℝ[G] (r / (2 * α)) := by
      have e : (2 * α) • P = algebraMap ℝ ℝ[G] r := by
        rw [h2P, neg_zero, ← single_add, AddMonoidAlgebra.coe_algebraMap, Function.comp_apply,
          Algebra.algebraMap_self, RingHom.id_apply]
      have h2 : (2 * α) ≠ 0 := by positivity
      calc P = (2 * α)⁻¹ • ((2 * α) • P) := by rw [smul_smul, inv_mul_cancel₀ h2, one_smul]
        _ = algebraMap ℝ ℝ[G] (r / (2 * α)) := by
            rw [e, Algebra.smul_def, ← map_mul, inv_mul_eq_div]
    have hpC : p = algebraMap ℝ ℝ[G] (r / (2 * α) - c) := by
      rw [map_sub, ← hPc, ← hP, add_sub_cancel_right]
    have hm := hp.2
    rw [hpC, AlgHom.commutes, Algebra.algebraMap_self, RingHom.id_apply] at hm
    rw [hpC, hm, map_one, pt_zero]

/-- **Instance: the integers have two unique sums**, so unknown weights are fixed on `ℤ`. -/
theorem weights_of_compound_eq_int {p q : ℝ[ℤ]} {lam mu lam' mu' : ℝ}
    (hl : 0 < lam) (hm : 0 < mu) (hl' : 0 < lam') (hm' : 0 < mu') (hs : lam + mu = 1)
    (hs' : lam' + mu' = 1) (hp : IsLaw p) (hp0 : p ≠ pt 0) (hq : IsLaw q)
    (h : compound lam mu p = compound lam' mu' q) : lam = lam' ∧ p = q :=
  weights_of_compound_eq hl hm hl' hm' hs hs' hp hp0 hq h

end UnknownWeights

/-! ### `ZMod 2`: the threshold is exact, and two talkers are not told apart -/

section ZMod2

/-- The law `(x, 1 − x)` on `ZMod 2`. -/
noncomputable def law2 (x : ℝ) : ℝ[ZMod 2] := single 0 x + single 1 (1 - x)

theorem zmod2_cases (g : ZMod 2) : g = 0 ∨ g = 1 := by
  revert g; decide

theorem sum_zmod2 (f : ZMod 2 → ℝ) : ∑ g, f g = f 0 + f 1 := Fin.sum_univ_two f

theorem coeff_law2_zero (x : ℝ) : (law2 x).coeff 0 = x := by
  simp [law2, coeff_add]

theorem coeff_law2_one (x : ℝ) : (law2 x).coeff 1 = 1 - x := by
  simp [law2, coeff_add]

theorem isLaw_law2 {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) : IsLaw (law2 x) := by
  refine ⟨fun g => ?_, ?_⟩
  · rcases zmod2_cases g with rfl | rfl
    · rw [coeff_law2_zero]; exact h0
    · rw [coeff_law2_one]; linarith
  · rw [mass_eq_sum, sum_zmod2, coeff_law2_zero, coeff_law2_one]; ring

theorem coeff_mul_zmod2 (f g : ℝ[ZMod 2]) :
    (f * g).coeff 0 = f.coeff 0 * g.coeff 0 + f.coeff 1 * g.coeff 1 ∧
      (f * g).coeff 1 = f.coeff 0 * g.coeff 1 + f.coeff 1 * g.coeff 0 := by
  rw [coeff_mul_eq_sum, coeff_mul_eq_sum, sum_zmod2, sum_zmod2]
  refine ⟨?_, ?_⟩ <;> congr 3

theorem ext_zmod2 {f g : ℝ[ZMod 2]} (h0 : f.coeff 0 = g.coeff 0) (h1 : f.coeff 1 = g.coeff 1) :
    f = g :=
  ext_coeff fun x => by rcases zmod2_cases x with rfl | rfl <;> assumption

/-- **On `ZMod 2` the threshold is exact**: for `μ > 0` and `λ ≥ 0`, two different laws with one
compound law exist exactly when `λ < 2μ`. -/
theorem zmod2_twin_iff {lam mu : ℝ} (hmu : 0 < mu) (hlam : 0 ≤ lam) :
    (∃ p q : ℝ[ZMod 2], IsLaw p ∧ IsLaw q ∧ p ≠ q ∧ compound lam mu p = compound lam mu q) ↔
      lam < 2 * mu := by
  constructor
  · rintro ⟨p, q, hp, hq, hne, h⟩
    by_contra hc
    push Not at hc
    exact hne (eq_of_compound_eq_of_le hmu.le hc (by linarith) hp hq h)
  · intro hlt
    set c := lam / (2 * mu) with hc
    have hc0 : 0 ≤ c := by positivity
    have hc1 : c < 1 := by rw [hc, div_lt_one (by positivity)]; exact hlt
    refine ⟨law2 0, law2 (1 - c), isLaw_law2 le_rfl zero_le_one, isLaw_law2 (by linarith)
      (by linarith), fun h => ?_, ?_⟩
    · have := congrArg (fun y => y.coeff 0) h
      simp only [coeff_law2_zero] at this
      linarith
    · have hlam : lam = 2 * mu * c := by rw [hc]; field_simp
      apply ext_zmod2
      · rw [coeff_compound, coeff_compound, (coeff_mul_zmod2 _ _).1, (coeff_mul_zmod2 _ _).1,
          coeff_law2_zero, coeff_law2_one, coeff_law2_zero, coeff_law2_one, hlam]
        ring
      · rw [coeff_compound, coeff_compound, (coeff_mul_zmod2 _ _).2, (coeff_mul_zmod2 _ _).2,
          coeff_law2_zero, coeff_law2_one, coeff_law2_zero, coeff_law2_one, hlam]
        ring

/-- **The pair at `λ = μ`**: `(2/5, 3/5)` and `(1/10, 9/10)` have one compound law. -/
theorem zmod2_pair_example : compound 1 1 (law2 (2 / 5)) = compound 1 1 (law2 (1 / 10)) := by
  apply ext_zmod2
  · rw [coeff_compound, coeff_compound, (coeff_mul_zmod2 _ _).1, (coeff_mul_zmod2 _ _).1,
      coeff_law2_zero, coeff_law2_one, coeff_law2_zero, coeff_law2_one]
    norm_num
  · rw [coeff_compound, coeff_compound, (coeff_mul_zmod2 _ _).2, (coeff_mul_zmod2 _ _).2,
      coeff_law2_zero, coeff_law2_one, coeff_law2_zero, coeff_law2_one]
    norm_num

/-- **…and they are two different laws**, so at `λ = μ` the hypothesis `2μ < λ` is used. -/
theorem zmod2_pair_twins :
    IsLaw (law2 (2 / 5)) ∧ IsLaw (law2 (1 / 10)) ∧ law2 (2 / 5) ≠ law2 (1 / 10) := by
  refine ⟨isLaw_law2 (by norm_num) (by norm_num), isLaw_law2 (by norm_num) (by norm_num),
    fun h => ?_⟩
  have := congrArg (fun y => y.coeff 0) h
  simp only [coeff_law2_zero] at this
  norm_num at this

/-- The compound law of two talkers `λ₁p₁ + λ₂p₂ + μ p₁ ∗ p₂`. -/
noncomputable def compound₂ {G : Type*} [AddCommGroup G] (lam₁ lam₂ mu : ℝ) (p₁ p₂ : ℝ[G]) :
    ℝ[G] :=
  lam₁ • p₁ + lam₂ • p₂ + mu • (p₁ * p₂)

/-- **Two talkers are not told apart on `ZMod 2`**: at `λ₁ = λ₂ = 2/5`, `μ = 1/5` the pairs `(u, u)`
and `((3/4, 1/4), (3/10, 7/10))` have one compound law, and the second is not the first
reordered. -/
theorem zmod2_two_laws_example :
    compound₂ (2 / 5) (2 / 5) (1 / 5) (law2 (1 / 2)) (law2 (1 / 2)) =
      compound₂ (2 / 5) (2 / 5) (1 / 5) (law2 (3 / 4)) (law2 (3 / 10)) ∧
      law2 (3 / 4) ≠ law2 (1 / 2) := by
  refine ⟨?_, fun h => ?_⟩
  · have hc : ∀ (a b c : ℝ) (p₁ p₂ : ℝ[ZMod 2]) (g : ZMod 2),
        (compound₂ a b c p₁ p₂).coeff g = a * p₁.coeff g + b * p₂.coeff g + c * (p₁ * p₂).coeff g :=
      fun a b c p₁ p₂ g => by
        simp only [compound₂, coeff_add, Finsupp.add_apply, coeff_smul, Finsupp.smul_apply,
          smul_eq_mul]
    apply ext_zmod2
    · rw [hc, hc, (coeff_mul_zmod2 _ _).1, (coeff_mul_zmod2 _ _).1]
      simp only [coeff_law2_zero, coeff_law2_one]
      norm_num
    · rw [hc, hc, (coeff_mul_zmod2 _ _).2, (coeff_mul_zmod2 _ _).2]
      simp only [coeff_law2_zero, coeff_law2_one]
      norm_num
  · have := congrArg (fun y => y.coeff 0) h
    simp only [coeff_law2_zero] at this
    norm_num at this

end ZMod2

/-! ### Laws on a real inner product space -/

section Measures

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

omit [FiniteDimensional ℝ E] in
/-- **The characteristic function is additive in the measure.** -/
theorem charFun_add_smul (a b : ℝ≥0) (μ ν : Measure E) [IsFiniteMeasure μ] [IsFiniteMeasure ν]
    (t : E) :
    charFun (a • μ + b • ν) t = ((a : ℝ) : ℂ) * charFun μ t + ((b : ℝ) : ℂ) * charFun ν t := by
  have hint : ∀ ρ : Measure E, IsFiniteMeasure ρ →
      Integrable (fun x : E => Complex.exp (↑(inner ℝ x t) * Complex.I)) ρ := fun ρ _ =>
    (integrable_const (1 : ℝ)).mono (by fun_prop) (by simp)
  rw [charFun_apply, integral_add_measure (hint _ inferInstance) (hint _ inferInstance),
    integral_smul_nnreal_measure, integral_smul_nnreal_measure, ← charFun_apply, ← charFun_apply]
  simp only [NNReal.smul_def, Complex.real_smul]

/-- **Laws on `E`**: if `a > 0`, `2b ≤ a` and `a·μ + b·μ ∗ μ = a·ν + b·ν ∗ ν` for probability
measures, then `μ = ν`. -/
theorem eq_of_compound_measure_eq {μ ν : Measure E} [IsProbabilityMeasure μ]
    [IsProbabilityMeasure ν] {a b : ℝ≥0} (ha : 0 < a) (hb : 2 * b ≤ a)
    (h : a • μ + b • (μ ∗ μ) = a • ν + b • (ν ∗ ν)) : μ = ν := by
  apply Measure.ext_of_charFun
  funext t
  have h1 := congrArg (fun ρ => charFun ρ t) h
  simp only [charFun_add_smul, charFun_conv] at h1
  have hφ := norm_charFun_le_one (μ := μ) t
  have hψ := norm_charFun_le_one (μ := ν) t
  set φ := charFun μ t
  set ψ := charFun ν t
  have hfac : (φ - ψ) * (((a : ℝ) : ℂ) + ((b : ℝ) : ℂ) * (φ + ψ)) = 0 := by
    linear_combination h1
  rcases mul_eq_zero.1 hfac with h2 | h2
  · exact sub_eq_zero.1 h2
  · have hre := congrArg Complex.re h2
    have him := congrArg Complex.im h2
    simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul,
      sub_zero, Complex.zero_re, Complex.add_im, Complex.mul_im, add_zero, zero_add,
      Complex.zero_im] at hre him
    have ha' : (0 : ℝ) < a := ha
    have hb' : (2 : ℝ) * b ≤ a := by exact_mod_cast hb
    have hb0 : (0 : ℝ) ≤ b := b.2
    have hre1 := Complex.abs_re_le_norm φ
    have hre2 := Complex.abs_re_le_norm ψ
    have hn1 : φ.re ^ 2 + φ.im ^ 2 ≤ 1 := by
      have := Complex.sq_norm φ
      rw [Complex.normSq_apply] at this
      nlinarith [norm_nonneg φ]
    have hn2 : ψ.re ^ 2 + ψ.im ^ 2 ≤ 1 := by
      have := Complex.sq_norm ψ
      rw [Complex.normSq_apply] at this
      nlinarith [norm_nonneg ψ]
    have hr1 : φ.re = -1 := by
      rw [abs_le] at hre1 hre2
      nlinarith
    have hr2 : ψ.re = -1 := by
      rw [abs_le] at hre1 hre2
      nlinarith
    have hi1 : φ.im = 0 := by nlinarith
    have hi2 : ψ.im = 0 := by nlinarith
    exact Complex.ext (by rw [hr1, hr2]) (by rw [hi1, hi2])

end Measures

#print axioms coeff_compound
#print axioms coeff_smul_add_smul_mul
#print axioms exists_max_abs
#print axioms max_point
#print axioms eq_zero_of_smul_add_smul_mul
#print axioms smul_add_smul_mul_of_compound_eq
#print axioms eq_of_compound_eq_of_le
#print axioms eq_of_compound_eq
#print axioms determined_three_one
#print axioms eq_of_compound_eq_of_eq
#print axioms compound_eq_square
#print axioms isLaw_compound
#print axioms overlap_not_determined
#print axioms eq_of_compound_eq_uniqueSums
#print axioms two_laws_factor
#print axioms eq_single_of_mul_eq
#print axioms weights_of_compound_eq
#print axioms weights_of_compound_eq_int
#print axioms zmod2_cases
#print axioms sum_zmod2
#print axioms coeff_law2_zero
#print axioms coeff_law2_one
#print axioms isLaw_law2
#print axioms coeff_mul_zmod2
#print axioms ext_zmod2
#print axioms zmod2_twin_iff
#print axioms zmod2_pair_example
#print axioms zmod2_pair_twins
#print axioms zmod2_two_laws_example
#print axioms charFun_add_smul
#print axioms eq_of_compound_measure_eq

end TimeFrequency.CompoundMixtureLaws
