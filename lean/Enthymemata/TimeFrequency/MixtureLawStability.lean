import Enthymemata.TimeFrequency.CompoundMixtureLaws

/-! # Stability of the talker law under matching of mixture laws

A talker with law `f` on a commutative group `G`, heard alone with weight `w₁`, in overlaps of `k`
talkers with weight `w_k` and silent with weight `w₀`, gives the channel the law
`c_w(f) = Σ_k w_k·f^k`. The *margin* is `κ(w) = w₁ − Σ_{k ≥ 2} k·w_k`.

* `ℓ¹` is submultiplicative on `ℝ[G]`, a law has norm `1`, and on the unit ball
  `‖f^k − g^k‖₁ ≤ k·‖f − g‖₁` by `f^{k+1} − g^{k+1} = f·(f^k − g^k) + (f − g)·g^k`. So the
  single-talk term `w₁·(f − g)` outweighs the overlap terms, and `κ(w)·‖f − g‖₁ ≤
  ‖c_w(f) − c_w(g)‖₁` on the unit ball (`margin_bound`). With `κ(w) > 0` this gives uniqueness for
  any number of talkers and a law matched to within `δ₁ + δ₂` is within `(δ₁ + δ₂)/κ(w)`.
* Noise `θ = (1 − ε)·δ₀ + ε·ν` costs at most the factor `1 − 2ε`; on `ZMod 2` the factor is
  attained, and at `ε = 1/2` every difference of mass `0` is removed.
* On `ZMod 2` the distance of two compound laws is `2|x − y|·|λ + 2μ(x + y − 1)|`. So for two
  talkers the margin `λ − 2μ` is the best constant, at `2μ = λ` the distance is quadratic, and
  beyond it two laws share a compound law.
* The same bound holds in the sup norm, through `‖h·f‖_∞ ≤ ‖h‖₁·‖f‖_∞`, which uses subtraction
  in `G`, and for two talkers with laws on an additive monoid with measurable addition, in the
  distance `sup_{|f| ≤ 1} |∫f dμ − ∫f dν|`: a test against `μ ∗ μ − ν ∗ ν` is two tests against
  `μ − ν`. -/

open AddMonoidAlgebra Finset TimeFrequency.MixtureLawRoots TimeFrequency.CompoundMixtureLaws

open scoped AddMonoidAlgebra

namespace TimeFrequency.MixtureLawStability

/-! ### The `ℓ¹` norm on `ℝ[G]` -/

section Norm

variable {G : Type*} [AddCommGroup G]

/-- The `ℓ¹` norm `‖f‖₁ = Σ_g |f(g)|`. -/
noncomputable def l1 (f : ℝ[G]) : ℝ := f.coeff.sum fun _ b => |b|

omit [AddCommGroup G] in
theorem l1_def (f : ℝ[G]) : l1 f = ∑ g ∈ f.coeff.support, |f.coeff g| := rfl

omit [AddCommGroup G] in
theorem l1_eq_sum_of_subset {f : ℝ[G]} {s : Finset G} (hs : f.coeff.support ⊆ s) :
    l1 f = ∑ g ∈ s, |f.coeff g| :=
  Finsupp.sum_of_support_subset f.coeff hs (fun _ b => |b|) fun _ _ => abs_zero

omit [AddCommGroup G] in
theorem l1_eq_sum [Fintype G] (f : ℝ[G]) : l1 f = ∑ g, |f.coeff g| :=
  l1_eq_sum_of_subset (Finset.subset_univ _)

omit [AddCommGroup G] in
theorem l1_nonneg (f : ℝ[G]) : 0 ≤ l1 f :=
  Finset.sum_nonneg fun _ _ => abs_nonneg _

theorem l1_zero : l1 (0 : ℝ[G]) = 0 := by
  simp [l1]

theorem l1_add_le (f g : ℝ[G]) : l1 (f + g) ≤ l1 f + l1 g := by
  classical
  have hfg : (f + g).coeff.support ⊆ f.coeff.support ∪ g.coeff.support := by
    rw [coeff_add]; exact Finsupp.support_add
  have hf : f.coeff.support ⊆ f.coeff.support ∪ g.coeff.support := Finset.subset_union_left
  have hg : g.coeff.support ⊆ f.coeff.support ∪ g.coeff.support := Finset.subset_union_right
  rw [l1_eq_sum_of_subset hf, l1_eq_sum_of_subset hg, l1_eq_sum_of_subset hfg,
    ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun x _ => ?_
  rw [coeff_add, Finsupp.add_apply]
  exact abs_add_le _ _

omit [AddCommGroup G] in
theorem l1_neg (f : ℝ[G]) : l1 (-f) = l1 f := by
  have hs : (-f).coeff.support ⊆ f.coeff.support := by rw [coeff_neg, Finsupp.support_neg]
  rw [l1_eq_sum_of_subset hs, l1_def]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [coeff_neg, Finsupp.neg_apply, abs_neg]

theorem l1_sub_comm (f g : ℝ[G]) : l1 (f - g) = l1 (g - f) := by
  rw [← neg_sub, l1_neg]

/-- `‖a‖₁ ≤ ‖a + b‖₁ + ‖b‖₁`. -/
theorem l1_le_add_add (a b : ℝ[G]) : l1 a ≤ l1 (a + b) + l1 b := by
  have h := l1_add_le (a + b) (-b)
  rwa [add_neg_cancel_right, l1_neg] at h

theorem l1_smul (c : ℝ) (f : ℝ[G]) : l1 (c • f) = |c| * l1 f := by
  have hs : (c • f).coeff.support ⊆ f.coeff.support := by
    rw [coeff_smul]; exact Finsupp.support_smul
  rw [l1_eq_sum_of_subset hs, l1_def, Finset.mul_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [coeff_smul, Finsupp.smul_apply, smul_eq_mul, abs_mul]

omit [AddCommGroup G] in
theorem l1_single (a : G) (c : ℝ) : l1 (single a c) = |c| := by
  classical
  have hs : (single a c).coeff.support ⊆ {a} := by
    rw [coeff_single]; exact Finsupp.support_single_subset
  rw [l1_eq_sum_of_subset hs, Finset.sum_singleton, coeff_single, Finsupp.single_eq_same]

theorem l1_one : l1 (1 : ℝ[G]) = 1 := by
  rw [one_def, l1_single, abs_one]

theorem l1_sum_le {ι : Type*} (s : Finset ι) (F : ι → ℝ[G]) :
    l1 (∑ i ∈ s, F i) ≤ ∑ i ∈ s, l1 (F i) := by
  classical
  induction s using Finset.induction_on with
  | empty => rw [Finset.sum_empty, Finset.sum_empty, l1_zero]
  | insert a s ha ih =>
    rw [Finset.sum_insert ha, Finset.sum_insert ha]
    linarith [l1_add_le (F a) (∑ i ∈ s, F i)]

/-- **`ℓ¹` is submultiplicative**: `‖f·g‖₁ ≤ ‖f‖₁·‖g‖₁`. -/
theorem l1_mul_le (f g : ℝ[G]) : l1 (f * g) ≤ l1 f * l1 g := by
  rw [AddMonoidAlgebra.mul_def]
  simp only [Finsupp.sum]
  calc l1 (∑ a ∈ f.coeff.support, ∑ b ∈ g.coeff.support, single (a + b) (f.coeff a * g.coeff b))
      ≤ ∑ a ∈ f.coeff.support,
          l1 (∑ b ∈ g.coeff.support, single (a + b) (f.coeff a * g.coeff b)) := l1_sum_le _ _
    _ ≤ ∑ a ∈ f.coeff.support, ∑ b ∈ g.coeff.support, |f.coeff a| * |g.coeff b| := by
        refine Finset.sum_le_sum fun a _ => (l1_sum_le _ _).trans (le_of_eq ?_)
        refine Finset.sum_congr rfl fun b _ => ?_
        rw [l1_single, abs_mul]
    _ = l1 f * l1 g := by rw [l1_def, l1_def, Finset.sum_mul_sum]

/-- **A law has norm `1`.** -/
theorem l1_of_isLaw {p : ℝ[G]} (hp : IsLaw p) : l1 p = 1 := by
  rw [← hp.2, mass_apply, l1]
  exact Finsupp.sum_congr fun g _ => abs_of_nonneg (hp.1 g)

theorem eq_zero_of_l1_eq_zero {f : ℝ[G]} (h : l1 f = 0) : f = 0 := by
  rw [l1_def] at h
  refine ext_coeff fun g => ?_
  rw [coeff_zero, Finsupp.zero_apply]
  by_cases hg : g ∈ f.coeff.support
  · exact abs_eq_zero.1 ((Finset.sum_eq_zero_iff_of_nonneg fun _ _ => abs_nonneg _).1 h g hg)
  · exact Finsupp.notMem_support_iff.1 hg

theorem l1_pow_le {f : ℝ[G]} (hf : l1 f ≤ 1) (k : ℕ) : l1 (f ^ k) ≤ 1 := by
  induction k with
  | zero => rw [pow_zero, l1_one]
  | succ k ih =>
    rw [pow_succ]
    calc l1 (f ^ k * f) ≤ l1 (f ^ k) * l1 f := l1_mul_le _ _
      _ ≤ 1 * 1 := mul_le_mul ih hf (l1_nonneg _) zero_le_one
      _ = 1 := one_mul 1

/-- **Powers on the unit ball**: `‖f^k − g^k‖₁ ≤ k·‖f − g‖₁` when `‖f‖₁, ‖g‖₁ ≤ 1`. -/
theorem l1_pow_sub_pow_le {f g : ℝ[G]} (hf : l1 f ≤ 1) (hg : l1 g ≤ 1) (k : ℕ) :
    l1 (f ^ k - g ^ k) ≤ k * l1 (f - g) := by
  induction k with
  | zero => rw [pow_zero, pow_zero, sub_self, l1_zero, Nat.cast_zero, zero_mul]
  | succ k ih =>
    have h : f ^ (k + 1) - g ^ (k + 1) = f * (f ^ k - g ^ k) + (f - g) * g ^ k := by ring
    rw [h]
    have h1 : l1 f * l1 (f ^ k - g ^ k) ≤ 1 * (k * l1 (f - g)) :=
      mul_le_mul hf ih (l1_nonneg _) zero_le_one
    have h2 : l1 (f - g) * l1 (g ^ k) ≤ l1 (f - g) * 1 :=
      mul_le_mul_of_nonneg_left (l1_pow_le hg k) (l1_nonneg _)
    calc l1 (f * (f ^ k - g ^ k) + (f - g) * g ^ k)
        ≤ l1 (f * (f ^ k - g ^ k)) + l1 ((f - g) * g ^ k) := l1_add_le _ _
      _ ≤ l1 f * l1 (f ^ k - g ^ k) + l1 (f - g) * l1 (g ^ k) :=
          add_le_add (l1_mul_le _ _) (l1_mul_le _ _)
      _ ≤ 1 * (k * l1 (f - g)) + l1 (f - g) * 1 := add_le_add h1 h2
      _ = ((k + 1 : ℕ) : ℝ) * l1 (f - g) := by push_cast; ring

end Norm

/-! ### The bound for any number of talkers -/

section Bound

variable {G : Type*} [AddCommGroup G]

/-- The mixture law `c_w(f) = Σ_{k=0}^{m} w_k·f^k`; `w₀` is the weight of silence. -/
noncomputable def mixLaw (m : ℕ) (w : ℕ → ℝ) (f : ℝ[G]) : ℝ[G] :=
  ∑ k ∈ Finset.range (m + 1), w k • f ^ k

/-- The margin `κ(w) = w₁ − Σ_{k=2}^{m} k·w_k`. -/
def margin (m : ℕ) (w : ℕ → ℝ) : ℝ := w 1 - ∑ k ∈ Finset.Icc 2 m, (k : ℝ) * w k

theorem sum_range_split {M : Type*} [AddCommMonoid M] {m : ℕ} (hm : 1 ≤ m) (F : ℕ → M) :
    ∑ k ∈ Finset.range (m + 1), F k = F 0 + F 1 + ∑ k ∈ Finset.Icc 2 m, F k := by
  have hs : Finset.range (m + 1) = insert 0 (insert 1 (Finset.Icc 2 m)) := by
    ext k
    simp only [Finset.mem_range, Finset.mem_insert, Finset.mem_Icc]
    omega
  rw [hs, Finset.sum_insert (by simp), Finset.sum_insert (by simp), add_assoc]

theorem mixLaw_sub (m : ℕ) (w : ℕ → ℝ) (f g : ℝ[G]) :
    mixLaw m w f - mixLaw m w g = ∑ k ∈ Finset.range (m + 1), w k • (f ^ k - g ^ k) := by
  rw [mixLaw, mixLaw, ← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun k _ => (smul_sub _ _ _).symm

/-- **The stability bound**: for `m ≥ 1`, overlap weights `w_k ≥ 0` (`k ≥ 2`) and `‖f‖₁, ‖g‖₁ ≤ 1`,
`κ(w)·‖f − g‖₁ ≤ ‖c_w(f) − c_w(g)‖₁`. -/
theorem margin_bound {m : ℕ} (hm : 1 ≤ m) {w : ℕ → ℝ} (hw : ∀ k ∈ Finset.Icc 2 m, 0 ≤ w k)
    {f g : ℝ[G]} (hf : l1 f ≤ 1) (hg : l1 g ≤ 1) :
    margin m w * l1 (f - g) ≤ l1 (mixLaw m w f - mixLaw m w g) := by
  obtain ⟨R, hR⟩ : ∃ R, R = ∑ k ∈ Finset.Icc 2 m, w k • (f ^ k - g ^ k) := ⟨_, rfl⟩
  have hdiff : mixLaw m w f - mixLaw m w g = w 1 • (f - g) + R := by
    rw [mixLaw_sub, sum_range_split hm, hR, pow_zero, pow_zero, sub_self, smul_zero, zero_add,
      pow_one, pow_one]
  have hRle : l1 R ≤ (∑ k ∈ Finset.Icc 2 m, (k : ℝ) * w k) * l1 (f - g) := by
    rw [hR, Finset.sum_mul]
    refine (l1_sum_le _ _).trans (Finset.sum_le_sum fun k hk => ?_)
    rw [l1_smul, abs_of_nonneg (hw k hk)]
    calc w k * l1 (f ^ k - g ^ k) ≤ w k * (k * l1 (f - g)) :=
          mul_le_mul_of_nonneg_left (l1_pow_sub_pow_le hf hg k) (hw k hk)
      _ = k * w k * l1 (f - g) := by ring
  have h1 : w 1 * l1 (f - g) ≤ l1 (w 1 • (f - g)) := by
    rw [l1_smul]; exact mul_le_mul_of_nonneg_right (le_abs_self _) (l1_nonneg _)
  rw [hdiff, margin, sub_mul]
  linarith [l1_le_add_add (w 1 • (f - g)) R]

/-- The weights `(0, λ, μ)` of one talker alone with weight `λ` and two with weight `μ`. -/
def twoTalk (lam mu : ℝ) : ℕ → ℝ := fun k => if k = 1 then lam else if k = 2 then mu else 0

theorem mixLaw_twoTalk (lam mu : ℝ) (p : ℝ[G]) :
    mixLaw 2 (twoTalk lam mu) p = compound lam mu p := by
  simp [mixLaw, twoTalk, compound, Finset.sum_range_succ, sq]

theorem margin_twoTalk (lam mu : ℝ) : margin 2 (twoTalk lam mu) = lam - 2 * mu := by
  simp [margin, twoTalk]

/-- **Two talkers**: `(λ − 2μ)·‖p − q‖₁ ≤ ‖compound λ μ p − compound λ μ q‖₁` for `μ ≥ 0` and
`‖p‖₁, ‖q‖₁ ≤ 1`, so for laws. -/
theorem compound_bound {lam mu : ℝ} (hmu : 0 ≤ mu) {p q : ℝ[G]} (hp : l1 p ≤ 1) (hq : l1 q ≤ 1) :
    (lam - 2 * mu) * l1 (p - q) ≤ l1 (compound lam mu p - compound lam mu q) := by
  have hw : ∀ k ∈ Finset.Icc 2 2, 0 ≤ twoTalk lam mu k := fun k hk => by
    rw [Finset.Icc_self, Finset.mem_singleton] at hk
    subst hk
    simpa [twoTalk] using hmu
  have h := margin_bound (by norm_num) hw hp hq
  rwa [margin_twoTalk, mixLaw_twoTalk, mixLaw_twoTalk] at h

/-- **Exact matching**: with `κ(w) > 0`, two elements of the unit ball with one mixture law are
equal. This covers any number of talkers at once. -/
theorem eq_of_mixLaw_eq {m : ℕ} (hm : 1 ≤ m) {w : ℕ → ℝ} (hw : ∀ k ∈ Finset.Icc 2 m, 0 ≤ w k)
    (hκ : 0 < margin m w) {f g : ℝ[G]} (hf : l1 f ≤ 1) (hg : l1 g ≤ 1)
    (h : mixLaw m w f = mixLaw m w g) : f = g := by
  have hb := margin_bound hm hw hf hg
  rw [h, sub_self, l1_zero] at hb
  have h0 : l1 (f - g) ≤ 0 := le_of_mul_le_mul_left (by rwa [mul_zero]) hκ
  exact sub_eq_zero.1 (eq_zero_of_l1_eq_zero (le_antisymm h0 (l1_nonneg _)))

/-- **…so a law is the only element of the unit ball, and the only law, with its mixture law.** -/
theorem eq_of_mixLaw_eq_isLaw {m : ℕ} (hm : 1 ≤ m) {w : ℕ → ℝ}
    (hw : ∀ k ∈ Finset.Icc 2 m, 0 ≤ w k) (hκ : 0 < margin m w) {p g : ℝ[G]} (hp : IsLaw p)
    (hg : l1 g ≤ 1) (h : mixLaw m w g = mixLaw m w p) : g = p :=
  eq_of_mixLaw_eq hm hw hκ hg (l1_of_isLaw hp).le h

/-- **Approximate matching**: with `κ(w) > 0`, if a model's mixture law `c_w(q)` and the true one
`c_w(p)` are within `δ₁` and `δ₂` of an observed `r`, then `‖p − q‖₁ ≤ (δ₁ + δ₂)/κ(w)`. Stated on
the unit ball, which holds the laws. -/
theorem approx_matching {m : ℕ} (hm : 1 ≤ m) {w : ℕ → ℝ} (hw : ∀ k ∈ Finset.Icc 2 m, 0 ≤ w k)
    (hκ : 0 < margin m w) {p q r : ℝ[G]} (hp : l1 p ≤ 1) (hq : l1 q ≤ 1) {δ₁ δ₂ : ℝ}
    (h₁ : l1 (mixLaw m w q - r) ≤ δ₁) (h₂ : l1 (mixLaw m w p - r) ≤ δ₂) :
    l1 (p - q) ≤ (δ₁ + δ₂) / margin m w := by
  rw [le_div_iff₀ hκ, mul_comm]
  have hb := margin_bound hm hw hp hq
  have ht : l1 (mixLaw m w p - mixLaw m w q) ≤ l1 (mixLaw m w p - r) + l1 (mixLaw m w q - r) := by
    have e : mixLaw m w p - mixLaw m w q = (mixLaw m w p - r) + -(mixLaw m w q - r) := by abel
    rw [e, ← l1_neg (mixLaw m w q - r)]
    exact l1_add_le _ _
  linarith

/-! ### Noise that mostly leaves a sample alone -/

/-- **Noise costs at most `1 − 2ε`**: for `θ = (1 − ε)·δ₀ + ε·ν`, `ν` a law, `0 ≤ ε ≤ 1`,
`(1 − 2ε)·‖f‖₁ ≤ ‖θ·f‖₁`. -/
theorem l1_noise_mul_ge {ε : ℝ} (hε0 : 0 ≤ ε) (hε1 : ε ≤ 1) {ν : ℝ[G]} (hν : IsLaw ν)
    (f : ℝ[G]) : (1 - 2 * ε) * l1 f ≤ l1 (((1 - ε) • pt 0 + ε • ν) * f) := by
  have h : ((1 - ε) • pt 0 + ε • ν) * f = (1 - ε) • f + ε • (ν * f) := by
    rw [add_mul, smul_mul_assoc, smul_mul_assoc, pt_zero, one_mul]
  rw [h]
  have h1 := l1_le_add_add ((1 - ε) • f) (ε • (ν * f))
  rw [l1_smul, l1_smul, abs_of_nonneg (by linarith : 0 ≤ 1 - ε), abs_of_nonneg hε0] at h1
  have h2 : l1 (ν * f) ≤ l1 f := by
    calc l1 (ν * f) ≤ l1 ν * l1 f := l1_mul_le _ _
      _ = l1 f := by rw [l1_of_isLaw hν, one_mul]
  nlinarith [mul_le_mul_of_nonneg_left h2 hε0]

/-- **The bound through noise**: `(1 − 2ε)·κ(w)·‖f − g‖₁ ≤ ‖θ·c_w(f) − θ·c_w(g)‖₁`, when
`ε ≤ 1/2` or `κ(w) ≥ 0`. Without either it fails (`noise_bound_needs_sign`). -/
theorem noise_bound {m : ℕ} (hm : 1 ≤ m) {w : ℕ → ℝ} (hw : ∀ k ∈ Finset.Icc 2 m, 0 ≤ w k)
    {ε : ℝ} (hε0 : 0 ≤ ε) (hε1 : ε ≤ 1) (hεκ : ε ≤ 1 / 2 ∨ 0 ≤ margin m w) {ν : ℝ[G]}
    (hν : IsLaw ν) {f g : ℝ[G]} (hf : l1 f ≤ 1) (hg : l1 g ≤ 1) :
    (1 - 2 * ε) * margin m w * l1 (f - g) ≤
      l1 (((1 - ε) • pt 0 + ε • ν) * mixLaw m w f - ((1 - ε) • pt 0 + ε • ν) * mixLaw m w g) := by
  rw [← mul_sub]
  have hb := margin_bound hm hw hf hg
  have hn := l1_noise_mul_ge hε0 hε1 hν (mixLaw m w f - mixLaw m w g)
  by_cases hε : ε ≤ 1 / 2
  · have h0 : 0 ≤ 1 - 2 * ε := by linarith
    calc (1 - 2 * ε) * margin m w * l1 (f - g) = (1 - 2 * ε) * (margin m w * l1 (f - g)) := by
          ring
      _ ≤ (1 - 2 * ε) * l1 (mixLaw m w f - mixLaw m w g) := mul_le_mul_of_nonneg_left hb h0
      _ ≤ _ := hn
  · have hκ := hεκ.resolve_left hε
    have h0 : (1 - 2 * ε) * margin m w * l1 (f - g) ≤ 0 := by
      have := mul_nonneg hκ (l1_nonneg (f - g))
      push Not at hε
      nlinarith
    exact h0.trans (l1_nonneg _)

end Bound

/-! ### `ZMod 2` exactly -/

section ZMod2

theorem law2_eq_noise (ε : ℝ) : law2 (1 - ε) = (1 - ε) • pt 0 + ε • pt 1 := by
  apply ext_zmod2
  · simp [coeff_law2_zero, coeff_add]
  · simp [coeff_law2_one, coeff_add]

theorem eq_law2 {p : ℝ[ZMod 2]} (hp : IsLaw p) : p = law2 (p.coeff 0) := by
  have hm := hp.2
  rw [mass_eq_sum, sum_zmod2] at hm
  apply ext_zmod2
  · rw [coeff_law2_zero]
  · rw [coeff_law2_one]; linarith

/-- **The noise constant is attained on `ZMod 2`**: for `f` of mass `0`,
`‖law2 (1 − ε) · f‖₁ = |1 − 2ε|·‖f‖₁`. -/
theorem l1_law2_mul {f : ℝ[ZMod 2]} (hf : mass f = 0) (ε : ℝ) :
    l1 (law2 (1 - ε) * f) = |1 - 2 * ε| * l1 f := by
  have h1 : f.coeff 1 = -f.coeff 0 := by
    rw [mass_eq_sum, sum_zmod2] at hf; linarith
  rw [l1_eq_sum, l1_eq_sum, sum_zmod2, sum_zmod2, (coeff_mul_zmod2 _ _).1,
    (coeff_mul_zmod2 _ _).2, coeff_law2_zero, coeff_law2_one, h1]
  have e1 : (1 - ε) * f.coeff 0 + (1 - (1 - ε)) * -f.coeff 0 = (1 - 2 * ε) * f.coeff 0 := by ring
  have e2 : (1 - ε) * -f.coeff 0 + (1 - (1 - ε)) * f.coeff 0 = -((1 - 2 * ε) * f.coeff 0) := by
    ring
  rw [e1, e2, abs_neg, abs_neg, abs_mul]
  ring

/-- **At `ε = 1/2` the noise removes every difference.** -/
theorem law2_half_mul {f : ℝ[ZMod 2]} (hf : mass f = 0) : law2 (1 / 2) * f = 0 := by
  have h := l1_law2_mul hf (1 / 2)
  norm_num at h
  exact eq_zero_of_l1_eq_zero h

theorem l1_law2_sub (x y : ℝ) : l1 (law2 x - law2 y) = 2 * |x - y| := by
  rw [l1_eq_sum, sum_zmod2, coeff_sub, Finsupp.sub_apply, Finsupp.sub_apply, coeff_law2_zero,
    coeff_law2_zero, coeff_law2_one, coeff_law2_one, show 1 - x - (1 - y) = -(x - y) by ring,
    abs_neg]
  ring

/-- **The distance of two compound laws on `ZMod 2`**:
`‖compound λ μ (law2 x) − compound λ μ (law2 y)‖₁ = 2·|x − y|·|λ + 2μ·(x + y − 1)|`. -/
theorem l1_compound_law2_sub (lam mu x y : ℝ) :
    l1 (compound lam mu (law2 x) - compound lam mu (law2 y)) =
      2 * |x - y| * |lam + 2 * mu * (x + y - 1)| := by
  have e0 : (compound lam mu (law2 x) - compound lam mu (law2 y)).coeff 0 =
      (x - y) * (lam + 2 * mu * (x + y - 1)) := by
    rw [coeff_sub, Finsupp.sub_apply, coeff_compound, coeff_compound, (coeff_mul_zmod2 _ _).1,
      (coeff_mul_zmod2 _ _).1]
    simp only [coeff_law2_zero, coeff_law2_one]
    ring
  have e1 : (compound lam mu (law2 x) - compound lam mu (law2 y)).coeff 1 =
      -((x - y) * (lam + 2 * mu * (x + y - 1))) := by
    rw [coeff_sub, Finsupp.sub_apply, coeff_compound, coeff_compound, (coeff_mul_zmod2 _ _).2,
      (coeff_mul_zmod2 _ _).2]
    simp only [coeff_law2_zero, coeff_law2_one]
    ring
  rw [l1_eq_sum, sum_zmod2, e0, e1, abs_neg, abs_mul]
  ring

/-- **The margin is the best constant**: for `0 ≤ 2μ ≤ λ` and every `K > λ − 2μ` there are laws
`p ≠ q` on `ZMod 2` with `‖compound λ μ p − compound λ μ q‖₁ < K·‖p − q‖₁`. -/
theorem margin_sharp {lam mu : ℝ} (hmu : 0 ≤ mu) (hlam : 2 * mu ≤ lam) {K : ℝ}
    (hK : lam - 2 * mu < K) :
    ∃ p q : ℝ[ZMod 2], IsLaw p ∧ IsLaw q ∧ p ≠ q ∧
      l1 (compound lam mu p - compound lam mu q) < K * l1 (p - q) := by
  obtain ⟨d, hd⟩ : ∃ d, d = K - (lam - 2 * mu) := ⟨_, rfl⟩
  have hd0 : 0 < d := by rw [hd]; linarith
  obtain ⟨y, hy⟩ : ∃ y, y = min 1 (d / (4 * mu + 1)) := ⟨_, rfl⟩
  have h4 : 0 < 4 * mu + 1 := by linarith
  have hy0 : 0 < y := by rw [hy]; exact lt_min one_pos (by positivity)
  have hy1 : y ≤ 1 := by rw [hy]; exact min_le_left _ _
  have hy2 : y ≤ d / (4 * mu + 1) := by rw [hy]; exact min_le_right _ _
  rw [le_div_iff₀ h4] at hy2
  have hlt : lam + 2 * mu * (0 + y - 1) < K := by nlinarith [mul_nonneg hmu hy0.le]
  refine ⟨law2 0, law2 y, isLaw_law2 le_rfl zero_le_one, isLaw_law2 hy0.le hy1, fun h => ?_, ?_⟩
  · have := congrArg (fun z => z.coeff 0) h
    simp only [coeff_law2_zero] at this
    linarith
  · rw [l1_compound_law2_sub, l1_law2_sub, zero_sub, abs_neg, abs_of_pos hy0,
      abs_of_nonneg (by nlinarith [mul_nonneg hmu hy0.le] : 0 ≤ lam + 2 * mu * (0 + y - 1))]
    nlinarith [mul_lt_mul_of_pos_left hlt (by linarith : 0 < 2 * y)]

/-- **At the threshold the distance is quadratic**: at `λ = 2μ`, `μ ≥ 0`, `η ≥ 0`, the compound
laws of `law2 0` and `law2 η` are at distance `4μη²`, which is `μ·‖law2 0 − law2 η‖₁²`. -/
theorem threshold_pair {lam mu : ℝ} (hmu : 0 ≤ mu) (hlam : lam = 2 * mu) {eta : ℝ}
    (heta : 0 ≤ eta) :
    l1 (compound lam mu (law2 0) - compound lam mu (law2 eta)) = 4 * mu * eta ^ 2 ∧
      4 * mu * eta ^ 2 = mu * l1 (law2 0 - law2 eta) ^ 2 := by
  refine ⟨?_, ?_⟩
  · rw [l1_compound_law2_sub, hlam, zero_sub, abs_neg, abs_of_nonneg heta,
      show 2 * mu + 2 * mu * (0 + eta - 1) = 2 * mu * eta by ring,
      abs_of_nonneg (by positivity : 0 ≤ 2 * mu * eta)]
    ring
  · rw [l1_law2_sub, zero_sub, abs_neg, abs_of_nonneg heta]
    ring

/-- **…and no linear bound holds there, only a quadratic one**: at `λ = 2μ`, `μ ≥ 0`, for laws
`p, q` on `ZMod 2`, `μ·‖p − q‖₁² ≤ ‖compound λ μ p − compound λ μ q‖₁`. -/
theorem threshold_lower {lam mu : ℝ} (hmu : 0 ≤ mu) (hlam : lam = 2 * mu) {p q : ℝ[ZMod 2]}
    (hp : IsLaw p) (hq : IsLaw q) :
    mu * l1 (p - q) ^ 2 ≤ l1 (compound lam mu p - compound lam mu q) := by
  have hx := hp.1 0
  have hy := hq.1 0
  rw [eq_law2 hp, eq_law2 hq, l1_compound_law2_sub, l1_law2_sub, hlam,
    show 2 * mu + 2 * mu * (p.coeff 0 + q.coeff 0 - 1) = 2 * mu * (p.coeff 0 + q.coeff 0) by ring,
    abs_of_nonneg (by positivity : 0 ≤ 2 * mu * (p.coeff 0 + q.coeff 0))]
  have hle : |p.coeff 0 - q.coeff 0| ≤ p.coeff 0 + q.coeff 0 :=
    abs_sub_le_iff.2 ⟨by linarith, by linarith⟩
  have h := mul_le_mul_of_nonneg_left hle
    (by positivity : 0 ≤ 4 * mu * |p.coeff 0 - q.coeff 0|)
  nlinarith [h]

/-- **Beyond the threshold**: for `2μ > λ ≥ 0`, `law2 0` and `law2 ((2μ − λ)/(2μ))` are different
laws with one compound law. -/
theorem beyond_twin {lam mu : ℝ} (hlam : 0 ≤ lam) (h : lam < 2 * mu) :
    IsLaw (law2 0) ∧ IsLaw (law2 ((2 * mu - lam) / (2 * mu))) ∧
      law2 0 ≠ law2 ((2 * mu - lam) / (2 * mu)) ∧
      compound lam mu (law2 0) = compound lam mu (law2 ((2 * mu - lam) / (2 * mu))) := by
  have hmu : 0 < 2 * mu := by linarith
  have hmu' : mu ≠ 0 := by linarith
  have hy0 : 0 < (2 * mu - lam) / (2 * mu) := div_pos (by linarith) hmu
  have hy1 : (2 * mu - lam) / (2 * mu) ≤ 1 := by rw [div_le_one hmu]; linarith
  refine ⟨isLaw_law2 le_rfl zero_le_one, isLaw_law2 hy0.le hy1, fun he => ?_, ?_⟩
  · have := congrArg (fun z => z.coeff 0) he
    simp only [coeff_law2_zero] at this
    linarith
  · refine sub_eq_zero.1 (eq_zero_of_l1_eq_zero ?_)
    rw [l1_compound_law2_sub]
    have e : lam + 2 * mu * (0 + (2 * mu - lam) / (2 * mu) - 1) = 0 := by
      field_simp
      ring
    rw [e, abs_zero, mul_zero]

/-- **The sign condition of `noise_bound` is needed**: with `κ = −2` (`λ = 0`, `μ = 1`) and
`ε = 1`, `ν = δ₀`, the inequality fails for `law2 0` and `law2 (1/2)`. -/
theorem noise_bound_needs_sign :
    ¬ ((1 - 2 * (1 : ℝ)) * margin 2 (twoTalk 0 1) * l1 (law2 0 - law2 (1 / 2)) ≤
      l1 (((1 - (1 : ℝ)) • pt 0 + (1 : ℝ) • pt 0) * mixLaw 2 (twoTalk 0 1) (law2 0) -
        ((1 - (1 : ℝ)) • pt 0 + (1 : ℝ) • pt 0) * mixLaw 2 (twoTalk 0 1) (law2 (1 / 2)))) := by
  have hθ : (1 - (1 : ℝ)) • pt (0 : ZMod 2) + (1 : ℝ) • pt 0 = 1 := by
    rw [sub_self, zero_smul, zero_add, one_smul, pt_zero]
  rw [hθ, one_mul, one_mul, mixLaw_twoTalk, mixLaw_twoTalk, margin_twoTalk, l1_compound_law2_sub,
    l1_law2_sub]
  norm_num

end ZMod2

/-! ### Instances -/

/-- **Instance, the bound**: on `ZMod 2` with `λ = 1`, `μ = 1/4`, `p = law2 0`, `q = law2 (1/2)`:
the margin is `1/2`, `‖p − q‖₁ = 1` and the compound laws are at distance `3/4`. -/
theorem bound_instance :
    IsLaw (law2 0) ∧ IsLaw (law2 (1 / 2)) ∧ margin 2 (twoTalk 1 (1 / 4)) = 1 / 2 ∧
      l1 (law2 0 - law2 (1 / 2)) = 1 ∧
      l1 (compound 1 (1 / 4) (law2 0) - compound 1 (1 / 4) (law2 (1 / 2))) = 3 / 4 ∧
      margin 2 (twoTalk 1 (1 / 4)) * l1 (law2 0 - law2 (1 / 2)) ≤
        l1 (compound 1 (1 / 4) (law2 0) - compound 1 (1 / 4) (law2 (1 / 2))) := by
  refine ⟨isLaw_law2 le_rfl zero_le_one, isLaw_law2 (by norm_num) (by norm_num), ?_, ?_, ?_, ?_⟩
  · rw [margin_twoTalk]; norm_num
  · rw [l1_law2_sub]; norm_num
  · rw [l1_compound_law2_sub]; norm_num
  · rw [margin_twoTalk, l1_law2_sub, l1_compound_law2_sub]; norm_num

/-- **Instance, noise**: `law2 (3/4) = (1 − 1/4)·δ₀ + (1/4)·δ₁` with `δ₁` a law and `ε = 1/4`, so
the constant `1 − 2ε` is `1/2`. -/
theorem noise_instance :
    law2 (3 / 4) = (1 - 1 / 4 : ℝ) • pt 0 + (1 / 4 : ℝ) • pt 1 ∧ IsLaw (pt (1 : ZMod 2)) ∧
      (0 : ℝ) ≤ 1 / 4 ∧ (1 / 4 : ℝ) ≤ 1 / 2 ∧ 1 - 2 * (1 / 4 : ℝ) = 1 / 2 := by
  refine ⟨?_, isLaw_pt 1, by norm_num, by norm_num, by norm_num⟩
  rw [← law2_eq_noise]
  norm_num

/-! ### Attempt: the sup norm -/

section SupNorm

variable {G : Type*} [AddCommGroup G]

/-- The sup norm `‖f‖_∞ = sup_g |f(g)|`. -/
noncomputable def linf (f : ℝ[G]) : ℝ := ⨆ g, |f.coeff g|

theorem bddAbove_abs_coeff (f : ℝ[G]) : BddAbove (Set.range fun g => |f.coeff g|) := by
  obtain ⟨x, hx⟩ := exists_max_abs f
  exact ⟨|f.coeff x|, by rintro _ ⟨g, rfl⟩; exact hx g⟩

theorem abs_le_linf (f : ℝ[G]) (g : G) : |f.coeff g| ≤ linf f :=
  le_ciSup (bddAbove_abs_coeff f) g

theorem linf_le {f : ℝ[G]} {c : ℝ} (h : ∀ g, |f.coeff g| ≤ c) : linf f ≤ c :=
  ciSup_le h

theorem linf_nonneg (f : ℝ[G]) : 0 ≤ linf f :=
  (abs_nonneg _).trans (abs_le_linf f 0)

theorem linf_zero : linf (0 : ℝ[G]) = 0 :=
  le_antisymm (linf_le fun g => by simp) (linf_nonneg _)

theorem linf_add_le (f g : ℝ[G]) : linf (f + g) ≤ linf f + linf g :=
  linf_le fun x => by
    rw [coeff_add, Finsupp.add_apply]
    exact (abs_add_le _ _).trans (add_le_add (abs_le_linf f x) (abs_le_linf g x))

omit [AddCommGroup G] in
theorem linf_neg (f : ℝ[G]) : linf (-f) = linf f := by
  simp only [linf, coeff_neg, Finsupp.neg_apply, abs_neg]

theorem linf_le_add_add (a b : ℝ[G]) : linf a ≤ linf (a + b) + linf b := by
  have h := linf_add_le (a + b) (-b)
  rwa [add_neg_cancel_right, linf_neg] at h

theorem linf_smul (c : ℝ) (f : ℝ[G]) : linf (c • f) = |c| * linf f := by
  rw [linf, linf, Real.mul_iSup_of_nonneg (abs_nonneg c)]
  congr 1
  funext g
  rw [coeff_smul, Finsupp.smul_apply, smul_eq_mul, abs_mul]

theorem linf_sum_le {ι : Type*} (s : Finset ι) (F : ι → ℝ[G]) :
    linf (∑ i ∈ s, F i) ≤ ∑ i ∈ s, linf (F i) := by
  classical
  induction s using Finset.induction_on with
  | empty => rw [Finset.sum_empty, Finset.sum_empty, linf_zero]
  | insert a s ha ih =>
    rw [Finset.sum_insert ha, Finset.sum_insert ha]
    linarith [linf_add_le (F a) (∑ i ∈ s, F i)]

/-- **`‖h·f‖_∞ ≤ ‖h‖₁·‖f‖_∞`**, through `(h·f)(x) = Σ_a h(a)·f(x − a)`, so a law does not increase
the sup norm. -/
theorem linf_mul_le (h f : ℝ[G]) : linf (h * f) ≤ l1 h * linf f := by
  refine linf_le fun x => ?_
  rw [coeff_mul_apply_left, Finsupp.sum, l1_def, Finset.sum_mul]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun a _ => ?_)
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (abs_le_linf f _) (abs_nonneg _)

theorem linf_pow_sub_pow_le {f g : ℝ[G]} (hf : l1 f ≤ 1) (hg : l1 g ≤ 1) (k : ℕ) :
    linf (f ^ k - g ^ k) ≤ k * linf (f - g) := by
  induction k with
  | zero => rw [pow_zero, pow_zero, sub_self, linf_zero, Nat.cast_zero, zero_mul]
  | succ k ih =>
    have h : f ^ (k + 1) - g ^ (k + 1) = f * (f ^ k - g ^ k) + g ^ k * (f - g) := by ring
    rw [h]
    have h1 : l1 f * linf (f ^ k - g ^ k) ≤ 1 * (k * linf (f - g)) :=
      mul_le_mul hf ih (linf_nonneg _) zero_le_one
    have h2 : l1 (g ^ k) * linf (f - g) ≤ 1 * linf (f - g) :=
      mul_le_mul_of_nonneg_right (l1_pow_le hg k) (linf_nonneg _)
    calc linf (f * (f ^ k - g ^ k) + g ^ k * (f - g))
        ≤ linf (f * (f ^ k - g ^ k)) + linf (g ^ k * (f - g)) := linf_add_le _ _
      _ ≤ l1 f * linf (f ^ k - g ^ k) + l1 (g ^ k) * linf (f - g) :=
          add_le_add (linf_mul_le _ _) (linf_mul_le _ _)
      _ ≤ 1 * (k * linf (f - g)) + 1 * linf (f - g) := add_le_add h1 h2
      _ = ((k + 1 : ℕ) : ℝ) * linf (f - g) := by push_cast; ring

/-- **Attempt, the sup norm**: `κ(w)·‖f − g‖_∞ ≤ ‖c_w(f) − c_w(g)‖_∞` on the `ℓ¹` unit ball, so for
laws. -/
theorem margin_bound_linf {m : ℕ} (hm : 1 ≤ m) {w : ℕ → ℝ} (hw : ∀ k ∈ Finset.Icc 2 m, 0 ≤ w k)
    {f g : ℝ[G]} (hf : l1 f ≤ 1) (hg : l1 g ≤ 1) :
    margin m w * linf (f - g) ≤ linf (mixLaw m w f - mixLaw m w g) := by
  obtain ⟨R, hR⟩ : ∃ R, R = ∑ k ∈ Finset.Icc 2 m, w k • (f ^ k - g ^ k) := ⟨_, rfl⟩
  have hdiff : mixLaw m w f - mixLaw m w g = w 1 • (f - g) + R := by
    rw [mixLaw_sub, sum_range_split hm, hR, pow_zero, pow_zero, sub_self, smul_zero, zero_add,
      pow_one, pow_one]
  have hRle : linf R ≤ (∑ k ∈ Finset.Icc 2 m, (k : ℝ) * w k) * linf (f - g) := by
    rw [hR, Finset.sum_mul]
    refine (linf_sum_le _ _).trans (Finset.sum_le_sum fun k hk => ?_)
    rw [linf_smul, abs_of_nonneg (hw k hk)]
    calc w k * linf (f ^ k - g ^ k) ≤ w k * (k * linf (f - g)) :=
          mul_le_mul_of_nonneg_left (linf_pow_sub_pow_le hf hg k) (hw k hk)
      _ = k * w k * linf (f - g) := by ring
  have h1 : w 1 * linf (f - g) ≤ linf (w 1 • (f - g)) := by
    rw [linf_smul]; exact mul_le_mul_of_nonneg_right (le_abs_self _) (linf_nonneg _)
  rw [hdiff, margin, sub_mul]
  linarith [linf_le_add_add (w 1 • (f - g)) R]

end SupNorm

/-! ### Attempt: measures -/

section Measures

open MeasureTheory

open scoped NNReal

variable {E : Type*} [MeasurableSpace E]

/-- The distance `sup |∫f dμ − ∫f dν|` over measurable `f` with `|f| ≤ 1`. -/
noncomputable def testDist (μ ν : Measure E) : ℝ :=
  sSup {r | ∃ f : E → ℝ, Measurable f ∧ (∀ x, |f x| ≤ 1) ∧ r = |∫ x, f x ∂μ - ∫ x, f x ∂ν|}

theorem abs_integral_le {μ : Measure E} [IsFiniteMeasure μ] {f : E → ℝ} {c : ℝ}
    (hf : ∀ x, |f x| ≤ c) : |∫ x, f x ∂μ| ≤ c * μ.real Set.univ := by
  rw [← Real.norm_eq_abs]
  exact norm_integral_le_of_norm_le_const
    (ae_of_all _ fun x => by rw [Real.norm_eq_abs]; exact hf x)

theorem integrable_of_abs_le {μ : Measure E} [IsFiniteMeasure μ] {f : E → ℝ} (hf : Measurable f)
    {c : ℝ} (h : ∀ x, |f x| ≤ c) : Integrable f μ :=
  Integrable.of_bound hf.aestronglyMeasurable c
    (ae_of_all _ fun x => by rw [Real.norm_eq_abs]; exact h x)

theorem bddAbove_testDist (μ ν : Measure E) [IsFiniteMeasure μ] [IsFiniteMeasure ν] :
    BddAbove
      {r | ∃ f : E → ℝ, Measurable f ∧ (∀ x, |f x| ≤ 1) ∧ r = |∫ x, f x ∂μ - ∫ x, f x ∂ν|} := by
  refine ⟨μ.real Set.univ + ν.real Set.univ, ?_⟩
  rintro _ ⟨f, -, h1, rfl⟩
  have a := abs_integral_le (μ := μ) h1
  have b := abs_integral_le (μ := ν) h1
  rw [one_mul] at a b
  exact (abs_sub _ _).trans (add_le_add a b)

theorem le_testDist {μ ν : Measure E} [IsFiniteMeasure μ] [IsFiniteMeasure ν] {f : E → ℝ}
    (hf : Measurable f) (h1 : ∀ x, |f x| ≤ 1) : |∫ x, f x ∂μ - ∫ x, f x ∂ν| ≤ testDist μ ν :=
  le_csSup (bddAbove_testDist μ ν) ⟨f, hf, h1, rfl⟩

theorem testDist_le {μ ν : Measure E} {c : ℝ}
    (h : ∀ f : E → ℝ, Measurable f → (∀ x, |f x| ≤ 1) → |∫ x, f x ∂μ - ∫ x, f x ∂ν| ≤ c) :
    testDist μ ν ≤ c :=
  csSup_le ⟨_, fun _ => (0 : ℝ), measurable_const, fun _ => by norm_num, rfl⟩
    (by rintro _ ⟨f, hf, h1, rfl⟩; exact h f hf h1)

theorem testDist_nonneg (μ ν : Measure E) [IsFiniteMeasure μ] [IsFiniteMeasure ν] :
    0 ≤ testDist μ ν :=
  (abs_nonneg _).trans (le_testDist (f := fun _ => (0 : ℝ)) measurable_const fun _ => by norm_num)

variable [AddMonoid E] [MeasurableAdd₂ E]

/-- **A test against two self-convolutions**: `|∫f d(μ ∗ μ) − ∫f d(ν ∗ ν)| ≤ 2·dist(μ, ν)`, by
`∫∫ f(x + y) dμ dμ − ∫∫ f(x + y) dν dν`, split at `∫∫ f(x + y) dμ(y) dν(x)`. -/
theorem conv_self_le {μ ν : Measure E} [IsProbabilityMeasure μ] [IsProbabilityMeasure ν]
    {f : E → ℝ} (hf : Measurable f) (h1 : ∀ x, |f x| ≤ 1) :
    |∫ x, f x ∂(μ ∗ μ) - ∫ x, f x ∂(ν ∗ ν)| ≤ 2 * testDist μ ν := by
  rw [integral_conv (integrable_of_abs_le hf h1), integral_conv (integrable_of_abs_le hf h1)]
  have hsm : StronglyMeasurable fun p : E × E => f (p.1 + p.2) :=
    (hf.comp measurable_add).stronglyMeasurable
  have hFm : Measurable fun x => ∫ y, f (x + y) ∂μ :=
    (hsm.integral_prod_right' (ν := μ)).measurable
  have hHm : Measurable fun x => ∫ y, f (x + y) ∂ν :=
    (hsm.integral_prod_right' (ν := ν)).measurable
  have hF1 : ∀ x, |∫ y, f (x + y) ∂μ| ≤ 1 := fun x => by
    simpa using abs_integral_le (μ := μ) fun y => h1 (x + y)
  have hH1 : ∀ x, |∫ y, f (x + y) ∂ν| ≤ 1 := fun x => by
    simpa using abs_integral_le (μ := ν) fun y => h1 (x + y)
  have hA : |∫ x, ∫ y, f (x + y) ∂μ ∂μ - ∫ x, ∫ y, f (x + y) ∂μ ∂ν| ≤ testDist μ ν :=
    le_testDist hFm hF1
  have hB : |∫ x, ∫ y, f (x + y) ∂μ ∂ν - ∫ x, ∫ y, f (x + y) ∂ν ∂ν| ≤ testDist μ ν := by
    rw [← integral_sub (integrable_of_abs_le hFm hF1) (integrable_of_abs_le hHm hH1)]
    simpa using abs_integral_le (μ := ν) (c := testDist μ ν) fun x =>
      le_testDist (hf.comp (measurable_const_add x)) fun y => h1 (x + y)
  calc |∫ x, ∫ y, f (x + y) ∂μ ∂μ - ∫ x, ∫ y, f (x + y) ∂ν ∂ν|
      = |(∫ x, ∫ y, f (x + y) ∂μ ∂μ - ∫ x, ∫ y, f (x + y) ∂μ ∂ν) +
          (∫ x, ∫ y, f (x + y) ∂μ ∂ν - ∫ x, ∫ y, f (x + y) ∂ν ∂ν)| := by
        congr 1; ring
    _ ≤ _ := abs_add_le _ _
    _ ≤ testDist μ ν + testDist μ ν := add_le_add hA hB
    _ = 2 * testDist μ ν := by ring

/-- **Attempt, measures**: for probability measures `μ, ν` on `E` and `l, m ≥ 0`,
`(l − 2m)·dist(μ, ν) ≤ dist(l•μ + m•(μ ∗ μ), l•ν + m•(ν ∗ ν))`. -/
theorem compound_measure_bound {μ ν : Measure E} [IsProbabilityMeasure μ]
    [IsProbabilityMeasure ν] (l m : ℝ≥0) :
    ((l : ℝ) - 2 * m) * testDist μ ν ≤ testDist (l • μ + m • (μ ∗ μ)) (l • ν + m • (ν ∗ ν)) := by
  obtain ⟨D, hD⟩ : ∃ D, D = testDist (l • μ + m • (μ ∗ μ)) (l • ν + m • (ν ∗ ν)) := ⟨_, rfl⟩
  rw [← hD]
  have hD0 : 0 ≤ D := by rw [hD]; exact testDist_nonneg _ _
  have hl : (0 : ℝ) ≤ l := NNReal.coe_nonneg l
  have hm : (0 : ℝ) ≤ m := NNReal.coe_nonneg m
  have key : ∀ f : E → ℝ, Measurable f → (∀ x, |f x| ≤ 1) →
      (l : ℝ) * |∫ x, f x ∂μ - ∫ x, f x ∂ν| ≤ D + 2 * m * testDist μ ν := by
    intro f hf h1
    have hsplit : ∀ (ρ : Measure E) [IsFiniteMeasure ρ],
        ∫ x, f x ∂(l • ρ + m • (ρ ∗ ρ)) = l * ∫ x, f x ∂ρ + m * ∫ x, f x ∂(ρ ∗ ρ) := by
      intro ρ _
      rw [integral_add_measure (integrable_of_abs_le hf h1) (integrable_of_abs_le hf h1),
        integral_smul_nnreal_measure, integral_smul_nnreal_measure, NNReal.smul_def,
        NNReal.smul_def, smul_eq_mul, smul_eq_mul]
    have hle := le_testDist (μ := l • μ + m • (μ ∗ μ)) (ν := l • ν + m • (ν ∗ ν)) hf h1
    rw [hsplit μ, hsplit ν, ← hD] at hle
    have hc := conv_self_le (μ := μ) (ν := ν) hf h1
    have e : (l : ℝ) * (∫ x, f x ∂μ - ∫ x, f x ∂ν) =
        ((l * ∫ x, f x ∂μ + m * ∫ x, f x ∂(μ ∗ μ)) - (l * ∫ x, f x ∂ν + m * ∫ x, f x ∂(ν ∗ ν))) -
          m * (∫ x, f x ∂(μ ∗ μ) - ∫ x, f x ∂(ν ∗ ν)) := by ring
    calc (l : ℝ) * |∫ x, f x ∂μ - ∫ x, f x ∂ν| = |(l : ℝ) * (∫ x, f x ∂μ - ∫ x, f x ∂ν)| := by
          rw [abs_mul, abs_of_nonneg hl]
      _ ≤ |(l * ∫ x, f x ∂μ + m * ∫ x, f x ∂(μ ∗ μ)) -
            (l * ∫ x, f x ∂ν + m * ∫ x, f x ∂(ν ∗ ν))| +
          |(m : ℝ) * (∫ x, f x ∂(μ ∗ μ) - ∫ x, f x ∂(ν ∗ ν))| := by
          rw [e]; exact abs_sub _ _
      _ ≤ D + m * (2 * testDist μ ν) := by
          rw [abs_mul, abs_of_nonneg hm]
          exact add_le_add hle (mul_le_mul_of_nonneg_left hc hm)
      _ = D + 2 * m * testDist μ ν := by ring
  have ht := testDist_nonneg μ ν
  rcases eq_or_lt_of_le hl with h0 | hpos
  · rw [← h0]
    nlinarith [mul_nonneg hm ht]
  · have h : testDist μ ν ≤ (D + 2 * m * testDist μ ν) / l :=
      testDist_le fun f hf h1 => by rw [le_div_iff₀ hpos, mul_comm]; exact key f hf h1
    rw [le_div_iff₀ hpos] at h
    nlinarith [h]

end Measures

#print axioms l1_def
#print axioms l1_eq_sum_of_subset
#print axioms l1_eq_sum
#print axioms l1_nonneg
#print axioms l1_zero
#print axioms l1_add_le
#print axioms l1_neg
#print axioms l1_sub_comm
#print axioms l1_le_add_add
#print axioms l1_smul
#print axioms l1_single
#print axioms l1_one
#print axioms l1_sum_le
#print axioms l1_mul_le
#print axioms l1_of_isLaw
#print axioms eq_zero_of_l1_eq_zero
#print axioms l1_pow_le
#print axioms l1_pow_sub_pow_le
#print axioms sum_range_split
#print axioms mixLaw_sub
#print axioms margin_bound
#print axioms mixLaw_twoTalk
#print axioms margin_twoTalk
#print axioms compound_bound
#print axioms eq_of_mixLaw_eq
#print axioms eq_of_mixLaw_eq_isLaw
#print axioms approx_matching
#print axioms l1_noise_mul_ge
#print axioms noise_bound
#print axioms law2_eq_noise
#print axioms eq_law2
#print axioms l1_law2_mul
#print axioms law2_half_mul
#print axioms l1_law2_sub
#print axioms l1_compound_law2_sub
#print axioms margin_sharp
#print axioms threshold_pair
#print axioms threshold_lower
#print axioms beyond_twin
#print axioms noise_bound_needs_sign
#print axioms bound_instance
#print axioms noise_instance
#print axioms bddAbove_abs_coeff
#print axioms abs_le_linf
#print axioms linf_le
#print axioms linf_nonneg
#print axioms linf_zero
#print axioms linf_add_le
#print axioms linf_neg
#print axioms linf_le_add_add
#print axioms linf_smul
#print axioms linf_sum_le
#print axioms linf_mul_le
#print axioms linf_pow_sub_pow_le
#print axioms margin_bound_linf
#print axioms abs_integral_le
#print axioms integrable_of_abs_le
#print axioms bddAbove_testDist
#print axioms le_testDist
#print axioms testDist_le
#print axioms testDist_nonneg
#print axioms conv_self_le
#print axioms compound_measure_bound

end TimeFrequency.MixtureLawStability
