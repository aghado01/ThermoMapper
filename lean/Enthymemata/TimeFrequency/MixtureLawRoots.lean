import Mathlib.Algebra.MonoidAlgebra.NoZeroDivisors
import Mathlib.Algebra.Group.UniqueProds.VectorSpace
import Mathlib.Algebra.Order.Chebyshev
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.RingTheory.Nilpotent.Basic
import Mathlib.Algebra.Group.Subgroup.Finite
import Mathlib.Data.ZMod.Defs
import Mathlib.Data.ZMod.Basic

/-! # The law of one source from the law of a sum of two: square roots under convolution

Two independent sources with one law `p` on a commutative group `G` have a sum with law `p ∗ p`.
In the group algebra `ℝ[G]` that is the square `p * p`, so the question whether the mixture fixes
the law of one source is a question about square roots.

* In a commutative ring the idempotents give square roots of one, `(1 − 2e)² = 1`; with `2` a unit
  this is a bijection, and the roots of a unit `p` are exactly the `(1 − 2e) p`.
* `ℝ[G]` has no nilpotents for every commutative group `G`: the value of `d * d̃` at `0` is the sum
  of the squares of `d`. An idempotent is symmetric and its squares sum to `e(0) ≤ 1`.
* On any commutative group supports add under convolution, translation preserves determinacy, and a
  point mass is determined exactly when no nonzero element has order two.
* Over a group with unique sums (`ℤ`, every vector space over `ℚ`) every root of `p` is `±p`, and
  two elements of equal nonzero mass with one `m`-th power are equal: every law is determined, for
  any number of sources. Sets are not determined by their sumsets and two unknown laws are not
  determined by their convolution.
* On a finite group twins come from subgroups, `2 u_H ∗ p − p`; they survive every shift that maps
  the subgroup onto itself; the law roots of `u_H` are the uniform laws on the cosets `a + H` with
  `a + a ∈ H`; and near the uniform law every root of mass one of a unit law is a law. -/

open AddMonoidAlgebra Finset

open scoped AddMonoidAlgebra Pointwise

namespace TimeFrequency.MixtureLawRoots

/-! ### Part 1: the algebra of roots in a commutative ring -/

section Ring

variable {R : Type*} [CommRing R]

/-- **An idempotent gives a square root of one**: `(1 − 2e)² = 1`. -/
theorem one_sub_two_mul_self {e : R} (he : IsIdempotentElem e) :
    (1 - 2 * e) * (1 - 2 * e) = 1 := by
  have h : e * e = e := he
  linear_combination 4 * h

/-- So `(1 − 2e) p` is a square root of `p²` for every `p`. -/
theorem root_of_idempotent {e : R} (he : IsIdempotentElem e) (p : R) :
    ((1 - 2 * e) * p) * ((1 - 2 * e) * p) = p * p := by
  linear_combination (p * p) * one_sub_two_mul_self he

/-- **With `2` a unit, `e ↦ 1 − 2e` is a bijection from the idempotents onto the square roots of
one**, with inverse `ε ↦ (1 − ε)/2`. -/
noncomputable def idempotentEquiv (h2 : IsUnit (2 : R)) :
    {e : R // IsIdempotentElem e} ≃ {ε : R // ε * ε = 1} where
  toFun e := ⟨1 - 2 * e, one_sub_two_mul_self e.2⟩
  invFun ε := ⟨↑h2.unit⁻¹ * (1 - ε), by
    have hw : (↑h2.unit⁻¹ : R) * 2 = 1 := h2.val_inv_mul
    have hε : ε.1 * ε.1 = 1 := ε.2
    change _ * _ = _
    linear_combination ((↑h2.unit⁻¹ : R) * ↑h2.unit⁻¹) * hε +
      ((↑h2.unit⁻¹ : R) * (1 - ε.1)) * hw⟩
  left_inv e := by
    have hw : (↑h2.unit⁻¹ : R) * 2 = 1 := h2.val_inv_mul
    apply Subtype.ext
    change (↑h2.unit⁻¹ : R) * (1 - (1 - 2 * e.1)) = e.1
    linear_combination e.1 * hw
  right_inv ε := by
    have hw : (↑h2.unit⁻¹ : R) * 2 = 1 := h2.val_inv_mul
    apply Subtype.ext
    change 1 - 2 * ((↑h2.unit⁻¹ : R) * (1 - ε.1)) = ε.1
    linear_combination (-(1 - ε.1)) * hw

/-- **The roots of a unit**: `q² = p²` exactly when `q = ε p` with `ε² = 1`. -/
theorem mul_self_eq_iff_of_isUnit {p q : R} (hp : IsUnit p) :
    q * q = p * p ↔ ∃ ε : R, ε * ε = 1 ∧ q = ε * p := by
  have hw : (↑hp.unit⁻¹ : R) * p = 1 := hp.val_inv_mul
  constructor
  · intro h
    refine ⟨q * ↑hp.unit⁻¹, ?_, ?_⟩
    · linear_combination ((↑hp.unit⁻¹ : R) * ↑hp.unit⁻¹) * h + ((↑hp.unit⁻¹ : R) * p + 1) * hw
    · linear_combination (-q) * hw
  · rintro ⟨ε, hε, rfl⟩
    linear_combination (p * p) * hε

/-- **The roots of a unit through idempotents**: with `2` a unit, `q² = p²` exactly when
`q = (1 − 2e) p` for an idempotent `e`, and that `e` is unique. -/
theorem mul_self_eq_iff_idempotent {p q : R} (hp : IsUnit p) (h2 : IsUnit (2 : R)) :
    q * q = p * p ↔ ∃! e : R, IsIdempotentElem e ∧ q = (1 - 2 * e) * p := by
  constructor
  · intro h
    obtain ⟨ε, hε, hq⟩ := (mul_self_eq_iff_of_isUnit hp).1 h
    let e := (idempotentEquiv h2).symm ⟨ε, hε⟩
    have he : 1 - 2 * e.1 = ε := congrArg Subtype.val ((idempotentEquiv h2).apply_symm_apply _)
    refine ⟨e.1, ⟨e.2, by rw [he, hq]⟩, fun e' ⟨_, hq'⟩ => ?_⟩
    have h1 : (1 - 2 * e') * p = (1 - 2 * e.1) * p := by rw [← hq', he, hq]
    have h3 : 2 * e' = 2 * e.1 := by
      have := hp.mul_left_inj.1 h1
      linear_combination -this
    exact h2.mul_right_inj.1 h3
  · rintro ⟨e, ⟨he, rfl⟩, -⟩
    exact root_of_idempotent he p

/-- **Without zero divisors** the roots of `p²` are `p` and `−p`. -/
theorem mul_self_eq_iff_of_noZeroDivisors [NoZeroDivisors R] {p q : R} :
    q * q = p * p ↔ q = p ∨ q = -p :=
  mul_self_eq_mul_self_iff

end Ring

/-! ### Part 1, continued: the real group algebra has no nilpotents -/

section GroupAlgebra

variable {G : Type*} [AddCommGroup G]

omit [AddCommGroup G] in
theorem ext_coeff {x y : ℝ[G]} (h : ∀ g, x.coeff g = y.coeff g) : x = y :=
  coeff_injective (Finsupp.ext h)

/-- The point mass `δ_g`. -/
noncomputable abbrev pt (g : G) : ℝ[G] := single g 1

/-- The reflection `p̃(g) = p(−g)`, an algebra automorphism of `ℝ[G]`. -/
noncomputable def refl : ℝ[G] ≃ₐ[ℝ] ℝ[G] := domCongr ℝ ℝ (AddEquiv.neg G)

@[simp] theorem coeff_refl (p : ℝ[G]) (g : G) : (refl p).coeff g = p.coeff (-g) := by
  simp [refl]

@[simp] theorem refl_refl (p : ℝ[G]) : refl (refl p) = p :=
  ext_coeff fun g => by simp

/-- **The value of `d * d̃` at `0` is the sum of the squares of `d`.** -/
theorem coeff_mul_refl_zero (d : ℝ[G]) :
    (d * refl d).coeff 0 = ∑ g ∈ d.coeff.support, d.coeff g ^ 2 := by
  rw [coeff_mul_apply_left]
  simp [Finsupp.sum, sq]

theorem eq_zero_of_mul_refl {d : ℝ[G]} (h : d * refl d = 0) : d = 0 := by
  have h0 := coeff_mul_refl_zero d
  rw [h] at h0
  have hall := (Finset.sum_eq_zero_iff_of_nonneg (fun g _ => sq_nonneg (d.coeff g))).1
    (by simpa using h0.symm)
  apply coeff_injective
  rw [coeff_zero]
  refine Finsupp.support_eq_empty.1 (Finset.eq_empty_of_forall_notMem fun g hg => ?_)
  exact (Finsupp.mem_support_iff.1 hg) (pow_eq_zero_iff two_ne_zero |>.1 (hall g hg))

/-- **`ℝ[G]` has no nilpotents**: `d * d = 0` forces `d = 0`. With `s = d * d̃`, `s̃ = s` and
`s * s = 0`, so the squares of `s` sum to `0`; then those of `d` do. -/
theorem eq_zero_of_mul_self {d : ℝ[G]} (h : d * d = 0) : d = 0 := by
  have hrs : refl (d * refl d) = d * refl d := by rw [map_mul, refl_refl, mul_comm]
  have hss : (d * refl d) * refl (d * refl d) = 0 := by
    rw [hrs]
    calc d * refl d * (d * refl d) = (d * d) * refl (d * d) := by rw [map_mul]; ring
      _ = 0 := by rw [h, zero_mul]
  exact eq_zero_of_mul_refl (eq_zero_of_mul_refl hss)

instance instIsReduced : IsReduced ℝ[G] :=
  (isReduced_iff_pow_one_lt 2 one_lt_two).2 fun d hd => eq_zero_of_mul_self (by rwa [← sq])

/-- For an idempotent `e` and `a = e − e ẽ`, `a ã = 0`. -/
theorem idempotent_defect {e : ℝ[G]} (he : IsIdempotentElem e) :
    (e - e * refl e) * refl (e - e * refl e) = 0 := by
  rw [map_sub, map_mul, refl_refl]
  linear_combination (refl e * refl e - refl e) * he.eq

/-- **An idempotent is symmetric**: `ẽ = e`. -/
theorem refl_eq_of_idempotent {e : ℝ[G]} (he : IsIdempotentElem e) : refl e = e := by
  have h1 : e = e * refl e := sub_eq_zero.1 (eq_zero_of_mul_refl (idempotent_defect he))
  calc refl e = refl (e * refl e) := by rw [← h1]
    _ = e * refl e := by rw [map_mul, refl_refl, mul_comm]
    _ = e := h1.symm

/-- **The squares of an idempotent sum to `e(0)`.** -/
theorem sum_sq_of_idempotent {e : ℝ[G]} (he : IsIdempotentElem e) :
    ∑ g ∈ e.coeff.support, e.coeff g ^ 2 = e.coeff 0 := by
  rw [← coeff_mul_refl_zero, refl_eq_of_idempotent he, he.eq]

/-- **`0 ≤ e(0) ≤ 1` for an idempotent.** -/
theorem coeff_zero_mem_Icc {e : ℝ[G]} (he : IsIdempotentElem e) :
    0 ≤ e.coeff 0 ∧ e.coeff 0 ≤ 1 := by
  have hsq : e.coeff 0 ^ 2 ≤ e.coeff 0 := by
    by_cases h0 : e.coeff 0 = 0
    · simp [h0]
    · have := Finset.single_le_sum (f := fun g => e.coeff g ^ 2) (fun g _ => sq_nonneg _)
        (Finsupp.mem_support_iff.2 h0)
      rwa [sum_sq_of_idempotent he] at this
  constructor <;> nlinarith [sq_nonneg (e.coeff 0)]

/-! ### Part 2: laws on any commutative group -/

/-- The mass `∑ p(g)`, a ring homomorphism to `ℝ`. -/
noncomputable def mass : ℝ[G] →ₐ[ℝ] ℝ := lift ℝ ℝ G 1

theorem mass_apply (p : ℝ[G]) : mass p = p.coeff.sum fun _ b => b := by
  simp [mass, lift_apply]

@[simp] theorem mass_single (g : G) (r : ℝ) : mass (single g r) = r := by
  simp [mass_apply]

theorem mass_eq_sum [Fintype G] (p : ℝ[G]) : mass p = ∑ g, p.coeff g := by
  rw [mass_apply, Finsupp.sum_fintype _ _ fun _ => rfl]

/-- A law: every value `≥ 0` and mass `1`. -/
def IsLaw (p : ℝ[G]) : Prop := (∀ g, 0 ≤ p.coeff g) ∧ mass p = 1

/-- A law is determined when every law with the same square is it. -/
def Determined (p : ℝ[G]) : Prop := ∀ q, IsLaw q → q * q = p * p → q = p

/-- A twin of `p`: a different law with the same square. -/
def IsTwin (p q : ℝ[G]) : Prop := IsLaw q ∧ q ≠ p ∧ q * q = p * p

theorem determined_iff_no_twin (p : ℝ[G]) : Determined p ↔ ¬ ∃ q, IsTwin p q := by
  constructor
  · rintro h ⟨q, hq, hne, hqq⟩
    exact hne (h q hq hqq)
  · intro h q hq hqq
    by_contra hne
    exact h ⟨q, hq, hne, hqq⟩

theorem ne_zero_of_mass {p : ℝ[G]} (hp : mass p = 1) : p ≠ 0 := by
  rintro rfl
  simp at hp

theorem support_nonempty_of_mass {p : ℝ[G]} (hp : mass p = 1) : p.coeff.support.Nonempty :=
  Finsupp.support_nonempty_iff.2 fun h => ne_zero_of_mass hp (coeff_injective (by rw [h]; rfl))

/-- **Supports add**: for `p` and `q` with every value `≥ 0`, the support of `p ∗ q` is the set of
sums of a point of each support. -/
theorem support_mul_of_nonneg {p q : ℝ[G]} (hp : ∀ g, 0 ≤ p.coeff g) (hq : ∀ g, 0 ≤ q.coeff g) :
    ((p * q).coeff.support : Set G) = (p.coeff.support : Set G) + (q.coeff.support : Set G) := by
  classical
  apply Set.Subset.antisymm
  · rw [← Finset.coe_add]
    exact_mod_cast support_coeff_mul_subset p q
  · rintro _ ⟨a, ha, b, hb, rfl⟩
    simp only [Finset.mem_coe, Finsupp.mem_support_iff] at ha hb ⊢
    rw [coeff_mul_apply_left, Finsupp.sum]
    have hterm : 0 < p.coeff a * q.coeff (-a + (a + b)) := by
      rw [neg_add_cancel_left]
      exact mul_pos (lt_of_le_of_ne (hp a) (Ne.symm ha)) (lt_of_le_of_ne (hq b) (Ne.symm hb))
    have hle := Finset.single_le_sum (f := fun h => p.coeff h * q.coeff (-h + (a + b)))
      (fun h _ => mul_nonneg (hp h) (hq _)) (Finsupp.mem_support_iff.2 ha)
    exact (lt_of_lt_of_le hterm hle).ne'

theorem pt_mul_pt (a b : G) : pt a * pt b = pt (a + b) := by
  simp [pt, single_mul_single]

theorem pt_zero : pt (0 : G) = 1 := rfl

theorem pt_mul_pt_neg (a : G) : pt a * pt (-a) = 1 := by
  rw [pt_mul_pt, add_neg_cancel, pt_zero]

@[simp] theorem coeff_pt_mul (a : G) (p : ℝ[G]) (g : G) :
    (pt a * p).coeff g = p.coeff (-a + g) := by
  simp [pt]

theorem mass_pt_mul (a : G) (p : ℝ[G]) : mass (pt a * p) = mass p := by
  simp [map_mul]

theorem IsLaw.pt_mul {p : ℝ[G]} (hp : IsLaw p) (a : G) : IsLaw (pt a * p) :=
  ⟨fun g => by rw [coeff_pt_mul]; exact hp.1 _, by rw [mass_pt_mul, hp.2]⟩

/-- **Translation**: `(δ_a ∗ p)² = δ_(a+a) ∗ p²`. -/
theorem pt_mul_mul_self (a : G) (p : ℝ[G]) :
    (pt a * p) * (pt a * p) = pt (a + a) * (p * p) := by
  rw [← pt_mul_pt]; ring

/-- **A translate by an element of order two is a root.** -/
theorem root_of_two_torsion {t : G} (ht : t + t = 0) (p : ℝ[G]) :
    (pt t * p) * (pt t * p) = p * p := by
  rw [pt_mul_mul_self, ht, pt_zero, one_mul]

theorem Determined.pt_mul {p : ℝ[G]} (hp : Determined p) (a : G) : Determined (pt a * p) := by
  intro q hq hqq
  have h2 : (pt (-a) * q) * (pt (-a) * q) = p * p := by
    rw [pt_mul_mul_self, hqq, pt_mul_mul_self, ← mul_assoc, pt_mul_pt,
      show -a + -a + (a + a) = 0 by abel, pt_zero, one_mul]
  have h3 := hp _ (hq.pt_mul (-a)) h2
  calc q = pt a * pt (-a) * q := by rw [pt_mul_pt_neg, one_mul]
    _ = pt a * p := by rw [mul_assoc, h3]

/-- **`p` is determined exactly when `δ_a ∗ p` is.** -/
theorem determined_pt_mul_iff (a : G) (p : ℝ[G]) : Determined (pt a * p) ↔ Determined p := by
  refine ⟨fun h => ?_, fun h => h.pt_mul a⟩
  have := h.pt_mul (-a)
  rwa [← mul_assoc, pt_mul_pt, neg_add_cancel, pt_zero, one_mul] at this

omit [AddCommGroup G] in
theorem coeff_pt (a : G) : (pt a).coeff = Finsupp.single a 1 := coeff_single a 1

/-- **A law whose square is a point mass is a point mass**: `q ∗ q = δ_g` gives `q = δ_h` with
`h + h = g`. -/
theorem eq_pt_of_mul_self {q : ℝ[G]} (hq : IsLaw q) {g : G} (h : q * q = pt g) :
    ∃ a, a + a = g ∧ q = pt a := by
  have hs := support_mul_of_nonneg hq.1 hq.1
  rw [h, coeff_pt, Finsupp.support_single _ one_ne_zero, Finset.coe_singleton] at hs
  obtain ⟨a, ha⟩ := support_nonempty_of_mass hq.2
  have hsum : ∀ b ∈ q.coeff.support, ∀ c ∈ q.coeff.support, b + c = g := fun b hb c hc => by
    have : b + c ∈ (q.coeff.support : Set G) + (q.coeff.support : Set G) := Set.add_mem_add hb hc
    rw [← hs] at this
    exact this
  have hsub : q.coeff.support ⊆ {a} := fun b hb => by
    rw [Finset.mem_singleton]
    exact add_left_cancel ((hsum a ha b hb).trans (hsum a ha a ha).symm)
  have hqa : q.coeff = Finsupp.single a (q.coeff a) := Finsupp.eq_single_iff.2 ⟨hsub, rfl⟩
  have hm : q.coeff a = 1 := by
    have := hq.2
    rwa [mass_apply, hqa, Finsupp.sum_single_index rfl] at this
  refine ⟨a, hsum a ha a ha, coeff_injective ?_⟩
  rw [hqa, hm, coeff_pt]

theorem isLaw_pt (g : G) : IsLaw (pt g) := by
  classical
  refine ⟨fun x => ?_, mass_single g 1⟩
  rw [coeff_pt, Finsupp.single_apply]
  split_ifs <;> norm_num

/-- **A point mass is determined exactly when no nonzero element has order two.** -/
theorem determined_pt_iff (g : G) : Determined (pt g) ↔ ∀ t : G, t + t = 0 → t = 0 := by
  constructor
  · intro h t ht
    have hq : IsLaw (pt (g + t)) := isLaw_pt _
    have hqq : pt (g + t) * pt (g + t) = pt g * pt g := by
      rw [pt_mul_pt, pt_mul_pt, show g + t + (g + t) = g + g + (t + t) by abel, ht, add_zero]
    have := h _ hq hqq
    rw [pt, pt, single_left_inj one_ne_zero] at this
    simpa using this
  · intro h q hq hqq
    rw [pt_mul_pt] at hqq
    obtain ⟨a, ha, rfl⟩ := eq_pt_of_mul_self hq hqq
    have : a - g = 0 := h _ (by rw [show a - g + (a - g) = a + a - (g + g) by abel, ha, sub_self])
    rw [sub_eq_zero.1 this]

/-! ### Part 3: amplitudes without torsion -/

section UniqueSums

variable [UniqueSums G]

/-- **Every root of `p` is `p` or `−p`** over a group with unique sums. -/
theorem mul_self_eq_iff_of_uniqueSums {p q : ℝ[G]} : q * q = p * p ↔ q = p ∨ q = -p :=
  mul_self_eq_mul_self_iff

/-- **A root with every value `≥ 0` is `p`**, for `p ≠ 0` with every value `≥ 0`. -/
theorem eq_of_nonneg_of_mul_self {p q : ℝ[G]} (hp : ∀ g, 0 ≤ p.coeff g)
    (hq : ∀ g, 0 ≤ q.coeff g) (hp0 : p ≠ 0) (h : q * q = p * p) : q = p := by
  rcases mul_self_eq_iff_of_uniqueSums.1 h with h | h
  · exact h
  · exfalso
    obtain ⟨g, hg⟩ : ∃ g, p.coeff g ≠ 0 := by
      by_contra hc
      exact hp0 (ext_coeff fun g => by simp [not_not.1 (not_exists.1 hc g)])
    have h1 := hq g
    rw [h, coeff_neg, Finsupp.neg_apply] at h1
    exact hg (le_antisymm (by linarith) (hp g))

/-- **Equal masses and equal `m`-th powers**: two elements of one nonzero mass with one `m`-th power
are equal, `m ≥ 1`. The factor `∑ qⁱ p^(m−1−i)` of `q^m − p^m` has mass `m c^(m−1) ≠ 0`. -/
theorem eq_of_pow_eq {p q : ℝ[G]} {m : ℕ} (hm : m ≠ 0) (hpq : mass q = mass p)
    (hp : mass p ≠ 0) (h : q ^ m = p ^ m) : q = p := by
  have key := geom_sum₂_mul q p m
  rw [h, sub_self] at key
  rcases mul_eq_zero.1 key with hS | hd
  · exfalso
    have hmass := congrArg mass hS
    simp only [map_sum, map_mul, map_pow, hpq, map_zero] at hmass
    have hterm : ∀ i ∈ Finset.range m, mass p ^ i * mass p ^ (m - 1 - i) = mass p ^ (m - 1) := by
      intro i hi
      rw [← pow_add]
      congr 1
      have := Finset.mem_range.1 hi
      omega
    rw [Finset.sum_congr rfl hterm, Finset.sum_const, Finset.card_range, nsmul_eq_mul] at hmass
    rcases mul_eq_zero.1 hmass with h0 | h0
    · exact hm (by exact_mod_cast h0)
    · exact hp (eq_zero_of_pow_eq_zero h0)
  · exact sub_eq_zero.1 hd

/-- **Every law is determined for any number of sources**: laws with one `m`-fold convolution are
equal, `m ≥ 1`. -/
theorem eq_of_pow_eq_of_isLaw {p q : ℝ[G]} {m : ℕ} (hm : m ≠ 0) (hp : IsLaw p) (hq : IsLaw q)
    (h : q ^ m = p ^ m) : q = p :=
  eq_of_pow_eq hm (by rw [hp.2, hq.2]) (by rw [hp.2]; exact one_ne_zero) h

/-- **Every element of mass one is determined**, a law in particular. -/
theorem determined_of_mass {p : ℝ[G]} (hp : mass p = 1) : Determined p := fun q hq hqq =>
  eq_of_pow_eq two_ne_zero (by rw [hp, hq.2]) (by rw [hp]; exact one_ne_zero)
    (by rw [sq, sq, hqq])

end UniqueSums

/-- The uniform law on a finite set. -/
noncomputable def unif (A : Finset G) : ℝ[G] := ∑ a ∈ A, single a (1 / (A.card : ℝ))

omit [AddCommGroup G] in
theorem coeff_unif [DecidableEq G] (A : Finset G) (g : G) :
    (unif A).coeff g = if g ∈ A then 1 / (A.card : ℝ) else 0 := by
  simp [unif, coeff_sum, Finsupp.single_apply]

theorem isLaw_unif {A : Finset G} (hA : A.Nonempty) : IsLaw (unif A) := by
  classical
  refine ⟨fun g => ?_, ?_⟩
  · rw [coeff_unif]
    split_ifs <;> positivity
  · have hc : (A.card : ℝ) ≠ 0 := by exact_mod_cast hA.card_pos.ne'
    simp [unif, map_sum, hc]

/-- **The uniform laws on two sets with a unique-sum product convolve to the uniform law on the
sumset.** -/
theorem unif_mul_unif [DecidableEq G] {A B : Finset G}
    (hinj : Set.InjOn (fun x : G × G => x.1 + x.2) ↑(A ×ˢ B)) :
    unif A * unif B = unif ((A ×ˢ B).image fun x => x.1 + x.2) := by
  unfold unif
  rw [Finset.sum_mul_sum, ← Finset.sum_product', Finset.card_image_of_injOn hinj,
    Finset.card_product, Finset.sum_image (fun x hx y hy hxy => hinj hx hy hxy)]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [single_mul_single]
  congr 1
  push_cast
  rw [one_div_mul_one_div]

end GroupAlgebra

/-! ### Part 3, instances on `ℤ` and on a real vector space -/

section Integers

/-- **Instance: a law on `ℤ` is determined**; `UniqueSums ℤ` is found. -/
theorem determined_int : Determined (unif ({0, 1, 3} : Finset ℤ)) :=
  determined_of_mass (isLaw_unif (by decide)).2

/-- **Instance: a law on a real vector space is determined**; `UniqueSums` is found through the
`ℚ`-module structure. -/
theorem determined_euclidean (x : EuclideanSpace ℝ (Fin 2)) :
    Determined (unif ({0, x} : Finset (EuclideanSpace ℝ (Fin 2)))) := by
  classical
  exact determined_of_mass (isLaw_unif (Finset.insert_nonempty _ _)).2

/-- **Sets are not determined by their sumsets**: `{0, 1, 3, 4}` and `{0, …, 4}` have one sumset. -/
theorem sumset_witness :
    ({0, 1, 3, 4} : Finset ℤ) + {0, 1, 3, 4} = ({0, 1, 2, 3, 4} : Finset ℤ) + {0, 1, 2, 3, 4} := by
  decide

/-- **…but their uniform laws have different mixtures.** -/
theorem unif_sq_ne :
    unif ({0, 1, 3, 4} : Finset ℤ) * unif {0, 1, 3, 4} ≠
      unif ({0, 1, 2, 3, 4} : Finset ℤ) * unif {0, 1, 2, 3, 4} := by
  intro h
  have := determined_of_mass (isLaw_unif (by decide : ({0, 1, 2, 3, 4} : Finset ℤ).Nonempty)).2 _
    (isLaw_unif (by decide)) h
  have h2 := congrArg (fun x => x.coeff 2) this
  simp only [coeff_unif] at h2
  norm_num at h2

/-- **Two unknown laws are not determined by their convolution**:
`U{0,1} ∗ U{0,2,4} = U{0,1,2} ∗ U{0,3} = U{0,…,5}`. -/
theorem two_laws_witness :
    unif ({0, 1} : Finset ℤ) * unif {0, 2, 4} = unif {0, 1, 2, 3, 4, 5} ∧
      unif ({0, 1, 2} : Finset ℤ) * unif {0, 3} = unif {0, 1, 2, 3, 4, 5} := by
  constructor
  · rw [unif_mul_unif (Finset.injOn_of_card_image_eq (by decide))]
    congr 1
    decide
  · rw [unif_mul_unif (Finset.injOn_of_card_image_eq (by decide))]
    congr 1
    decide

/-- **Neither pair is the other reordered or translated**: no translate of `U{0,1}` is `U{0,1,2}`
or `U{0,3}`. -/
theorem two_laws_not_translate (t : ℤ) :
    pt t * unif ({0, 1} : Finset ℤ) ≠ unif {0, 1, 2} ∧
      pt t * unif ({0, 1} : Finset ℤ) ≠ unif {0, 3} := by
  have c2 : (({0, 1} : Finset ℤ).card : ℝ) = 2 := by
    rw [show ({0, 1} : Finset ℤ).card = 2 by decide]; norm_num
  have c3 : (({0, 1, 2} : Finset ℤ).card : ℝ) = 3 := by
    rw [show ({0, 1, 2} : Finset ℤ).card = 3 by decide]; norm_num
  have c2' : (({0, 3} : Finset ℤ).card : ℝ) = 2 := by
    rw [show ({0, 3} : Finset ℤ).card = 2 by decide]; norm_num
  constructor
  · intro h
    have h0 := congrArg (fun x => x.coeff 0) h
    simp only [coeff_pt_mul, coeff_unif, c2, c3] at h0
    rw [if_pos (by decide : (0 : ℤ) ∈ ({0, 1, 2} : Finset ℤ))] at h0
    split_ifs at h0 <;> norm_num at h0
  · intro h
    have h0 := congrArg (fun x => x.coeff 0) h
    have h3 := congrArg (fun x => x.coeff 3) h
    simp only [coeff_pt_mul, coeff_unif, c2, c2'] at h0 h3
    rw [if_pos (by decide : (0 : ℤ) ∈ ({0, 3} : Finset ℤ))] at h0
    rw [if_pos (by decide : (3 : ℤ) ∈ ({0, 3} : Finset ℤ))] at h3
    by_cases ha : -t + 0 ∈ ({0, 1} : Finset ℤ)
    · by_cases hb : -t + 3 ∈ ({0, 1} : Finset ℤ)
      · simp only [Finset.mem_insert, Finset.mem_singleton] at ha hb
        omega
      · rw [if_neg hb] at h3
        norm_num at h3
    · rw [if_neg ha] at h0
      norm_num at h0

end Integers

/-! ### Automorphisms, units and the mass of a root, on any commutative group -/

section Units

variable {G : Type*} [AddCommGroup G]

/-- The action of an automorphism, `(T p)(g) = p(T⁻¹ g)`: the law of `T s` when `s` has law `p`. -/
noncomputable def act (T : G ≃+ G) : ℝ[G] ≃ₐ[ℝ] ℝ[G] := domCongr ℝ ℝ T

@[simp] theorem coeff_act (T : G ≃+ G) (p : ℝ[G]) (g : G) :
    (act T p).coeff g = p.coeff (T.symm g) :=
  coeff_domCongr T p g

theorem coeff_two_mul (x : ℝ[G]) (g : G) : (2 * x).coeff g = 2 * x.coeff g := by
  rw [two_mul, coeff_add, Finsupp.add_apply, two_mul]

theorem isUnit_two : IsUnit (2 : ℝ[G]) := by
  have := (IsUnit.mk0 (2 : ℝ) two_ne_zero).map (algebraMap ℝ ℝ[G])
  rwa [map_ofNat] at this

theorem isUnit_pt (g : G) : IsUnit (pt g) :=
  ⟨⟨pt g, pt (-g), pt_mul_pt_neg g, by rw [mul_comm]; exact pt_mul_pt_neg g⟩, rfl⟩

/-- **The roots of a unit law**: exactly the `(1 − 2e) ∗ p` with `e` idempotent, each from one
`e`. -/
theorem unit_law_roots {p q : ℝ[G]} (hp : IsUnit p) :
    q * q = p * p ↔ ∃! e : ℝ[G], IsIdempotentElem e ∧ q = (1 - 2 * e) * p :=
  mul_self_eq_iff_idempotent hp isUnit_two

/-- **The mass of an idempotent is `0` or `1`.** -/
theorem mass_idempotent {e : ℝ[G]} (he : IsIdempotentElem e) : mass e = 0 ∨ mass e = 1 :=
  IsIdempotentElem.iff_eq_zero_or_one.1 (he.map mass)

/-- **The root `(1 − 2e) ∗ p` has mass `1 − 2·(mass of e)`** when `p` has mass one. -/
theorem mass_root (e : ℝ[G]) {p : ℝ[G]} (hp : mass p = 1) :
    mass ((1 - 2 * e) * p) = 1 - 2 * mass e := by
  simp [map_mul, map_sub, map_ofNat, hp]

/-- **The roots of mass one are those with `e` of mass zero.** -/
theorem mass_root_eq_one_iff (e : ℝ[G]) {p : ℝ[G]} (hp : mass p = 1) :
    mass ((1 - 2 * e) * p) = 1 ↔ mass e = 0 := by
  rw [mass_root e hp]
  constructor <;> intro h <;> linarith

theorem coeff_one [DecidableEq G] (g : G) : (1 : ℝ[G]).coeff g = if g = 0 then 1 else 0 := by
  rw [one_def, coeff_single, Finsupp.single_apply]
  simp [eq_comm]

end Units

/-- The shift in time on signals `ZMod n → K`, an automorphism of their additive group. -/
def timeShift (K : Type*) [AddCommGroup K] {n : ℕ} (j : ZMod n) :
    (ZMod n → K) ≃+ (ZMod n → K) where
  toFun f i := f (i + j)
  invFun f i := f (i - j)
  left_inv f := by funext i; simp
  right_inv f := by funext i; simp
  map_add' _ _ := rfl

/-! ### Part 4: finite groups -/

section Finite

variable {G : Type*} [AddCommGroup G] [Fintype G]

theorem coeff_mul_eq_sum (p q : ℝ[G]) (g : G) :
    (p * q).coeff g = ∑ a, p.coeff a * q.coeff (g - a) := by
  rw [coeff_mul_apply_left, Finsupp.sum_fintype _ _ fun _ => zero_mul _]
  simp only [neg_add_eq_sub]

/-- The uniform law `u_H` on a subgroup `H`. -/
noncomputable def unifSub (H : AddSubgroup G) : ℝ[G] :=
  ofCoeff (Finsupp.equivFunOnFinite.symm ((H : Set G).indicator fun _ => (Nat.card H : ℝ)⁻¹))

variable (H : AddSubgroup G)

theorem coeff_unifSub (g : G) :
    (unifSub H).coeff g = (H : Set G).indicator (fun _ => (Nat.card H : ℝ)⁻¹) g := by
  simp [unifSub]

theorem coeff_unifSub_of_mem {g : G} (hg : g ∈ H) : (unifSub H).coeff g = (Nat.card H : ℝ)⁻¹ := by
  rw [coeff_unifSub, Set.indicator_of_mem (by exact hg)]

theorem coeff_unifSub_of_notMem {g : G} (hg : g ∉ H) : (unifSub H).coeff g = 0 := by
  rw [coeff_unifSub, Set.indicator_of_notMem (by exact hg)]

theorem coeff_unifSub_eq_of_iff {x y : G} (h : x ∈ H ↔ y ∈ H) :
    (unifSub H).coeff x = (unifSub H).coeff y := by
  by_cases hy : y ∈ H
  · rw [coeff_unifSub_of_mem H (h.2 hy), coeff_unifSub_of_mem H hy]
  · rw [coeff_unifSub_of_notMem H fun hx => hy (h.1 hx), coeff_unifSub_of_notMem H hy]

omit [Fintype G] in
theorem card_ne_zero [Finite G] : (Nat.card H : ℝ) ≠ 0 := by
  exact_mod_cast Nat.card_pos.ne'

theorem sum_indicator (c : ℝ) : ∑ a, (H : Set G).indicator (fun _ => c) a = c * Nat.card H := by
  classical
  simp only [Set.indicator_apply, SetLike.mem_coe]
  rw [Finset.sum_ite, Finset.sum_const_zero, add_zero, Finset.sum_const, nsmul_eq_mul, mul_comm,
    Nat.card_eq_fintype_card, Fintype.card_subtype]

theorem mass_unifSub : mass (unifSub H) = 1 := by
  rw [mass_eq_sum]
  simp only [coeff_unifSub]
  rw [sum_indicator, inv_mul_cancel₀ (card_ne_zero H)]

theorem isLaw_unifSub : IsLaw (unifSub H) := by
  refine ⟨fun g => ?_, mass_unifSub H⟩
  rw [coeff_unifSub]
  exact Set.indicator_nonneg (fun _ _ => by positivity) g

theorem support_unifSub : ((unifSub H).coeff.support : Set G) = H := by
  ext g
  simp only [Finsupp.mem_support_iff, SetLike.mem_coe]
  by_cases hg : g ∈ H
  · simp [coeff_unifSub_of_mem H hg, card_ne_zero H, hg]
  · simp [coeff_unifSub_of_notMem H hg, hg]

/-- **`u_H ∗ u_H = u_H`.** -/
theorem unifSub_mul_self : unifSub H * unifSub H = unifSub H := by
  apply ext_coeff
  intro x
  rw [coeff_mul_eq_sum]
  by_cases hx : x ∈ H
  · have hterm : ∀ a, (unifSub H).coeff a * (unifSub H).coeff (x - a) =
        (H : Set G).indicator (fun _ => (Nat.card H : ℝ)⁻¹ * (Nat.card H : ℝ)⁻¹) a := by
      intro a
      by_cases ha : a ∈ H
      · rw [coeff_unifSub_of_mem H ha, coeff_unifSub_of_mem H (H.sub_mem hx ha),
          Set.indicator_of_mem (by exact ha)]
      · rw [coeff_unifSub_of_notMem H ha, zero_mul, Set.indicator_of_notMem (by exact ha)]
    rw [Finset.sum_congr rfl fun a _ => hterm a, sum_indicator, coeff_unifSub_of_mem H hx]
    field_simp [card_ne_zero H]
  · rw [coeff_unifSub_of_notMem H hx]
    refine Finset.sum_eq_zero fun a _ => ?_
    by_cases ha : a ∈ H
    · rw [coeff_unifSub_of_notMem H (g := x - a) fun h => hx (by
        have := H.add_mem h ha; rwa [sub_add_cancel] at this), mul_zero]
    · rw [coeff_unifSub_of_notMem H ha, zero_mul]

/-- **`u_H ∗ p` at `g` is the average of `p` over the coset `g + H`.** -/
theorem coeff_unifSub_mul [DecidablePred (· ∈ H)] (p : ℝ[G]) (g : G) :
    (unifSub H * p).coeff g = (∑ h : H, p.coeff (g + h)) / Nat.card H := by
  rw [coeff_mul_eq_sum]
  simp only [coeff_unifSub, Set.indicator_apply, SetLike.mem_coe, ite_mul, zero_mul]
  rw [← Finset.sum_filter, ← Finset.mul_sum,
    Finset.sum_subtype (p := (· ∈ H)) _ (fun x => by simp) (fun a => p.coeff (g - a))]
  rw [← Equiv.sum_comp (Equiv.neg H)]
  simp [sub_eq_add_neg, div_eq_inv_mul]

/-- **`u ∗ p` is `u` times the mass of `p`**, `u` the uniform law. -/
theorem unifSub_top_mul (p : ℝ[G]) : unifSub ⊤ * p = mass p • unifSub ⊤ := by
  apply ext_coeff
  intro g
  rw [coeff_mul_eq_sum, coeff_smul, Finsupp.smul_apply, smul_eq_mul, mass_eq_sum]
  simp only [coeff_unifSub_of_mem _ (AddSubgroup.mem_top _)]
  rw [← Finset.mul_sum, show ∑ i, p.coeff (g - i) = ∑ i, p.coeff i from
    Equiv.sum_comp (Equiv.subLeft g) p.coeff, mul_comm]

theorem unifSub_top_mul_of_mass {p : ℝ[G]} (hp : mass p = 1) : unifSub ⊤ * p = unifSub ⊤ := by
  rw [unifSub_top_mul, hp, one_smul]

theorem coeff_unifSub_top (g : G) :
    (unifSub (⊤ : AddSubgroup G)).coeff g = 1 / Fintype.card G := by
  rw [coeff_unifSub_of_mem _ (AddSubgroup.mem_top g), AddSubgroup.card_top,
    Nat.card_eq_fintype_card, one_div]

/-- The twin `2·u_H ∗ p − p` from a subgroup. -/
noncomputable def subTwin (p : ℝ[G]) : ℝ[G] := 2 * (unifSub H * p) - p

theorem coeff_subTwin (p : ℝ[G]) (g : G) :
    (subTwin H p).coeff g = 2 * (unifSub H * p).coeff g - p.coeff g := by
  rw [subTwin, coeff_sub, Finsupp.sub_apply, coeff_two_mul]

theorem mass_subTwin {p : ℝ[G]} (hp : mass p = 1) : mass (subTwin H p) = 1 := by
  simp only [subTwin, map_sub, map_mul, map_ofNat, mass_unifSub, hp]
  norm_num

/-- **Twins from subgroups**: `(2·u_H ∗ p − p)² = p²`. -/
theorem subTwin_mul_self (p : ℝ[G]) : subTwin H p * subTwin H p = p * p := by
  have hu := unifSub_mul_self H
  unfold subTwin
  linear_combination (4 * p * p) * hu

/-- **It is a law exactly when `p(g)` is at most twice the average of `p` over `g + H`.** -/
theorem isLaw_subTwin_iff {p : ℝ[G]} (hp : IsLaw p) :
    IsLaw (subTwin H p) ↔ ∀ g, p.coeff g ≤ 2 * (unifSub H * p).coeff g := by
  constructor
  · intro h g
    have := h.1 g
    rw [coeff_subTwin] at this
    linarith
  · intro h
    refine ⟨fun g => ?_, mass_subTwin H hp.2⟩
    rw [coeff_subTwin]
    linarith [h g]

/-- **It is `p` exactly when `p` is constant on the cosets of `H`.** -/
theorem subTwin_eq_self_iff (p : ℝ[G]) :
    subTwin H p = p ↔ ∀ g, ∀ h ∈ H, p.coeff (g + h) = p.coeff g := by
  classical
  have hc := card_ne_zero H
  have hfix : subTwin H p = p ↔ ∀ g, (∑ h : H, p.coeff (g + h)) = Nat.card H * p.coeff g := by
    constructor
    · intro h g
      have := congrArg (fun x => x.coeff g) h
      simp only [coeff_subTwin, coeff_unifSub_mul] at this
      field_simp at this
      linarith
    · intro h
      apply ext_coeff
      intro g
      rw [coeff_subTwin, coeff_unifSub_mul, h g]
      field_simp
      ring
  rw [hfix]
  constructor
  · intro h g h₀ hh₀
    have e := Equiv.sum_comp (Equiv.addLeft (⟨h₀, hh₀⟩ : H)) (fun h : H => p.coeff (g + h))
    simp only [Equiv.coe_addLeft, AddSubgroup.coe_add, ← add_assoc] at e
    exact mul_left_cancel₀ hc ((h (g + h₀)).symm.trans (e.trans (h g)))
  · intro h g
    rw [Finset.sum_congr rfl fun (x : H) _ => h g x x.2, Finset.sum_const, Finset.card_univ,
      nsmul_eq_mul, Nat.card_eq_fintype_card]

theorem subTwin_top {p : ℝ[G]} (hp : mass p = 1) : subTwin ⊤ p = 2 * unifSub ⊤ - p := by
  rw [subTwin, unifSub_top_mul_of_mass hp]

/-- **At `H = G`: every law `p ≠ u` with every value `≤ 2/n` has the twin `2u − p`.** -/
theorem twin_top {p : ℝ[G]} (hp : IsLaw p) (hne : p ≠ unifSub ⊤)
    (hle : ∀ g, p.coeff g ≤ 2 / Fintype.card G) : IsTwin p (2 * unifSub ⊤ - p) := by
  rw [← subTwin_top hp.2]
  refine ⟨(isLaw_subTwin_iff ⊤ hp).2 fun g => ?_, fun h => hne ?_, subTwin_mul_self ⊤ p⟩
  · rw [unifSub_top_mul_of_mass hp.2, coeff_unifSub_top]
    have := hle g
    rw [mul_one_div]
    exact this
  · apply ext_coeff
    intro g
    have := congrArg (fun x => x.coeff g) h
    simp only [coeff_subTwin, unifSub_top_mul_of_mass hp.2] at this
    linarith

/-- **At `|H| = 2` the twin is `p` translated by the nonzero element of `H`.** -/
theorem subTwin_card_two {t : G} (hH : Nat.card H = 2) (ht : t ∈ H) (ht0 : t ≠ 0) (p : ℝ[G]) :
    subTwin H p = pt t * p := by
  classical
  have hne : (⟨0, H.zero_mem⟩ : H) ≠ ⟨t, ht⟩ := fun h => ht0 (congrArg Subtype.val h).symm
  have huniv : (Finset.univ : Finset H) = {⟨0, H.zero_mem⟩, ⟨t, ht⟩} := by
    refine (Finset.eq_of_subset_of_card_le (Finset.subset_univ _) ?_).symm
    rw [Finset.card_univ, ← Nat.card_eq_fintype_card, hH, Finset.card_pair hne]
  have hmem : ∀ h ∈ H, h = 0 ∨ h = t := fun h hh => by
    have : (⟨h, hh⟩ : H) ∈ (Finset.univ : Finset H) := Finset.mem_univ _
    rw [huniv, Finset.mem_insert, Finset.mem_singleton] at this
    rcases this with h1 | h1
    · exact Or.inl (congrArg Subtype.val h1)
    · exact Or.inr (congrArg Subtype.val h1)
  have htt : t + t = 0 := by
    rcases hmem _ (H.add_mem ht ht) with h1 | h1
    · exact h1
    · exact absurd (by simpa using h1) ht0
  have hneg : -t = t := by rw [neg_eq_iff_add_eq_zero, htt]
  apply ext_coeff
  intro g
  rw [coeff_subTwin, coeff_unifSub_mul, huniv, Finset.sum_pair hne, coeff_pt_mul, hH, hneg]
  simp only [add_zero]
  push_cast
  rw [add_comm t g]
  ring

/-- **The uniform law is determined, and more**: the only `q` of mass one with `q ∗ q = u` is `u`.
With `d = q − u`, `d ∗ d = 0`. -/
theorem eq_unifSub_top_of_mul_self {q : ℝ[G]} (hq : mass q = 1) (h : q * q = unifSub ⊤) :
    q = unifSub ⊤ := by
  have hqu : q * unifSub ⊤ = unifSub ⊤ := by rw [mul_comm, unifSub_top_mul_of_mass hq]
  have huu := unifSub_mul_self (⊤ : AddSubgroup G)
  have hd : (q - unifSub ⊤) * (q - unifSub ⊤) = 0 := by
    linear_combination h - 2 * hqu + huu
  exact sub_eq_zero.1 (eq_zero_of_mul_self hd)

theorem determined_unifSub_top : Determined (unifSub (⊤ : AddSubgroup G)) := fun _ hq hqq =>
  eq_unifSub_top_of_mul_self hq.2 (by rw [hqq, unifSub_mul_self])

theorem pt_mul_unifSub {a : G} (ha : a ∈ H) : pt a * unifSub H = unifSub H := by
  apply ext_coeff
  intro g
  rw [coeff_pt_mul]
  exact coeff_unifSub_eq_of_iff H (H.add_mem_cancel_left (H.neg_mem ha))

theorem mul_unifSub_of_support {q : ℝ[G]} (hsupp : ∀ g, q.coeff g ≠ 0 → g ∈ H)
    (hq : mass q = 1) : q * unifSub H = unifSub H := by
  apply ext_coeff
  intro g
  rw [coeff_mul_eq_sum]
  have hterm : ∀ a, q.coeff a * (unifSub H).coeff (g - a) = q.coeff a * (unifSub H).coeff g := by
    intro a
    by_cases ha : q.coeff a = 0
    · rw [ha, zero_mul, zero_mul]
    · have hm := hsupp a ha
      rw [coeff_unifSub_eq_of_iff H (x := g - a) (y := g)
        ⟨fun h => by have := H.add_mem h hm; rwa [sub_add_cancel] at this,
          fun h => H.sub_mem h hm⟩]
  rw [Finset.sum_congr rfl fun a _ => hterm a, ← Finset.sum_mul, ← mass_eq_sum, hq, one_mul]

/-- **The law roots of `u_H` are the uniform laws on the cosets `a + H` with `a + a ∈ H`.** Supports
add, which puts `q` on one such coset; after a translation `d = q − u_H` has `d ∗ d = 0`. -/
theorem mul_self_eq_unifSub_iff {q : ℝ[G]} (hq : IsLaw q) :
    q * q = unifSub H ↔ ∃ a, a + a ∈ H ∧ q = pt a * unifSub H := by
  constructor
  · intro h
    have hs := support_mul_of_nonneg hq.1 hq.1
    rw [h, support_unifSub] at hs
    obtain ⟨a, ha⟩ := support_nonempty_of_mass hq.2
    have hsum : ∀ b ∈ q.coeff.support, ∀ c ∈ q.coeff.support, b + c ∈ H := fun b hb c hc => by
      have : b + c ∈ (q.coeff.support : Set G) + (q.coeff.support : Set G) := Set.add_mem_add hb hc
      rw [← hs] at this
      exact this
    have haa : a + a ∈ H := hsum a ha a ha
    have hsupp : ∀ g, (pt (-a) * q).coeff g ≠ 0 → g ∈ H := fun g hg => by
      rw [coeff_pt_mul, neg_neg] at hg
      have := H.sub_mem (hsum a ha _ (Finsupp.mem_support_iff.2 hg)) haa
      rwa [show a + (a + g) - (a + a) = g by abel] at this
    have hm : mass (pt (-a) * q) = 1 := by rw [mass_pt_mul, hq.2]
    have hsq : (pt (-a) * q) * (pt (-a) * q) = unifSub H := by
      rw [pt_mul_mul_self, h, pt_mul_unifSub H (by rw [← neg_add]; exact H.neg_mem haa)]
    have hqu := mul_unifSub_of_support H hsupp hm
    have huu := unifSub_mul_self H
    have hd : (pt (-a) * q - unifSub H) * (pt (-a) * q - unifSub H) = 0 := by
      linear_combination hsq - 2 * hqu + huu
    have h1 := sub_eq_zero.1 (eq_zero_of_mul_self hd)
    refine ⟨a, haa, ?_⟩
    calc q = pt a * pt (-a) * q := by rw [pt_mul_pt_neg, one_mul]
      _ = pt a * unifSub H := by rw [mul_assoc, h1]
  · rintro ⟨a, ha, rfl⟩
    rw [pt_mul_mul_self, unifSub_mul_self, pt_mul_unifSub H ha]

/-- **`u_H` is determined exactly when `a + a ∈ H` implies `a ∈ H`.** -/
theorem determined_unifSub_iff : Determined (unifSub H) ↔ ∀ a, a + a ∈ H → a ∈ H := by
  constructor
  · intro hdet a ha
    have hq := (isLaw_unifSub H).pt_mul a
    have h1 := hdet _ hq (by rw [unifSub_mul_self, (mul_self_eq_unifSub_iff H hq).2 ⟨a, ha, rfl⟩])
    have h2 := congrArg (fun x => x.coeff a) h1
    simp only [coeff_pt_mul, neg_add_cancel, coeff_unifSub_of_mem H H.zero_mem] at h2
    by_contra hna
    rw [coeff_unifSub_of_notMem H hna] at h2
    exact inv_ne_zero (card_ne_zero H) h2
  · intro h q hq hqq
    rw [unifSub_mul_self] at hqq
    obtain ⟨a, ha, rfl⟩ := (mul_self_eq_unifSub_iff H hq).1 hqq
    exact pt_mul_unifSub H (h a ha)

/-- An automorphism mapping `H` onto itself fixes `u_H`. -/
theorem act_unifSub {T : G ≃+ G} (hT : ∀ g, T g ∈ H ↔ g ∈ H) : act T (unifSub H) = unifSub H := by
  apply ext_coeff
  intro g
  rw [coeff_act]
  exact coeff_unifSub_eq_of_iff H (by rw [← hT (T.symm g), AddEquiv.apply_symm_apply])

/-- **Shifts keep the twins**: for an automorphism `T` with `T(H) = H`,
`(2·u_H ∗ p − p) ∗ T(2·u_H ∗ p − p) = p ∗ T p`. -/
theorem subTwin_mul_act {T : G ≃+ G} (hT : ∀ g, T g ∈ H ↔ g ∈ H) (p : ℝ[G]) :
    subTwin H p * act T (subTwin H p) = p * act T p := by
  have hu := unifSub_mul_self H
  have hTp : act T (subTwin H p) = 2 * (unifSub H * act T p) - act T p := by
    simp only [subTwin, map_sub, map_mul, map_ofNat, act_unifSub H hT]
  rw [hTp]
  unfold subTwin
  linear_combination (4 * p * act T p) * hu

/-- **With `H = G` this is every automorphism.** -/
theorem subTwin_top_mul_act (T : G ≃+ G) (p : ℝ[G]) :
    subTwin ⊤ p * act T (subTwin ⊤ p) = p * act T p :=
  subTwin_mul_act ⊤ (fun _ => by simp) p

end Finite

/-! ### Part 4, continued: near the uniform law, and the instances -/

section Near

variable {G : Type*} [AddCommGroup G] [Fintype G]

theorem sum_sq_univ_of_idempotent {e : ℝ[G]} (he : IsIdempotentElem e) :
    ∑ g, e.coeff g ^ 2 = e.coeff 0 := by
  rw [← sum_sq_of_idempotent he]
  exact (Finset.sum_subset (Finset.subset_univ _) fun g _ hg => by
    rw [Finsupp.notMem_support_iff.1 hg]; ring).symm

/-- **The absolute values of an idempotent sum to at most `√n`**, by Cauchy–Schwarz and
`∑ e² = e(0) ≤ 1`. -/
theorem sum_abs_coeff_le_sqrt {e : ℝ[G]} (he : IsIdempotentElem e) :
    ∑ g, |e.coeff g| ≤ √(Fintype.card G) := by
  have hcs := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := fun g => |e.coeff g|)
  simp only [sq_abs, Finset.card_univ] at hcs
  rw [sum_sq_univ_of_idempotent he] at hcs
  have h2 : (∑ g, |e.coeff g|) ^ 2 ≤ Fintype.card G := by
    calc _ ≤ (Fintype.card G : ℝ) * e.coeff 0 := hcs
      _ ≤ Fintype.card G * 1 := by gcongr; exact (coeff_zero_mem_Icc he).2
      _ = _ := mul_one _
  have := Real.abs_le_sqrt h2
  rwa [abs_of_nonneg (Finset.sum_nonneg fun g _ => abs_nonneg _)] at this

/-- **The absolute values of `1 − 2e` sum to at most `1 + 2√n`.** -/
theorem sum_abs_one_sub_two_le {e : ℝ[G]} (he : IsIdempotentElem e) :
    ∑ g, |(1 - 2 * e).coeff g| ≤ 1 + 2 * √(Fintype.card G) := by
  classical
  have hterm : ∀ g, |(1 - 2 * e).coeff g| ≤ |(1 : ℝ[G]).coeff g| + 2 * |e.coeff g| := by
    intro g
    rw [coeff_sub, Finsupp.sub_apply, coeff_two_mul]
    have h1 := le_abs_self ((1 : ℝ[G]).coeff g)
    have h2 := neg_abs_le ((1 : ℝ[G]).coeff g)
    have h3 := le_abs_self (e.coeff g)
    have h4 := neg_abs_le (e.coeff g)
    exact abs_le.2 ⟨by linarith, by linarith⟩
  have hone : ∑ g, |(1 : ℝ[G]).coeff g| = 1 := by
    rw [Finset.sum_eq_single 0 (fun b _ hb => by simp [coeff_one, hb])
      (fun h => absurd (Finset.mem_univ _) h)]
    simp
  calc _ ≤ ∑ g, (|(1 : ℝ[G]).coeff g| + 2 * |e.coeff g|) := Finset.sum_le_sum fun g _ => hterm g
    _ = 1 + 2 * ∑ g, |e.coeff g| := by rw [Finset.sum_add_distrib, hone, Finset.mul_sum]
    _ ≤ _ := by gcongr; exact sum_abs_coeff_le_sqrt he

/-- **Near the uniform law positivity removes nothing**: if `|p(g) − 1/n| ≤ 1/(n(1 + 2√n))` for
every `g` and `e` is an idempotent of mass `0`, then `(1 − 2e) ∗ p` is a law. -/
theorem isLaw_root_near_unif {p e : ℝ[G]} (hp : mass p = 1) (he : IsIdempotentElem e)
    (he0 : mass e = 0)
    (hnear : ∀ g, |p.coeff g - 1 / Fintype.card G| ≤
      1 / (Fintype.card G * (1 + 2 * √(Fintype.card G)))) :
    IsLaw ((1 - 2 * e) * p) := by
  have hS := sum_abs_one_sub_two_le he
  have hmc : ∑ a, (1 - 2 * e).coeff a = 1 := by
    rw [← mass_eq_sum, map_sub, map_mul, map_one, map_ofNat, he0]; ring
  set N : ℝ := (Fintype.card G : ℝ) with hN
  set c := 1 - 2 * e with hc
  have hNpos : 0 < N := by rw [hN]; exact_mod_cast Fintype.card_pos
  have hA : 0 < 1 + 2 * √N := by positivity
  refine ⟨fun g => ?_, (mass_root_eq_one_iff e hp).2 he0⟩
  rw [coeff_mul_eq_sum]
  have hsplit : ∑ a, c.coeff a * p.coeff (g - a) =
      1 / N + ∑ a, c.coeff a * (p.coeff (g - a) - 1 / N) := by
    rw [Finset.sum_congr rfl (fun a _ => show c.coeff a * p.coeff (g - a) =
      c.coeff a * (p.coeff (g - a) - 1 / N) + c.coeff a * (1 / N) by ring),
      Finset.sum_add_distrib, ← Finset.sum_mul, hmc]
    ring
  have hb : ∀ a, -(|c.coeff a| * (1 / (N * (1 + 2 * √N)))) ≤
      c.coeff a * (p.coeff (g - a) - 1 / N) := by
    intro a
    calc -(|c.coeff a| * (1 / (N * (1 + 2 * √N))))
        ≤ -(|c.coeff a| * |p.coeff (g - a) - 1 / N|) :=
          neg_le_neg (mul_le_mul_of_nonneg_left (hnear (g - a)) (abs_nonneg _))
      _ = -|c.coeff a * (p.coeff (g - a) - 1 / N)| := by rw [abs_mul]
      _ ≤ _ := neg_abs_le _
  have hsum := Finset.sum_le_sum fun a (_ : a ∈ Finset.univ) => hb a
  rw [Finset.sum_neg_distrib, ← Finset.sum_mul] at hsum
  have hbound : (∑ a, |c.coeff a|) * (1 / (N * (1 + 2 * √N))) ≤ 1 / N := by
    calc _ ≤ (1 + 2 * √N) * (1 / (N * (1 + 2 * √N))) := by gcongr
      _ = 1 / N := by field_simp
  rw [hsplit]
  linarith

/-- **So a unit law this close to `u` has the twin `(1 − 2e) ∗ p` for every `e ≠ 0` of mass
`0`.** -/
theorem twin_near_unif {p e : ℝ[G]} (hp : IsLaw p) (hu : IsUnit p) (he : IsIdempotentElem e)
    (he0 : mass e = 0) (hne : e ≠ 0)
    (hnear : ∀ g, |p.coeff g - 1 / Fintype.card G| ≤
      1 / (Fintype.card G * (1 + 2 * √(Fintype.card G)))) :
    IsTwin p ((1 - 2 * e) * p) := by
  refine ⟨isLaw_root_near_unif hp.2 he he0 hnear, fun h => hne ?_, root_of_idempotent he p⟩
  have h1 : (1 - 2 * e) * p = 1 * p := by rw [h, one_mul]
  have h2 := hu.mul_left_inj.1 h1
  have h3 : 2 * e = 2 * 0 := by linear_combination -h2
  exact isUnit_two.mul_right_inj.1 h3

end Near

/-- **Instance, shifts**: on `G = ZMod n → ZMod 2` with `n ≥ 1`, the uniform law on the nonzero
signals, a set holding at least half of `G` and not all of it, has a twin, and every shift in time
`T` gives the same law of `s₁ + T s₂` for both. -/
theorem shift_instance (n : ℕ) [NeZero n] (j : ZMod n) :
    let A := (Finset.univ : Finset (ZMod n → ZMod 2)).erase 0
    Fintype.card (ZMod n → ZMod 2) ≤ 2 * A.card ∧ A ≠ Finset.univ ∧
      ∃ q, IsTwin (unif A) q ∧
        q * act (timeShift (ZMod 2) j) q = unif A * act (timeShift (ZMod 2) j) (unif A) := by
  classical
  intro A
  have hcard : Fintype.card (ZMod n → ZMod 2) = 2 ^ n := by
    rw [Fintype.card_fun, ZMod.card, ZMod.card]
  have hN2 : 2 ≤ Fintype.card (ZMod n → ZMod 2) := by
    rw [hcard]; exact Nat.le_self_pow (NeZero.ne n) 2
  have hA : A.card = Fintype.card (ZMod n → ZMod 2) - 1 := by
    rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ]
  have hAne : A.Nonempty := Finset.card_pos.1 (by omega)
  have hp := isLaw_unif hAne
  refine ⟨by omega, fun h => by simpa [A] using congrArg (0 ∈ ·) h, subTwin ⊤ (unif A),
    ⟨(isLaw_subTwin_iff ⊤ hp).2 fun g => ?_, fun h => ?_, subTwin_mul_self ⊤ _⟩,
    subTwin_top_mul_act _ _⟩
  · rw [unifSub_top_mul_of_mass hp.2, coeff_unifSub_top, coeff_unif, hA]
    have hN : (2 : ℝ) ≤ Fintype.card (ZMod n → ZMod 2) := by exact_mod_cast hN2
    split_ifs
    · rw [Nat.cast_sub (by omega), Nat.cast_one, mul_one_div,
        div_le_div_iff₀ (by linarith) (by linarith)]
      linarith
    · positivity
  · obtain ⟨x, hx⟩ := Fintype.exists_ne_of_one_lt_card (by omega) (0 : ZMod n → ZMod 2)
    have := (subTwin_eq_self_iff ⊤ _).1 h 0 x (AddSubgroup.mem_top x)
    rw [zero_add, coeff_unif, coeff_unif, if_pos (by simpa [A] using hx), if_neg (by simp [A]),
      hA] at this
    have hpos : (0 : ℝ) < ((Fintype.card (ZMod n → ZMod 2) - 1 : ℕ) : ℝ) := by
      exact_mod_cast (by omega : 0 < Fintype.card (ZMod n → ZMod 2) - 1)
    exact (one_div_pos.2 hpos).ne' this

section ZMod3

theorem zmod3_zero_ne_one : (0 : ZMod 3) ≠ 1 := by decide
theorem zmod3_zero_ne_two : (0 : ZMod 3) ≠ 2 := by decide
theorem zmod3_one_ne_two : (1 : ZMod 3) ≠ 2 := by decide
theorem zmod3_one_ne_zero : (1 : ZMod 3) ≠ 0 := by decide
theorem zmod3_two_ne_zero : (2 : ZMod 3) ≠ 0 := by decide
theorem zmod3_two_ne_one : (2 : ZMod 3) ≠ 1 := by decide

theorem sum_zmod3 (f : ZMod 3 → ℝ) : ∑ g, f g = f 0 + f 1 + f 2 := Fin.sum_univ_three f

theorem zmod3_cases (g : ZMod 3) : g = 0 ∨ g = 1 ∨ g = 2 := by
  revert g; decide

/-- **Instance: the idempotents of mass `0` in `ℝ[ZMod 3]` are `0` and `1 − u`**, from part 1:
`ẽ = e` gives `e(1) = e(2)`, the mass gives `e(0) = −2 e(1)`, and `∑ e² = e(0)` leaves
`e(1) ∈ {0, −1/3}`. -/
theorem zmod3_idempotents {e : ℝ[ZMod 3]} (he : IsIdempotentElem e) (he0 : mass e = 0) :
    e = 0 ∨ e = 1 - unifSub ⊤ := by
  have h12 : e.coeff 2 = e.coeff 1 := by
    have := congrArg (fun x => x.coeff 2) (refl_eq_of_idempotent he)
    simp only [coeff_refl] at this
    rw [← this]; rfl
  have hm : e.coeff 0 + e.coeff 1 + e.coeff 2 = 0 := by rw [← sum_zmod3, ← mass_eq_sum, he0]
  have hsq : e.coeff 0 ^ 2 + e.coeff 1 ^ 2 + e.coeff 2 ^ 2 = e.coeff 0 := by
    rw [← sum_zmod3 (fun g => e.coeff g ^ 2), sum_sq_univ_of_idempotent he]
  have hy : e.coeff 1 * (3 * e.coeff 1 + 1) = 0 := by nlinarith
  have hu : ∀ g, (unifSub (⊤ : AddSubgroup (ZMod 3))).coeff g = 1 / 3 := fun g => by
    rw [coeff_unifSub_top, ZMod.card]; norm_num
  rcases mul_eq_zero.1 hy with h | h
  · left
    apply ext_coeff
    intro g
    rcases zmod3_cases g with rfl | rfl | rfl <;> simp <;> linarith
  · right
    apply ext_coeff
    intro g
    rw [coeff_sub, Finsupp.sub_apply, hu, coeff_one]
    rcases zmod3_cases g with rfl | rfl | rfl <;>
      simp [zmod3_two_ne_zero] <;> linarith

/-- **Instance, part 1 unit bullet and part 4 unit laws**: on `ZMod 3` the roots of mass `1` of
the unit `δ_g` are `δ_g` and `2u − δ_g`. -/
theorem zmod3_pt_roots (g : ZMod 3) (q : ℝ[ZMod 3]) :
    q * q = pt g * pt g ∧ mass q = 1 ↔ q = pt g ∨ q = 2 * unifSub ⊤ - pt g := by
  have hm : mass (pt g) = 1 := mass_single g 1
  constructor
  · rintro ⟨h, hq⟩
    obtain ⟨e, ⟨he, rfl⟩, -⟩ := (unit_law_roots (isUnit_pt g)).1 h
    rcases zmod3_idempotents he ((mass_root_eq_one_iff e hm).1 hq) with rfl | rfl
    · left; ring
    · right
      rw [show (1 - 2 * (1 - unifSub ⊤)) * pt g = 2 * (unifSub ⊤ * pt g) - pt g by ring,
        unifSub_top_mul_of_mass hm]
  · rintro (rfl | rfl)
    · exact ⟨rfl, hm⟩
    · rw [← subTwin_top hm]
      exact ⟨subTwin_mul_self ⊤ _, mass_subTwin ⊤ hm⟩

/-- **…and `2u − δ_g` has a negative value**, so positivity removes that root. -/
theorem zmod3_pt_root_neg (g : ZMod 3) : (2 * unifSub ⊤ - pt g).coeff g < 0 := by
  rw [coeff_sub, Finsupp.sub_apply, coeff_two_mul, coeff_unifSub_top, ZMod.card, coeff_pt,
    Finsupp.single_eq_same]
  norm_num

/-- **On `ZMod 3` every point mass is determined**, no element having order two. -/
theorem zmod3_pt_determined (g : ZMod 3) : Determined (pt g) :=
  (determined_pt_iff g).2 (by decide)

/-- **Instance, part 2**: on `ZMod 2`, `δ_0` and `δ_1` are twins. -/
theorem zmod2_pt_twins : IsTwin (pt (0 : ZMod 2)) (pt 1) :=
  ⟨isLaw_pt 1, fun h => by
    rw [pt, pt, single_left_inj one_ne_zero] at h
    exact absurd h (by decide), by rw [pt_mul_pt, pt_mul_pt]; rfl⟩

/-- **Instance, part 4 at `|H| = 2`**: on `ZMod 2` the twin from `H = ⊤` is the translate by `1`. -/
theorem zmod2_subTwin (p : ℝ[ZMod 2]) : subTwin ⊤ p = pt 1 * p :=
  subTwin_card_two ⊤ (by rw [AddSubgroup.card_top, Nat.card_eq_fintype_card, ZMod.card])
    (AddSubgroup.mem_top 1) (by decide) p

/-- The law `(1/2, 1/2, 0)` on `ZMod 3`. -/
noncomputable def halfLaw : ℝ[ZMod 3] := single 0 (1 / 2) + single 1 (1 / 2)

theorem coeff_halfLaw (g : ZMod 3) :
    halfLaw.coeff g = if g = 2 then 0 else 1 / 2 := by
  rcases zmod3_cases g with rfl | rfl | rfl <;>
    simp [halfLaw, coeff_add, zmod3_zero_ne_two, zmod3_one_ne_two, zmod3_two_ne_zero,
      zmod3_two_ne_one]

/-- **Instance**: `(1/2, 1/2, 0)` is a unit of `ℝ[ZMod 3]`, with inverse `δ_0 − δ_1 + δ_2`. -/
theorem halfLaw_isUnit : IsUnit halfLaw := by
  have hx3 : pt (1 : ZMod 3) * pt 1 * pt 1 = 1 := by
    rw [pt_mul_pt, pt_mul_pt, show (1 + 1 + 1 : ZMod 3) = 0 by decide, pt_zero]
  have h2 : (1 + pt (1 : ZMod 3)) * (1 - pt 1 + pt 1 * pt 1) = 2 := by
    linear_combination hx3
  have hhalf : single (0 : ZMod 3) (1 / 2 : ℝ) * 2 = 1 := by
    rw [ofNat_def, single_mul_single, zero_add]; norm_num; rfl
  have hp : halfLaw = single 0 (1 / 2) * (1 + pt 1) := by
    rw [mul_add, mul_one, pt, single_mul_single, zero_add, mul_one]; rfl
  refine ⟨⟨halfLaw, 1 - pt 1 + pt 1 * pt 1, ?_, ?_⟩, rfl⟩
  · rw [hp, mul_assoc, h2, hhalf]
  · rw [mul_comm, hp, mul_assoc, h2, hhalf]

/-- **Instance**: `(1/2, 1/2, 0)` has the twin `2u − p = (1/6, 1/6, 2/3)`. -/
theorem halfLaw_twin :
    IsTwin halfLaw (2 * unifSub ⊤ - halfLaw) ∧
      (2 * unifSub ⊤ - halfLaw).coeff 0 = 1 / 6 ∧ (2 * unifSub ⊤ - halfLaw).coeff 1 = 1 / 6 ∧
      (2 * unifSub ⊤ - halfLaw).coeff 2 = 2 / 3 := by
  have hu : ∀ g, (unifSub (⊤ : AddSubgroup (ZMod 3))).coeff g = 1 / 3 := fun g => by
    rw [coeff_unifSub_top, ZMod.card]; norm_num
  have hc : ∀ g, (2 * unifSub ⊤ - halfLaw).coeff g = 2 * (1 / 3) - halfLaw.coeff g := fun g => by
    rw [coeff_sub, Finsupp.sub_apply, coeff_two_mul, hu]
  have hlaw : IsLaw halfLaw := by
    refine ⟨fun g => by rw [coeff_halfLaw]; split_ifs <;> norm_num, ?_⟩
    rw [mass_eq_sum, sum_zmod3, coeff_halfLaw, coeff_halfLaw, coeff_halfLaw]
    simp [zmod3_zero_ne_two, zmod3_one_ne_two]
    norm_num
  refine ⟨twin_top hlaw (fun h => ?_) fun g => ?_, ?_, ?_, ?_⟩
  · have := congrArg (fun x => x.coeff 2) h
    simp only [coeff_halfLaw, hu] at this
    norm_num at this
  · rw [coeff_halfLaw, ZMod.card]; split_ifs <;> norm_num
  all_goals rw [hc, coeff_halfLaw]; simp [zmod3_zero_ne_two, zmod3_one_ne_two]; norm_num

end ZMod3

/-! ### Instance: a unit law near the uniform law -/

section NearInstance

variable {G : Type*} [AddCommGroup G] [Fintype G]

/-- The law `(1 − ε) u + ε δ_0`. -/
noncomputable def nearUnif (ε : ℝ) : ℝ[G] := (1 - ε) • unifSub ⊤ + ε • pt 0

theorem coeff_nearUnif [DecidableEq G] (ε : ℝ) (g : G) :
    (nearUnif ε).coeff g = (1 - ε) / Fintype.card G + if g = 0 then ε else 0 := by
  rw [nearUnif, coeff_add, Finsupp.add_apply, coeff_smul, coeff_smul, Finsupp.smul_apply,
    Finsupp.smul_apply, coeff_unifSub_top, coeff_pt, smul_eq_mul, smul_eq_mul]
  by_cases h : g = 0
  · subst h
    rw [Finsupp.single_eq_same, if_pos rfl]
    ring
  · rw [Finsupp.single_eq_of_ne h, if_neg h]
    ring

theorem isLaw_nearUnif {ε : ℝ} (h0 : 0 ≤ ε) (h1 : ε ≤ 1) : IsLaw (nearUnif (G := G) ε) := by
  classical
  refine ⟨fun g => ?_, ?_⟩
  · rw [coeff_nearUnif]
    have : 0 ≤ (1 - ε) / Fintype.card G := div_nonneg (by linarith) (Nat.cast_nonneg _)
    split_ifs <;> linarith
  · simp only [nearUnif, map_add, map_smul, mass_unifSub, mass_single, smul_eq_mul]
    ring

/-- **`(1 − ε) u + ε δ_0` is a unit for `ε ≠ 0`**, with inverse `−((1 − ε)/ε) u + (1/ε) δ_0`. -/
theorem isUnit_nearUnif {ε : ℝ} (hε : ε ≠ 0) : IsUnit (nearUnif (G := G) ε) := by
  have hu := unifSub_mul_self (⊤ : AddSubgroup G)
  let C := algebraMap ℝ ℝ[G]
  have hp : nearUnif (G := G) ε = C (1 - ε) * unifSub ⊤ + C ε := by
    rw [nearUnif, Algebra.smul_def, Algebra.smul_def, pt_zero, mul_one]
  have key : nearUnif (G := G) ε * (C (-(1 - ε) / ε) * unifSub ⊤ + C (1 / ε)) = 1 := by
    rw [hp]
    have h1 : C (1 - ε) * C (-(1 - ε) / ε) + C (1 - ε) * C (1 / ε) + C ε * C (-(1 - ε) / ε) =
        0 := by
      rw [← map_mul, ← map_mul, ← map_mul, ← map_add, ← map_add]
      convert map_zero C
      field_simp
      ring
    have h2 : C ε * C (1 / ε) = 1 := by
      rw [← map_mul, mul_one_div_cancel hε, map_one]
    linear_combination (C (1 - ε) * C (-(1 - ε) / ε)) * hu + unifSub ⊤ * h1 + h2
  exact ⟨⟨_, _, key, by rw [mul_comm]; exact key⟩, rfl⟩

theorem nearUnif_near {ε : ℝ} (h0 : 0 ≤ ε) (g : G) :
    |(nearUnif ε).coeff g - 1 / Fintype.card G| ≤ ε := by
  classical
  have hN : (1 : ℝ) ≤ Fintype.card G := by exact_mod_cast Fintype.card_pos
  have hN0 : (0 : ℝ) < Fintype.card G := by linarith
  have hinv : 1 / (Fintype.card G : ℝ) ≤ 1 := by rw [div_le_one hN0]; exact hN
  have hinv0 : 0 ≤ 1 / (Fintype.card G : ℝ) := by positivity
  rw [coeff_nearUnif]
  have e1 : (1 - ε) / Fintype.card G = 1 / Fintype.card G - ε * (1 / Fintype.card G) := by ring
  rw [abs_le]
  split_ifs <;> constructor <;> nlinarith

/-- **Instance, near the uniform law**: on every finite group with at least two elements,
`p = (1 − ε) u + ε δ_0` with `ε = 1/(n(1 + 2√n))` is a unit law within the stated distance of `u`,
and `e = 1 − u` is a nonzero idempotent of mass `0`, so `(1 − 2e) ∗ p` is a twin of `p`. -/
theorem near_instance (hG : 2 ≤ Fintype.card G) :
    let ε := 1 / (Fintype.card G * (1 + 2 * √(Fintype.card G)))
    IsLaw (nearUnif (G := G) ε) ∧ IsUnit (nearUnif (G := G) ε) ∧
      (∀ g, |(nearUnif (G := G) ε).coeff g - 1 / Fintype.card G| ≤ ε) ∧
      IsIdempotentElem (1 - unifSub (⊤ : AddSubgroup G)) ∧
      mass (1 - unifSub (⊤ : AddSubgroup G)) = 0 ∧ (1 - unifSub (⊤ : AddSubgroup G)) ≠ 0 ∧
      IsTwin (nearUnif (G := G) ε) ((1 - 2 * (1 - unifSub ⊤)) * nearUnif ε) := by
  intro ε
  have hN : (2 : ℝ) ≤ Fintype.card G := by exact_mod_cast hG
  have hε0 : 0 < ε := by positivity
  have hε1 : ε ≤ 1 := by
    rw [div_le_one (by positivity)]
    nlinarith [Real.sqrt_nonneg (Fintype.card G : ℝ)]
  have hu := unifSub_mul_self (⊤ : AddSubgroup G)
  have he : IsIdempotentElem (1 - unifSub (⊤ : AddSubgroup G)) := by
    change (1 - unifSub ⊤) * (1 - unifSub ⊤) = 1 - unifSub ⊤
    linear_combination hu
  have he0 : mass (1 - unifSub (⊤ : AddSubgroup G)) = 0 := by
    rw [map_sub, map_one, mass_unifSub, sub_self]
  have hne : (1 - unifSub (⊤ : AddSubgroup G)) ≠ 0 := by
    intro h
    have := congrArg (fun x => x.coeff 0) (sub_eq_zero.1 h)
    simp only [← pt_zero, coeff_pt, Finsupp.single_eq_same, coeff_unifSub_top] at this
    rw [eq_div_iff (by linarith)] at this
    linarith
  have hlaw := isLaw_nearUnif (G := G) hε0.le hε1
  have hunit := isUnit_nearUnif (G := G) hε0.ne'
  have hnear := nearUnif_near (G := G) hε0.le
  exact ⟨hlaw, hunit, hnear, he, he0, hne, twin_near_unif hlaw hunit he he0 hne hnear⟩

end NearInstance

#print axioms one_sub_two_mul_self
#print axioms root_of_idempotent
#print axioms mul_self_eq_iff_of_isUnit
#print axioms mul_self_eq_iff_idempotent
#print axioms mul_self_eq_iff_of_noZeroDivisors
#print axioms ext_coeff
#print axioms coeff_refl
#print axioms refl_refl
#print axioms coeff_mul_refl_zero
#print axioms eq_zero_of_mul_refl
#print axioms eq_zero_of_mul_self
#print axioms instIsReduced
#print axioms idempotent_defect
#print axioms refl_eq_of_idempotent
#print axioms sum_sq_of_idempotent
#print axioms coeff_zero_mem_Icc
#print axioms mass_apply
#print axioms mass_single
#print axioms mass_eq_sum
#print axioms determined_iff_no_twin
#print axioms ne_zero_of_mass
#print axioms support_nonempty_of_mass
#print axioms support_mul_of_nonneg
#print axioms pt_mul_pt
#print axioms pt_zero
#print axioms pt_mul_pt_neg
#print axioms coeff_pt_mul
#print axioms mass_pt_mul
#print axioms IsLaw.pt_mul
#print axioms pt_mul_mul_self
#print axioms root_of_two_torsion
#print axioms Determined.pt_mul
#print axioms determined_pt_mul_iff
#print axioms coeff_pt
#print axioms eq_pt_of_mul_self
#print axioms isLaw_pt
#print axioms determined_pt_iff
#print axioms mul_self_eq_iff_of_uniqueSums
#print axioms eq_of_nonneg_of_mul_self
#print axioms eq_of_pow_eq
#print axioms eq_of_pow_eq_of_isLaw
#print axioms determined_of_mass
#print axioms coeff_unif
#print axioms isLaw_unif
#print axioms unif_mul_unif
#print axioms determined_int
#print axioms determined_euclidean
#print axioms sumset_witness
#print axioms unif_sq_ne
#print axioms two_laws_witness
#print axioms two_laws_not_translate
#print axioms coeff_act
#print axioms coeff_two_mul
#print axioms isUnit_two
#print axioms isUnit_pt
#print axioms unit_law_roots
#print axioms mass_idempotent
#print axioms mass_root
#print axioms mass_root_eq_one_iff
#print axioms coeff_one
#print axioms coeff_mul_eq_sum
#print axioms coeff_unifSub
#print axioms coeff_unifSub_of_mem
#print axioms coeff_unifSub_of_notMem
#print axioms coeff_unifSub_eq_of_iff
#print axioms card_ne_zero
#print axioms sum_indicator
#print axioms mass_unifSub
#print axioms isLaw_unifSub
#print axioms support_unifSub
#print axioms unifSub_mul_self
#print axioms coeff_unifSub_mul
#print axioms unifSub_top_mul
#print axioms unifSub_top_mul_of_mass
#print axioms coeff_unifSub_top
#print axioms coeff_subTwin
#print axioms mass_subTwin
#print axioms subTwin_mul_self
#print axioms isLaw_subTwin_iff
#print axioms subTwin_eq_self_iff
#print axioms subTwin_top
#print axioms twin_top
#print axioms subTwin_card_two
#print axioms eq_unifSub_top_of_mul_self
#print axioms determined_unifSub_top
#print axioms pt_mul_unifSub
#print axioms mul_unifSub_of_support
#print axioms mul_self_eq_unifSub_iff
#print axioms determined_unifSub_iff
#print axioms act_unifSub
#print axioms subTwin_mul_act
#print axioms subTwin_top_mul_act
#print axioms sum_sq_univ_of_idempotent
#print axioms sum_abs_coeff_le_sqrt
#print axioms sum_abs_one_sub_two_le
#print axioms isLaw_root_near_unif
#print axioms twin_near_unif
#print axioms shift_instance
#print axioms zmod3_zero_ne_one
#print axioms zmod3_zero_ne_two
#print axioms zmod3_one_ne_two
#print axioms zmod3_one_ne_zero
#print axioms zmod3_two_ne_zero
#print axioms zmod3_two_ne_one
#print axioms sum_zmod3
#print axioms zmod3_cases
#print axioms zmod3_idempotents
#print axioms zmod3_pt_roots
#print axioms zmod3_pt_root_neg
#print axioms zmod3_pt_determined
#print axioms zmod2_pt_twins
#print axioms zmod2_subTwin
#print axioms coeff_halfLaw
#print axioms halfLaw_isUnit
#print axioms halfLaw_twin
#print axioms coeff_nearUnif
#print axioms isLaw_nearUnif
#print axioms isUnit_nearUnif
#print axioms nearUnif_near
#print axioms near_instance

end TimeFrequency.MixtureLawRoots
