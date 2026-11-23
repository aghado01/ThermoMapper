import Enthymemata.TimeFrequency.MeasuredStability

/-!
# Decoding a signal that lies off the model (S34)

Blumensath, Carmi 2014 chapter 2, Lemma 3 with (2.18), corrected. `M` maps signals to measurements,
`C` is a set of signals, and `k > 0` is a lower constant of `M` on `C` in the sign-quotient
`distance`. The signal `x` is anywhere; `c ∈ C`; `l2 (M x − z) ≤ η`; and the decoded `x̃ ∈ C` fits
`z` within `δ` of `c`'s fit.

* `distance_triangle`: `distance x y ≤ distance x w + distance w y`.
* `offModel_bound`: `distance x x̃ ≤ distance x c + (2·(η + l2 (M x − M c)) + δ)/k`, for every
  `c ∈ C`. `offModel_bound_in_model`: with `x ∈ C`, `c = x`, `δ = 0` it is `residual_error`'s
  `2η/k`.
* `offModel_bound_lipschitz`: if also `l2 (M x − M c) ≤ K·distance x c`, then
  `distance x x̃ ≤ (1 + 2K/k)·distance x c + (2η + δ)/k`.
* `printed_bound_fails`: the printed `(1/k)·l2 (M x − M c)` fails on two samples and one
  measurement, where `distance x x̃ = √(2509/2500)` exceeds the printed `3/5`; the corrected bound
  gives `57/50` there (`printed_witness_corrected`).
* `constant_two_best`: for every `κ < 2` an instance beats `distance x c + (κ/k)·l2 (M x − M c)`.
* `model_constants_do_not_bound`: with `M` isometric on `C`, the error is not bounded by any
  multiple of `distance x c`.

The three witnesses are one family (`family`): `C = {(0, 0), (1, 0)}`, `M (u, v) = u + m·v`,
`x = (0, s)` with `m·s ≥ 1/2`, where the nearest member is `(0, 0)` but the nearest image is
`(1, 0)`.
-/

namespace TimeFrequency.MeasuredStability

open SignCut Finset

variable {T J : Type*} [Fintype T] [Fintype J]

/-! ### The norm and the sign-quotient distance -/

omit [Fintype T] in
theorem l2_nonneg (z : J → ℝ) : 0 ≤ l2 z := norm_nonneg _

omit [Fintype T] in
theorem l2_add_le (a b : J → ℝ) : l2 (a + b) ≤ l2 a + l2 b := by
  unfold l2
  rw [WithLp.toLp_add]
  exact norm_add_le _ _

omit [Fintype T] in
theorem l2_neg (a : J → ℝ) : l2 (-a) = l2 a := by
  unfold l2
  rw [WithLp.toLp_neg, norm_neg]

omit [Fintype T] in
theorem l2_sub_comm (a b : J → ℝ) : l2 (a - b) = l2 (b - a) := by
  rw [← neg_sub, l2_neg]

omit [Fintype T] in
theorem l2_sub_le (a b c : J → ℝ) : l2 (a - c) ≤ l2 (a - b) + l2 (b - c) := by
  have := l2_add_le (a - b) (b - c)
  rwa [sub_add_sub_cancel] at this

omit [Fintype T] in
theorem l2_zero : l2 (0 : J → ℝ) = 0 := by
  unfold l2
  rw [WithLp.toLp_zero, norm_zero]

omit [Fintype T] in
theorem l2_eq_sqrt (z : J → ℝ) : l2 z = √(∑ j, z j ^ 2) := by
  rw [← l2_sq, Real.sqrt_sq (l2_nonneg z)]

omit [Fintype J] in
theorem distance_self (x : T → ℝ) : distance x x = 0 := by
  rw [distance, sub_self, l2_zero]
  exact min_eq_left (l2_nonneg _)

omit [Fintype J] in
/-- **S34.** The triangle inequality for the sign-quotient distance. -/
theorem distance_triangle (x y w : T → ℝ) : distance x y ≤ distance x w + distance w y := by
  have h1 : l2 (x - y) ≤ l2 (x - w) + l2 (w - y) := l2_sub_le x w y
  have h2 : l2 (x + y) ≤ l2 (x - w) + l2 (w + y) := by
    have := l2_add_le (x - w) (w + y)
    rwa [show x - w + (w + y) = x + y by abel] at this
  have h3 : l2 (x + y) ≤ l2 (x + w) + l2 (w - y) := by
    have := l2_add_le (x + w) (-(w - y))
    rwa [show x + w + -(w - y) = x + y by abel, l2_neg] at this
  have h4 : l2 (x - y) ≤ l2 (x + w) + l2 (w + y) := by
    have := l2_add_le (x + w) (-(w + y))
    rwa [show x + w + -(w + y) = x - y by abel, l2_neg] at this
  unfold distance
  rcases min_cases (l2 (x - w)) (l2 (x + w)) with ⟨ha, _⟩ | ⟨ha, _⟩ <;>
    rcases min_cases (l2 (w - y)) (l2 (w + y)) with ⟨hb, _⟩ | ⟨hb, _⟩ <;>
    rw [ha, hb]
  · exact (min_le_left _ _).trans h1
  · exact (min_le_right _ _).trans h2
  · exact (min_le_right _ _).trans h3
  · exact (min_le_left _ _).trans h4

/-! ### The corrected bound -/

/-- **S34, the bound.** For `x` anywhere and every `c ∈ C`:
`distance x x̃ ≤ distance x c + (2·(η + l2 (M x − M c)) + δ)/k`. -/
theorem offModel_bound (M : (T → ℝ) → J → ℝ) (C : Set (T → ℝ)) {k : ℝ} (hk : 0 < k)
    (h : ∀ x ∈ C, ∀ y ∈ C, k * distance x y ≤ l2 (M x - M y)) (x : T → ℝ) {c xd : T → ℝ}
    (hc : c ∈ C) (hxd : xd ∈ C) (z : J → ℝ) {η δ : ℝ} (hη : l2 (M x - z) ≤ η)
    (hfit : l2 (M xd - z) ≤ l2 (M c - z) + δ) :
    distance x xd ≤ distance x c + (2 * (η + l2 (M x - M c)) + δ) / k := by
  have htri := distance_triangle x xd c
  have hcz : l2 (M c - z) ≤ l2 (M x - M c) + η := by
    have := l2_sub_le (M c) (M x) z
    rw [l2_sub_comm (M c) (M x)] at this
    linarith
  have hcxd : l2 (M c - M xd) ≤ 2 * (η + l2 (M x - M c)) + δ := by
    have := l2_sub_le (M c) z (M xd)
    rw [l2_sub_comm z (M xd)] at this
    linarith
  have hlow : distance c xd ≤ (2 * (η + l2 (M x - M c)) + δ) / k := by
    rw [le_div_iff₀ hk, mul_comm]
    exact (h c hc xd hxd).trans hcxd
  linarith

/-- **S34.** With `x ∈ C`, `c = x` and `δ = 0` the bound is `residual_error`'s `2η/k`. -/
theorem offModel_bound_in_model (M : (T → ℝ) → J → ℝ) (C : Set (T → ℝ)) {k : ℝ} (hk : 0 < k)
    (h : ∀ x ∈ C, ∀ y ∈ C, k * distance x y ≤ l2 (M x - M y)) {x xd : T → ℝ} (hx : x ∈ C)
    (hxd : xd ∈ C) (z : J → ℝ) {η : ℝ} (hη : l2 (M x - z) ≤ η)
    (hfit : l2 (M xd - z) ≤ l2 (M x - z)) : distance x xd ≤ 2 * η / k := by
  have := offModel_bound M C hk h x hx hxd z (δ := 0) hη (by linarith)
  rwa [distance_self, sub_self, l2_zero, add_zero, add_zero, zero_add] at this

/-- **S34, with a constant for `M` off the model.** If `l2 (M x − M c) ≤ K·distance x c`, then
`distance x x̃ ≤ (1 + 2K/k)·distance x c + (2η + δ)/k`. -/
theorem offModel_bound_lipschitz (M : (T → ℝ) → J → ℝ) (C : Set (T → ℝ)) {k : ℝ} (hk : 0 < k)
    (h : ∀ x ∈ C, ∀ y ∈ C, k * distance x y ≤ l2 (M x - M y)) (x : T → ℝ) {c xd : T → ℝ}
    (hc : c ∈ C) (hxd : xd ∈ C) (z : J → ℝ) {η δ K : ℝ} (hη : l2 (M x - z) ≤ η)
    (hfit : l2 (M xd - z) ≤ l2 (M c - z) + δ) (hK : l2 (M x - M c) ≤ K * distance x c) :
    distance x xd ≤ (1 + 2 * K / k) * distance x c + (2 * η + δ) / k := by
  have hb := offModel_bound M C hk h x hc hxd z hη hfit
  have hmono : (2 * (η + l2 (M x - M c)) + δ) / k ≤ (2 * (η + K * distance x c) + δ) / k :=
    div_le_div_of_nonneg_right (by linarith) hk.le
  have e : distance x c + (2 * (η + K * distance x c) + δ) / k =
      (1 + 2 * K / k) * distance x c + (2 * η + δ) / k := by
    field_simp
    ring
  linarith

/-! ### One family of witnesses -/

/-- The two-member model `{(0, 0), (1, 0)}`. -/
def twoPoint : Set (Fin 2 → ℝ) := {![0, 0], ![1, 0]}

/-- One measurement, `M (u, v) = u + m·v`. -/
def lineMeas (m : ℝ) : (Fin 2 → ℝ) → Fin 1 → ℝ := fun v _ => v 0 + m * v 1

theorem l2_fin_one (z : Fin 1 → ℝ) : l2 z = |z 0| := by
  rw [l2_eq_sqrt, Fin.sum_univ_one, Real.sqrt_sq_eq_abs]

theorem l2_fin_two (z : Fin 2 → ℝ) : l2 z = √(z 0 ^ 2 + z 1 ^ 2) := by
  rw [l2_eq_sqrt, Fin.sum_univ_two]

/-- On `{(0, 0), (1, 0)}`, `lineMeas m` has lower constant `1` and is an isometry. -/
theorem lineMeas_isometry (m : ℝ) :
    ∀ a ∈ twoPoint, ∀ b ∈ twoPoint, l2 (lineMeas m a - lineMeas m b) = distance a b := by
  have h01 : distance ![(0 : ℝ), 0] ![1, 0] = 1 := by
    simp [distance, l2_fin_two]
  have h10 : distance ![(1 : ℝ), 0] ![0, 0] = 1 := by
    simp [distance, l2_fin_two]
  intro a ha b hb
  simp only [twoPoint, Set.mem_insert_iff, Set.mem_singleton_iff] at ha hb
  rcases ha with rfl | rfl <;> rcases hb with rfl | rfl
  · simp [distance_self, l2_zero]
  · rw [h01, l2_fin_one]; simp [lineMeas]
  · rw [h10, l2_fin_one]; simp [lineMeas]
  · simp [distance_self, l2_zero]

theorem lineMeas_lower (m : ℝ) :
    ∀ a ∈ twoPoint, ∀ b ∈ twoPoint, 1 * distance a b ≤ l2 (lineMeas m a - lineMeas m b) :=
  fun a ha b hb => by rw [one_mul, lineMeas_isometry m a ha b hb]

/-- **The family.** For `x = (0, s)`, `s > 0`, and `m·s ≥ 1/2`: the nearest member is `(0, 0)` at
distance `s`, the member whose image is nearest to `M x` is `(1, 0)`, the error is
`√(1 + s²) ≥ 1`, and `l2 (M x − M (0, 0)) = m·s`. -/
theorem family {m s : ℝ} (hs : 0 < s) (hms : 1 / 2 ≤ m * s) :
    distance ![0, s] ![0, 0] = s ∧ distance ![0, s] ![1, 0] = √(1 + s ^ 2) ∧
      1 ≤ √(1 + s ^ 2) ∧ l2 (lineMeas m ![0, s] - lineMeas m ![0, 0]) = m * s ∧
      (∀ c' ∈ twoPoint, distance ![0, s] ![0, 0] ≤ distance ![0, s] c') ∧
      (∀ c' ∈ twoPoint, l2 (lineMeas m ![1, 0] - lineMeas m ![0, s]) ≤
        l2 (lineMeas m c' - lineMeas m ![0, s])) := by
  have hd0 : distance ![0, s] ![0, 0] = s := by
    simp [distance, l2_fin_two, Real.sqrt_sq hs.le]
  have hd1 : distance ![0, s] ![1, 0] = √(1 + s ^ 2) := by
    simp [distance, l2_fin_two]
  have h1 : 1 ≤ √(1 + s ^ 2) := (Real.le_sqrt' one_pos).2 (by nlinarith)
  have hss : s ≤ √(1 + s ^ 2) := (Real.le_sqrt' hs).2 (by nlinarith)
  refine ⟨hd0, hd1, h1, ?_, ?_, ?_⟩
  · have e : (lineMeas m ![0, s] - lineMeas m ![0, 0]) 0 = m * s := by simp [lineMeas]
    rw [l2_fin_one, e, abs_of_nonneg (by linarith)]
  · intro c' hc'
    simp only [twoPoint, Set.mem_insert_iff, Set.mem_singleton_iff] at hc'
    rcases hc' with rfl | rfl
    · exact le_rfl
    · rw [hd0, hd1]
      exact hss
  · intro c' hc'
    simp only [twoPoint, Set.mem_insert_iff, Set.mem_singleton_iff] at hc'
    rcases hc' with rfl | rfl
    · have e1 : (lineMeas m ![1, 0] - lineMeas m ![0, s]) 0 = 1 - m * s := by simp [lineMeas]
      have e2 : (lineMeas m ![0, 0] - lineMeas m ![0, s]) 0 = -(m * s) := by simp [lineMeas]
      rw [l2_fin_one, l2_fin_one, e1, e2, abs_neg, abs_of_nonneg (show (0 : ℝ) ≤ m * s by linarith),
        abs_le]
      constructor <;> linarith
    · exact le_rfl

/-! ### The printed bound fails -/

/-- **S34, the printed bound fails.** `C = {(0, 0), (1, 0)}`, `M (u, v) = u + 9v`, `k = 1`,
`x = (0, 3/50)`, `z = M x`, `η = δ = 0`: the nearest member is `c = (0, 0)` and the decoder returns
`x̃ = (1, 0)`, at distance `√(2509/2500)`, above the printed
`distance x c + l2 (M x − M c) = 3/5`. -/
theorem printed_bound_fails :
    (∀ a ∈ twoPoint, ∀ b ∈ twoPoint, 1 * distance a b ≤ l2 (lineMeas 9 a - lineMeas 9 b)) ∧
      (∀ c' ∈ twoPoint, distance ![0, 3 / 50] ![0, 0] ≤ distance ![0, 3 / 50] c') ∧
      (∀ c' ∈ twoPoint, l2 (lineMeas 9 ![1, 0] - lineMeas 9 ![0, 3 / 50]) ≤
        l2 (lineMeas 9 c' - lineMeas 9 ![0, 3 / 50])) ∧
      distance ![0, 3 / 50] ![1, 0] = √(2509 / 2500) ∧
      distance ![0, 3 / 50] ![0, 0] +
          l2 (lineMeas 9 ![0, 3 / 50] - lineMeas 9 ![0, 0]) / 1 = 3 / 5 ∧
      (3 / 5 : ℝ) < distance ![0, 3 / 50] ![1, 0] := by
  obtain ⟨hd0, hd1, h1, hl, hnear, himg⟩ :=
    family (m := 9) (s := 3 / 50) (by norm_num) (by norm_num)
  refine ⟨lineMeas_lower 9, hnear, himg, ?_, ?_, ?_⟩
  · rw [hd1]
    norm_num
  · rw [hd0, hl]
    norm_num
  · rw [hd1]
    linarith

/-- The same instance meets the corrected bound: `√(2509/2500) ≤ 57/50`. -/
theorem printed_witness_corrected : distance ![0, 3 / 50] ![1, 0] ≤ 57 / 50 := by
  have h := offModel_bound (lineMeas 9) twoPoint one_pos (lineMeas_lower 9) ![0, 3 / 50]
    (c := ![0, 0]) (xd := ![1, 0]) (by simp [twoPoint]) (by simp [twoPoint])
    (lineMeas 9 ![0, 3 / 50]) (η := 0) (δ := 0) (by rw [sub_self, l2_zero])
    (by have := (family (m := 9) (s := 3 / 50) (by norm_num) (by norm_num)).2.2.2.2.2
          ![0, 0] (by simp [twoPoint]); linarith)
  obtain ⟨hd0, -, -, hl, -, -⟩ := family (m := 9) (s := 3 / 50) (by norm_num) (by norm_num)
  rw [hd0, hl] at h
  norm_num at h
  linarith

/-! ### The constant 2 is the best one -/

/-- **S34, the constant `2` is the best one.** For every `κ < 2` there is an instance with
`η = δ = 0`, `c` nearest to `x` and `x̃` a nearest-image member, in which
`distance x x̃ > distance x c + (κ/k)·l2 (M x − M c)`. -/
theorem constant_two_best {κ : ℝ} (hκ : κ < 2) :
    ∃ (m s : ℝ), 0 < s ∧
      (∀ a ∈ twoPoint, ∀ b ∈ twoPoint, 1 * distance a b ≤ l2 (lineMeas m a - lineMeas m b)) ∧
      (∀ c' ∈ twoPoint, distance ![0, s] ![0, 0] ≤ distance ![0, s] c') ∧
      (∀ c' ∈ twoPoint, l2 (lineMeas m ![1, 0] - lineMeas m ![0, s]) ≤
        l2 (lineMeas m c' - lineMeas m ![0, s])) ∧
      distance ![0, s] ![0, 0] + κ / 1 * l2 (lineMeas m ![0, s] - lineMeas m ![0, 0]) <
        distance ![0, s] ![1, 0] := by
  set κ₀ := max κ 0
  have hκ₀ : κ₀ < 2 := max_lt hκ (by norm_num)
  have hκ₀0 : 0 ≤ κ₀ := le_max_right _ _
  set t := (1 - κ₀ / 2) / (κ₀ + 1) / 2
  have ht : 0 < t := div_pos (div_pos (by linarith) (by linarith)) two_pos
  have hbound : t * (κ₀ + 1) < 1 - κ₀ / 2 := by
    simp only [t]
    rw [div_div, div_mul_eq_mul_div, div_lt_iff₀ (by positivity)]
    nlinarith
  set m := (1 / 2 + t) / t
  have hms : m * t = 1 / 2 + t := by simp only [m]; field_simp
  obtain ⟨hd0, hd1, h1, hl, hnear, himg⟩ := family (m := m) (s := t) ht (by rw [hms]; linarith)
  refine ⟨m, t, ht, lineMeas_lower m, hnear, himg, ?_⟩
  rw [hd0, hl, hms, div_one]
  have hκle : κ * (1 / 2 + t) ≤ κ₀ * (1 / 2 + t) :=
    mul_le_mul_of_nonneg_right (le_max_left _ _) (by linarith)
  nlinarith

/-! ### The constants of `M` on the model do not bound the error -/

/-- **S34, model constants do not bound the error.** For every `A` there are `M`, isometric on
`C = {(0, 0), (1, 0)}`, and `x` with `η = δ = 0` and `c` the member nearest to `x`, such that
`distance x x̃ > A·distance x c`. -/
theorem model_constants_do_not_bound (A : ℝ) :
    ∃ (m s : ℝ), 0 < s ∧
      (∀ a ∈ twoPoint, ∀ b ∈ twoPoint, l2 (lineMeas m a - lineMeas m b) = distance a b) ∧
      (∀ c' ∈ twoPoint, distance ![0, s] ![0, 0] ≤ distance ![0, s] c') ∧
      (∀ c' ∈ twoPoint, l2 (lineMeas m ![1, 0] - lineMeas m ![0, s]) ≤
        l2 (lineMeas m c' - lineMeas m ![0, s])) ∧
      A * distance ![0, s] ![0, 0] < distance ![0, s] ![1, 0] := by
  set m := max 1 (27 * A / 50 + 1)
  have hm1 : 1 ≤ m := le_max_left _ _
  have hmA : 27 * A / 50 < m := lt_of_lt_of_le (by linarith) (le_max_right _ _)
  have hm0 : 0 < m := by linarith
  set s := 27 / (50 * m)
  have hs : 0 < s := by positivity
  have hms : m * s = 27 / 50 := by simp only [s]; field_simp
  obtain ⟨hd0, hd1, h1, -, hnear, himg⟩ := family (m := m) (s := s) hs (by rw [hms]; norm_num)
  refine ⟨m, s, hs, lineMeas_isometry m, hnear, himg, ?_⟩
  rw [hd0]
  have : A * s < 1 := by
    simp only [s]
    rw [mul_div_assoc', div_lt_one (by positivity)]
    linarith
  linarith

/-! ### Witness of the general bound's hypotheses -/

/-- The bound's hypotheses hold together: the printed-bound instance, with `η = δ = 0`. -/
theorem offModel_bound_witness :
    distance ![0, 3 / 50] ![1, 0] ≤ distance ![0, 3 / 50] ![0, 0] +
      (2 * (0 + l2 (lineMeas 9 ![0, 3 / 50] - lineMeas 9 ![0, 0])) + 0) / 1 :=
  offModel_bound (lineMeas 9) twoPoint one_pos (lineMeas_lower 9) ![0, 3 / 50]
    (by simp [twoPoint]) (by simp [twoPoint]) (lineMeas 9 ![0, 3 / 50]) (by rw [sub_self, l2_zero])
    (by have := (family (m := 9) (s := 3 / 50) (by norm_num) (by norm_num)).2.2.2.2.2
          ![0, 0] (by simp [twoPoint]); linarith)

#print axioms distance_triangle
#print axioms offModel_bound
#print axioms offModel_bound_in_model
#print axioms offModel_bound_lipschitz
#print axioms family
#print axioms printed_bound_fails
#print axioms printed_witness_corrected
#print axioms constant_two_best
#print axioms model_constants_do_not_bound
#print axioms offModel_bound_witness

end TimeFrequency.MeasuredStability
