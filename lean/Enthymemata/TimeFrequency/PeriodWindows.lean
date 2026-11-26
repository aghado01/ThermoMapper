import Enthymemata.TimeFrequency.SourcesAlone
import Mathlib.Data.List.PeriodicityLemma
import Mathlib.Topology.Instances.AddCircle.DenseSubgroup

/-! # The window that separates two periods

For periods `d` and `e` dividing `n` and `L = d + e − gcd(d, e)`:

* a vector of `P_d + P_e` that vanishes on `L` consecutive positions is `0` (`eq_zero_of_window`).
  On the window the `d`-periodic part equals minus the `e`-periodic part, so the word of its values
  has both periods and, by Fine and Wilf, period `gcd(d, e)`; the part then has that period
  everywhere, the sum has period `e`, and it vanishes on `e` consecutive positions;
* so two mixtures that agree on the window have sources that differ by a part of period `gcd(d, e)`
  (`sources_of_window`), and no set of fewer than `L` positions suffices
  (`exists_ne_zero_of_card_lt`), the space having dimension `L`;
* equal windows at two positions make their difference a period (`period_of_equal_windows`), so a
  mixture with no shorter period has as many different windows as positions (`windows_injective`);
* Fine and Wilf on `ℤ` with values in any type (`fine_wilf_int`);
* for periods `1` and `α` irrational on `ℝ`, the vectors of samples at fixed offsets are dense in
  the image of the torus (`torus_dense`). -/

namespace TimeFrequency.PeriodWindows

open Module SharedKernelViews SourcesAlone

/-! ### Fine and Wilf on a window of natural positions -/

/-- **Fine and Wilf on a window.** A function on `0, …, L − 1` with periods `d` and `e` and
`L ≥ d + e − gcd(d, e)` has period `gcd(d, e)`, through Mathlib's `List.HasPeriod.gcd`. -/
theorem window_fine_wilf {α : Type*} (f : ℕ → α) {d e L : ℕ}
    (hd : ∀ k, k + d < L → f (k + d) = f k) (he : ∀ k, k + e < L → f (k + e) = f k)
    (hL : d + e - Nat.gcd d e ≤ L) : ∀ k, k + Nat.gcd d e < L → f (k + Nat.gcd d e) = f k := by
  let w : List α := (List.range L).map f
  have hlen : w.length = L := by simp [w]
  have hget : ∀ i, w[i]? = if i < L then some (f i) else none := by
    intro i
    simp only [w, List.getElem?_map]
    split_ifs with h
    · rw [List.getElem?_range h]
      rfl
    · rw [List.getElem?_eq_none (by simp; omega)]
      rfl
  have hper : ∀ p, (∀ k, k + p < L → f (k + p) = f k) → w.HasPeriod p := by
    intro p hp
    rw [List.hasPeriod_iff_getElem?, hlen]
    intro i hi
    rw [hget, hget, if_pos (by omega), if_pos (by omega), hp i (by omega)]
  have hg := (hper d hd).gcd (hper e he) (by rw [hlen]; exact hL)
  rw [List.hasPeriod_iff_getElem?, hlen] at hg
  intro k hk
  have := hg k (by omega)
  rw [hget, hget, if_pos (by omega), if_pos hk] at this
  exact (Option.some_inj.1 this).symm

/-- On a window with period `g`, positions congruent modulo `g` carry one value. -/
theorem window_congr {α : Type*} (f : ℕ → α) {g L : ℕ} (hg : 0 < g)
    (hper : ∀ k, k + g < L → f (k + g) = f k) {i j : ℕ} (hi : i < L) (hj : j < L)
    (hij : i % g = j % g) : f i = f j := by
  have key : ∀ q r, r + q * g < L → f (r + q * g) = f r := by
    intro q
    induction q with
    | zero => intro r _; simp
    | succ q ih =>
      intro r h
      have e1 : r + (q + 1) * g = r + q * g + g := by ring
      have h2 : r + q * g + g < L := by rw [← e1]; exact h
      have h3 : r + q * g < L := by linarith
      rw [e1, hper _ h2, ih r h3]
  have hi' : i % g + i / g * g = i := Nat.mod_add_div' i g
  have hj' : j % g + j / g * g = j := Nat.mod_add_div' j g
  have h1 := key (i / g) (i % g) (by rw [hi']; exact hi)
  have h2 := key (j / g) (j % g) (by rw [hj']; exact hj)
  rw [hi'] at h1
  rw [hj'] at h2
  rw [h1, h2, hij]

/-! ### Part 2 on `ZMod n` -/

variable {K : Type*} [Field K] {n : ℕ} [NeZero n]

omit [Field K] [NeZero n] in
theorem periodic_reduce {v : ZMod n → K} {d : ℕ} (h : ∀ i, v (i + d) = v i) (x : ZMod n)
    (m : ℕ) : v (x + m) = v (x + ((m % d : ℕ) : ZMod n)) := by
  conv_lhs => rw [← Nat.mod_add_div m d]
  rw [Nat.cast_add, Nat.cast_mul, ← add_assoc, mul_comm, ← nsmul_eq_mul]
  exact iter_periodic h _ _

theorem eq_add_val (i i₀ : ZMod n) : i = i₀ + (((i - i₀).val : ℕ) : ZMod n) := by
  rw [ZMod.natCast_zmod_val, add_sub_cancel]

/-- **The window of length `d + e − gcd(d, e)` fixes the mixture.** A vector of `P_d + P_e` that
vanishes on `L` consecutive positions is `0`. -/
theorem eq_zero_of_window {d e : ℕ} (hd : d ∣ n) (he : e ∣ n) {v : ZMod n → K}
    (hv : v ∈ per K n d ⊔ per K n e) (i₀ : ZMod n)
    (hw : ∀ k : ℕ, k < d + e - Nat.gcd d e → v (i₀ + k) = 0) : v = 0 := by
  obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.1 hv
  rw [mem_per] at ha hb
  have hn := NeZero.pos n
  have hd0 : 0 < d := Nat.pos_of_dvd_of_pos hd hn
  have he0 : 0 < e := Nat.pos_of_dvd_of_pos he hn
  have hgd : Nat.gcd d e ∣ d := Nat.gcd_dvd_left d e
  have hge : Nat.gcd d e ∣ e := Nat.gcd_dvd_right d e
  have hg0 : 0 < Nat.gcd d e := Nat.gcd_pos_of_pos_left e hd0
  have hgle : Nat.gcd d e ≤ e := Nat.le_of_dvd he0 hge
  have hgld : Nat.gcd d e ≤ d := Nat.le_of_dvd hd0 hgd
  set g := Nat.gcd d e
  set L := d + e - g with hL
  have hab : ∀ k : ℕ, k < L → a (i₀ + k) = -b (i₀ + k) := fun k hk => by
    have := hw k hk
    simp only [Pi.add_apply] at this
    linear_combination this
  -- the word of `a` on the window has periods `d` and `e`, hence `g`
  have hfd : ∀ k, k + d < L → a (i₀ + ((k + d : ℕ) : ZMod n)) = a (i₀ + (k : ℕ)) := by
    intro k _
    rw [Nat.cast_add, ← add_assoc, ha]
  have hfe : ∀ k, k + e < L → a (i₀ + ((k + e : ℕ) : ZMod n)) = a (i₀ + (k : ℕ)) := by
    intro k hk
    rw [hab _ hk, hab k (by omega), Nat.cast_add, ← add_assoc, hb]
  have hfg := window_fine_wilf (fun k : ℕ => a (i₀ + k)) hfd hfe le_rfl
  -- so `a` has period `g`
  have hag : ∀ i, a (i + g) = a i := by
    intro i
    have e1 : i = i₀ + ((i - i₀).val : ZMod n) := eq_add_val i i₀
    set m := (i - i₀).val
    rw [e1, add_assoc, ← Nat.cast_add, periodic_reduce ha i₀ (m + g), periodic_reduce ha i₀ m]
    have hm1 := Nat.mod_lt (m + g) hd0
    have hm2 := Nat.mod_lt m hd0
    refine window_congr (fun k : ℕ => a (i₀ + k)) hg0 hfg (by omega) (by omega) ?_
    rw [Nat.mod_mod_of_dvd _ hgd, Nat.mod_mod_of_dvd _ hgd, Nat.add_mod_right]
  -- then `a` has period `e`, and so does the sum
  have hae : ∀ i, a (i + e) = a i := by
    have := per_le_of_dvd (K := K) (n := n) hge
    have hmem : a ∈ per K n g := mem_per.2 hag
    exact mem_per.1 (this hmem)
  funext i
  have e1 : i = i₀ + ((i - i₀).val : ZMod n) := eq_add_val i i₀
  set m := (i - i₀).val
  have hsum : ∀ j, (a + b) (j + e) = (a + b) j := fun j => by
    simp only [Pi.add_apply, hae, hb]
  rw [e1, periodic_reduce hsum i₀ m, Pi.zero_apply]
  have hm := Nat.mod_lt m he0
  exact hw _ (by omega)

/-- **Two mixtures that agree on the window have sources that differ by a part of period
`gcd(d, e)`.** -/
theorem sources_of_window {d e : ℕ} (hd : d ∣ n) (he : e ∣ n) {a a' b b' : ZMod n → K}
    (ha : a ∈ per K n d) (ha' : a' ∈ per K n d) (hb : b ∈ per K n e) (hb' : b' ∈ per K n e)
    (i₀ : ZMod n) (hw : ∀ k : ℕ, k < d + e - Nat.gcd d e → (a + b) (i₀ + k) = (a' + b') (i₀ + k)) :
    a - a' = b' - b ∧ a - a' ∈ per K n (Nat.gcd d e) := by
  have hv : (a + b) - (a' + b') ∈ per K n d ⊔ per K n e := by
    have : (a + b) - (a' + b') = (a - a') + (b - b') := by abel
    rw [this]
    exact Submodule.add_mem_sup (sub_mem ha ha') (sub_mem hb hb')
  have h0 := eq_zero_of_window hd he hv i₀ fun k hk => by
    simp only [Pi.sub_apply, hw k hk, sub_self]
  exact (add_eq_add_iff ha ha' hb hb').1 (sub_eq_zero.1 h0)

/-- **No fewer samples suffice**: for every set of fewer than `L` positions some nonzero vector of
`P_d + P_e` vanishes on it, the space having dimension `L`. -/
theorem exists_ne_zero_of_card_lt {d e : ℕ} (hd : d ∣ n) (he : e ∣ n) (T : Finset (ZMod n))
    (hT : T.card < d + e - Nat.gcd d e) :
    ∃ v ∈ per K n d ⊔ per K n e, v ≠ 0 ∧ ∀ t ∈ T, v t = 0 := by
  let f : ↥(per K n d ⊔ per K n e) →ₗ[K] (T → K) :=
    { toFun := fun v t => v.1 t.1
      map_add' := fun _ _ => rfl
      map_smul' := fun _ _ => rfl }
  have hdim : finrank K (T → K) < finrank K ↥(per K n d ⊔ per K n e) := by
    rw [finrank_per_sup hd he, Module.finrank_fintype_fun_eq_card, Fintype.card_coe]
    exact hT
  obtain ⟨v, hv, hv0⟩ :=
    Submodule.ne_bot_iff _ |>.1 (LinearMap.ker_ne_bot_of_finrank_lt (f := f) hdim)
  refine ⟨v.1, v.2, fun h => hv0 (Subtype.ext h), fun t ht => ?_⟩
  have := congrFun (LinearMap.mem_ker.1 hv) ⟨t, ht⟩
  simpa [f] using this

omit [NeZero n] in
theorem shift_mem_per {d : ℕ} {u : ZMod n → K} (hu : u ∈ per K n d) (s : ZMod n) :
    (fun i => u (i + s)) ∈ per K n d := by
  rw [mem_per] at hu ⊢
  intro i
  rw [add_right_comm]
  exact hu _

/-- **Windows as points**: equal windows at `t` and `t′` make `t′ − t` a period. -/
theorem period_of_equal_windows {d e : ℕ} (hd : d ∣ n) (he : e ∣ n) {v : ZMod n → K}
    (hv : v ∈ per K n d ⊔ per K n e) {t t' : ZMod n}
    (hw : ∀ k : ℕ, k < d + e - Nat.gcd d e → v (t + k) = v (t' + k)) :
    ∀ i, v (i + (t' - t)) = v i := by
  have hshift : (fun i => v (i + (t' - t))) ∈ per K n d ⊔ per K n e := by
    obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.1 hv
    exact Submodule.add_mem_sup (shift_mem_per ha _) (shift_mem_per hb _)
  have h0 := eq_zero_of_window hd he (sub_mem hshift hv) t fun k hk => by
    simp only [Pi.sub_apply]
    rw [show t + (k : ZMod n) + (t' - t) = t' + k by ring, hw k hk, sub_self]
  intro i
  exact sub_eq_zero.1 (congrFun h0 i)

/-- **A mixture with no shorter period has as many different windows as positions.** -/
theorem windows_injective {d e : ℕ} (hd : d ∣ n) (he : e ∣ n) {v : ZMod n → K}
    (hv : v ∈ per K n d ⊔ per K n e) (hnp : ∀ s : ZMod n, (∀ i, v (i + s) = v i) → s = 0) :
    Function.Injective fun t : ZMod n => fun k : Fin (d + e - Nat.gcd d e) => v (t + k) := by
  intro t t' h
  have hp := period_of_equal_windows hd he hv (t := t) (t' := t') fun k hk => by
    have := congrFun h ⟨k, hk⟩
    exact this
  have := hnp _ hp
  exact (sub_eq_zero.1 this).symm

/-- **Instance: `n = 6`, `d = 2`, `e = 3`, `L = 4`.** The sum has dimension `4`, and some nonzero
vector of it vanishes on the three positions `0, 1, 2`. -/
theorem windows_instance :
    finrank K ↥(per K 6 2 ⊔ per K 6 3) = 4 ∧
      ∃ v ∈ per K 6 2 ⊔ per K 6 3, v ≠ 0 ∧ ∀ t ∈ ({0, 1, 2} : Finset (ZMod 6)), v t = 0 :=
  ⟨periods_instance.2, exists_ne_zero_of_card_lt (by norm_num) (by norm_num) _ (by decide)⟩

/-! ### Attempt: Fine and Wilf on `ℤ` -/

theorem int_periodic {α : Type*} {f : ℤ → α} {d : ℤ} (h : ∀ i, f (i + d) = f i) (i q : ℤ) :
    f (i + q * d) = f i := by
  induction q using Int.induction_on generalizing i with
  | zero => simp
  | succ q ih => rw [add_mul, one_mul, ← add_assoc, h, ih]
  | pred q ih =>
    have := h (i + (-(q : ℤ) - 1) * d)
    rw [show i + (-(q : ℤ) - 1) * d + d = i + (-(q : ℤ)) * d by ring, ih] at this
    exact this.symm

/-- A `d`-periodic function on `ℤ` whose word on a window of length `≥ d` has period `g ∣ d` has
period `g`. -/
theorem int_period_of_window {α : Type*} {f : ℤ → α} {d g L : ℕ} (hd0 : 0 < d) (hg0 : 0 < g)
    (hgd : g ∣ d) (hdL : d ≤ L) (hf : ∀ i, f (i + d) = f i) (i₀ : ℤ)
    (hw : ∀ k, k + g < L → f (i₀ + ((k + g : ℕ) : ℤ)) = f (i₀ + (k : ℕ))) (i : ℤ) :
    f (i + g) = f i := by
  have red : ∀ x : ℤ, f x = f (i₀ + (((x - i₀) % d).toNat : ℕ)) := by
    intro x
    have h1 : 0 ≤ (x - i₀) % d := Int.emod_nonneg _ (by exact_mod_cast hd0.ne')
    rw [Int.toNat_of_nonneg h1]
    have h2 := int_periodic hf (i₀ + (x - i₀) % d) ((x - i₀) / d)
    rw [show i₀ + (x - i₀) % d + (x - i₀) / d * (d : ℤ) = x by
      have := Int.emod_add_ediv_mul (x - i₀) d; linarith] at h2
    exact h2
  have hlt : ∀ x : ℤ, ((x - i₀) % d).toNat < L := by
    intro x
    have h1 : 0 ≤ (x - i₀) % d := Int.emod_nonneg _ (by exact_mod_cast hd0.ne')
    have h2 : (x - i₀) % d < d := Int.emod_lt_of_pos _ (by exact_mod_cast hd0)
    omega
  rw [red (i + g), red i]
  refine window_congr (fun k : ℕ => f (i₀ + k)) hg0 hw (hlt _) (hlt _) ?_
  have h1 : 0 ≤ (i + g - i₀) % d := Int.emod_nonneg _ (by exact_mod_cast hd0.ne')
  have h2 : 0 ≤ (i - i₀) % d := Int.emod_nonneg _ (by exact_mod_cast hd0.ne')
  have hgd' : (g : ℤ) ∣ d := by exact_mod_cast hgd
  zify [h1, h2]
  rw [Int.toNat_of_nonneg h1, Int.toNat_of_nonneg h2, Int.emod_emod_of_dvd _ hgd',
    Int.emod_emod_of_dvd _ hgd', show i + g - i₀ = (i - i₀) + g by ring, Int.add_emod_right]

/-- **Fine and Wilf on `ℤ`** (attempt): a sequence of period `d` and a sequence of period `e`, with
values in any type, that agree on `d + e − gcd(d, e)` consecutive integers are equal. -/
theorem fine_wilf_int {α : Type*} {f g : ℤ → α} {d e : ℕ} (hd0 : 0 < d) (he0 : 0 < e)
    (hf : ∀ i, f (i + d) = f i) (hg : ∀ i, g (i + e) = g i) (i₀ : ℤ)
    (hw : ∀ k : ℕ, k < d + e - Nat.gcd d e → f (i₀ + k) = g (i₀ + k)) : f = g := by
  have hG0 : 0 < Nat.gcd d e := Nat.gcd_pos_of_pos_left e hd0
  have hGd : Nat.gcd d e ≤ d := Nat.le_of_dvd hd0 (Nat.gcd_dvd_left d e)
  have hGe : Nat.gcd d e ≤ e := Nat.le_of_dvd he0 (Nat.gcd_dvd_right d e)
  set L := d + e - Nat.gcd d e
  have hwd : ∀ k, k + d < L → f (i₀ + ((k + d : ℕ) : ℤ)) = f (i₀ + (k : ℕ)) := by
    intro k _
    rw [Nat.cast_add, ← add_assoc, hf]
  have hwe : ∀ k, k + e < L → f (i₀ + ((k + e : ℕ) : ℤ)) = f (i₀ + (k : ℕ)) := by
    intro k hk
    rw [hw _ hk, hw k (by omega), Nat.cast_add, ← add_assoc, hg]
  have hfG := window_fine_wilf (fun k : ℕ => f (i₀ + k)) hwd hwe le_rfl
  have hgG : ∀ k, k + Nat.gcd d e < L →
      g (i₀ + ((k + Nat.gcd d e : ℕ) : ℤ)) = g (i₀ + (k : ℕ)) := by
    intro k hk
    rw [← hw _ hk, ← hw k (by omega)]
    exact hfG k hk
  have hfper := int_period_of_window hd0 hG0 (Nat.gcd_dvd_left d e) (by omega) hf i₀ hfG
  have hgper := int_period_of_window he0 hG0 (Nat.gcd_dvd_right d e) (by omega) hg i₀ hgG
  funext i
  have hf' : ∀ j, f (j + (Nat.gcd d e : ℕ)) = f j := hfper
  have hg' : ∀ j, g (j + (Nat.gcd d e : ℕ)) = g j := hgper
  have red : ∀ (h : ℤ → α), (∀ j, h (j + (Nat.gcd d e : ℕ)) = h j) →
      h i = h (i₀ + (((i - i₀) % (Nat.gcd d e : ℕ)).toNat : ℕ)) := by
    intro h hh
    have h1 : 0 ≤ (i - i₀) % (Nat.gcd d e : ℕ) :=
      Int.emod_nonneg _ (by exact_mod_cast hG0.ne')
    rw [Int.toNat_of_nonneg h1]
    have h2 := int_periodic hh (i₀ + (i - i₀) % (Nat.gcd d e : ℕ)) ((i - i₀) / (Nat.gcd d e : ℕ))
    rw [show i₀ + (i - i₀) % (Nat.gcd d e : ℕ) + (i - i₀) / (Nat.gcd d e : ℕ) *
        ((Nat.gcd d e : ℕ) : ℤ) = i by
      have := Int.emod_add_ediv_mul (i - i₀) (Nat.gcd d e : ℕ); linarith] at h2
    exact h2
  rw [red f hf', red g hg']
  apply hw
  have h1 : 0 ≤ (i - i₀) % (Nat.gcd d e : ℕ) := Int.emod_nonneg _ (by exact_mod_cast hG0.ne')
  have h2 : (i - i₀) % (Nat.gcd d e : ℕ) < (Nat.gcd d e : ℕ) :=
    Int.emod_lt_of_pos _ (by exact_mod_cast hG0)
  omega

/-! ### Attempt: two incommensurate periods on `ℝ` -/

/-- **Attempt, the torus.** For `g` continuous of period `1`, `h` of period `α` irrational and
offsets `τ_k`, the vectors `(f(t + τ_k))_k` with `f = g + h` lie in the image of the torus under
`(x, y) ↦ (g(x + τ_k) + h(y + τ_k))_k` and are dense in it. The image is taken over `ℝ × ℝ`, which
by the two periods is the image of `(ℝ/ℤ) × (ℝ/αℤ)`; `h` needs no continuity. -/
theorem torus_dense {g h : ℝ → ℝ} {α : ℝ} (hg : Continuous g) (hg1 : Function.Periodic g 1)
    (hh : Function.Periodic h α) (hα : Irrational α) {M : ℕ} (τ : Fin M → ℝ) :
    Set.range (fun t : ℝ => fun k => g (t + τ k) + h (t + τ k)) ⊆
        Set.range (fun p : ℝ × ℝ => fun k => g (p.1 + τ k) + h (p.2 + τ k)) ∧
      Set.range (fun p : ℝ × ℝ => fun k => g (p.1 + τ k) + h (p.2 + τ k)) ⊆
        closure (Set.range fun t : ℝ => fun k => g (t + τ k) + h (t + τ k)) := by
  refine ⟨?_, ?_⟩
  · rintro _ ⟨t, rfl⟩
    exact ⟨(t, t), rfl⟩
  · rintro _ ⟨⟨x, y⟩, rfl⟩
    have hc : Continuous fun s : ℝ => fun k => g (s + τ k) + h (y + τ k) :=
      continuous_pi fun k => (hg.comp (continuous_id.add continuous_const)).add continuous_const
    have hd : Dense (AddSubgroup.closure {α, (1 : ℝ)} : Set ℝ) :=
      dense_addSubgroupClosure_pair_iff.2 (by simpa using hα)
    rw [mem_closure_iff_nhds]
    intro U hU
    obtain ⟨O, hOU, hO, hxO⟩ := mem_nhds_iff.1 (hc.continuousAt.preimage_mem_nhds hU)
    obtain ⟨u, huO, huG⟩ := hd.inter_open_nonempty ((fun u => y + u) ⁻¹' O)
      (hO.preimage (continuous_const.add continuous_id)) ⟨x - y, by simpa using hxO⟩
    obtain ⟨m, l, hml⟩ := AddSubgroup.mem_closure_pair.1 huG
    have hv : (fun k => g (y + m * α + τ k) + h (y + m * α + τ k)) =
        fun k => g ((y + u) + τ k) + h (y + τ k) := by
      funext k
      congr 1
      · rw [show y + m * α + τ k = (y + u + τ k) - l * 1 by
          rw [← hml]; simp only [zsmul_eq_mul]; ring]
        exact hg1.sub_int_mul_eq l
      · rw [show y + m * α + τ k = (y + τ k) + m * α by ring]
        exact hh.int_mul m (y + τ k)
    refine ⟨_, ?_, y + m * α, rfl⟩
    change (fun k => g (y + m * α + τ k) + h (y + m * α + τ k)) ∈ U
    rw [hv]
    exact hOU huO

#print axioms window_fine_wilf
#print axioms window_congr
#print axioms periodic_reduce
#print axioms eq_add_val
#print axioms eq_zero_of_window
#print axioms sources_of_window
#print axioms exists_ne_zero_of_card_lt
#print axioms shift_mem_per
#print axioms period_of_equal_windows
#print axioms windows_injective
#print axioms windows_instance
#print axioms int_periodic
#print axioms int_period_of_window
#print axioms fine_wilf_int
#print axioms torus_dense

end TimeFrequency.PeriodWindows
