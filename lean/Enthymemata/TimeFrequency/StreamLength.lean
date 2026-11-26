import Enthymemata.TimeFrequency.AlternatingToneStreams
import Lemmas.RandomClusterExit
import Mathlib.Algebra.Order.Field.GeomSum

/-!
# Two streams over a long sequence (speech-hearing slice 6, parts 4 to 6)

On `n` alternating tones (`toneCoupling`), with `p_x = 1 − e^(−β·J_x)` across the streams and
`p_s = 1 − e^(−β·J_s)` along them:

* Part 4: a tone reaches a tone `m` places along its own stream, inside that stream, with
  probability at most `p_s^m` (`rcProb_reach_le`), so by the first-exit bound it is joined to the
  other stream with probability at most
  `2·p_x·(1 + p_s)/(1 − p_s) = 2·(1 − e^(−βJ_x))·(2e^(βJ_s) − 1)` (`rcProb_leak_le`). The bound
  does not contain `n`.
* Part 5: every `β` with `log E/J_s ≤ β` and that bound below `θ` splits the cut graph into the even
  and the odd tones (`window_streams`). At `β = log E/J_s` this holds whenever
  `J_s/J_x > 2(2E − 1)·log E/θ` (`streams_at_threshold`), for every number of tones; in the
  stimulus, for every separation above `log(2(2E − 1)·log E/θ)` (`streams_of_separation`). At
  `q = 2`, `θ = 1/2` the constant `20·log 3` lies in `(21.9, 22)`, and the cut bound's
  `(n − 1)·log 3/log 2` passes it between `14` and `15` tones (`check_values`). With slice 3 the
  separation needed is at most the smaller of the two (`streams_of_separation_min`).
* Part 6: two tones are joined with probability `ρ(p_x, q)` (`two_tones`); with three or more, tones
  `i` and `i + 1` are joined with probability at least `ρ_x + (1 − p_x)·ρ_s·ρ_x`
  (`three_tones_lower`), so the connection across the streams rises from two tones to three
  (`connection_rises`).
-/

open Real Bifiltration Finset TimeFrequency.AlternatingToneStreams

namespace TimeFrequency.StreamLength

noncomputable section

variable {n : ℕ} {Jx Js β : ℝ}

theorem tones_isEdgeParameter (hx : 0 ≤ Jx) (hs : 0 ≤ Js) (hβ : 0 ≤ β) :
    IsEdgeParameter (pe (toneCoupling n Jx Js) β) :=
  pe_isEdgeParameter _ (toneCoupling_nonneg hx hs) (toneCoupling_symm n Jx Js) hβ

theorem pe_tone_one {i j : Fin n} (h : (i : ℕ) + 1 = j ∨ (j : ℕ) + 1 = i) :
    pe (toneCoupling n Jx Js) β i j = 1 - exp (-(β * Jx)) := by
  simp only [pe, toneCoupling, if_pos h]

theorem pe_tone_two {i j : Fin n} (h : (i : ℕ) + 2 = j ∨ (j : ℕ) + 2 = i) :
    pe (toneCoupling n Jx Js) β i j = 1 - exp (-(β * Js)) := by
  have h1 : ¬((i : ℕ) + 1 = j ∨ (j : ℕ) + 1 = i) := by omega
  simp only [pe, toneCoupling, if_neg h1, if_pos h]

theorem tone_near_of_pe_ne_zero {i j : Fin n} (h : pe (toneCoupling n Jx Js) β i j ≠ 0) :
    ((i : ℕ) + 1 = j ∨ (j : ℕ) + 1 = i) ∨ ((i : ℕ) + 2 = j ∨ (j : ℕ) + 2 = i) := by
  by_contra hc
  apply h
  have h1 : ¬((i : ℕ) + 1 = j ∨ (j : ℕ) + 1 = i) := fun h' => hc (Or.inl h')
  have h2 : ¬((i : ℕ) + 2 = j ∨ (j : ℕ) + 2 = i) := fun h' => hc (Or.inr h')
  simp only [pe, toneCoupling, if_neg h1, if_neg h2, mul_zero, neg_zero, exp_zero, sub_self]

/-- The stream of `u`: the tones of its parity. -/
def stream (u : Fin n) : Finset (Fin n) := univ.filter fun v => (v : ℕ) % 2 = (u : ℕ) % 2

theorem mem_stream {u v : Fin n} : v ∈ stream u ↔ (v : ℕ) % 2 = (u : ℕ) % 2 := by
  simp [stream]

theorem stream_eq {u v : Fin n} (h : (v : ℕ) % 2 = (u : ℕ) % 2) : stream v = stream u := by
  ext w
  simp only [mem_stream, h]

/-! ### Part 4: reach along a stream, and the leak -/

/-- **Reach along a stream.** A tone reaches the tone `m` places along its stream, inside the
stream, with probability at most `p_s^m`: the pair entering that tone from below must be open, and
reaching the tone below it does not read that pair. -/
theorem rcProb_reach_le (hx : 0 ≤ Jx) (hs : 0 ≤ Js) (hβ : 0 ≤ β) {q : ℝ} (hq : 1 ≤ q)
    (x : Fin n) : ∀ (m : ℕ) (y : Fin n), (y : ℕ) = x + 2 * m →
      rcProb (tones_isEdgeParameter hx hs hβ) q (ReachIn (stream x : Set (Fin n)) x y) ≤
        (1 - exp (-(β * Js))) ^ m := by
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  have hp := tones_isEdgeParameter (n := n) hx hs hβ
  have hps : 0 ≤ 1 - exp (-(β * Js)) := by
    have : exp (-(β * Js)) ≤ 1 := exp_le_one_iff.2 (by nlinarith)
    linarith
  intro m
  induction m with
  | zero =>
    intro y _
    rw [pow_zero]
    exact rcProb_le_one _ hq0 _
  | succ m ih =>
    intro y hy
    have hc : (x : ℕ) + 2 * m < n := by have := y.isLt; omega
    let c : Fin n := ⟨x + 2 * m, hc⟩
    let T : Finset (Fin n) := (stream x).filter fun v => (v : ℕ) ≤ x + 2 * m
    have hTS : (T : Set (Fin n)) ⊆ (stream x : Set (Fin n)) := fun v hv => (mem_filter.1 hv).1
    have hcT : c ∈ (T : Set (Fin n)) :=
      mem_filter.2 ⟨mem_stream.2 (by simp only [c]; omega), le_refl _⟩
    have hxT : x ∈ (T : Set (Fin n)) := mem_filter.2 ⟨mem_stream.2 rfl, by omega⟩
    have hyT : y ∉ (T : Set (Fin n)) := fun h => by have := (mem_filter.1 h).2; omega
    have hpc : pe (toneCoupling n Jx Js) β c y = 1 - exp (-(β * Js)) :=
      pe_tone_two (Or.inl (by simp only [c]; omega))
    have hside : sideGraph (T : Set (Fin n)) ≤ sideGraph (stream x : Set (Fin n)) :=
      fun v w h => ⟨h.1, hTS h.2.1, hTS h.2.2⟩
    have step1 : rcProb (tones_isEdgeParameter hx hs hβ) q
        (ReachIn (stream x : Set (Fin n)) x y) ≤
        rcProb (tones_isEdgeParameter hx hs hβ) q
          (ReachIn (T : Set (Fin n)) x c ∩ {ω | ω.Adj c y}) := by
      refine rcProb_le_of_weight _ hq0 fun ω hW hω => ?_
      obtain ⟨a, haT, b, hbT, hra, hab⟩ :=
        exists_exit (ω := ω ⊓ sideGraph (stream x : Set (Fin n))) hxT hyT hω
      have hab' : ω.Adj a b := hab.1
      have hbS : b ∈ stream x := hab.2.2.2
      have hnear := tone_near_of_pe_ne_zero (param_ne_zero_of_adj _ hW hab')
      have ha := mem_filter.1 haT
      have haS := mem_stream.1 ha.1
      have hbS' := mem_stream.1 hbS
      have hbT' : ¬ (b : ℕ) ≤ x + 2 * m := fun h => hbT (mem_filter.2 ⟨hbS, h⟩)
      have hac : a = c := Fin.ext (by simp only [c]; omega)
      have hby : b = y := Fin.ext (by omega)
      rw [hac, hby] at hab'
      rw [hac] at hra
      refine ⟨?_, hab'⟩
      have heq : ω ⊓ sideGraph (stream x : Set (Fin n)) ⊓ sideGraph (T : Set (Fin n)) =
          ω ⊓ sideGraph (T : Set (Fin n)) := by
        rw [inf_assoc, inf_eq_right.2 hside]
      simp only [ReachIn, Set.mem_setOf_eq]
      rwa [← heq]
    have step2 := rcProb_reachIn_adj_le (tones_isEdgeParameter hx hs hβ) hq hcT hyT (u := x)
    have step3 : rcProb (tones_isEdgeParameter hx hs hβ) q (ReachIn (T : Set (Fin n)) x c) ≤
        rcProb (tones_isEdgeParameter hx hs hβ) q (ReachIn (stream x : Set (Fin n)) x c) :=
      rcProb_mono_set _ hq0 fun ω hω => SimpleGraph.Reachable.mono (inf_le_inf_left _ hside) hω
    have h4 := ih c rfl
    rw [hpc] at step2
    calc _ ≤ _ := step1
      _ ≤ _ := step2
      _ ≤ (1 - exp (-(β * Js))) ^ m * (1 - exp (-(β * Js))) :=
          mul_le_mul_of_nonneg_right (step3.trans h4) hps
      _ = _ := (pow_succ _ _).symm

/-- The distance along the stream, in places. -/
def places (u a : Fin n) : ℕ := if (u : ℕ) ≤ a then ((a : ℕ) - u) / 2 else ((u : ℕ) - a) / 2

theorem rcProb_reach_le_places (hx : 0 ≤ Jx) (hs : 0 ≤ Js) (hβ : 0 ≤ β) {q : ℝ} (hq : 1 ≤ q)
    {u a : Fin n} (ha : a ∈ stream u) :
    rcProb (tones_isEdgeParameter hx hs hβ) q (ReachIn (stream u : Set (Fin n)) u a) ≤
      (1 - exp (-(β * Js))) ^ places u a := by
  have hpar := mem_stream.1 ha
  unfold places
  split_ifs with h
  · exact rcProb_reach_le hx hs hβ hq u _ a (by omega)
  · have hset : ReachIn (stream u : Set (Fin n)) u a = ReachIn (stream a : Set (Fin n)) a u := by
      rw [stream_eq hpar]
      ext ω
      exact ⟨SimpleGraph.Reachable.symm, SimpleGraph.Reachable.symm⟩
    rw [hset]
    exact rcProb_reach_le hx hs hβ hq a _ u (by omega)

theorem sum_ite_le_of_unique {P : Fin n → Prop} [DecidablePred P]
    (hP : ∀ b b', P b → P b' → b = b') {r : ℝ} (hr : 0 ≤ r) :
    ∑ b : Fin n, (if P b then r else 0) ≤ r := by
  rw [← sum_filter, sum_const, nsmul_eq_mul]
  have h1 : (univ.filter P).card ≤ 1 :=
    card_le_one.2 fun b hb b' hb' => hP b b' (mem_filter.1 hb).2 (mem_filter.1 hb').2
  have h2 : ((univ.filter P).card : ℝ) ≤ 1 := by exact_mod_cast h1
  nlinarith

/-- **A tone has at most two partners across the streams**, each of parameter `p_x`. -/
theorem sum_cross_le (hx : 0 ≤ Jx) (hβ : 0 ≤ β) {a u : Fin n} (ha : a ∈ stream u) :
    ∑ b ∈ (stream u)ᶜ, pe (toneCoupling n Jx Js) β a b ≤ 2 * (1 - exp (-(β * Jx))) := by
  have hpx : 0 ≤ 1 - exp (-(β * Jx)) := by
    have : exp (-(β * Jx)) ≤ 1 := exp_le_one_iff.2 (by nlinarith)
    linarith
  have hpar := mem_stream.1 ha
  have hpt : ∀ b ∈ (stream u)ᶜ, pe (toneCoupling n Jx Js) β a b ≤
      (if (b : ℕ) = a + 1 then 1 - exp (-(β * Jx)) else 0) +
        (if (b : ℕ) + 1 = a then 1 - exp (-(β * Jx)) else 0) := by
    intro b hb
    have hbp : ¬ (b : ℕ) % 2 = (u : ℕ) % 2 := fun h => (mem_compl.1 hb) (mem_stream.2 h)
    have hnn : 0 ≤ (if (b : ℕ) = a + 1 then 1 - exp (-(β * Jx)) else 0) +
        (if (b : ℕ) + 1 = a then 1 - exp (-(β * Jx)) else 0) := by
      split_ifs <;> linarith
    by_cases h0 : pe (toneCoupling n Jx Js) β a b = 0
    · rw [h0]; exact hnn
    · rcases tone_near_of_pe_ne_zero h0 with h1 | h2
      · rw [pe_tone_one h1]
        rcases h1 with h1 | h1
        · rw [if_pos h1.symm, if_neg (by omega)]
          linarith
        · rw [if_neg (by omega), if_pos h1]
          linarith
      · exfalso
        omega
  calc ∑ b ∈ (stream u)ᶜ, pe (toneCoupling n Jx Js) β a b
      ≤ ∑ b ∈ (stream u)ᶜ, ((if (b : ℕ) = a + 1 then 1 - exp (-(β * Jx)) else 0) +
          (if (b : ℕ) + 1 = a then 1 - exp (-(β * Jx)) else 0)) := sum_le_sum hpt
    _ ≤ ∑ b : Fin n, ((if (b : ℕ) = a + 1 then 1 - exp (-(β * Jx)) else 0) +
          (if (b : ℕ) + 1 = a then 1 - exp (-(β * Jx)) else 0)) :=
        sum_le_sum_of_subset_of_nonneg (subset_univ _) fun b _ _ => by split_ifs <;> linarith
    _ = (∑ b : Fin n, if (b : ℕ) = a + 1 then 1 - exp (-(β * Jx)) else 0) +
          ∑ b : Fin n, if (b : ℕ) + 1 = a then 1 - exp (-(β * Jx)) else 0 := sum_add_distrib
    _ ≤ (1 - exp (-(β * Jx))) + (1 - exp (-(β * Jx))) :=
        add_le_add (sum_ite_le_of_unique (fun b b' h h' => Fin.ext (h.trans h'.symm)) hpx)
          (sum_ite_le_of_unique (fun b b' h h' => Fin.ext (by omega)) hpx)
    _ = 2 * (1 - exp (-(β * Jx))) := by ring

/-- **The places along a stream sum to at most `(1 + r)/(1 − r)`.** -/
theorem sum_places_le {r : ℝ} (hr0 : 0 ≤ r) (hr1 : r < 1) (u : Fin n) :
    ∑ a ∈ stream u, r ^ places u a ≤ (1 + r) / (1 - r) := by
  rw [← sum_filter_add_sum_filter_not (stream u) (fun a : Fin n => (u : ℕ) ≤ a)]
  have up : ∑ a ∈ (stream u).filter (fun a : Fin n => (u : ℕ) ≤ a), r ^ places u a ≤
      1 / (1 - r) := by
    have hinj : Set.InjOn (fun a : Fin n => ((a : ℕ) - u) / 2)
        ((stream u).filter (fun a : Fin n => (u : ℕ) ≤ a) : Set (Fin n)) := by
      intro a ha a' ha' h
      simp only [coe_filter, Set.mem_setOf_eq, mem_stream] at ha ha'
      exact Fin.ext (by simp only at h; omega)
    calc ∑ a ∈ (stream u).filter (fun a : Fin n => (u : ℕ) ≤ a), r ^ places u a
        = ∑ a ∈ (stream u).filter (fun a : Fin n => (u : ℕ) ≤ a), r ^ (((a : ℕ) - u) / 2) :=
          sum_congr rfl fun a ha => by rw [places, if_pos (mem_filter.1 ha).2]
      _ = ∑ m ∈ ((stream u).filter (fun a : Fin n => (u : ℕ) ≤ a)).image
            (fun a : Fin n => ((a : ℕ) - u) / 2), r ^ m := (sum_image hinj).symm
      _ ≤ ∑ m ∈ Ico 0 n, r ^ m :=
          sum_le_sum_of_subset_of_nonneg (fun m hm => by
            obtain ⟨a, -, rfl⟩ := mem_image.1 hm
            have := a.isLt
            exact mem_Ico.2 ⟨Nat.zero_le _, by omega⟩) fun m _ _ => pow_nonneg hr0 m
      _ ≤ r ^ 0 / (1 - r) := geom_sum_Ico_le_of_lt_one hr0 hr1
      _ = 1 / (1 - r) := by rw [pow_zero]
  have down : ∑ a ∈ (stream u).filter (fun a : Fin n => ¬ (u : ℕ) ≤ a), r ^ places u a ≤
      r / (1 - r) := by
    have hinj : Set.InjOn (fun a : Fin n => ((u : ℕ) - a) / 2)
        ((stream u).filter (fun a : Fin n => ¬ (u : ℕ) ≤ a) : Set (Fin n)) := by
      intro a ha a' ha' h
      simp only [coe_filter, Set.mem_setOf_eq, mem_stream] at ha ha'
      exact Fin.ext (by simp only at h; omega)
    calc ∑ a ∈ (stream u).filter (fun a : Fin n => ¬ (u : ℕ) ≤ a), r ^ places u a
        = ∑ a ∈ (stream u).filter (fun a : Fin n => ¬ (u : ℕ) ≤ a), r ^ (((u : ℕ) - a) / 2) :=
          sum_congr rfl fun a ha => by rw [places, if_neg (mem_filter.1 ha).2]
      _ = ∑ m ∈ ((stream u).filter (fun a : Fin n => ¬ (u : ℕ) ≤ a)).image
            (fun a : Fin n => ((u : ℕ) - a) / 2), r ^ m := (sum_image hinj).symm
      _ ≤ ∑ m ∈ Ico 1 n, r ^ m :=
          sum_le_sum_of_subset_of_nonneg (fun m hm => by
            obtain ⟨a, ha, rfl⟩ := mem_image.1 hm
            have h1 := (mem_filter.1 ha).2
            have h2 := mem_stream.1 (mem_filter.1 ha).1
            have := u.isLt
            exact mem_Ico.2 ⟨by omega, by omega⟩) fun m _ _ => pow_nonneg hr0 m
      _ ≤ r ^ 1 / (1 - r) := geom_sum_Ico_le_of_lt_one hr0 hr1
      _ = r / (1 - r) := by rw [pow_one]
  calc _ ≤ 1 / (1 - r) + r / (1 - r) := add_le_add up down
    _ = (1 + r) / (1 - r) := by rw [← add_div]

/-- **The leak does not grow with the number of tones.** For every tone `u`, `β ≥ 0` and `q ≥ 1`,
`P(u is joined to the other stream) ≤ 2·(1 − e^(−βJ_x))·(2e^(βJ_s) − 1)`. -/
theorem rcProb_leak_le (hx : 0 ≤ Jx) (hs : 0 ≤ Js) (hβ : 0 ≤ β) {q : ℝ} (hq : 1 ≤ q)
    (u : Fin n) :
    rcProb (tones_isEdgeParameter hx hs hβ) q (Leaves (stream u : Set (Fin n)) u) ≤
      2 * (1 - exp (-(β * Jx))) * (2 * exp (β * Js) - 1) := by
  have hps0 : 0 ≤ 1 - exp (-(β * Js)) := by
    have : exp (-(β * Js)) ≤ 1 := exp_le_one_iff.2 (by nlinarith)
    linarith
  have hps1 : 1 - exp (-(β * Js)) < 1 := by have := exp_pos (-(β * Js)); linarith
  have hpx : 0 ≤ 1 - exp (-(β * Jx)) := by
    have : exp (-(β * Jx)) ≤ 1 := exp_le_one_iff.2 (by nlinarith)
    linarith
  have hform : (1 + (1 - exp (-(β * Js)))) / (1 - (1 - exp (-(β * Js)))) =
      2 * exp (β * Js) - 1 := by
    rw [sub_sub_cancel, exp_neg]
    field_simp
    ring
  have h1 := rcProb_leaves_le_exit (tones_isEdgeParameter hx hs hβ) hq (stream u)
    (mem_stream.2 rfl)
  refine h1.trans ?_
  calc ∑ a ∈ stream u, ∑ b ∈ (stream u)ᶜ,
        rcProb (tones_isEdgeParameter hx hs hβ) q (ReachIn (stream u : Set (Fin n)) u a) *
          pe (toneCoupling n Jx Js) β a b
      = ∑ a ∈ stream u,
          rcProb (tones_isEdgeParameter hx hs hβ) q (ReachIn (stream u : Set (Fin n)) u a) *
            ∑ b ∈ (stream u)ᶜ, pe (toneCoupling n Jx Js) β a b :=
        sum_congr rfl fun a _ => (mul_sum _ _ _).symm
    _ ≤ ∑ a ∈ stream u, (1 - exp (-(β * Js))) ^ places u a * (2 * (1 - exp (-(β * Jx)))) :=
        sum_le_sum fun a ha => mul_le_mul (rcProb_reach_le_places hx hs hβ hq ha)
          (sum_cross_le hx hβ ha)
          (sum_nonneg fun b _ => (tones_isEdgeParameter hx hs hβ).nonneg _ _)
          (pow_nonneg hps0 _)
    _ = 2 * (1 - exp (-(β * Jx))) * ∑ a ∈ stream u, (1 - exp (-(β * Js))) ^ places u a := by
        rw [mul_sum]; exact sum_congr rfl fun a _ => by ring
    _ ≤ 2 * (1 - exp (-(β * Jx))) *
          ((1 + (1 - exp (-(β * Js)))) / (1 - (1 - exp (-(β * Js))))) :=
        mul_le_mul_of_nonneg_left (sum_places_le hps0 hps1 u) (by linarith)
    _ = _ := by rw [hform]

/-- **At `p_x = 0` the streams are never joined.** -/
theorem rcProb_leak_zero (hs : 0 ≤ Js) (hβ : 0 ≤ β) {q : ℝ} (hq : 1 ≤ q) (u : Fin n) :
    rcProb (tones_isEdgeParameter (Jx := 0) le_rfl hs hβ) q
      (Leaves (stream u : Set (Fin n)) u) = 0 := by
  refine le_antisymm ?_ (rcProb_nonneg _ (zero_lt_one.trans_le hq) _)
  have := rcProb_leak_le (Jx := 0) le_rfl hs hβ hq u
  simpa using this

/-! ### Part 5: a window that does not depend on `n` -/

theorem conn_subset_leaves {u v : Fin n} (h : (u : ℕ) % 2 ≠ (v : ℕ) % 2) :
    Conn u v ⊆ Leaves (stream u : Set (Fin n)) u := fun _ hω =>
  ⟨v, fun hv => h (mem_stream.1 (Finset.mem_coe.1 hv)).symm, hω⟩

/-- **A window that does not depend on `n`.** For `q ≥ 1`, `θ ∈ (0, 1)`, `J_x ≥ 0`, `J_s > 0`: every
`β` with `log E/J_s ≤ β` and `2·(1 − e^(−βJ_x))·(2e^(βJ_s) − 1) < θ` makes the connection cut graph
join every pair two steps apart and no pair of opposite parity. -/
theorem window_streams {Jx Js q θ β : ℝ} (hx : 0 ≤ Jx) (hs : 0 < Js) (hq : 1 ≤ q)
    (φ : (Fin n → Fin n → ℝ) → Set (Config (Fin n)) → ℝ) (hφ : IsRandomCluster φ q)
    (hθ0 : 0 < θ) (hθ1 : θ < 1) (hlo : linkThreshold q θ / Js ≤ β)
    (hhi : 2 * (1 - exp (-(β * Jx))) * (2 * exp (β * Js) - 1) < θ) :
    (∀ i j : Fin n, (i : ℕ) + 2 = j → (connCutGraph (toneCoupling n Jx Js) φ β θ).Adj i j) ∧
      ∀ u v : Fin n, (u : ℕ) % 2 ≠ (v : ℕ) % 2 →
        ¬ (connCutGraph (toneCoupling n Jx Js) φ β θ).Adj u v := by
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  have hL := linkThreshold_pos hq0 hθ0 hθ1
  have hβ : 0 ≤ β := (div_pos hL hs).le.trans hlo
  have hp := tones_isEdgeParameter (n := n) hx hs.le hβ
  refine ⟨fun i j hij => ?_, fun u v huv hadj => ?_⟩
  · have hne : i ≠ j := fun h => by rw [h] at hij; omega
    refine ⟨hne, ?_⟩
    rw [hφ _ hp]
    refine le_trans ?_ (linkValue_le_rcProb_conn hp hq hne)
    rw [linkValue_pe _ hq0 (mul_nonneg hβ (toneCoupling_nonneg hx hs.le i j)),
      toneCoupling_two Jx Js hij, le_tempLink_iff hq0 (mul_nonneg hβ hs.le) hθ0 hθ1]
    rwa [div_le_iff₀ hs] at hlo
  · have h1 := hadj.2
    rw [hφ _ hp] at h1
    have h2 := rcProb_mono_set hp hq0 (conn_subset_leaves huv)
    have h3 := rcProb_leak_le hx hs.le hβ hq u
    linarith

/-- **The components are the two streams**, for every number of tones. -/
theorem window_components {Jx Js q θ β : ℝ} (hx : 0 ≤ Jx) (hs : 0 < Js) (hq : 1 ≤ q)
    (φ : (Fin n → Fin n → ℝ) → Set (Config (Fin n)) → ℝ) (hφ : IsRandomCluster φ q)
    (hθ0 : 0 < θ) (hθ1 : θ < 1) (hlo : linkThreshold q θ / Js ≤ β)
    (hhi : 2 * (1 - exp (-(β * Jx))) * (2 * exp (β * Js) - 1) < θ) (u v : Fin n) :
    (connCutGraph (toneCoupling n Jx Js) φ β θ).Reachable u v ↔ (u : ℕ) % 2 = (v : ℕ) % 2 :=
  have h := window_streams hx hs hq φ hφ hθ0 hθ1 hlo hhi
  parity_components h.1 h.2 u v

/-- **At `β = log E/J_s`, a ratio `J_s/J_x > 2(2E − 1)·log E/θ` gives two streams for every number
of tones**, with `E = 1 + qθ/(1 − θ)`. -/
theorem streams_at_threshold {Jx Js q θ : ℝ} (hx : 0 ≤ Jx) (hs : 0 < Js) (hq : 1 ≤ q)
    (φ : (Fin n → Fin n → ℝ) → Set (Config (Fin n)) → ℝ) (hφ : IsRandomCluster φ q)
    (hθ0 : 0 < θ) (hθ1 : θ < 1)
    (hratio : 2 * (2 * (1 + q * θ / (1 - θ)) - 1) * log (1 + q * θ / (1 - θ)) * Jx < θ * Js)
    (u v : Fin n) :
    (connCutGraph (toneCoupling n Jx Js) φ (linkThreshold q θ / Js) θ).Reachable u v ↔
      (u : ℕ) % 2 = (v : ℕ) % 2 := by
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  have hE1 : 1 ≤ 1 + q * θ / (1 - θ) := by
    have : 0 ≤ q * θ / (1 - θ) := div_nonneg (by positivity) (by linarith)
    linarith
  have hL : linkThreshold q θ = log (1 + q * θ / (1 - θ)) := rfl
  refine window_components hx hs hq φ hφ hθ0 hθ1 le_rfl ?_ u v
  have hβ : 0 ≤ linkThreshold q θ / Js := div_nonneg (linkThreshold_pos hq0 hθ0 hθ1).le hs.le
  have hexp : exp (linkThreshold q θ / Js * Js) = 1 + q * θ / (1 - θ) := by
    rw [div_mul_cancel₀ _ hs.ne', hL, exp_log (by linarith)]
  have h1 : 1 - exp (-(linkThreshold q θ / Js * Jx)) ≤ linkThreshold q θ / Js * Jx := by
    have := add_one_le_exp (-(linkThreshold q θ / Js * Jx))
    linarith
  have h2 : linkThreshold q θ / Js * Jx * (2 * (1 + q * θ / (1 - θ)) - 1) * 2 < θ := by
    have e : linkThreshold q θ / Js * Jx * (2 * (1 + q * θ / (1 - θ)) - 1) * 2 =
        2 * (2 * (1 + q * θ / (1 - θ)) - 1) * log (1 + q * θ / (1 - θ)) * Jx / Js := by
      rw [hL]
      field_simp
    rw [e, div_lt_iff₀ hs]
    linarith
  rw [hexp]
  have h2E : 0 ≤ 2 * (1 + q * θ / (1 - θ)) - 1 := by linarith
  nlinarith [mul_le_mul_of_nonneg_right h1 h2E]

/-- **In the stimulus: a separation above `log(2(2E − 1)·log E/θ)` gives two streams for every
number of tones.** -/
theorem streams_of_separation {q θ d Δ τt τf : ℝ} (hq : 1 ≤ q)
    (φ : (Fin n → Fin n → ℝ) → Set (Config (Fin n)) → ℝ) (hφ : IsRandomCluster φ q)
    (hθ0 : 0 < θ) (hθ1 : θ < 1)
    (hsep : log (2 * (2 * (1 + q * θ / (1 - θ)) - 1) * log (1 + q * θ / (1 - θ)) / θ) <
      separation d Δ τt τf) (u v : Fin n) :
    (connCutGraph (toneCoupling n (crossCoupling d Δ τt τf) (sameCoupling d τt)) φ
      (linkThreshold q θ / sameCoupling d τt) θ).Reachable u v ↔ (u : ℕ) % 2 = (v : ℕ) % 2 := by
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  have hE : 1 < 1 + q * θ / (1 - θ) := by
    have : 0 < q * θ / (1 - θ) := div_pos (by positivity) (by linarith)
    linarith
  have hlog : 0 < log (1 + q * θ / (1 - θ)) := log_pos hE
  have hc : 0 < 2 * (2 * (1 + q * θ / (1 - θ)) - 1) * log (1 + q * θ / (1 - θ)) / θ := by
    have : 0 < 2 * (1 + q * θ / (1 - θ)) - 1 := by linarith
    positivity
  have hx := crossCoupling_pos d Δ τt τf
  have hs := sameCoupling_pos d τt
  have h1 := (log_lt_iff_lt_exp hc).1 hsep
  rw [← same_div_cross d Δ τt τf, lt_div_iff₀ hx] at h1
  refine streams_at_threshold hx.le hs hq φ hφ hθ0 hθ1 ?_ u v
  have e : 2 * (2 * (1 + q * θ / (1 - θ)) - 1) * log (1 + q * θ / (1 - θ)) *
      crossCoupling d Δ τt τf =
      θ * (2 * (2 * (1 + q * θ / (1 - θ)) - 1) * log (1 + q * θ / (1 - θ)) / θ *
        crossCoupling d Δ τt τf) := by
    field_simp
  rw [e]
  exact mul_lt_mul_of_pos_left h1 hθ0

/-! ### Part 5, with slice 3: the smaller of the two separations -/

open Classical in
/-- **The even tones' cut weight is at most `(n − 1)·J_x`** for every `n`: a cut pair has
coupling `J_x` when its tones are neighbours and `0` otherwise, and there are at most `n − 1`
neighbouring pairs. -/
theorem cutWeight_evens_le (hx : 0 ≤ Jx) :
    cutWeight (toneCoupling n Jx Js) (toneCoupling_symm n Jx Js) (evens n) ≤
      ((n - 1 : ℕ) : ℝ) * Jx := by
  let adj : Sym2 (Fin n) → Prop := fun e => ∃ a b : Fin n, e = s(a, b) ∧ (a : ℕ) + 1 = b
  have hpt : ∀ e ∈ cutPairs (evens n),
      symCoupling (toneCoupling n Jx Js) (toneCoupling_symm n Jx Js) e ≤
        if adj e then Jx else 0 := by
    intro e he
    induction e using Sym2.ind with
    | _ a b =>
      have hc := crosses_mk.1 (mem_filter.1 he).2
      simp only [evens, Set.mem_setOf_eq] at hc
      have hpar : (a : ℕ) % 2 ≠ (b : ℕ) % 2 := by
        intro h
        apply hc
        constructor <;> intro <;> omega
      have hval : symCoupling (toneCoupling n Jx Js) (toneCoupling_symm n Jx Js) s(a, b) =
          toneCoupling n Jx Js a b := rfl
      rw [hval]
      by_cases h1 : (a : ℕ) + 1 = b ∨ (b : ℕ) + 1 = a
      · have hadj : adj s(a, b) := by
          rcases h1 with h1 | h1
          · exact ⟨a, b, rfl, h1⟩
          · exact ⟨b, a, Sym2.eq_swap, h1⟩
        rw [if_pos hadj]
        unfold toneCoupling
        rw [if_pos h1]
      · have h2 : ¬((a : ℕ) + 2 = b ∨ (b : ℕ) + 2 = a) := by omega
        unfold toneCoupling
        rw [if_neg h1, if_neg h2]
        split_ifs <;> linarith
  have hcard : (univ.filter adj).card ≤ n - 1 := by
    let mv : Sym2 (Fin n) → ℕ := Sym2.lift ⟨fun a b => min (a : ℕ) b, fun a b => min_comm _ _⟩
    have h := card_le_card_of_injOn (s := univ.filter adj) (t := range (n - 1)) mv
      (fun e he => by
        obtain ⟨a, b, rfl, hab⟩ := (mem_filter.1 he).2
        have := b.isLt
        simp only [mv, Sym2.lift_mk, coe_range, Set.mem_Iio]
        omega)
      (fun e he e' he' h => by
        obtain ⟨a, b, rfl, hab⟩ := (mem_filter.1 (mem_coe.1 he)).2
        obtain ⟨a', b', rfl, hab'⟩ := (mem_filter.1 (mem_coe.1 he')).2
        simp only [mv, Sym2.lift_mk] at h
        have ha : a = a' := Fin.ext (by omega)
        have hb : b = b' := Fin.ext (by omega)
        rw [ha, hb])
    rwa [card_range] at h
  calc cutWeight (toneCoupling n Jx Js) (toneCoupling_symm n Jx Js) (evens n)
      ≤ ∑ e ∈ cutPairs (evens n), (if adj e then Jx else 0) := sum_le_sum hpt
    _ ≤ ∑ e : Sym2 (Fin n), (if adj e then Jx else 0) :=
        sum_le_sum_of_subset_of_nonneg (subset_univ _) fun e _ _ => by split_ifs <;> linarith
    _ = (univ.filter adj).card * Jx := by rw [← sum_filter, sum_const, nsmul_eq_mul]
    _ ≤ ((n - 1 : ℕ) : ℝ) * Jx := mul_le_mul_of_nonneg_right (by exact_mod_cast hcard) hx

open Classical in
/-- **The even tones' cut weight is at least `J_x`** once there are two tones. -/
theorem cutWeight_evens_ge (hn : 2 ≤ n) (hx : 0 ≤ Jx) (hs : 0 ≤ Js) :
    Jx ≤ cutWeight (toneCoupling n Jx Js) (toneCoupling_symm n Jx Js) (evens n) := by
  have hmem : s((⟨0, by omega⟩ : Fin n), ⟨1, by omega⟩) ∈ cutPairs (evens n) := by
    refine mem_filter.2 ⟨mem_univ _, crosses_mk.2 ?_⟩
    simp [evens]
  have hval : symCoupling (toneCoupling n Jx Js) (toneCoupling_symm n Jx Js)
      s((⟨0, by omega⟩ : Fin n), ⟨1, by omega⟩) = Jx := by
    simp [symCoupling, toneCoupling]
  rw [← hval]
  refine single_le_sum (f := symCoupling (toneCoupling n Jx Js) (toneCoupling_symm n Jx Js))
    (fun e _ => ?_) hmem
  induction e using Sym2.ind with
  | _ a b => exact toneCoupling_nonneg hx hs a b

/-- **With slice 3, the separation needed is at most the smaller of
`log(n − 1) + log(log E/(−log(1 − θ)))` and `log(2(2E − 1)·log E/θ)`**: above either, some `β`
splits the `n ≥ 3` tones into the two streams. -/
theorem streams_of_separation_min (hn : 3 ≤ n) {q θ d Δ τt τf : ℝ} (hq : 1 ≤ q)
    (φ : (Fin n → Fin n → ℝ) → Set (Config (Fin n)) → ℝ) (hφ : IsRandomCluster φ q)
    (hθ0 : 0 < θ) (hθ1 : θ < 1)
    (hsep : min (log ((n : ℝ) - 1) + log (linkThreshold q θ / -log (1 - θ)))
        (log (2 * (2 * (1 + q * θ / (1 - θ)) - 1) * log (1 + q * θ / (1 - θ)) / θ)) <
      separation d Δ τt τf) :
    ∃ β, ∀ u v : Fin n, (connCutGraph (toneCoupling n (crossCoupling d Δ τt τf)
      (sameCoupling d τt)) φ β θ).Reachable u v ↔ (u : ℕ) % 2 = (v : ℕ) % 2 := by
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  rcases min_lt_iff.1 hsep with h | h
  · have hc : (0 : ℝ) < (n : ℝ) - 1 := by
      have : (3 : ℝ) ≤ n := by exact_mod_cast hn
      linarith
    obtain ⟨β, hlo, hhi⟩ := (window_nonempty_iff_separation hq0 hθ0 hθ1 hc).2 h
    have hx := crossCoupling_pos d Δ τt τf
    have hs := sameCoupling_pos d τt
    have hW0 := (cutWeight_evens_ge (n := n) (Js := sameCoupling d τt) (by omega) hx.le
      hs.le)
    have hWle := cutWeight_evens_le (n := n) (Js := sameCoupling d τt) hx.le
    rw [Nat.cast_sub (by omega), Nat.cast_one] at hWle
    have hlog : 0 < -log (1 - θ) := by
      have : log (1 - θ) < 0 := log_neg (by linarith) (by linarith)
      linarith
    refine ⟨β, streams_of_window hn hx.le hs hq φ hφ hθ0 hθ1 rfl (hx.trans_le hW0) hlo ?_⟩
    exact hhi.trans_le (div_le_div_of_nonneg_left hlog.le (hx.trans_le hW0) hWle)
  · exact ⟨_, streams_of_separation hq φ hφ hθ0 hθ1 h⟩

theorem log_three_bounds : (23 : ℝ) / 21 < log 3 ∧ log 3 < 11 / 10 := by
  constructor
  · rw [lt_log_iff_exp_lt (by norm_num)]
    refine lt_of_pow_lt_pow_left₀ 21 (by norm_num) ?_
    rw [← exp_nat_mul, show ((21 : ℕ) : ℝ) * (23 / 21) = ((23 : ℕ) : ℝ) by norm_num,
      ← exp_one_pow]
    calc exp 1 ^ 23 < (2.7182818286 : ℝ) ^ 23 := pow_lt_pow_left₀ exp_one_lt_d9 (exp_pos 1).le
          (by norm_num)
      _ < 3 ^ 21 := by norm_num
  · rw [log_lt_iff_lt_exp (by norm_num)]
    refine lt_of_pow_lt_pow_left₀ 10 (exp_pos _).le ?_
    rw [← exp_nat_mul, show ((10 : ℕ) : ℝ) * (11 / 10) = ((11 : ℕ) : ℝ) by norm_num,
      ← exp_one_pow]
    calc (3 : ℝ) ^ 10 < (2.7182818283 : ℝ) ^ 11 := by norm_num
      _ < exp 1 ^ 11 := pow_lt_pow_left₀ exp_one_gt_d9 (by norm_num) (by norm_num)

/-- **Check values at `q = 2`, `θ = 1/2`.** `E = 3`; the constant `2(2E − 1)·log E/θ = 20·log 3`
lies in `(21.9, 22.0)`; the cut bound's `(n − 1)·log 3/log 2` is below it at `14` tones and above
it at `15`. -/
theorem check_values :
    1 + 2 * (1 / 2 : ℝ) / (1 - 1 / 2) = 3 ∧
      (21.9 : ℝ) < 2 * (2 * 3 - 1) * log 3 / (1 / 2) ∧
      2 * (2 * 3 - 1) * log 3 / (1 / 2) < 22 ∧
      ((14 : ℝ) - 1) * log 3 / log 2 < 2 * (2 * 3 - 1) * log 3 / (1 / 2) ∧
      2 * (2 * 3 - 1) * log 3 / (1 / 2) < ((15 : ℝ) - 1) * log 3 / log 2 := by
  obtain ⟨h3lo, h3hi⟩ := log_three_bounds
  have h2lo := log_two_gt_d9
  have h2hi := log_two_lt_d9
  have hl2 : 0 < log 2 := by linarith
  have hl3 : 0 < log 3 := by linarith
  have e : 2 * (2 * 3 - 1) * log 3 / (1 / 2) = 20 * log 3 := by ring
  refine ⟨by norm_num, ?_, ?_, ?_, ?_⟩
  · rw [e]; linarith
  · rw [e]; linarith
  · rw [e, div_lt_iff₀ hl2]; nlinarith
  · rw [e, lt_div_iff₀ hl2]; nlinarith

/-- **Witness for every number of tones.** At `q = 2`, `θ = 1/2`, `J_x = 1`, `J_s = 22` and
`β = log 3/22`, the components of the cut graph are the even and the odd tones. -/
theorem long_sequence_witness (u v : Fin n) :
    (connCutGraph (toneCoupling n 1 22) (randomCluster 2) (log 3 / 22) (1 / 2)).Reachable u v ↔
      (u : ℕ) % 2 = (v : ℕ) % 2 := by
  have hL : linkThreshold 2 (1 / 2) = log 3 := by unfold linkThreshold; norm_num
  have hE : (1 + 2 * (1 / 2 : ℝ) / (1 - 1 / 2)) = 3 := by norm_num
  have h3 := log_three_bounds.2
  have := streams_at_threshold (n := n) (Jx := 1) (Js := 22) (q := 2) (θ := 1 / 2) zero_le_one
    (by norm_num) (by norm_num) (randomCluster 2) (isRandomCluster_randomCluster 2)
    (by norm_num) (by norm_num) (by rw [hE]; linarith) u v
  rwa [hL] at this

/-! ### Part 6: the connection rises from two tones to three -/

/-- **Two tones are joined with probability `ρ(p_x, q)`.** -/
theorem two_tones (hx : 0 ≤ Jx) (hs : 0 ≤ Js) (hβ : 0 ≤ β) {q : ℝ} (hq : 0 < q) :
    rcProb (tones_isEdgeParameter (n := 2) hx hs hβ) q (Conn 0 1) =
      linkValue (1 - exp (-(β * Jx))) q := by
  rw [conn_fin_two, rcProb_one_edge _ hq, pe_tone_one (by decide)]
  rfl

/-- **Three or more tones**: tones `i`, `i + 1`, `i + 2` give
`P(i joined to i + 1) ≥ ρ_x + (1 − p_x)·ρ_s·ρ_x`. The direct pair is open, or it is closed while the
two pairs through `i + 2` are open. -/
theorem three_tones_lower (hx : 0 ≤ Jx) (hs : 0 ≤ Js) (hβ : 0 ≤ β) {q : ℝ} (hq : 1 ≤ q)
    {i j k : Fin n} (hij : (i : ℕ) + 1 = j) (hik : (i : ℕ) + 2 = k) :
    linkValue (1 - exp (-(β * Jx))) q +
        (1 - (1 - exp (-(β * Jx)))) * linkValue (1 - exp (-(β * Js))) q *
          linkValue (1 - exp (-(β * Jx))) q ≤
      rcProb (tones_isEdgeParameter hx hs hβ) q (Conn i j) := by
  classical
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  have hp := tones_isEdgeParameter (n := n) hx hs hβ
  have hne : i ≠ j := fun h => by rw [h] at hij; omega
  have hik' : i ≠ k := fun h => by rw [h] at hik; omega
  have hjk : j ≠ k := fun h => by rw [h] at hij; omega
  have hpij : pe (toneCoupling n Jx Js) β i j = 1 - exp (-(β * Jx)) := pe_tone_one (Or.inl hij)
  have hpik : pe (toneCoupling n Jx Js) β i k = 1 - exp (-(β * Js)) := pe_tone_two (Or.inl hik)
  have hpjk : pe (toneCoupling n Jx Js) β j k = 1 - exp (-(β * Jx)) :=
    pe_tone_one (Or.inl (by omega))
  have hdiff : s(i, k) ≠ s(j, k) := by
    intro h
    rcases Sym2.eq_iff.1 h with ⟨h1, -⟩ | ⟨h1, -⟩
    · exact hne h1
    · exact hik' h1
  have hnotin : s(i, j) ∉ ({s(i, k), s(j, k)} : Finset (Sym2 (Fin n))) := by
    simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
    refine ⟨fun h => ?_, fun h => ?_⟩
    · rcases Sym2.eq_iff.1 h with ⟨-, h1⟩ | ⟨h1, -⟩
      · exact hjk h1
      · exact hik' h1
    · rcases Sym2.eq_iff.1 h with ⟨h1, -⟩ | ⟨h1, -⟩
      · exact hne h1
      · exact hik' h1
  have hF : ∀ e ∈ ({s(i, k), s(j, k)} : Finset (Sym2 (Fin n))), ¬ e.IsDiag := by
    intro e he
    simp only [Finset.mem_insert, Finset.mem_singleton] at he
    rcases he with rfl | rfl
    · exact Sym2.mk_isDiag_iff.not.2 hik'
    · exact Sym2.mk_isDiag_iff.not.2 hjk
  set A1 : Set (Config (Fin n)) := {ω | ω.Adj i j}
  set A2 : Set (Config (Fin n)) := OpenOn {s(i, k), s(j, k)} ∩ {ω | ¬ ω.Adj i j}
  have hsub : A1 ∪ A2 ⊆ Conn i j := by
    rintro ω (h | ⟨h, -⟩)
    · exact SimpleGraph.Adj.reachable h
    · have h1 : ω.Adj i k := h _ (Finset.mem_insert_self _ _)
      have h2 : ω.Adj j k := h _ (Finset.mem_insert_of_mem (Finset.mem_singleton_self _))
      exact h1.reachable.trans h2.reachable.symm
  have hdisj : Disjoint A1 A2 := Set.disjoint_left.2 fun ω h1 h2 => h2.2 h1
  have hA1 := linkValue_le_rcProb_adj hp hq hne
  rw [hpij] at hA1
  have hA2 := rcProb_inter_closed_ge hp hq hne (B := OpenOn {s(i, k), s(j, k)})
    fun ω _ => openOn_openPair_iff hnotin
  have hopen := (rcProb_openOn_bounds hp hq _ hF).1
  rw [Finset.prod_pair hdiff, edgeParam_mk, edgeParam_mk, hpik, hpjk] at hopen
  rw [hpij] at hA2
  have hpx1 : 0 ≤ 1 - (1 - exp (-(β * Jx))) := by have := exp_pos (-(β * Jx)); linarith
  calc _ ≤ rcProb hp q A1 + rcProb hp q A2 := by
        refine add_le_add hA1 ?_
        calc (1 - (1 - exp (-(β * Jx)))) * linkValue (1 - exp (-(β * Js))) q *
              linkValue (1 - exp (-(β * Jx))) q
            ≤ (1 - (1 - exp (-(β * Jx)))) * rcProb hp q (OpenOn {s(i, k), s(j, k)}) := by
              rw [mul_assoc]; exact mul_le_mul_of_nonneg_left hopen hpx1
          _ ≤ _ := hA2
    _ = rcProb hp q (A1 ∪ A2) := (rcProb_union_of_disjoint hp q hdisj).symm
    _ ≤ _ := rcProb_mono_set hp hq0 hsub

theorem linkValue_pos {p q : ℝ} (hp0 : 0 < p) (hp1 : p < 1) (hq : 0 < q) : 0 < linkValue p q :=
  div_pos hp0 (by nlinarith)

/-- **The connection across the streams rises from two tones to three**: for `p_x, p_s > 0`, tones
`i` and `i + 1` of a longer sequence are joined with probability strictly above that of two
tones. -/
theorem connection_rises (hx : 0 < Jx) (hs : 0 < Js) (hβ : 0 < β) {q : ℝ} (hq : 1 ≤ q)
    {i j k : Fin n} (hij : (i : ℕ) + 1 = j) (hik : (i : ℕ) + 2 = k) :
    rcProb (tones_isEdgeParameter (n := 2) hx.le hs.le hβ.le) q (Conn 0 1) <
      rcProb (tones_isEdgeParameter hx.le hs.le hβ.le) q (Conn i j) := by
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  have hex : exp (-(β * Jx)) < 1 := by
    rw [← exp_zero]; exact exp_lt_exp.2 (by nlinarith [mul_pos hβ hx])
  have hes : exp (-(β * Js)) < 1 := by
    rw [← exp_zero]; exact exp_lt_exp.2 (by nlinarith [mul_pos hβ hs])
  have hx0 := exp_pos (-(β * Jx))
  have hs0 := exp_pos (-(β * Js))
  have hρx := linkValue_pos (p := 1 - exp (-(β * Jx))) (by linarith) (by linarith) hq0
  have hρs := linkValue_pos (p := 1 - exp (-(β * Js))) (by linarith) (by linarith) hq0
  have hpx1 : 0 < 1 - (1 - exp (-(β * Jx))) := by have := exp_pos (-(β * Jx)); linarith
  rw [two_tones hx.le hs.le hβ.le hq0]
  have h := three_tones_lower hx.le hs.le hβ.le hq hij hik
  have : 0 < (1 - (1 - exp (-(β * Jx)))) * linkValue (1 - exp (-(β * Js))) q *
      linkValue (1 - exp (-(β * Jx))) q := by positivity
  linarith

/-- **Witness**: slice 3's four-tone law, `J_x = 1`, `J_s = 8`, `β = log 3/8`, `q = 2`: tones `0`
and `1` of four are joined more often than two tones alone. -/
theorem connection_rises_witness :
    rcProb (tones_isEdgeParameter (n := 2) (Jx := 1) (Js := 8) (β := log 3 / 8) zero_le_one
        (by norm_num) (div_nonneg (log_nonneg (by norm_num)) (by norm_num))) 2 (Conn 0 1) <
      rcProb (tones_isEdgeParameter (n := 4) (Jx := 1) (Js := 8) (β := log 3 / 8) zero_le_one
        (by norm_num) (div_nonneg (log_nonneg (by norm_num)) (by norm_num))) 2 (Conn 0 1) :=
  connection_rises one_pos (by norm_num) (div_pos (log_pos (by norm_num)) (by norm_num))
    (by norm_num) (i := 0) (j := 1) (k := 2) rfl rfl


end

#print axioms tones_isEdgeParameter
#print axioms pe_tone_one
#print axioms pe_tone_two
#print axioms tone_near_of_pe_ne_zero
#print axioms mem_stream
#print axioms stream_eq
#print axioms rcProb_reach_le
#print axioms rcProb_reach_le_places
#print axioms sum_ite_le_of_unique
#print axioms sum_cross_le
#print axioms sum_places_le
#print axioms rcProb_leak_le
#print axioms rcProb_leak_zero
#print axioms conn_subset_leaves
#print axioms window_streams
#print axioms window_components
#print axioms streams_at_threshold
#print axioms streams_of_separation
#print axioms cutWeight_evens_le
#print axioms cutWeight_evens_ge
#print axioms streams_of_separation_min
#print axioms log_three_bounds
#print axioms check_values
#print axioms long_sequence_witness
#print axioms two_tones
#print axioms three_tones_lower
#print axioms linkValue_pos
#print axioms connection_rises
#print axioms connection_rises_witness

end TimeFrequency.StreamLength
