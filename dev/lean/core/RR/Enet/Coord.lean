import RR.Enet.Basic

/-!
# Coordinate descent for the elastic net

The inner loop of `enet()` (`update()`, `cycle()`, `cycle_cov()` and
`cycle_sparse()` in `src/enet_path.h`) changes one coefficient at a time to

  `update1 lo hi p1 c u`  with  `u = g + v * β j`  and  `c = v + p2`,

where `g = score w X y β j` is the gradient entry, `v = gram w X j j` the
weighted sum of squares of column `j`: soft-threshold `u` by `p1`, divide by
`c`, and clip to the coefficient limits. The intercept is the same update with
`p1 = p2 = 0` (it moves by `g / v`).

This file proves

* `update1_vi`, `cd_exact`: the update is the exact minimiser of the objective
  over that coefficient within its limits;
* `cd_decrease`: an update lowers the objective by at least `c / 2` times the
  squared change, so by at least half the quantity `v * change²` that the code
  compares with its convergence threshold;
* `cd_fixed_iff`, `isMin_iff_cd_fixed`: a coefficient is left unchanged exactly
  when its KKT condition holds, and a point that every update leaves unchanged
  is exactly a global optimum;
* `score_update`, `wrss_cov`: the bookkeeping of the cross-product
  ("covariance") form, `g_k -= d * gram j k` and the residual sum of squares
  from the gradient;
* `screen_isMin`: a solution on a subset `E` of the columns that passes the
  KKT check on the other columns is a solution of the full problem. This is
  what makes the strong rule and the ever-active set safe.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Enet

open Finset
open RR.Ols (fit resid wrss score gram xty)

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-! ### The update of one coefficient -/

/-- The values allowed by a lower and an upper limit; `none` is no limit. -/
def box (lo hi : Option K) : Set K := {b | (∀ l ∈ lo, l ≤ b) ∧ ∀ h ∈ hi, b ≤ h}

theorem box_ordConnected (lo hi : Option K) : (box lo hi).OrdConnected :=
  ⟨fun x hx y hy z hz =>
    ⟨fun l hl => (hx.1 l hl).trans hz.1, fun h hh => hz.2.trans (hy.2 h hh)⟩⟩

@[simp] theorem box_none : box (none : Option K) none = Set.univ := by
  ext b; simp [box]

/-- Raise `b` to the lower limit. -/
def clipLo (lo : Option K) (b : K) : K :=
  match lo with
  | some l => if b < l then l else b
  | none => b

/-- Clip to the limits, as `update()` does: `b > hi ? hi : (b < lo ? lo : b)`. -/
def clip (lo hi : Option K) (b : K) : K :=
  match hi with
  | some h => if h < b then h else clipLo lo b
  | none => clipLo lo b

/-- The soft-threshold operator. -/
def soft (p u : K) : K := if 0 < |u| - p then (if 0 ≤ u then |u| - p else -(|u| - p)) else 0

/-- `update()` of `src/enet_path.h`: the new value of a coefficient from
`u = gradient + v * old value`, the lasso weight `p`, the curvature
`c = v + ridge weight` and the limits. -/
def update1 (lo hi : Option K) (p c u : K) : K :=
  if 0 < |u| - p then clip lo hi ((if 0 ≤ u then |u| - p else -(|u| - p)) / c) else 0

/-- Without limits the update is the soft threshold divided by the curvature. -/
theorem update1_none (p c u : K) : update1 none none p c u = soft p u / c := by
  unfold update1 soft clip clipLo
  split_ifs <;> simp

theorem clip_cases (lo hi : Option K) (b : K) :
    clip lo hi b = b ∨ (∃ h ∈ hi, h < b ∧ clip lo hi b = h)
      ∨ (∃ l ∈ lo, b < l ∧ clip lo hi b = l) := by
  unfold clip clipLo
  cases hi with
  | none =>
    cases lo with
    | none => left; rfl
    | some l =>
      by_cases h : b < l
      · right; right; exact ⟨l, rfl, h, by simp [h]⟩
      · left; simp [h]
  | some h =>
    by_cases hh : h < b
    · right; left; exact ⟨h, rfl, hh, by simp [hh]⟩
    · cases lo with
      | none => left; simp [hh]
      | some l =>
        by_cases hl : b < l
        · right; right; exact ⟨l, rfl, hl, by simp [hh, hl]⟩
        · left; simp [hh, hl]

theorem clip_mem {lo hi : Option K} (hlo : ∀ l ∈ lo, l ≤ 0) (hhi : ∀ h ∈ hi, 0 ≤ h) (b : K) :
    clip lo hi b ∈ box lo hi := by
  unfold clip clipLo box
  cases hi with
  | none =>
    cases lo with
    | none => simp
    | some l =>
      by_cases h : b < l
      · simp [h]
      · simp [h]; exact not_lt.mp h
  | some h =>
    have h0 := hhi h rfl
    by_cases hh : h < b
    · simp only [hh, ite_true]
      refine ⟨fun l hl => (hlo l hl).trans h0, fun h' hh' => ?_⟩
      simp at hh'; rw [hh']
    · cases lo with
      | none => simp [hh]; exact not_lt.mp hh
      | some l =>
        have l0 := hlo l rfl
        by_cases hl : b < l
        · simp [hh, hl]; exact l0.trans h0
        · simp [hh, hl]; exact ⟨not_lt.mp hl, not_lt.mp hh⟩

theorem vi_at_nonneg {g p s b : K} (hs : 0 ≤ s) (hp : 0 ≤ p) (hg : p ≤ g)
    (h : b ≤ s ∨ g = p) : g * (b - s) ≤ p * (|b| - |s|) := by
  rw [abs_of_nonneg hs]
  have h3 : p * b ≤ p * |b| := mul_le_mul_of_nonneg_left (le_abs_self b) hp
  rcases h with h | h
  · nlinarith
  · rw [h]; linarith

theorem vi_at_nonpos {g p s b : K} (hs : s ≤ 0) (hp : 0 ≤ p) (hg : g ≤ -p)
    (h : s ≤ b ∨ g = -p) : g * (b - s) ≤ p * (|b| - |s|) := by
  rw [abs_of_nonpos hs]
  have h3 : p * (-b) ≤ p * |b| := mul_le_mul_of_nonneg_left (neg_le_abs b) hp
  rcases h with h | h
  · nlinarith
  · rw [h]; linarith

/-- **The update solves the one-coefficient problem.** With curvature `c > 0`,
lasso weight `p ≥ 0` and limits `lo ≤ 0 ≤ hi`, the new value `s` is within the
limits and satisfies the variational inequality of
`b ↦ c / 2 * b² - u * b + p * |b|` on them. -/
theorem update1_vi {lo hi : Option K} (hlo : ∀ l ∈ lo, l ≤ 0) (hhi : ∀ h ∈ hi, 0 ≤ h)
    {p c : K} (hp : 0 ≤ p) (hc : 0 < c) (u : K) :
    update1 lo hi p c u ∈ box lo hi ∧
      ∀ b ∈ box lo hi, (u - c * update1 lo hi p c u) * (b - update1 lo hi p c u)
        ≤ p * (|b| - |update1 lo hi p c u|) := by
  unfold update1
  by_cases hpos : 0 < |u| - p
  · simp only [hpos, ite_true]
    refine ⟨clip_mem hlo hhi _, fun b hb => ?_⟩
    by_cases hu : 0 ≤ u
    · simp only [hu, ite_true]
      rw [abs_of_nonneg hu] at hpos ⊢
      set s0 := (u - p) / c with hs0
      have hs0pos : 0 < s0 := div_pos hpos hc
      have hcs0 : c * s0 = u - p := by rw [hs0]; field_simp
      rcases clip_cases lo hi s0 with h | ⟨h, hh, hlt, he⟩ | ⟨l, hl, hlt, he⟩
      · rw [h]
        exact vi_at_nonneg hs0pos.le hp (by linarith) (Or.inr (by linarith))
      · rw [he]
        have : c * h < c * s0 := mul_lt_mul_of_pos_left hlt hc
        exact vi_at_nonneg (hhi h hh) hp (by linarith) (Or.inl (hb.2 h hh))
      · exact absurd (hlo l hl) (by linarith)
    · simp only [hu, ite_false]
      push Not at hu
      rw [abs_of_neg hu] at hpos ⊢
      set s0 := -(-u - p) / c with hs0
      have hs0neg : s0 < 0 := div_neg_of_neg_of_pos (by linarith) hc
      have hcs0 : c * s0 = u + p := by rw [hs0]; field_simp; ring
      rcases clip_cases lo hi s0 with h | ⟨h, hh, hlt, he⟩ | ⟨l, hl, hlt, he⟩
      · rw [h]
        exact vi_at_nonpos hs0neg.le hp (by linarith) (Or.inr (by linarith))
      · exact absurd (hhi h hh) (by linarith)
      · rw [he]
        have : c * s0 < c * l := mul_lt_mul_of_pos_left hlt hc
        exact vi_at_nonpos (hlo l hl) hp (by linarith) (Or.inl (hb.1 l hl))
  · simp only [hpos, ite_false]
    refine ⟨⟨fun l hl => hlo l hl, fun h hh => hhi h hh⟩, fun b _ => ?_⟩
    push Not at hpos
    simp only [mul_zero, sub_zero, abs_zero]
    calc u * b ≤ |u * b| := le_abs_self _
      _ = |u| * |b| := abs_mul _ _
      _ ≤ p * |b| := mul_le_mul_of_nonneg_right (by linarith) (abs_nonneg _)

/-- **The update is the exact minimiser** of `b ↦ c / 2 * b² - u * b + p * |b|`
within the limits, and any other allowed value is worse by at least
`c / 2 * (b - s)²`. -/
theorem update1_min {lo hi : Option K} (hlo : ∀ l ∈ lo, l ≤ 0) (hhi : ∀ h ∈ hi, 0 ≤ h)
    {p c : K} (hp : 0 ≤ p) (hc : 0 < c) (u : K) {b : K} (hb : b ∈ box lo hi) :
    c / 2 * update1 lo hi p c u ^ 2 - u * update1 lo hi p c u + p * |update1 lo hi p c u|
        + c / 2 * (b - update1 lo hi p c u) ^ 2
      ≤ c / 2 * b ^ 2 - u * b + p * |b| := by
  have h := (update1_vi hlo hhi hp hc u).2 b hb
  nlinarith

/-! ### The update inside the full problem -/

section problem

variable [DecidableEq κ]

/-- The new value of coefficient `j` in one step of coordinate descent. -/
def cdNew (lo hi : κ → Option K) (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K)
    (β : κ → K) (j : κ) : K :=
  update1 (lo j) (hi j) (p1 j) (gram w X j j + p2 j) (score w X y β j + gram w X j j * β j)

/-- The coefficients after one step of coordinate descent on coefficient `j`. -/
def cdStep (lo hi : κ → Option K) (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K)
    (β : κ → K) (j : κ) : κ → K :=
  Function.update β j (cdNew lo hi w X y p1 p2 β j)

variable {lo hi : κ → Option K} {w : ι → K} {X : ι → κ → K} {y : ι → K} {p1 p2 : κ → K}

theorem obj_update_sub (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K) (β : κ → K)
    (j : κ) (s b : K) :
    obj w X y p1 p2 (Function.update β j b)
      = obj w X y p1 p2 (Function.update β j s)
        + (gram w X j j + p2 j) / 2 * (b - s) ^ 2
        - (score w X y β j + gram w X j j * β j - (gram w X j j + p2 j) * s) * (b - s)
        + p1 j * (|b| - |s|) := by
  rw [obj_update, obj_update]; unfold dgrad; ring

/-- **A coordinate-descent step is the exact minimiser over its coefficient**
within the limits; any other allowed value of that coefficient gives an
objective larger by at least `c / 2 * (b - new)²`. -/
theorem cd_exact (hlo : ∀ j, ∀ l ∈ lo j, l ≤ 0) (hhi : ∀ j, ∀ h ∈ hi j, 0 ≤ h)
    (hp1 : ∀ j, 0 ≤ p1 j) (β : κ → K) (j : κ) (hc : 0 < gram w X j j + p2 j)
    {b : K} (hb : b ∈ box (lo j) (hi j)) :
    obj w X y p1 p2 (cdStep lo hi w X y p1 p2 β j)
        + (gram w X j j + p2 j) / 2 * (b - cdNew lo hi w X y p1 p2 β j) ^ 2
      ≤ obj w X y p1 p2 (Function.update β j b) := by
  have h := (update1_vi (hlo j) (hhi j) (hp1 j) hc
    (score w X y β j + gram w X j j * β j)).2 b hb
  rw [obj_update_sub w X y p1 p2 β j (cdNew lo hi w X y p1 p2 β j) b]
  unfold cdStep
  unfold cdNew at h ⊢
  linarith

/-- **A step never raises the objective**: it lowers it by at least
`c / 2 * (change)²` with `c = gram w X j j + p2 j`. The code's convergence
measure `dlx` is the largest `gram w X j j * (change)²` of a cycle, so a cycle
with `dlx ≥ thr` has lowered the objective by at least `thr / 2`. -/
theorem cd_decrease (hlo : ∀ j, ∀ l ∈ lo j, l ≤ 0) (hhi : ∀ j, ∀ h ∈ hi j, 0 ≤ h)
    (hp1 : ∀ j, 0 ≤ p1 j) (β : κ → K) (j : κ) (hc : 0 < gram w X j j + p2 j)
    (hβ : β j ∈ box (lo j) (hi j)) :
    obj w X y p1 p2 (cdStep lo hi w X y p1 p2 β j)
        + (gram w X j j + p2 j) / 2 * (β j - cdNew lo hi w X y p1 p2 β j) ^ 2
      ≤ obj w X y p1 p2 β := by
  have h := cd_exact (w := w) (X := X) (y := y) (p2 := p2) hlo hhi hp1 β j hc hβ
  rwa [Function.update_eq_self] at h

theorem cdNew_mem (hlo : ∀ j, ∀ l ∈ lo j, l ≤ 0) (hhi : ∀ j, ∀ h ∈ hi j, 0 ≤ h)
    (hp1 : ∀ j, 0 ≤ p1 j) (β : κ → K) (j : κ) (hc : 0 < gram w X j j + p2 j) :
    cdNew lo hi w X y p1 p2 β j ∈ box (lo j) (hi j) :=
  (update1_vi (hlo j) (hhi j) (hp1 j) hc _).1

/-- **A step leaves a coefficient unchanged exactly when its KKT condition
holds.** -/
theorem cd_fixed_iff (hlo : ∀ j, ∀ l ∈ lo j, l ≤ 0) (hhi : ∀ j, ∀ h ∈ hi j, 0 ≤ h)
    (hp1 : ∀ j, 0 ≤ p1 j) (β : κ → K) (j : κ) (hc : 0 < gram w X j j + p2 j) :
    cdNew lo hi w X y p1 p2 β j = β j
      ↔ β j ∈ box (lo j) (hi j) ∧ KKTat (fun j => box (lo j) (hi j)) w X y p1 p2 β j := by
  have hvi := update1_vi (hlo j) (hhi j) (hp1 j) hc (score w X y β j + gram w X j j * β j)
  constructor
  · intro h
    unfold cdNew at h
    rw [h] at hvi
    refine ⟨hvi.1, fun b hb => ?_⟩
    have := hvi.2 b hb
    unfold dgrad
    have e : score w X y β j + gram w X j j * β j - (gram w X j j + p2 j) * β j
        = score w X y β j - p2 j * β j := by ring
    rwa [e] at this
  · rintro ⟨hmem, hk⟩
    have h1 := hvi.2 (β j) hmem
    have h2 := hk _ hvi.1
    unfold dgrad at h2
    unfold cdNew
    set s := update1 (lo j) (hi j) (p1 j) (gram w X j j + p2 j)
      (score w X y β j + gram w X j j * β j) with hs
    have h3 : (gram w X j j + p2 j) * (β j - s) ^ 2 ≤ 0 := by nlinarith
    have h4 : (β j - s) ^ 2 ≤ 0 := by
      by_contra hcon
      push Not at hcon
      have := mul_pos hc hcon
      linarith
    have h5 : β j - s = 0 := pow_eq_zero_iff (by norm_num) |>.mp
      (le_antisymm h4 (sq_nonneg _))
    linarith

/-- **The fixed points of coordinate descent are exactly the global optima.** -/
theorem isMin_iff_cd_fixed (hw : ∀ i, 0 ≤ w i) (hlo : ∀ j, ∀ l ∈ lo j, l ≤ 0)
    (hhi : ∀ j, ∀ h ∈ hi j, 0 ≤ h) (hp1 : ∀ j, 0 ≤ p1 j) (hp2 : ∀ j, 0 ≤ p2 j)
    (hc : ∀ j, 0 < gram w X j j + p2 j) (β : κ → K) :
    IsMin (fun j => box (lo j) (hi j)) w X y p1 p2 β
      ↔ ∀ j, cdNew lo hi w X y p1 p2 β j = β j := by
  rw [isMin_iff_kkt hw hp1 hp2 (fun j => box_ordConnected _ _)]
  constructor
  · rintro ⟨hf, hk⟩ j
    exact (cd_fixed_iff hlo hhi hp1 β j (hc j)).mpr ⟨hf j, hk j⟩
  · intro h
    exact ⟨fun j => ((cd_fixed_iff hlo hhi hp1 β j (hc j)).mp (h j)).1,
      fun j => ((cd_fixed_iff hlo hhi hp1 β j (hc j)).mp (h j)).2⟩

/-! ### Bookkeeping of the cross-product form -/

/-- After coefficient `j` changes by `d`, every gradient entry `k` changes by
`-d * gram k j` (`cycle_cov()`: `g[k] -= d * c[k]`). -/
theorem score_update (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) (j : κ) (b : K)
    (k : κ) :
    score w X y (Function.update β j b) k = score w X y β k - (b - β j) * gram w X k j := by
  unfold score
  simp only [Ols.gram_apply, mul_sum]
  rw [← sum_sub_distrib]
  refine sum_congr rfl fun i _ => ?_
  rw [Ols.resid_sub X y β (Function.update β j b) i, fit_update_sub]
  ring

/-- The same for the penalised gradient. -/
theorem dgrad_update_of_ne (w : ι → K) (X : ι → κ → K) (y : ι → K) (p2 : κ → K) (β : κ → K)
    (j : κ) (b : K) {k : κ} (hk : k ≠ j) :
    dgrad w X y p2 (Function.update β j b) k
      = dgrad w X y p2 β k - (b - β j) * gram w X k j := by
  unfold dgrad
  rw [score_update, Function.update_of_ne hk]; ring

end problem

/-- The residual sum of squares from the cross products (`refresh_cov()`):
`Σ w y² - Σ j, β j * (xty j + g j)`. -/
theorem wrss_cov (w : ι → K) (X : ι → κ → K) (y : ι → K) (β : κ → K) :
    wrss w X y β = ∑ i, w i * y i ^ 2 - ∑ j, β j * (xty w X y j + score w X y β j) := by
  have h1 := Ols.cross w X y β β
  have h2 : ∑ j, β j * xty w X y j = ∑ i, w i * y i * fit X β i := by
    unfold xty fit
    simp only [mul_sum]
    rw [sum_comm]
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
  simp only [mul_add, sum_add_distrib]
  rw [← h1, h2]
  unfold wrss
  rw [← sum_add_distrib, ← sum_sub_distrib]
  refine sum_congr rfl fun i _ => ?_
  unfold resid; ring

/-! ### Screening -/

/-- **The KKT check makes screening safe.** Let `β` be zero outside a set `E`
of columns (the ever-active or strong set) and optimal among the vectors that
are zero outside `E`. If every column outside `E` passes the check
`|gradient| ≤ p1 j` (`kkt_violated()`, `kkt_violated_cov()`), then `β` is a
global optimum of the full problem. -/
theorem screen_isMin {S : κ → Set K} {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K}
    {y : ι → K} {p1 p2 : κ → K} (hp1 : ∀ j, 0 ≤ p1 j) (hp2 : ∀ j, 0 ≤ p2 j)
    (hS : ∀ j, (S j).OrdConnected) (E : κ → Prop) {β : κ → K} (hβ : Feasible S β)
    (hE : ∀ j, ¬ E j → β j = 0)
    (hsub : ∀ β', Feasible S β' → (∀ j, ¬ E j → β' j = 0) →
      obj w X y p1 p2 β ≤ obj w X y p1 p2 β')
    (hchk : ∀ j, ¬ E j → |score w X y β j| ≤ p1 j) :
    IsMin S w X y p1 p2 β := by
  classical
  refine isMin_of_kkt hw hp2 hβ fun j => ?_
  by_cases hj : E j
  · refine kktAt_of_coordMin hp1 (hS j) (hβ j) fun b hb => hsub _ (fun k => ?_) (fun k hk => ?_)
    · by_cases hkj : k = j
      · subst hkj; simpa using hb
      · rw [Function.update_of_ne hkj]; exact hβ k
    · have hkj : k ≠ j := fun h => hk (h ▸ hj)
      rw [Function.update_of_ne hkj]; exact hE k hk
  · have h0 := hE j hj
    refine kktAt_of_interior ?_ ?_
    · unfold dgrad; rw [h0]; simpa using hchk j hj
    · rw [h0]; simp

/-- Conversely, without limits a column with a zero coefficient that fails the
check shows that `β` is not optimal: a violator has to be added. -/
theorem not_isMin_of_violation {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K} {y : ι → K}
    {p1 p2 : κ → K} (hp1 : ∀ j, 0 ≤ p1 j) (hp2 : ∀ j, 0 ≤ p2 j) {β : κ → K} {j : κ}
    (h0 : β j = 0) (hv : p1 j < |score w X y β j|) :
    ¬ IsMin (fun _ => Set.univ) w X y p1 p2 β := by
  intro h
  have := ((isMin_iff_kkt0 hw hp1 hp2).mp h j).1
  unfold dgrad at this
  rw [h0] at this
  simp only [mul_zero, sub_zero] at this
  linarith

end RR.Enet
