import RR.Ares.Backward

/-!
# What does not change a MARS fit

Every decision of the forward and backward pass is a comparison of residual
sums of squares, so the fit is unchanged by the changes of units below. The
theorems are stated for the quantities the decisions are made from.

* Response. Adding to `y` any combination of the current columns (a constant,
  once the intercept is in) leaves the residual unchanged (`perp_add_span`);
  multiplying `y` by `a` multiplies the residual by `a` (`perp_smul`) and every
  score by `a²` (`gain_smul_resid`, `gain1_smul_resid`, `scanGain_smul_resid`).
  A common positive factor changes neither the order of the candidates
  (`better_red_scale`), nor the `auto.linpreds` decision (`useLinear_scale`),
  nor the GCV comparison (`gcv_smul`, `optLt_map_mul`), and scales `delInc`
  (`delInc_smul`).
* Predictors. Under `x ↦ a x + b` with `a > 0` the candidate knots move the
  same way (`sortAsc_map`, `knots_map`), the column of each term made of hinges
  is multiplied by a positive constant (`Term.eval_rescale` in `Hinge.lean`;
  for linear factors see below), and scores do not
  depend on the scale of a column or on the choice of basis of the span
  (`gain_smul_col`, `rss_congr` in `Project.lean`). The order of knots by value
  is kept, so the tie rule picks the same knot.
* Weights. Multiplying all weights by `c > 0` multiplies inner products and
  scores by `c` and leaves projections unchanged (`ip_smul_weight`,
  `proj_smul_weight`, `gain_smul_weight`).
* Rows. Inner products do not depend on the order of the rows (`ip_rowEquiv`
  in `Project.lean`), and the candidate knots depend on the rows only through
  the sorted values.

Not invariances. Shifting a predictor that enters through a linear factor: the
linear term of `auto.linpreds` is the predictor itself, measured from 0
(`Factor.lin 0`). Under the intercept or a hinge parent the shifted column
spans the same space together with the parent, but as the parent of a further
interaction it gives other columns, and other rows where the parent is zero,
so with `degree ≥ 2` the fit can change with the origin of a predictor (the
package test has an example). Rescaling without a shift is covered. A negative scale of a predictor swaps
the two hinges of a pair
(`hingeP_affine_neg`) and leaves the span of a pair unchanged, but the candidate
knots are chosen walking upwards (`knotLoop`) and ties go to the smaller knot,
so the mirrored problem can have other candidates. Replacing repeated rows by
weights changes the fit as well: `endspan`, `minspan` and the `n` of GCV count
rows.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Ares

open Finset

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι : Type*} [Fintype ι]

/-! ### The response -/

/-- Adding to `y` something the model already spans does not change the
residual. -/
theorem perp_add_span {w : ι → K} (hw : ∀ i, 0 < w i) {Q : List (ι → K)} (hQ : Orth w Q)
    (y : ι → K) {v : ι → K} (hv : v ∈ span Q) : perp w Q (y + v) = perp w Q y := by
  rw [perp_add, perp_of_mem_span hw hQ hv, add_zero]

theorem gs2_smul (a pr mr pp mm pm : K) :
    gs2 (a * pr) (a * mr) pp mm pm = a ^ 2 * gs2 pr mr pp mm pm := by
  unfold gs2
  split_ifs <;> ring

theorem scanGain_smul_resid (w : ι → K) (Q : List (ι → K)) (a : K) (r cp cm : ι → K) :
    scanGain w Q (a • r) cp cm = a ^ 2 * scanGain w Q r cp cm := by
  unfold scanGain
  rw [ip_smul_right, ip_smul_right, gs2_smul]

theorem gain1_smul_resid (w : ι → K) (Q : List (ι → K)) (a : K) (r c : ι → K) :
    gain1 w Q (a • r) c = a ^ 2 * gain1 w Q r c := by
  unfold gain1; rw [ip_smul_right]
  split_ifs
  · rw [mul_zero]
  · ring

/-- A common positive factor on the scores does not change which candidate is
preferred. -/
theorem better_red_scale {p : ℕ} {c : K} (hc : 0 < c) (a b : Cand p K) :
    better { a with red := c * a.red } { b with red := c * b.red } ↔ better a b := by
  unfold better
  have h1 : c * b.red < c * a.red ↔ b.red < a.red :=
    ⟨fun h => lt_of_mul_lt_mul_left h hc.le, fun h => mul_lt_mul_of_pos_left h hc⟩
  have h2 : c * a.red = c * b.red ↔ a.red = b.red :=
    ⟨fun h => mul_left_cancel₀ hc.ne' h, fun h => by rw [h]⟩
  simp only [h1, h2]

/-- The `auto.linpreds` rule only looks at ratios. -/
theorem useLinear_scale {c : K} (hc : 0 < c) (autoLin boundary : Bool) (gl red rssS : K)
    (n M : ℕ) :
    useLinear autoLin boundary (c * gl) (c * red) (c * rssS) n M
      = useLinear autoLin boundary gl red rssS n M := by
  have hle : ∀ x y : K, c * x ≤ c * y ↔ x ≤ y := fun x y =>
    ⟨fun h => le_of_mul_le_mul_left h hc, fun h => mul_le_mul_of_nonneg_left h hc.le⟩
  have e1 : 0 < c * gl ↔ 0 < gl :=
    ⟨fun h => by
      rcases lt_trichotomy 0 gl with h1 | h1 | h1
      · exact h1
      · rw [← h1, mul_zero] at h; exact absurd h (lt_irrefl _)
      · exact absurd h (not_lt.mpr (mul_nonpos_of_nonneg_of_nonpos hc.le h1.le)),
     fun h => mul_pos hc h⟩
  have hm : max (c * rssS - c * red) 0 = c * max (rssS - red) 0 := by
    rw [mul_max_of_nonneg _ _ hc.le, mul_zero, mul_sub]
  have e2 : (c * red - c * gl ≤ linTol * (c * rssS)
        ∨ (c * red - c * gl) * ((n : K) - M - 2) ≤ 16 * max (c * rssS - c * red) 0)
      ↔ (red - gl ≤ linTol * rssS ∨ (red - gl) * ((n : K) - M - 2) ≤ 16 * max (rssS - red) 0) := by
    rw [hm, show c * red - c * gl = c * (red - gl) by ring,
      show linTol * (c * rssS) = c * (linTol * rssS) by ring,
      show c * (red - gl) * ((n : K) - M - 2) = c * ((red - gl) * ((n : K) - M - 2)) by ring,
      show 16 * (c * max (rssS - red) 0) = c * (16 * max (rssS - red) 0) by ring, hle, hle]
  unfold useLinear
  rw [decide_eq_decide.mpr e1, decide_eq_decide.mpr e2]

theorem gcv_smul (n : ℕ) (pen : K) (m : ℕ) (c rss : K) :
    gcv n pen m (c * rss) = (gcv n pen m rss).map (c * ·) := by
  unfold gcv; split_ifs
  · simp [gcvVal_smul]
  · rfl

theorem optLt_map_mul {c : K} (hc : 0 < c) (a b : Option K) :
    optLt (a.map (c * ·)) (b.map (c * ·)) ↔ optLt a b := by
  cases a <;> cases b <;> simp only [optLt, Option.map]
  exact ⟨fun h => lt_of_mul_lt_mul_left h hc.le, fun h => mul_lt_mul_of_pos_left h hc⟩

theorem delInc_smul {κ : Type*} (A : Matrix κ κ K) (a : K) (β : κ → K) (j : κ) :
    delInc A (a • β) j = a ^ 2 * delInc A β j := by
  unfold delInc; simp only [Pi.smul_apply, smul_eq_mul]; ring

/-! ### The weights -/

theorem ip_smul_weight (c : K) (w u v : ι → K) : ip (c • w) u v = c * ip w u v := by
  unfold ip; rw [mul_sum]
  exact sum_congr rfl fun i _ => by simp only [Pi.smul_apply, smul_eq_mul]; ring

theorem proj_smul_weight {c : K} (hc : c ≠ 0) (w : ι → K) (Q : List (ι → K)) (x : ι → K) :
    proj (c • w) Q x = proj w Q x := by
  unfold proj
  congr 2
  funext q
  rw [ip_smul_weight, ip_smul_weight, mul_div_mul_left _ _ hc]

theorem perp_smul_weight {c : K} (hc : c ≠ 0) (w : ι → K) (Q : List (ι → K)) (x : ι → K) :
    perp (c • w) Q x = perp w Q x := by
  unfold perp; rw [proj_smul_weight hc]

/-- Multiplying all weights by `c` multiplies every score by `c`. -/
theorem gain_smul_weight {c : K} (hc : c ≠ 0) (w : ι → K) (Q : List (ι → K)) (r x : ι → K) :
    gain (c • w) Q r x = c * gain w Q r x := by
  unfold gain
  rw [perp_smul_weight hc, ip_smul_weight, ip_smul_weight]
  by_cases h : ip w (perp w Q x) (perp w Q x) = 0
  · simp [h]
  · have h2 : ¬ (c * ip w (perp w Q x) (perp w Q x) = 0) := mul_ne_zero hc h
    simp only [h, h2, ↓reduceIte]
    field_simp

/-! ### The predictors: candidate knots -/

theorem sortedInsert_map {f : K → K} (hf : StrictMono f) (a : K) (l : List K) :
    sortedInsert (f a) (l.map f) = (sortedInsert a l).map f := by
  induction l with
  | nil => rfl
  | cons b l ih =>
    simp only [List.map_cons, sortedInsert, hf.le_iff_le]
    split_ifs
    · rfl
    · rw [List.map_cons, ih]

/-- Sorting commutes with an increasing change of units. -/
theorem sortAsc_map {f : K → K} (hf : StrictMono f) (l : List K) :
    sortAsc (l.map f) = (sortAsc l).map f := by
  induction l with
  | nil => rfl
  | cons a l ih =>
    simp only [sortAsc, List.map_cons, List.foldr_cons] at ih ⊢
    rw [ih, sortedInsert_map hf]

theorem getD_map {f : K → K} (xs : List K) {k : ℕ} (hk : k < xs.length) :
    (xs.map f).getD k 0 = f (xs.getD k 0) := by
  simp [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hk]

theorem knotLoop_map {f : K → K} (hf : Function.Injective f) (xs : List K) (ms : ℕ) (xmax : K)
    (ks : List ℕ) (last : Option ℕ) (hks : ∀ k ∈ ks, k < xs.length)
    (hlast : ∀ l, last = some l → l < xs.length) :
    knotLoop (xs.map f) ms (f xmax) ks last = knotLoop xs ms xmax ks last := by
  induction ks generalizing last with
  | nil => simp [knotLoop]
  | cons k ks ih =>
    have hk := hks k List.mem_cons_self
    have hks' : ∀ k' ∈ ks, k' < xs.length := fun k' h => hks k' (List.mem_cons_of_mem _ h)
    cases last with
    | none =>
      simp only [knotLoop]
      rw [ih _ hks' (fun l h => by rw [← Option.some.inj h]; exact hk)]
    | some l =>
      have hl := hlast l rfl
      simp only [knotLoop, getD_map xs hk, getD_map xs hl, hf.eq_iff]
      rw [ih _ hks' (fun l' h => by rw [← Option.some.inj h]; exact hl),
        ih _ hks' (fun l' h => by rw [← Option.some.inj h]; exact hk)]

/-- The accepted positions do not change under a one-to-one change of units. -/
theorem knotPos_map {f : K → K} (hf : Function.Injective f) (xs : List K) (es ms : ℕ) :
    knotPos (xs.map f) es ms = knotPos xs es ms := by
  unfold knotPos
  rw [List.length_map]
  split_ifs with h
  · rfl
  · have hlen : xs.length - 1 < xs.length := by omega
    rw [getD_map xs hlen]
    refine knotLoop_map hf xs ms _ _ none (fun k hk => ?_) (fun l h => by simp at h)
    rw [List.mem_range'_1] at hk
    omega

/-- The candidate knots move with the data. -/
theorem knots_map {f : K → K} (hf : Function.Injective f) (xs : List K) (es ms : ℕ) :
    knots (xs.map f) es ms = (knots xs es ms).map f := by
  unfold knots
  rw [knotPos_map hf, List.map_map]
  refine List.map_congr_left fun k hk => ?_
  have hk' : k < xs.length := by
    unfold knotPos at hk
    split_ifs at hk with h
    · simp at hk
    · have := knotLoop_subset _ _ _ _ _ k hk
      rw [List.mem_range'_1] at this
      omega
  simp only [Function.comp_apply, getD_map xs hk']

end RR.Ares
