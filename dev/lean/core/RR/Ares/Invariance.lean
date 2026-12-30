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
  (`better_red_scale`), nor which scores are within the tie band of the
  largest (`band_scale`), nor the `auto.linpreds` decision (`useLinear_scale`),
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
(`Factor.lin 0`). Under a parent that does not change with the shift (the
intercept, a product of hinges) the shifted linear column is the old one plus
a multiple of the parent's column (`Term.eval_lin_shift`), so the model spans
the same space: with `degree = 1` shifts change nothing. But as the parent of
a further term the linear term gives other columns after a shift
(`Term.eval_lin_parent_shift`: the child changes by a multiple of the new
factor alone, which need not be in the model), and other rows where the
parent is zero (`lin_zero_rows_shift`), so with `auto.linpreds` and
`degree ≥ 2` the fit can change with the origin of a predictor. This is
proved by example: `shift_changes_fit` and `shift_changes_size` in
`Golden.lean` (`exE`, `exF`). earth behaves the same way; measuring linear
factors from the smallest value or the mean of the predictor would remove the
dependence but fitted worse in the package's benchmark, so it is documented
instead. Rescaling without a shift is covered. A negative scale of a predictor swaps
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

/-- A common positive factor on the scores does not change which of them are
within the tie band of the largest. -/
theorem band_scale {c : K} (hc : 0 < c) (tol M red : K) :
    tieFloor tol (c * M) ≤ c * red ↔ tieFloor tol M ≤ red := by
  rw [tieFloor_mul hc.le]
  exact ⟨fun h => le_of_mul_le_mul_left h hc, fun h => mul_le_mul_of_nonneg_left h hc.le⟩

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

/-! ### The predictors: linear factors and shifts -/

section linear

variable {κ : Type*} [Fintype κ] [DecidableEq κ]

/-- A term does not depend on a predictor it does not use. -/
theorem Term.eval_update_unused (T : Term κ K) {v : κ} (hv : T v = .none) (x : κ → K) (c : K) :
    T.eval (Function.update x v c) = T.eval x := by
  unfold Term.eval
  refine prod_congr rfl fun j _ => ?_
  by_cases hj : j = v
  · subst hj; rw [hv]; rfl
  · rw [Function.update_of_ne hj]

/-- Shifting predictor `v` by `b` changes the linear child of a term that does
not use `v` by `b` times the term itself: with the parent in the model, the
model spans the same space before and after the shift. This is why a shift
changes nothing when linear terms have the intercept or hinges as parents. -/
theorem Term.eval_lin_shift (T : Term κ K) {v : κ} (hv : T v = .none) (x : κ → K) (b : K) :
    Term.eval (Function.update T v (.lin 0)) (Function.update x v (x v + b))
      = Term.eval (Function.update T v (.lin 0)) x + b * T.eval x := by
  rw [Term.eval_update T hv, Term.eval_update T hv, Term.eval_update_unused T hv]
  simp only [Factor.eval, Function.update_self]; ring

/-- As a parent the linear term is not shift-equivariant: after shifting
predictor `v` by `b`, the child of the linear term on `v` with a further factor
`f` on another predictor `u` changes by `b` times the term with the factor `f`
alone. That term is in general not in the model, so the candidate columns span
another space. -/
theorem Term.eval_lin_parent_shift {v u : κ} (huv : u ≠ v) (f : Factor K) (x : κ → K) (b : K) :
    Term.eval (Function.update (Function.update (Term.one : Term κ K) v (.lin 0)) u f)
        (Function.update x v (x v + b))
      = Term.eval (Function.update (Function.update (Term.one : Term κ K) v (.lin 0)) u f) x
        + b * Term.eval (Function.update (Term.one : Term κ K) u f) x := by
  have h1 : (Function.update (Term.one : Term κ K) v (.lin 0)) u = .none := by
    rw [Function.update_of_ne huv]; rfl
  have h2 : (Term.one : Term κ K) v = .none := rfl
  have h3 : (Term.one : Term κ K) u = .none := rfl
  rw [Term.eval_update _ h1, Term.eval_update _ h1, Term.eval_update _ h2, Term.eval_update _ h2,
    Term.eval_update _ h3, Term.eval_one, Term.eval_one, Function.update_self,
    Function.update_of_ne huv]
  simp only [Factor.eval]; ring

/-- The rows where a linear term is zero (which the knot scan leaves out when
the term is a parent) are the rows with `x = 0`; after a shift by `b` they are
the rows with `x = -b`: other rows. -/
theorem lin_zero_rows_shift (x b : K) :
    (Factor.lin (0 : K)).eval (x + b) = 0 ↔ x = -b := by
  simp only [Factor.eval, sub_zero]
  exact ⟨fun h => eq_neg_of_add_eq_zero_left h, fun h => by rw [h, neg_add_cancel]⟩

end linear

end RR.Ares
