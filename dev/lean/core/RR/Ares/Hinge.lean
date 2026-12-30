import RR.Prelude

/-!
# MARS basis functions: hinges and their products

`ares()` builds its model from hinge functions

  `hingeP x t = max 0 (x - t)`,  `hingeM x t = max 0 (t - x)`

of single predictors. A basis term is a product over the predictors of one
factor each: nothing, a hinge of either sign, or the predictor itself (a
"linear" factor, used by `auto.linpreds`). This is the `dirs` / `cuts` coding of
`src/ares.cpp` (`build_term_column`): `dirs = 0, 1, -1, 2` are `Factor.none`,
`Factor.pos`, `Factor.neg`, `Factor.lin`. A predictor can enter a term at most
once because a term has exactly one factor per predictor.

This file proves

* the elementary hinge identities (`hingeP_sub_hingeM`, `hingeP_add_hingeM`,
  `hingeP_mul_hingeM`), that a hinge pair and the constant reproduce every
  straight line (`affine_eq_hinges`), monotonicity and the Lipschitz bound;
* how a hinge changes when its knot moves (`hingeP_knot_ge`, `hingeP_knot_mid`,
  `hingeP_knot_le`) and under an affine change of the predictor
  (`hingeP_affine`, `hingeP_affine_neg`: a negative scale swaps the two hinges);
* that extending a term by a factor on an unused predictor multiplies its
  value by that factor (`Term.eval_update`) and raises its degree by one;
* the running-sum formulas the knot scan of `KnotScanner::run` relies on
  (`sum_mul_hingeP`, `sum_mul_hingeM`, `sum_mul_hingeP_sq`, `sum_mul_hingeM_sq`,
  `sum_high`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Ares

open Finset

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- The hinge `(x - t)₊`. -/
def hingeP (x t : K) : K := max 0 (x - t)

/-- The mirror hinge `(t - x)₊`. -/
def hingeM (x t : K) : K := max 0 (t - x)

/-! ### One hinge -/

theorem hingeP_nonneg (x t : K) : 0 ≤ hingeP x t := le_max_left _ _

theorem hingeM_nonneg (x t : K) : 0 ≤ hingeM x t := le_max_left _ _

theorem hingeP_of_le {x t : K} (h : x ≤ t) : hingeP x t = 0 :=
  max_eq_left (sub_nonpos.mpr h)

/-- At and beyond the knot the hinge is a straight line; in particular it
continues linearly outside the range of the training data. -/
theorem hingeP_of_ge {x t : K} (h : t ≤ x) : hingeP x t = x - t :=
  max_eq_right (sub_nonneg.mpr h)

theorem hingeM_of_le {x t : K} (h : x ≤ t) : hingeM x t = t - x :=
  max_eq_right (sub_nonneg.mpr h)

theorem hingeM_of_ge {x t : K} (h : t ≤ x) : hingeM x t = 0 :=
  max_eq_left (sub_nonpos.mpr h)

theorem hingeM_eq_hingeP_neg (x t : K) : hingeM x t = hingeP (-x) (-t) := by
  unfold hingeM hingeP; congr 1; ring

/-- `(x - t)₊ - (t - x)₊ = x - t`. -/
theorem hingeP_sub_hingeM (x t : K) : hingeP x t - hingeM x t = x - t := by
  rcases le_total x t with h | h
  · rw [hingeP_of_le h, hingeM_of_le h]; ring
  · rw [hingeP_of_ge h, hingeM_of_ge h]; ring

/-- `(x - t)₊ + (t - x)₊ = |x - t|`. -/
theorem hingeP_add_hingeM (x t : K) : hingeP x t + hingeM x t = |x - t| := by
  rcases le_total x t with h | h
  · rw [hingeP_of_le h, hingeM_of_le h, abs_of_nonpos (sub_nonpos.mpr h)]; ring
  · rw [hingeP_of_ge h, hingeM_of_ge h, abs_of_nonneg (sub_nonneg.mpr h)]; ring

/-- The two hinges of a pair are never both non-zero (the knot scan uses
`h+ · h- = 0`). -/
theorem hingeP_mul_hingeM (x t : K) : hingeP x t * hingeM x t = 0 := by
  rcases le_total x t with h | h
  · rw [hingeP_of_le h]; ring
  · rw [hingeM_of_ge h]; ring

/-- A hinge pair with the constant reproduces every straight line. -/
theorem affine_eq_hinges (a b x t : K) :
    a * x + b = (a * t + b) * 1 + a * hingeP x t - a * hingeM x t := by
  have h := hingeP_sub_hingeM x t
  linear_combination (-a) * h

theorem hingeP_mono (t : K) {x x' : K} (h : x ≤ x') : hingeP x t ≤ hingeP x' t :=
  max_le_max le_rfl (sub_le_sub_right h t)

theorem hingeM_anti (t : K) {x x' : K} (h : x ≤ x') : hingeM x' t ≤ hingeM x t :=
  max_le_max le_rfl (sub_le_sub_left h t)

/-- A hinge is continuous: it changes by at most the change of its argument. -/
theorem hingeP_lipschitz (x x' t : K) : |hingeP x t - hingeP x' t| ≤ |x - x'| := by
  unfold hingeP
  rw [max_comm 0, max_comm 0]
  calc |max (x - t) 0 - max (x' - t) 0| ≤ |(x - t) - (x' - t)| := abs_max_sub_max_le_abs _ _ _
    _ = |x - x'| := by congr 1; ring

theorem hingeM_lipschitz (x x' t : K) : |hingeM x t - hingeM x' t| ≤ |x - x'| := by
  rw [hingeM_eq_hingeP_neg, hingeM_eq_hingeP_neg]
  calc |hingeP (-x) (-t) - hingeP (-x') (-t)| ≤ |(-x) - (-x')| := hingeP_lipschitz _ _ _
    _ = |x - x'| := by rw [← abs_neg]; congr 1; ring

/-! ### Moving the knot -/

/-- Lowering the knot from `t` to `u`: above the old knot the hinge grows by
the constant `t - u`. -/
theorem hingeP_knot_ge {x t u : K} (hu : u ≤ t) (hx : t ≤ x) :
    hingeP x u = hingeP x t + (t - u) := by
  rw [hingeP_of_ge (hu.trans hx), hingeP_of_ge hx]; ring

/-- Between the two knots the new hinge is `x - u` and the old one is zero. -/
theorem hingeP_knot_mid {x t u : K} (hu : u ≤ x) (hx : x ≤ t) :
    hingeP x u = x - u ∧ hingeP x t = 0 :=
  ⟨hingeP_of_ge hu, hingeP_of_le hx⟩

/-- Below the new knot both hinges are zero. -/
theorem hingeP_knot_le {x t u : K} (hu : u ≤ t) (hx : x ≤ u) :
    hingeP x u = 0 ∧ hingeP x t = 0 :=
  ⟨hingeP_of_le hx, hingeP_of_le (hx.trans hu)⟩

/-! ### Affine changes of the predictor -/

/-- Rescaling a predictor by `a > 0` and shifting it, with the knot moved the
same way, multiplies the hinge by `a`. -/
theorem hingeP_affine {a : K} (ha : 0 < a) (b x t : K) :
    hingeP (a * x + b) (a * t + b) = a * hingeP x t := by
  unfold hingeP
  rw [show a * x + b - (a * t + b) = a * (x - t) by ring, mul_max_of_nonneg _ _ ha.le, mul_zero]

theorem hingeM_affine {a : K} (ha : 0 < a) (b x t : K) :
    hingeM (a * x + b) (a * t + b) = a * hingeM x t := by
  unfold hingeM
  rw [show a * t + b - (a * x + b) = a * (t - x) by ring, mul_max_of_nonneg _ _ ha.le, mul_zero]

/-- A negative scale swaps the two hinges of a pair. -/
theorem hingeP_affine_neg {a : K} (ha : a < 0) (b x t : K) :
    hingeP (a * x + b) (a * t + b) = -a * hingeM x t := by
  unfold hingeP hingeM
  rw [show a * x + b - (a * t + b) = -a * (t - x) by ring,
    mul_max_of_nonneg _ _ (neg_pos.mpr ha).le, mul_zero]

theorem hingeM_affine_neg {a : K} (ha : a < 0) (b x t : K) :
    hingeM (a * x + b) (a * t + b) = -a * hingeP x t := by
  unfold hingeP hingeM
  rw [show a * t + b - (a * x + b) = -a * (x - t) by ring,
    mul_max_of_nonneg _ _ (neg_pos.mpr ha).le, mul_zero]

/-! ### Terms -/

/-- What one predictor contributes to a term (`dirs` and `cuts` of the fit):
nothing (`dirs = 0`), the hinge `(x - t)₊` (`1`), the hinge `(t - x)₊` (`-1`),
or `x - t` itself (`2`; the fit stores `t = 0` for these). -/
inductive Factor (K : Type*) where
  | none : Factor K
  | pos (t : K) : Factor K
  | neg (t : K) : Factor K
  | lin (t : K) : Factor K
  deriving DecidableEq, Repr

/-- The value of a factor at the predictor value `x`. -/
def Factor.eval : Factor K → K → K
  | .none, _ => 1
  | .pos t, x => hingeP x t
  | .neg t, x => hingeM x t
  | .lin t, x => x - t

/-- A factor that is a hinge or absent (not linear). -/
def Factor.IsHinge : Factor K → Prop
  | .lin _ => False
  | _ => True

/-- A basis term: one factor for every predictor. -/
abbrev Term (κ : Type*) (K : Type*) := κ → Factor K

variable {κ : Type*} [Fintype κ] [DecidableEq κ]

/-- The value of a term at a point: the product of its factors
(`build_term_column`, `mars_basis_cpp`). -/
def Term.eval (T : Term κ K) (x : κ → K) : K := ∏ j, (T j).eval (x j)

/-- The intercept. -/
def Term.one : Term κ K := fun _ => .none

/-- The number of predictors a term uses (`term_degree`). -/
def Term.degree (T : Term κ K) : ℕ := (univ.filter fun j => T j ≠ .none).card

@[simp] theorem Term.eval_one (x : κ → K) : (Term.one : Term κ K).eval x = 1 := by
  simp [Term.eval, Term.one, Factor.eval]

@[simp] theorem Term.degree_one : (Term.one : Term κ K).degree = 0 := by
  simp [Term.degree, Term.one]

/-- Extending a term by a factor on a predictor it does not use multiplies its
value by that factor: the child column is the parent column times the hinge. -/
theorem Term.eval_update (T : Term κ K) {v : κ} (hv : T v = .none) (f : Factor K) (x : κ → K) :
    Term.eval (Function.update T v f) x = T.eval x * f.eval (x v) := by
  unfold Term.eval
  rw [← mul_prod_erase univ _ (mem_univ v), ← mul_prod_erase univ (fun j => (T j).eval (x j)) (mem_univ v)]
  have h : ∏ j ∈ univ.erase v, (Function.update T v f j).eval (x j)
      = ∏ j ∈ univ.erase v, (T j).eval (x j) :=
    prod_congr rfl fun j hj => by rw [Function.update_of_ne (ne_of_mem_erase hj)]
  rw [h, Function.update_self, hv]
  simp only [Factor.eval]; ring

theorem Term.degree_update (T : Term κ K) {v : κ} (hv : T v = .none) {f : Factor K}
    (hf : f ≠ .none) : Term.degree (Function.update T v f) = T.degree + 1 := by
  unfold Term.degree
  have h : (univ.filter fun j => Function.update T v f j ≠ .none)
      = insert v (univ.filter fun j => T j ≠ .none) := by
    ext j
    by_cases hj : j = v
    · subst hj; simp [hf]
    · simp [hj]
  rw [h, card_insert_of_notMem (by simp [hv])]

/-- A term without linear factors is non-negative everywhere. -/
theorem Term.eval_nonneg (T : Term κ K) (hT : ∀ j, (T j).IsHinge) (x : κ → K) :
    0 ≤ T.eval x := by
  refine prod_nonneg fun j _ => ?_
  have := hT j
  cases h : T j with
  | none => simp [Factor.eval]
  | pos t => exact hingeP_nonneg _ _
  | neg t => exact hingeM_nonneg _ _
  | lin t => rw [h] at this; exact this.elim

/-- The two children of a pair differ by the parent times `x - t`. -/
theorem Term.eval_pair_sub (T : Term κ K) {v : κ} (hv : T v = .none) (t : K) (x : κ → K) :
    Term.eval (Function.update T v (.pos t)) x - Term.eval (Function.update T v (.neg t)) x
      = T.eval x * (x v - t) := by
  rw [Term.eval_update T hv, Term.eval_update T hv, ← mul_sub]
  simp only [Factor.eval, hingeP_sub_hingeM]

/-- The linear child of a term is a combination of the parent and the hinge
pair at any knot: once the parent is in the model, a pair can reproduce the
linear effect. -/
theorem Term.eval_lin (T : Term κ K) {v : κ} (hv : T v = .none) (t : K) (x : κ → K) :
    Term.eval (Function.update T v (.lin 0)) x
      = Term.eval (Function.update T v (.pos t)) x - Term.eval (Function.update T v (.neg t)) x
        + t * T.eval x := by
  rw [Term.eval_pair_sub T hv, Term.eval_update T hv]
  simp only [Factor.eval]; ring

/-- The two children of a pair are never both non-zero. -/
theorem Term.eval_pair_mul (T : Term κ K) {v : κ} (hv : T v = .none) (t : K) (x : κ → K) :
    Term.eval (Function.update T v (.pos t)) x * Term.eval (Function.update T v (.neg t)) x = 0 := by
  rw [Term.eval_update T hv, Term.eval_update T hv]
  simp only [Factor.eval]
  rw [show T.eval x * hingeP (x v) t * (T.eval x * hingeM (x v) t)
    = T.eval x * T.eval x * (hingeP (x v) t * hingeM (x v) t) by ring, hingeP_mul_hingeM, mul_zero]

/-- The factor with its knot moved by `x ↦ a * x + b`. -/
def Factor.rescale (a b : K) : Factor K → Factor K
  | .none => .none
  | .pos t => .pos (a * t + b)
  | .neg t => .neg (a * t + b)
  | .lin t => .lin (a * t + b)

/-- What a factor is multiplied by when its predictor is multiplied by `a`. -/
def Factor.scale (a : K) : Factor K → K
  | .none => 1
  | _ => a

theorem Factor.eval_rescale {a : K} (ha : 0 < a) (b : K) (f : Factor K) (x : K) :
    (f.rescale a b).eval (a * x + b) = f.scale a * f.eval x := by
  cases f with
  | none => simp [Factor.rescale, Factor.eval, Factor.scale]
  | pos t => simp [Factor.rescale, Factor.eval, Factor.scale, hingeP_affine ha]
  | neg t => simp [Factor.rescale, Factor.eval, Factor.scale, hingeM_affine ha]
  | lin t => simp [Factor.rescale, Factor.eval, Factor.scale]; ring

/-- Changing the units of the predictors (positive scales `a`, shifts `b`) and
moving the knots along multiplies a term by a positive constant that does not
depend on the point: the term spans the same column. Note that a linear factor
moves too (`lin t` becomes `lin (a t + b)`), whereas the fit always stores
`lin 0`: for terms with a linear factor this covers pure rescaling (`b = 0`)
only. -/
theorem Term.eval_rescale (T : Term κ K) {a : κ → K} (ha : ∀ j, 0 < a j) (b : κ → K)
    (x : κ → K) :
    Term.eval (fun j => (T j).rescale (a j) (b j)) (fun j => a j * x j + b j)
      = (∏ j, (T j).scale (a j)) * T.eval x := by
  unfold Term.eval
  rw [← prod_mul_distrib]
  exact prod_congr rfl fun j _ => Factor.eval_rescale (ha j) _ _ _

theorem Term.scale_pos (T : Term κ K) {a : κ → K} (ha : ∀ j, 0 < a j) :
    0 < ∏ j, (T j).scale (a j) := by
  refine prod_pos fun j _ => ?_
  cases T j <;> simp [Factor.scale, ha j]

/-! ### Running sums for the knot scan

For a knot `t`, split the rows into a low side `L` (values at most `t`) and
the rest (values at least `t`); rows equal to `t` may be on either side. Then
every sum of `a i * hinge` or `a i * hinge²` over all rows is a combination of
the sums of `a`, `a x` and `a x²` over one side. With `a = p r`, `a = p²` and
`a = p q` (`p` the parent column, `r` the residual, `q` a column of `Q`) these
are the identities listed above `KnotScanner` in `src/ares.cpp`. -/

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

theorem sum_mul_hingeM (a x : ι → K) (t : K) (L : Finset ι) (hL : ∀ i ∈ L, x i ≤ t)
    (hH : ∀ i, i ∉ L → t ≤ x i) :
    ∑ i, a i * hingeM (x i) t = t * ∑ i ∈ L, a i - ∑ i ∈ L, a i * x i := by
  rw [mul_sum, ← sum_sub_distrib, ← sum_subset (subset_univ L)]
  · exact sum_congr rfl fun i hi => by rw [hingeM_of_le (hL i hi)]; ring
  · intro i _ hi; rw [hingeM_of_ge (hH i hi), mul_zero]

theorem sum_mul_hingeP (a x : ι → K) (t : K) (H : Finset ι) (hH : ∀ i ∈ H, t ≤ x i)
    (hL : ∀ i, i ∉ H → x i ≤ t) :
    ∑ i, a i * hingeP (x i) t = ∑ i ∈ H, a i * x i - t * ∑ i ∈ H, a i := by
  rw [mul_sum, ← sum_sub_distrib, ← sum_subset (subset_univ H)]
  · exact sum_congr rfl fun i hi => by rw [hingeP_of_ge (hH i hi)]; ring
  · intro i _ hi; rw [hingeP_of_le (hL i hi), mul_zero]

theorem sum_mul_hingeM_sq (a x : ι → K) (t : K) (L : Finset ι) (hL : ∀ i ∈ L, x i ≤ t)
    (hH : ∀ i, i ∉ L → t ≤ x i) :
    ∑ i, a i * hingeM (x i) t ^ 2
      = t ^ 2 * ∑ i ∈ L, a i - 2 * t * ∑ i ∈ L, a i * x i + ∑ i ∈ L, a i * x i ^ 2 := by
  rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib, ← sum_subset (subset_univ L)]
  · exact sum_congr rfl fun i hi => by rw [hingeM_of_le (hL i hi)]; ring
  · intro i _ hi; rw [hingeM_of_ge (hH i hi)]; ring

theorem sum_mul_hingeP_sq (a x : ι → K) (t : K) (H : Finset ι) (hH : ∀ i ∈ H, t ≤ x i)
    (hL : ∀ i, i ∉ H → x i ≤ t) :
    ∑ i, a i * hingeP (x i) t ^ 2
      = ∑ i ∈ H, a i * x i ^ 2 - 2 * t * ∑ i ∈ H, a i * x i + t ^ 2 * ∑ i ∈ H, a i := by
  rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib, ← sum_subset (subset_univ H)]
  · exact sum_congr rfl fun i hi => by rw [hingeP_of_ge (hH i hi)]; ring
  · intro i _ hi; rw [hingeP_of_le (hL i hi)]; ring

/-- The high-side sums are the totals minus the low-side sums minus the row
at the knot (`H_* = T_* - S_* - row k`). -/
theorem sum_high (f : ι → K) (L : Finset ι) (k : ι) (hk : k ∉ L) :
    ∑ i ∈ (univ \ L).erase k, f i = ∑ i, f i - ∑ i ∈ L, f i - f k := by
  have h1 : ∑ i ∈ univ \ L, f i = ∑ i, f i - ∑ i ∈ L, f i := by
    rw [eq_sub_iff_add_eq, sum_sdiff (subset_univ L)]
  rw [← h1, ← sum_erase_add _ _ (show k ∈ univ \ L by simp [hk])]; ring

/-- The two hinge columns of a pair are orthogonal under any weights. -/
theorem sum_hingeP_mul_hingeM (a x : ι → K) (t : K) :
    ∑ i, a i * hingeP (x i) t * hingeM (x i) t = 0 :=
  sum_eq_zero fun i _ => by rw [mul_assoc, hingeP_mul_hingeM, mul_zero]

/-- Measuring the predictor from another origin (the scan subtracts the median)
does not change a hinge. -/
theorem hingeP_shift (x t x0 : K) : hingeP (x - x0) (t - x0) = hingeP x t := by
  unfold hingeP; congr 1; ring

theorem hingeM_shift (x t x0 : K) : hingeM (x - x0) (t - x0) = hingeM x t := by
  unfold hingeM; congr 1; ring

end RR.Ares
