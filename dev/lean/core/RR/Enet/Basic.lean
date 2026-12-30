import RR.Ols.Basic

/-!
# The elastic net: objective, optimality conditions, uniqueness

For the squared-error loss `enet()` (and `ridge()`, `lasso()`) minimises

  `obj w X y p1 p2 β = 1/2 * Σ i, w i * (y i - Σ j, X i j * β j)²
                       + Σ j, (p1 j * |β j| + p2 j / 2 * β j ^ 2)`

over coefficient vectors `β` whose entries lie in given sets `S j` (the
coefficient limits; `Set.univ` when there are none).

* The weights `w` are the observation weights divided by their sum, which is
  where glmnet's `1/(2N)` comes from.
* The intercept is a column of ones in `X` with `p1 = p2 = 0`; so is any
  predictor with penalty factor zero.
* `p1 j` and `p2 j` are the lasso and ridge weights of coefficient `j`. For
  `enet(alpha, lambda, penalty.factor = v)` on standardised predictors they
  are `alpha * lambda * v j` and `(1 - alpha) * lambda / s_y * v j`
  (`RR.Enet.enetP1`, `RR.Enet.enetP2` in `Path.lean`); on the original scale
  of the predictors they pick up the column scales (`Scale.lean`).

This file proves

* `obj_diff`: an exact formula for the difference of two objective values;
* `kkt_lower`, `isMin_of_kkt`: the optimality (KKT) conditions are sufficient
  for a global optimum, with a quadratic margin;
* `kktAt_of_coordMin`, `isMin_iff_kkt`, `isMin_iff_coordMin`: they are also
  necessary, and a point that cannot be improved by changing one coefficient
  at a time is a global optimum;
* `kkt_univ_iff`, `kktAt_of_interior`, `kktAt_of_upper`, `kktAt_of_lower`:
  the conditions in their usual form `|gradient| ≤ p1`, with the two extra
  cases for a coefficient sitting on a limit;
* `fit_unique`, `coef_unique`: all minimisers have the same fitted values,
  and the same coefficient wherever the ridge weight is positive;
* `kkt_gap`: if the conditions hold only approximately, the objective is
  within an explicit distance of any competitor.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Enet

open Finset
open RR.Ols (fit resid wrss score gram)

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The elastic-net penalty with lasso weights `p1` and ridge weights `p2`. -/
def pen (p1 p2 : κ → K) (β : κ → K) : K := ∑ j, (p1 j * |β j| + p2 j / 2 * β j ^ 2)

/-- The elastic-net objective for the squared-error loss. -/
def obj (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K) (β : κ → K) : K :=
  1 / 2 * wrss w X y β + pen p1 p2 β

/-- Minus the derivative of the smooth part of the objective (loss plus ridge
penalty) in coefficient `j`. `score w X y β j = Σ i, w i * X i j * residual i`
is the gradient `g_` that the C++ keeps. -/
def dgrad (w : ι → K) (X : ι → κ → K) (y : ι → K) (p2 : κ → K) (β : κ → K) (j : κ) : K :=
  score w X y β j - p2 j * β j

/-- Every coefficient is within its limits. -/
def Feasible (S : κ → Set K) (β : κ → K) : Prop := ∀ j, β j ∈ S j

/-- `β` is within the limits and minimises the objective among such vectors. -/
def IsMin (S : κ → Set K) (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K)
    (β : κ → K) : Prop :=
  Feasible S β ∧ ∀ β', Feasible S β' → obj w X y p1 p2 β ≤ obj w X y p1 p2 β'

/-- The optimality condition for coefficient `j`, as a variational inequality:
no value `b` within the limits is a descent direction. -/
def KKTat (S : κ → Set K) (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K)
    (β : κ → K) (j : κ) : Prop :=
  ∀ b ∈ S j, dgrad w X y p2 β j * (b - β j) ≤ p1 j * (|b| - |β j|)

/-- The optimality (Karush-Kuhn-Tucker) conditions. -/
def KKT (S : κ → Set K) (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K)
    (β : κ → K) : Prop :=
  ∀ j, KKTat S w X y p1 p2 β j

/-- The conditions in their usual form when there are no limits: every
gradient entry is at most `p1 j` in absolute value, and equals `± p1 j` with
the sign of `β j` where `β j ≠ 0`. All parts are finitely many (in)equalities,
so on the rationals they can be evaluated. -/
def KKT0 (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K) (β : κ → K) : Prop :=
  ∀ j, |dgrad w X y p2 β j| ≤ p1 j ∧ dgrad w X y p2 β j * β j = p1 j * |β j|

/-- No change of a single coefficient within its limits lowers the objective. -/
def CoordMin [DecidableEq κ] (S : κ → Set K) (w : ι → K) (X : ι → κ → K) (y : ι → K)
    (p1 p2 : κ → K) (β : κ → K) : Prop :=
  ∀ j, ∀ b ∈ S j, obj w X y p1 p2 β ≤ obj w X y p1 p2 (Function.update β j b)

/-- The curvature of the objective along `d`: half the weighted sum of squares
of the change in fitted values, plus the ridge part. -/
def curv (w : ι → K) (X : ι → κ → K) (p2 : κ → K) (d : κ → K) : K :=
  1 / 2 * ∑ i, w i * fit X d i ^ 2 + ∑ j, p2 j / 2 * d j ^ 2

theorem curv_nonneg {w : ι → K} (hw : ∀ i, 0 ≤ w i) (X : ι → κ → K) {p2 : κ → K}
    (hp2 : ∀ j, 0 ≤ p2 j) (d : κ → K) : 0 ≤ curv w X p2 d := by
  unfold curv
  have h1 : 0 ≤ ∑ i, w i * fit X d i ^ 2 :=
    sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  have h2 : 0 ≤ ∑ j, p2 j / 2 * d j ^ 2 :=
    sum_nonneg fun j _ => mul_nonneg (div_nonneg (hp2 j) (by norm_num)) (sq_nonneg _)
  linarith

/-- Exact difference of the objective at two coefficient vectors. -/
theorem obj_diff (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K) (β β' : κ → K) :
    obj w X y p1 p2 β' = obj w X y p1 p2 β + curv w X p2 (β' - β)
      - ∑ j, dgrad w X y p2 β j * (β' j - β j)
      + ∑ j, p1 j * (|β' j| - |β j|) := by
  unfold obj pen curv dgrad
  rw [Ols.wrss_diff w X y β β']
  have h : ∑ j, (p1 j * |β' j| + p2 j / 2 * β' j ^ 2)
      = ∑ j, (p1 j * |β j| + p2 j / 2 * β j ^ 2) + ∑ j, p2 j / 2 * (β' - β) j ^ 2
        - ∑ j, (score w X y β j - p2 j * β j) * (β' j - β j)
        + ∑ j, p1 j * (|β' j| - |β j|)
        + ∑ j, (β' - β) j * score w X y β j := by
    rw [← sum_add_distrib, ← sum_sub_distrib, ← sum_add_distrib, ← sum_add_distrib]
    exact sum_congr rfl fun j _ => by simp only [Pi.sub_apply]; ring
  rw [h]; ring

/-! ### Sufficiency -/

/-- **The KKT conditions are sufficient, with a margin.** At a point that
satisfies them, every competitor within the limits has an objective larger by
at least the curvature along the difference. -/
theorem kkt_lower {S : κ → Set K} {w : ι → K} {X : ι → κ → K} {y : ι → K} {p1 p2 : κ → K}
    {β : κ → K} (h : KKT S w X y p1 p2 β) {β' : κ → K} (hβ' : Feasible S β') :
    obj w X y p1 p2 β + curv w X p2 (β' - β) ≤ obj w X y p1 p2 β' := by
  rw [obj_diff w X y p1 p2 β β']
  have : ∑ j, dgrad w X y p2 β j * (β' j - β j) ≤ ∑ j, p1 j * (|β' j| - |β j|) :=
    sum_le_sum fun j _ => h j (β' j) (hβ' j)
  linarith

/-- **The KKT conditions are sufficient for a global optimum** (non-negative
weights and ridge weights). -/
theorem isMin_of_kkt {S : κ → Set K} {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K}
    {y : ι → K} {p1 p2 : κ → K} (hp2 : ∀ j, 0 ≤ p2 j) {β : κ → K} (hβ : Feasible S β)
    (h : KKT S w X y p1 p2 β) : IsMin S w X y p1 p2 β :=
  ⟨hβ, fun β' hβ' => by
    have := kkt_lower h hβ'
    have := curv_nonneg hw X hp2 (β' - β)
    linarith⟩

/-! ### Necessity -/

/-- A convex function of one variable of the form quadratic plus `p * |·|`
that is not decreased by moving part of the way from `x` to `x + Δ` satisfies
the variational inequality at `x`. -/
theorem vi_of_min1 {c d p x Δ : K} (hp : 0 ≤ p)
    (hmin : ∀ t : K, 0 < t → t ≤ 1 →
      0 ≤ c / 2 * (t * Δ) ^ 2 - d * (t * Δ) + p * (|x + t * Δ| - |x|)) :
    d * Δ ≤ p * (|x + Δ| - |x|) := by
  by_contra hcon
  push Not at hcon
  set r := d * Δ - p * (|x + Δ| - |x|) with hr
  have hrpos : 0 < r := by linarith
  by_cases hsmall : c * Δ ^ 2 ≤ r
  · have h1 := hmin 1 one_pos le_rfl
    simp only [one_mul] at h1
    nlinarith
  · push Not at hsmall
    have hcd : 0 < c * Δ ^ 2 := lt_trans hrpos hsmall
    set t := r / (c * Δ ^ 2) with ht
    have ht0 : 0 < t := div_pos hrpos hcd
    have ht1 : t ≤ 1 := by rw [ht, div_le_one hcd]; exact hsmall.le
    have h1 := hmin t ht0 ht1
    have habs : |x + t * Δ| ≤ (1 - t) * |x| + t * |x + Δ| := by
      have e : x + t * Δ = (1 - t) * x + t * (x + Δ) := by ring
      rw [e]
      calc |(1 - t) * x + t * (x + Δ)| ≤ |(1 - t) * x| + |t * (x + Δ)| := abs_add_le _ _
        _ = (1 - t) * |x| + t * |x + Δ| := by
          rw [abs_mul, abs_mul, abs_of_nonneg (by linarith : (0 : K) ≤ 1 - t),
            abs_of_pos ht0]
    have h2 : p * (|x + t * Δ| - |x|) ≤ p * (t * (|x + Δ| - |x|)) :=
      mul_le_mul_of_nonneg_left (by linarith) hp
    have h3 : c / 2 * (t * Δ) ^ 2 = t * (r / 2) := by
      rw [ht]; field_simp
    have h4 : 0 ≤ t * (r / 2 - r) := by
      have : t * (r / 2 - r)
          = c / 2 * (t * Δ) ^ 2 - d * (t * Δ) + p * (t * (|x + Δ| - |x|)) := by
        rw [h3, hr]; ring
      rw [this]; linarith
    have : t * (r / 2 - r) < 0 := mul_neg_of_pos_of_neg ht0 (by linarith)
    linarith

section coord

variable [DecidableEq κ]

theorem fit_update_sub (X : ι → κ → K) (β : κ → K) (j : κ) (b : K) (i : ι) :
    fit X (Function.update β j b - β) i = X i j * (b - β j) := by
  unfold fit
  rw [sum_eq_single j]
  · simp
  · intro k _ hk; simp [Function.update_of_ne hk]
  · intro h; exact absurd (mem_univ _) h

/-- The objective along one coordinate: a quadratic with curvature
`gram w X j j + p2 j` plus `p1 j * |b|`. -/
theorem obj_update (w : ι → K) (X : ι → κ → K) (y : ι → K) (p1 p2 : κ → K) (β : κ → K)
    (j : κ) (b : K) :
    obj w X y p1 p2 (Function.update β j b)
      = obj w X y p1 p2 β + (gram w X j j + p2 j) / 2 * (b - β j) ^ 2
        - dgrad w X y p2 β j * (b - β j) + p1 j * (|b| - |β j|) := by
  rw [obj_diff w X y p1 p2 β (Function.update β j b)]
  have hc : curv w X p2 (Function.update β j b - β)
      = (gram w X j j + p2 j) / 2 * (b - β j) ^ 2 := by
    unfold curv
    simp only [fit_update_sub]
    rw [sum_eq_single j]
    · simp only [Pi.sub_apply, Function.update_self, Ols.gram_apply]
      have : ∑ i, w i * (X i j * (b - β j)) ^ 2 = (∑ i, w i * X i j * X i j) * (b - β j) ^ 2 := by
        rw [sum_mul]; exact sum_congr rfl fun i _ => by ring
      rw [this]; ring
    · intro k _ hk; simp [Function.update_of_ne hk]
    · intro h; exact absurd (mem_univ _) h
  have h1 : ∑ k, dgrad w X y p2 β k * (Function.update β j b k - β k)
      = dgrad w X y p2 β j * (b - β j) := by
    rw [sum_eq_single j]
    · simp
    · intro k _ hk; simp [Function.update_of_ne hk]
    · intro h; exact absurd (mem_univ _) h
  have h2 : ∑ k, p1 k * (|Function.update β j b k| - |β k|) = p1 j * (|b| - |β j|) := by
    rw [sum_eq_single j]
    · simp
    · intro k _ hk; simp [Function.update_of_ne hk]
    · intro h; exact absurd (mem_univ _) h
  rw [hc, h1, h2]

/-- **Necessity, one coordinate at a time.** If no value of coefficient `j`
between `β j` and `b` gives a lower objective, the variational inequality
holds for `b`. -/
theorem vi_of_coordMin {w : ι → K} {X : ι → κ → K} {y : ι → K} {p1 p2 : κ → K}
    (hp1 : ∀ j, 0 ≤ p1 j) {β : κ → K} {j : κ} {b : K}
    (hmin : ∀ t : K, 0 < t → t ≤ 1 →
      obj w X y p1 p2 β ≤ obj w X y p1 p2 (Function.update β j (β j + t * (b - β j)))) :
    dgrad w X y p2 β j * (b - β j) ≤ p1 j * (|b| - |β j|) := by
  have h := vi_of_min1 (c := gram w X j j + p2 j) (d := dgrad w X y p2 β j) (p := p1 j)
    (x := β j) (Δ := b - β j) (hp1 j) (fun t ht0 ht1 => by
      have := hmin t ht0 ht1
      rw [obj_update] at this
      have e : β j + t * (b - β j) - β j = t * (b - β j) := by ring
      rw [e] at this
      linarith)
  have e : β j + (b - β j) = b := by ring
  rwa [e] at h

/-- If the limits of coefficient `j` form an interval and no value of it
within them lowers the objective, the KKT condition holds for `j`. -/
theorem kktAt_of_coordMin {S : κ → Set K} {w : ι → K} {X : ι → κ → K} {y : ι → K}
    {p1 p2 : κ → K} (hp1 : ∀ j, 0 ≤ p1 j) {β : κ → K} {j : κ}
    (hS : (S j).OrdConnected) (hβj : β j ∈ S j)
    (hmin : ∀ b ∈ S j, obj w X y p1 p2 β ≤ obj w X y p1 p2 (Function.update β j b)) :
    KKTat S w X y p1 p2 β j := by
  intro b hb
  refine vi_of_coordMin hp1 fun t ht0 ht1 => hmin _ ?_
  refine hS.uIcc_subset hβj hb ?_
  rw [Set.mem_uIcc]
  rcases le_total (β j) b with h | h
  · left; constructor <;> nlinarith
  · right; constructor <;> nlinarith

theorem coordMin_of_isMin {S : κ → Set K} {w : ι → K} {X : ι → κ → K} {y : ι → K}
    {p1 p2 : κ → K} {β : κ → K} (h : IsMin S w X y p1 p2 β) : CoordMin S w X y p1 p2 β := by
  intro j b hb
  refine h.2 _ fun k => ?_
  by_cases hk : k = j
  · subst hk; simpa using hb
  · rw [Function.update_of_ne hk]; exact h.1 k

theorem kkt_of_coordMin {S : κ → Set K} {w : ι → K} {X : ι → κ → K} {y : ι → K}
    {p1 p2 : κ → K} (hp1 : ∀ j, 0 ≤ p1 j) (hS : ∀ j, (S j).OrdConnected) {β : κ → K}
    (hβ : Feasible S β) (h : CoordMin S w X y p1 p2 β) : KKT S w X y p1 p2 β :=
  fun j => kktAt_of_coordMin hp1 (hS j) (hβ j) (h j)

end coord

/-- **The KKT conditions are necessary** when the limits are intervals. -/
theorem kkt_of_isMin {S : κ → Set K} {w : ι → K} {X : ι → κ → K} {y : ι → K}
    {p1 p2 : κ → K} (hp1 : ∀ j, 0 ≤ p1 j) (hS : ∀ j, (S j).OrdConnected) {β : κ → K}
    (h : IsMin S w X y p1 p2 β) : KKT S w X y p1 p2 β := by
  classical
  exact kkt_of_coordMin hp1 hS h.1 (coordMin_of_isMin h)

/-- **Global optimum = KKT conditions.** -/
theorem isMin_iff_kkt {S : κ → Set K} {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K}
    {y : ι → K} {p1 p2 : κ → K} (hp1 : ∀ j, 0 ≤ p1 j) (hp2 : ∀ j, 0 ≤ p2 j)
    (hS : ∀ j, (S j).OrdConnected) {β : κ → K} :
    IsMin S w X y p1 p2 β ↔ Feasible S β ∧ KKT S w X y p1 p2 β :=
  ⟨fun h => ⟨h.1, kkt_of_isMin hp1 hS h⟩, fun h => isMin_of_kkt hw hp2 h.1 h.2⟩

/-- **Global optimum = no single coefficient can be improved.** This is why
coordinate descent can only stop at a global optimum. -/
theorem isMin_iff_coordMin [DecidableEq κ] {S : κ → Set K} {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    {X : ι → κ → K} {y : ι → K} {p1 p2 : κ → K} (hp1 : ∀ j, 0 ≤ p1 j)
    (hp2 : ∀ j, 0 ≤ p2 j) (hS : ∀ j, (S j).OrdConnected) {β : κ → K} :
    IsMin S w X y p1 p2 β ↔ Feasible S β ∧ CoordMin S w X y p1 p2 β :=
  ⟨fun h => ⟨h.1, coordMin_of_isMin h⟩,
   fun h => isMin_of_kkt hw hp2 h.1 (kkt_of_coordMin hp1 hS h.1 h.2)⟩

/-! ### The conditions in their usual form -/

/-- A coefficient whose gradient entry is at most `p1 j` in absolute value and
satisfies `gradient * β j = p1 j * |β j|` meets its KKT condition, whatever
the limits. -/
theorem kktAt_of_interior {S : κ → Set K} {w : ι → K} {X : ι → κ → K} {y : ι → K}
    {p1 p2 : κ → K} {β : κ → K} {j : κ} (h1 : |dgrad w X y p2 β j| ≤ p1 j)
    (h2 : dgrad w X y p2 β j * β j = p1 j * |β j|) : KKTat S w X y p1 p2 β j := by
  intro b _
  have hb : dgrad w X y p2 β j * b ≤ p1 j * |b| :=
    calc dgrad w X y p2 β j * b ≤ |dgrad w X y p2 β j * b| := le_abs_self _
      _ = |dgrad w X y p2 β j| * |b| := abs_mul _ _
      _ ≤ p1 j * |b| := mul_le_mul_of_nonneg_right h1 (abs_nonneg _)
  linarith [mul_sub (dgrad w X y p2 β j) b (β j), mul_sub (p1 j) |b| |β j|]

/-- A coefficient on its upper limit (which is not negative) meets its KKT
condition when the gradient entry is at least `p1 j`: it would like to grow. -/
theorem kktAt_of_upper {S : κ → Set K} {w : ι → K} {X : ι → κ → K} {y : ι → K}
    {p1 p2 : κ → K} {β : κ → K} {j : κ} (hp : 0 ≤ p1 j) (hS : ∀ b ∈ S j, b ≤ β j)
    (h0 : 0 ≤ β j) (h1 : p1 j ≤ dgrad w X y p2 β j) : KKTat S w X y p1 p2 β j := by
  intro b hb
  have hle := hS b hb
  rw [abs_of_nonneg h0]
  have h3 : p1 j * b ≤ p1 j * |b| := mul_le_mul_of_nonneg_left (le_abs_self b) hp
  nlinarith

/-- A coefficient on its lower limit (which is not positive) meets its KKT
condition when the gradient entry is at most `-p1 j`. -/
theorem kktAt_of_lower {S : κ → Set K} {w : ι → K} {X : ι → κ → K} {y : ι → K}
    {p1 p2 : κ → K} {β : κ → K} {j : κ} (hp : 0 ≤ p1 j) (hS : ∀ b ∈ S j, β j ≤ b)
    (h0 : β j ≤ 0) (h1 : dgrad w X y p2 β j ≤ -p1 j) : KKTat S w X y p1 p2 β j := by
  intro b hb
  have hle := hS b hb
  rw [abs_of_nonpos h0]
  have h3 : p1 j * (-b) ≤ p1 j * |b| := mul_le_mul_of_nonneg_left (neg_le_abs b) hp
  nlinarith

/-- Without limits the KKT conditions are exactly the usual ones. -/
theorem kkt_univ_iff {w : ι → K} {X : ι → κ → K} {y : ι → K} {p1 p2 : κ → K}
    (hp1 : ∀ j, 0 ≤ p1 j) {β : κ → K} :
    KKT (fun _ => Set.univ) w X y p1 p2 β ↔ KKT0 w X y p1 p2 β := by
  constructor
  · intro h j
    have h0 := h j 0 (Set.mem_univ _)
    have h2 := h j (2 * β j) (Set.mem_univ _)
    have h1 := h j (β j + 1) (Set.mem_univ _)
    have hm := h j (β j - 1) (Set.mem_univ _)
    have e2 : |2 * β j| = 2 * |β j| := by rw [abs_mul]; simp
    rw [e2] at h2
    simp only [abs_zero] at h0
    have heq : dgrad w X y p2 β j * β j = p1 j * |β j| := by linarith
    refine ⟨?_, heq⟩
    have t1 : |β j + 1| ≤ |β j| + 1 := (abs_add_le _ _).trans (by simp)
    have t2 : |β j - 1| ≤ |β j| + 1 := (abs_sub _ _).trans (by simp)
    have hp := hp1 j
    have a1 : dgrad w X y p2 β j * (β j + 1 - β j) = dgrad w X y p2 β j := by ring
    have a2 : dgrad w X y p2 β j * (β j - 1 - β j) = -dgrad w X y p2 β j := by ring
    rw [a1] at h1; rw [a2] at hm
    have c1 : p1 j * (|β j + 1| - |β j|) ≤ p1 j * 1 :=
      mul_le_mul_of_nonneg_left (by linarith) hp
    have c2 : p1 j * (|β j - 1| - |β j|) ≤ p1 j * 1 :=
      mul_le_mul_of_nonneg_left (by linarith) hp
    rw [abs_le]
    constructor <;> nlinarith
  · intro h j
    exact kktAt_of_interior (h j).1 (h j).2

/-- **Without limits: global optimum = the usual KKT conditions.** -/
theorem isMin_iff_kkt0 {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K} {y : ι → K}
    {p1 p2 : κ → K} (hp1 : ∀ j, 0 ≤ p1 j) (hp2 : ∀ j, 0 ≤ p2 j) {β : κ → K} :
    IsMin (fun _ => Set.univ) w X y p1 p2 β ↔ KKT0 w X y p1 p2 β := by
  rw [isMin_iff_kkt hw hp1 hp2 (fun _ => Set.ordConnected_univ), kkt_univ_iff hp1]
  exact ⟨fun h => h.2, fun h => ⟨fun _ => Set.mem_univ _, h⟩⟩

/-! ### Uniqueness -/

theorem curv_eq_zero_of_isMin {S : κ → Set K} {w : ι → K} {X : ι → κ → K} {y : ι → K}
    {p1 p2 : κ → K} (hp1 : ∀ j, 0 ≤ p1 j) (hS : ∀ j, (S j).OrdConnected) {β β' : κ → K}
    (h : IsMin S w X y p1 p2 β) (h' : IsMin S w X y p1 p2 β') :
    curv w X p2 (β' - β) ≤ 0 := by
  have h1 := kkt_lower (kkt_of_isMin hp1 hS h) h'.1
  have h2 := h'.2 β h.1
  linarith

/-- **All minimisers have the same fitted values** (positive weights), also
for the lasso and for a design with more columns than rows. -/
theorem fit_unique {S : κ → Set K} {w : ι → K} (hw : ∀ i, 0 < w i) {X : ι → κ → K}
    {y : ι → K} {p1 p2 : κ → K} (hp1 : ∀ j, 0 ≤ p1 j) (hp2 : ∀ j, 0 ≤ p2 j)
    (hS : ∀ j, (S j).OrdConnected) {β β' : κ → K}
    (h : IsMin S w X y p1 p2 β) (h' : IsMin S w X y p1 p2 β') (i : ι) :
    fit X β' i = fit X β i := by
  have hc := curv_eq_zero_of_isMin hp1 hS h h'
  unfold curv at hc
  have h2 : 0 ≤ ∑ j, p2 j / 2 * (β' - β) j ^ 2 :=
    sum_nonneg fun j _ => mul_nonneg (div_nonneg (hp2 j) (by norm_num)) (sq_nonneg _)
  have h1 : ∀ i ∈ univ, 0 ≤ w i * fit X (β' - β) i ^ 2 :=
    fun i _ => mul_nonneg (hw i).le (sq_nonneg _)
  have h0 : ∑ i, w i * fit X (β' - β) i ^ 2 = 0 :=
    le_antisymm (by linarith) (sum_nonneg h1)
  have := (sum_eq_zero_iff_of_nonneg h1).mp h0 i (mem_univ i)
  have hz : fit X (β' - β) i = 0 := by
    rcases mul_eq_zero.mp this with h | h
    · exact absurd h (hw i).ne'
    · exact pow_eq_zero_iff (by norm_num) |>.mp h
  rw [Ols.fit_sub] at hz
  linarith

/-- **A coefficient with a positive ridge weight is the same in all
minimisers.** With `alpha < 1` and positive penalty factors that is every
penalised coefficient: the elastic-net solution is unique. -/
theorem coef_unique {S : κ → Set K} {w : ι → K} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → K}
    {y : ι → K} {p1 p2 : κ → K} (hp1 : ∀ j, 0 ≤ p1 j) (hp2 : ∀ j, 0 ≤ p2 j)
    (hS : ∀ j, (S j).OrdConnected) {β β' : κ → K}
    (h : IsMin S w X y p1 p2 β) (h' : IsMin S w X y p1 p2 β') {j : κ} (hj : 0 < p2 j) :
    β' j = β j := by
  have hc := curv_eq_zero_of_isMin hp1 hS h h'
  unfold curv at hc
  have h1 : 0 ≤ ∑ i, w i * fit X (β' - β) i ^ 2 :=
    sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  have h2 : ∀ j ∈ univ, 0 ≤ p2 j / 2 * (β' - β) j ^ 2 :=
    fun j _ => mul_nonneg (div_nonneg (hp2 j) (by norm_num)) (sq_nonneg _)
  have h0 : ∑ j, p2 j / 2 * (β' - β) j ^ 2 = 0 :=
    le_antisymm (by linarith) (sum_nonneg h2)
  have := (sum_eq_zero_iff_of_nonneg h2).mp h0 j (mem_univ j)
  rcases mul_eq_zero.mp this with h | h
  · exact absurd h (by positivity)
  · have := pow_eq_zero_iff (by norm_num) |>.mp h
    simp only [Pi.sub_apply] at this
    linarith

/-! ### Approximate optimality -/

/-- **Approximate KKT conditions give an approximate optimum** (no limits).
For any competitor `β'`, the objective at `β` exceeds the competitor's by at
most: the amount by which each gradient entry exceeds `p1 j`, times `|β' j|`,
plus the slack `p1 j * |β j| - gradient * β j`. Both are zero at an exact
solution. For the intercept and other unpenalised columns `p1 j = 0`, so the
terms are `|gradient| * |β' j|` and `-gradient * β j`. -/
theorem kkt_gap {w : ι → K} (hw : ∀ i, 0 ≤ w i) (X : ι → κ → K) (y : ι → K)
    (p1 : κ → K) {p2 : κ → K} (hp2 : ∀ j, 0 ≤ p2 j) (β β' : κ → K) :
    obj w X y p1 p2 β
      ≤ obj w X y p1 p2 β'
        + ∑ j, max (|dgrad w X y p2 β j| - p1 j) 0 * |β' j|
        + ∑ j, (p1 j * |β j| - dgrad w X y p2 β j * β j) := by
  have hd := obj_diff w X y p1 p2 β β'
  have hc := curv_nonneg hw X hp2 (β' - β)
  have h3 : ∑ j, dgrad w X y p2 β j * (β' j - β j) - ∑ j, p1 j * (|β' j| - |β j|)
      ≤ ∑ j, max (|dgrad w X y p2 β j| - p1 j) 0 * |β' j|
        + ∑ j, (p1 j * |β j| - dgrad w X y p2 β j * β j) := by
    rw [← sum_add_distrib, ← sum_sub_distrib]
    refine sum_le_sum fun j _ => ?_
    have hb : dgrad w X y p2 β j * β' j ≤ |dgrad w X y p2 β j| * |β' j| := by
      rw [← abs_mul]; exact le_abs_self _
    have hcc : (|dgrad w X y p2 β j| - p1 j) * |β' j|
        ≤ max (|dgrad w X y p2 β j| - p1 j) 0 * |β' j| :=
      mul_le_mul_of_nonneg_right (le_max_left _ _) (abs_nonneg _)
    linarith [mul_sub (dgrad w X y p2 β j) (β' j) (β j),
      sub_mul |dgrad w X y p2 β j| (p1 j) |β' j|, mul_sub (p1 j) |β' j| |β j|]
  linarith

end RR.Enet
