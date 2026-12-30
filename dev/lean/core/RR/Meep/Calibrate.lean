import RR.Prelude

/-!
# Calibration of binomial nuisances, and the binomial loss

With `calibrate = "isotonic"` (the default) the combined out-of-fold
prediction of a binomial nuisance is replaced by `g(prediction)`, truncated
to `calibrate_bounds`, where `g` is the step function of the isotonic
regression (`stats::isoreg`) of the response on the prediction over all rows
(`.meep_isotonic_calibrator()`, `.meep_apply_calibrator()`).

Specified here: what an isotonic regression is (`IsIso`), the step function
through its fitted values (`stepFun`), and the truncation (`clampB`). The
pool-adjacent-violators algorithm of `isoreg` is not modelled.

This file proves

* `isIso_unique`: the isotonic regression is unique;
* `stepFun_mono`, `calibrate_mono`: the calibration map is non-decreasing,
  so it never reverses the order of two predictions;
* `clampB_mem`: calibrated values lie within the bounds;
* `clipP_mem`, `devTerm_nonneg`: the clipping in the binomial loss.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Meep

open Finset

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- `f` is an isotonic regression of `y` (rows in the order of the
prediction): non-decreasing, and closest to `y` in the sum of squares among
the non-decreasing vectors. -/
def IsIso {n : ℕ} (y f : Fin n → K) : Prop :=
  Monotone f ∧ ∀ g : Fin n → K, Monotone g → ∑ i, (y i - f i) ^ 2 ≤ ∑ i, (y i - g i) ^ 2

/-- **The isotonic regression is unique.** -/
theorem isIso_unique {n : ℕ} {y f g : Fin n → K} (hf : IsIso y f) (hg : IsIso y g) : f = g := by
  set h : Fin n → K := fun i => (f i + g i) / 2 with hh
  have hmono : Monotone h := fun a b hab => by
    simp only [hh]; linarith [hf.1 hab, hg.1 hab]
  have h1 := hf.2 h hmono
  have h2 := hg.2 h hmono
  have h3 := hf.2 g hg.1
  have h4 := hg.2 f hf.1
  have hid : ∑ i, (y i - h i) ^ 2
      = (∑ i, (y i - f i) ^ 2 + ∑ i, (y i - g i) ^ 2) / 2 - (∑ i, (f i - g i) ^ 2) / 4 := by
    have e : ∑ i, (y i - h i) ^ 2
        = ∑ i, (((y i - f i) ^ 2 + (y i - g i) ^ 2) / 2 - (f i - g i) ^ 2 / 4) :=
      sum_congr rfl fun i _ => by simp only [hh]; ring
    rw [e, sum_sub_distrib, ← sum_div, ← sum_div, sum_add_distrib]
  have hz : ∑ i, (f i - g i) ^ 2 ≤ 0 := by linarith
  have hnn : ∀ i ∈ (univ : Finset (Fin n)), 0 ≤ (f i - g i) ^ 2 := fun i _ => sq_nonneg _
  have h0 := (sum_eq_zero_iff_of_nonneg hnn).mp (le_antisymm hz (sum_nonneg hnn))
  funext i
  have := pow_eq_zero_iff (two_ne_zero) |>.mp (h0 i (mem_univ i))
  linarith

/-- The step function through the points `(xs k, yf k)`: the value at the
last `xs k ≤ p`, and `yf 0` to the left of all of them
(`approxfun(method = "constant", rule = 2)`). -/
def stepFun {m : ℕ} (xs yf : Fin (m + 1) → K) (p : K) : K :=
  if h : (univ.filter fun k => xs k ≤ p).Nonempty then
    yf ((univ.filter fun k => xs k ≤ p).max' h)
  else yf 0

/-- **The step function of non-decreasing values is non-decreasing.** -/
theorem stepFun_mono {m : ℕ} (xs : Fin (m + 1) → K) {yf : Fin (m + 1) → K} (hy : Monotone yf) :
    Monotone (stepFun xs yf) := by
  intro p q hpq
  unfold stepFun
  have hsub : (univ.filter fun k => xs k ≤ p) ⊆ (univ.filter fun k => xs k ≤ q) :=
    fun k hk => by
      rw [mem_filter] at hk ⊢; exact ⟨hk.1, hk.2.trans hpq⟩
  split_ifs with hp hq hq
  · exact hy (max'_subset hp hsub)
  · exact absurd (hp.mono hsub) hq
  · exact hy (Fin.zero_le _)
  · exact le_rfl

/-- Truncation to the calibration bounds: `pmin(pmax(p, lo), hi)`. -/
def clampB (lo hi p : K) : K := min (max p lo) hi

theorem clampB_mem {lo hi : K} (h : lo ≤ hi) (p : K) : lo ≤ clampB lo hi p ∧ clampB lo hi p ≤ hi :=
  ⟨le_min (le_max_right _ _) h, min_le_right _ _⟩

theorem clampB_mono (lo hi : K) : Monotone (clampB lo hi) := fun a b hab =>
  min_le_min (max_le_max hab le_rfl) le_rfl

/-- The calibrated prediction. -/
def calibrate {m : ℕ} (xs yf : Fin (m + 1) → K) (lo hi p : K) : K :=
  clampB lo hi (stepFun xs yf p)

/-- **Calibration never reverses the order of two predictions.** -/
theorem calibrate_mono {m : ℕ} (xs : Fin (m + 1) → K) {yf : Fin (m + 1) → K}
    (hy : Monotone yf) (lo hi : K) : Monotone (calibrate xs yf lo hi) :=
  (clampB_mono lo hi).comp (stepFun_mono xs hy)

/-! ### The binomial loss of `.meep_loss()` -/

/-- Predicted probabilities are clipped to `[eps, 1 - eps]` (`eps = 1e-12`). -/
def clipP (eps p : K) : K := min (max p eps) (1 - eps)

theorem clipP_mem {eps : K} (h : eps ≤ 1 / 2) (p : K) :
    eps ≤ clipP eps p ∧ clipP eps p ≤ 1 - eps :=
  ⟨le_min (le_max_right _ _) (by linarith), min_le_right _ _⟩

/-- The deviance of one row. -/
noncomputable def devTerm (eps y p : ℝ) : ℝ :=
  -2 * (y * Real.log (clipP eps p) + (1 - y) * Real.log (1 - clipP eps p))

/-- `.meep_loss()` for a binomial nuisance: the weighted mean deviance. -/
noncomputable def deviance {ι : Type*} [Fintype ι] (eps : ℝ) (w y p : ι → ℝ) : ℝ :=
  (∑ i, w i * devTerm eps (y i) (p i)) / ∑ i, w i

theorem devTerm_nonneg {eps : ℝ} (h0 : 0 < eps) (h : eps ≤ 1 / 2) {y : ℝ} (hy0 : 0 ≤ y)
    (hy1 : y ≤ 1) (p : ℝ) : 0 ≤ devTerm eps y p := by
  obtain ⟨h1, h2⟩ := clipP_mem h p
  have ha : Real.log (clipP eps p) ≤ 0 := Real.log_nonpos (by linarith) (by linarith)
  have hb : Real.log (1 - clipP eps p) ≤ 0 := Real.log_nonpos (by linarith) (by linarith)
  unfold devTerm
  nlinarith [mul_nonneg hy0 (neg_nonneg.mpr ha), mul_nonneg (sub_nonneg.mpr hy1) (neg_nonneg.mpr hb)]

end RR.Meep
