import RR.Prelude

/-!
# BART: the scale the sampler works on, and the prior settings

`bart()` does not run the sampler on the response itself (R/bart.R, "Scale of
the response and the priors").

* Gaussian: with `lo`, `hi` the smallest and largest response,
  `scale = hi - lo` (1 when the response is constant), `shift = lo + scale / 2`
  and the sampler sees `(y - shift) / scale`, which lies in `[-1/2, 1/2]`. A
  stored leaf value `f` is turned back by `shift + scale * f`.
* Leaf values have prior variance `tau = (c / (k sqrt(n.trees)))²` with
  `c = 1/2` (gaussian) or `c = 3` (binomial): the sum of `n.trees` independent
  leaf values has prior standard deviation `c / k`.
* The residual variance on the sampler's scale has the prior
  `nu lambda / chisq(nu)` with `nu = sigdf` and
  `lambda = (sigest / scale)² qchisq(1 - sigquant, nu) / nu`, which puts
  probability `sigquant` on `sigma < sigest / scale` (`prior_below_iff`).
  The returned `sigma` draws are `scale` times the sampler's.
* Binomial: no scaling (`scale = 1`, `shift = 0`), `sigma = 1`.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bart

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- `yscale`: the range of the response, or 1 when it is constant. -/
def yScale (lo hi : K) : K := if 0 < hi - lo then hi - lo else 1

/-- `shift = rng[1] + 0.5 * yscale`. -/
def yShift (lo hi : K) : K := lo + 1 / 2 * yScale lo hi

/-- The response the sampler sees: `(y - shift) / yscale`. -/
def toScaled (shift scale y : K) : K := (y - shift) / scale

/-- Back to the scale of the response: `shift + yscale * f`
(`fitted.values`, `bart_predict_cpp`). -/
def fromScaled (shift scale f : K) : K := shift + scale * f

theorem yScale_pos (lo hi : K) : 0 < yScale lo hi := by
  unfold yScale; split_ifs with h
  · exact h
  · exact one_pos

theorem yScale_of_lt {lo hi : K} (h : lo < hi) : yScale lo hi = hi - lo := by
  unfold yScale; simp [sub_pos.mpr h]

/-- The two maps are inverse to each other. -/
theorem fromScaled_toScaled (shift : K) {scale : K} (h : scale ≠ 0) (y : K) :
    fromScaled shift scale (toScaled shift scale y) = y := by
  unfold fromScaled toScaled; field_simp; ring

theorem toScaled_fromScaled (shift : K) {scale : K} (h : scale ≠ 0) (f : K) :
    toScaled shift scale (fromScaled shift scale f) = f := by
  unfold fromScaled toScaled; field_simp; ring

/-- The smallest response becomes `-1/2` and the largest `1/2`. -/
theorem toScaled_lo_hi {lo hi : K} (h : lo < hi) :
    toScaled (yShift lo hi) (yScale lo hi) lo = -1 / 2
      ∧ toScaled (yShift lo hi) (yScale lo hi) hi = 1 / 2 := by
  have hd : hi - lo ≠ 0 := (sub_pos.mpr h).ne'
  unfold toScaled yShift
  rw [yScale_of_lt h]
  constructor <;> field_simp <;> ring

/-- **The scaled response lies in `[-1/2, 1/2]`.** -/
theorem toScaled_mem {lo hi y : K} (h : lo < hi) (h1 : lo ≤ y) (h2 : y ≤ hi) :
    -1 / 2 ≤ toScaled (yShift lo hi) (yScale lo hi) y
      ∧ toScaled (yShift lo hi) (yScale lo hi) y ≤ 1 / 2 := by
  have hd : 0 < hi - lo := sub_pos.mpr h
  unfold toScaled yShift
  rw [yScale_of_lt h]
  constructor
  · rw [le_div_iff₀ hd]; linarith
  · rw [div_le_iff₀ hd]; linarith

/-- A constant response is scaled to `-1/2` (the scale is 1 and the shift is
the value plus one half). -/
theorem toScaled_const (c : K) : toScaled (yShift c c) (yScale c c) c = -1 / 2 := by
  unfold toScaled yShift yScale; simp; norm_num

/-- **Affine invariance.** Replacing the response by `a y + b` with `a > 0`
gives the sampler the same numbers. (For a constant response this fails: the
scale stays 1.) -/
theorem toScaled_affine {lo hi : K} (h : lo < hi) {a : K} (ha : 0 < a) (b y : K) :
    toScaled (yShift (a * lo + b) (a * hi + b)) (yScale (a * lo + b) (a * hi + b)) (a * y + b)
      = toScaled (yShift lo hi) (yScale lo hi) y := by
  have h' : a * lo + b < a * hi + b := by nlinarith
  have hd : hi - lo ≠ 0 := (sub_pos.mpr h).ne'
  unfold toScaled yShift
  rw [yScale_of_lt h, yScale_of_lt h']
  have : a * hi + b - (a * lo + b) = a * (hi - lo) := by ring
  rw [this]
  field_simp
  ring

/-- With `a < 0` the smallest and largest response change places and the
sampler sees the numbers with the opposite sign. -/
theorem toScaled_affine_neg {lo hi : K} (h : lo < hi) {a : K} (ha : a < 0) (b y : K) :
    toScaled (yShift (a * hi + b) (a * lo + b)) (yScale (a * hi + b) (a * lo + b)) (a * y + b)
      = -toScaled (yShift lo hi) (yScale lo hi) y := by
  have h' : a * hi + b < a * lo + b := by nlinarith
  have hd : hi - lo ≠ 0 := (sub_pos.mpr h).ne'
  unfold toScaled yShift
  rw [yScale_of_lt h, yScale_of_lt h']
  have : a * lo + b - (a * hi + b) = -a * (hi - lo) := by ring
  rw [this]
  have ha' : a ≠ 0 := ha.ne
  field_simp
  ring

/-- The same sampler output `f` is mapped back to `a` times the old
prediction plus `b`. -/
theorem fromScaled_affine {lo hi : K} (h : lo < hi) {a : K} (ha : 0 < a) (b f : K) :
    fromScaled (yShift (a * lo + b) (a * hi + b)) (yScale (a * lo + b) (a * hi + b)) f
      = a * fromScaled (yShift lo hi) (yScale lo hi) f + b := by
  have h' : a * lo + b < a * hi + b := by nlinarith
  unfold fromScaled yShift
  rw [yScale_of_lt h, yScale_of_lt h']
  ring

/-! ### Prior settings -/

/-- Prior variance of a leaf value in rational form: `(c / k)² / m`, `m` the
number of trees, `c = 1/2` (gaussian) or `3` (binomial). -/
def leafVar (c k m : K) : K := (c / k) ^ 2 / m

/-- The sum of the `m` leaf values a row meets has prior variance `(c / k)²`:
its standard deviation is half the range of the scaled response over `k`. -/
theorem leafVar_sum (c k : K) {m : K} (hm : m ≠ 0) : m * leafVar c k m = (c / k) ^ 2 := by
  unfold leafVar; field_simp

/-- The code's expression `(c / (k * sqrt(n.trees)))^2` is `leafVar`. -/
theorem leafVar_eq_code (c k : ℝ) {m : ℝ} (hm : 0 < m) :
    (c / (k * Real.sqrt m)) ^ 2 = leafVar c k m := by
  unfold leafVar
  rw [div_pow, mul_pow, Real.sq_sqrt hm.le, div_pow]
  by_cases hk : k = 0
  · simp [hk]
  · field_simp

/-- `lambda = sig_s^2 * qchisq(1 - sigquant, sigdf) / sigdf`, with `qc` the
quantile. -/
def lambdaOf (sig qc nu : K) : K := sig ^ 2 * qc / nu

/-- **What the calibration achieves.** A draw `nu lambda / c` of the prior of
the residual variance (`c` a chi-squared variable with `nu` degrees of
freedom) is below `sig²` exactly when `c` is above the quantile `qc`; by the
choice of `qc` that has probability `sigquant`. -/
theorem prior_below_iff {sig qc nu c : K} (hs : 0 < sig) (hn : 0 < nu) (hc : 0 < c) :
    nu * lambdaOf sig qc nu / c < sig ^ 2 ↔ qc < c := by
  unfold lambdaOf
  rw [div_lt_iff₀ hc]
  have : nu * (sig ^ 2 * qc / nu) = sig ^ 2 * qc := by field_simp
  rw [this]
  exact mul_lt_mul_iff_right₀ (by positivity)

end RR.Bart
