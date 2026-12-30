import RR.Bart.Leaf

/-!
# BART: the draw of the residual variance

After every sweep the gaussian sampler draws
`s2 = (nu * lambda + sse) / chisq(nu + n)` (`bart_draw_s2`), `sse` the
(weighted) sum of squared residuals `Σ w e²` of the current fit and `n` the
number of rows.

The prior of `s2` is the scaled inverse chi-squared distribution with `nu`
degrees of freedom and scale `lambda`, whose density at `x > 0` is
proportional to `x^(-(nu/2 + 1)) exp(-nu lambda / (2 x))` (`sicKernel`). The
likelihood of the residuals is proportional to `x^(-n/2) exp(-sse / (2 x))`
(`likKernel`, `prod_normalPdf_eq`). Their product is the kernel of the same
family with `nu + n` degrees of freedom and scale
`(nu lambda + sse) / (nu + n)` (`sigma_conjugate`), and a draw from that
distribution is `(nu + n) scale / chisq(nu + n)`, which is the code's
expression (`drawS2_eq`). That a scaled inverse chi-squared variable is
`nu scale / chisq(nu)` is the definition of the family and is not formalised.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bart

open Finset Real

/-- Density of the scaled inverse chi-squared distribution with `nu` degrees
of freedom and scale `t2` at `x`, without its normalising constant. -/
noncomputable def sicKernel (nu t2 x : ℝ) : ℝ :=
  x ^ (-(nu / 2 + 1)) * Real.exp (-(nu * t2) / (2 * x))

/-- Likelihood of `n` residuals with (weighted) sum of squares `sse` as a
function of the variance `x`, without constants. -/
noncomputable def likKernel (n sse x : ℝ) : ℝ := x ^ (-(n / 2)) * Real.exp (-sse / (2 * x))

/-- Scale of the conditional distribution of the residual variance. -/
def postScale {K : Type*} [Field K] (nu lam n sse : K) : K := (nu * lam + sse) / (nu + n)

/-- The code's draw, given the chi-squared draw `c` with `nu + n` degrees of
freedom: `(nu * lambda + sse) / c`. -/
def drawS2 {K : Type*} [Field K] (nu lam sse c : K) : K := (nu * lam + sse) / c

/-- **Conjugacy of the residual variance**: prior kernel times likelihood is
the kernel with `nu + n` degrees of freedom and scale `postScale`. -/
theorem sigma_conjugate {nu lam n sse x : ℝ} (hx : 0 < x) (hn : nu + n ≠ 0) :
    sicKernel nu lam x * likKernel n sse x
      = sicKernel (nu + n) (postScale nu lam n sse) x := by
  unfold sicKernel likKernel postScale
  rw [mul_mul_mul_comm, ← Real.rpow_add hx, ← Real.exp_add]
  congr 2
  · ring
  · field_simp
    ring

/-- The code's draw is `(nu + n) * postScale / chisq(nu + n)`. -/
theorem drawS2_eq {K : Type*} [Field K] {nu lam n sse c : K} (hn : nu + n ≠ 0) :
    drawS2 nu lam sse c = (nu + n) * postScale nu lam n sse / c := by
  unfold drawS2 postScale; field_simp

/-- With no data the draw is a draw from the prior, `nu lambda / chisq(nu)`. -/
theorem drawS2_prior {K : Type*} [Field K] (nu lam c : K) :
    drawS2 nu lam 0 c = nu * lam / c := by
  unfold drawS2; rw [add_zero]

/-- The likelihood of residuals `e i ~ N(0, x / w i)` is a constant times
`likKernel` with `n` the number of rows and `sse = Σ w e²`. -/
theorem prod_normalPdf_eq {ι : Type*} (w e : ι → ℝ) (s : Finset ι) (hw : ∀ i ∈ s, 0 < w i)
    {x : ℝ} (hx : 0 < x) :
    ∏ i ∈ s, normalPdf 0 (x / w i) (e i)
      = (∏ i ∈ s, (Real.sqrt (2 * π / w i))⁻¹) * likKernel s.card (srr w e s) x := by
  unfold normalPdf likKernel
  rw [prod_mul_distrib, ← Real.exp_sum]
  have h1 : ∏ i ∈ s, (Real.sqrt (2 * π * (x / w i)))⁻¹
      = (∏ i ∈ s, (Real.sqrt (2 * π / w i))⁻¹) * x ^ (-((s.card : ℝ) / 2)) := by
    have hx' : x ^ (-((s.card : ℝ) / 2)) = ∏ _i ∈ s, (Real.sqrt x)⁻¹ := by
      rw [prod_const, Real.sqrt_eq_rpow, ← Real.rpow_neg hx.le, ← Real.rpow_natCast,
        ← Real.rpow_mul hx.le]
      congr 1; ring
    rw [hx', ← prod_mul_distrib]
    refine prod_congr rfl fun i hi => ?_
    have hwi := hw i hi
    rw [← mul_inv, ← Real.sqrt_mul (by positivity)]
    congr 2
    field_simp
  have h2 : ∑ i ∈ s, -(e i - 0) ^ 2 / (2 * (x / w i)) = -(srr w e s) / (2 * x) := by
    unfold srr
    rw [neg_div, sum_div, ← sum_neg_distrib]
    refine sum_congr rfl fun i hi => ?_
    have := (hw i hi).ne'
    field_simp
    ring
  rw [h1, h2]
  ring

end RR.Bart
