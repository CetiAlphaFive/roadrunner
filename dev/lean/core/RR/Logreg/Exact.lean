import RR.Logreg.Newton
import RR.Logreg.Invariance

/-!
# Logistic regression: data sets whose estimate is known exactly

The maximum-likelihood estimate of a logistic regression is rarely a rational
number, so worked examples cannot simply state it as a fraction. They can when
the design has non-negative whole-number entries and the estimate is the
logarithm of rational numbers: with `β j = log (o j)` the odds of row `i` are
the rational number `∏ j, o j ^ N i j`, the fitted probabilities are rational,
and the score equations are equalities of rational numbers that Lean checks by
computation.

* `rowOdds`, `rowProb`: the odds and fitted probability of a row;
* `fit_log`, `prob_log`: they are the linear predictor (after `exp`) and the
  fitted probability at `β = log o`;
* `isMLE_logRational`: if the rational score equations hold, `log o` is a
  maximum-likelihood estimate;
* `colIndep_of_inv`, `unique_logRational`: and the only one, when the
  information matrix has an inverse;
* `deviance_binary`: the deviance of a 0/1 response in terms of logarithms of
  the fitted probabilities;
* `quasiSep_cast`: a separating direction with rational entries.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Logreg

open Finset Matrix
open RR.Ols (fit gram ColIndep)
open RR.Enet (sigmoid softplus nll prob gradL irlsW)

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The odds of row `i` when coefficient `j` is `log (o j)`. -/
def rowOdds (o : κ → ℚ) (N : ι → κ → ℕ) (i : ι) : ℚ := ∏ j, o j ^ N i j

/-- The fitted probability of row `i` when coefficient `j` is `log (o j)`. -/
def rowProb (o : κ → ℚ) (N : ι → κ → ℕ) (i : ι) : ℚ := rowOdds o N i / (1 + rowOdds o N i)

theorem rowOdds_pos {o : κ → ℚ} (ho : ∀ j, 0 < o j) (N : ι → κ → ℕ) (i : ι) :
    0 < rowOdds o N i := prod_pos fun j _ => pow_pos (ho j) _

/-- The linear predictor at `β = log o` is the logarithm of the row's odds. -/
theorem fit_log {o : κ → ℚ} (ho : ∀ j, 0 < o j) (N : ι → κ → ℕ) (i : ι) :
    fit (fun i j => (N i j : ℝ)) (fun j => Real.log (o j)) i
      = Real.log (rowOdds o N i) := by
  unfold fit rowOdds
  push_cast
  rw [Real.log_prod (fun j _ => pow_ne_zero _ (by exact_mod_cast (ho j).ne'))]
  exact sum_congr rfl fun j _ => by rw [Real.log_pow]

/-- The fitted probability at `β = log o` is the rational `rowProb`. -/
theorem prob_log {o : κ → ℚ} (ho : ∀ j, 0 < o j) (N : ι → κ → ℕ) (i : ι) :
    prob (fun i j => (N i j : ℝ)) (fun j => Real.log (o j)) i = (rowProb o N i : ℝ) := by
  unfold prob
  rw [fit_log ho, sigmoid_log (by exact_mod_cast rowOdds_pos ho N i)]
  unfold rowProb
  push_cast
  rfl

/-- **Exact estimates.** For a design of non-negative whole numbers `N`,
rational weights and response, and positive rationals `o`: if the score
equations hold at the rational probabilities `rowProb o N`, then
`β j = log (o j)` is a maximum-likelihood estimate. -/
theorem isMLE_logRational {w : ι → ℚ} (hw : ∀ i, 0 ≤ w i) {o : κ → ℚ} (ho : ∀ j, 0 < o j)
    {N : ι → κ → ℕ} {y : ι → ℚ}
    (h : ∀ j, scoreAt w (fun i j => (N i j : ℚ)) y (rowProb o N) j = 0) :
    IsMLE (fun i => (w i : ℝ)) (fun i j => (N i j : ℝ)) (fun i => (y i : ℝ))
      (fun j => Real.log (o j)) := by
  refine isMLE_of_prob (fun i => by exact_mod_cast hw i) (prob_log ho N) fun j => ?_
  have := congrArg (fun q : ℚ => (q : ℝ)) (h j)
  unfold scoreAt at this
  push_cast at this
  exact this

/-- A design whose weighted cross-product matrix has an inverse has
independent columns. -/
theorem colIndep_of_inv {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    [DecidableEq κ] {v : ι → K} {X : ι → κ → K} {A : Matrix κ κ K}
    (hA : gram v X * A = 1) : ColIndep X := by
  intro d hd
  have h0 : gram v X *ᵥ d = 0 := by
    funext j
    show ∑ k, gram v X j k * d k = 0
    simp only [RR.Ols.gram_apply, sum_mul]
    rw [sum_comm]
    refine sum_eq_zero fun i _ => ?_
    have : ∑ k, v i * X i j * X i k * d k = v i * X i j * fit X d i := by
      unfold fit; rw [mul_sum]; exact sum_congr rfl fun k _ => by ring
    rw [this, hd i, mul_zero]
  calc d = (A * gram v X) *ᵥ d := by rw [mul_eq_one_comm.mp hA, Matrix.one_mulVec]
    _ = 0 := by rw [← Matrix.mulVec_mulVec, h0, Matrix.mulVec_zero]

/-- Independence of the columns of a rational design carries over to the
real numbers. -/
theorem colIndep_cast [DecidableEq κ] {v : ι → ℚ} {X : ι → κ → ℚ} {A : Matrix κ κ ℚ}
    (hA : gram v X * A = 1) : ColIndep (fun i j => (X i j : ℝ)) := by
  have hG : gram (fun i => (v i : ℝ)) (fun i j => (X i j : ℝ))
      = (gram v X).map (Rat.castHom ℝ) := by
    ext j k; simp [RR.Ols.gram_apply]
  have : gram (fun i => (v i : ℝ)) (fun i j => (X i j : ℝ)) * A.map (Rat.castHom ℝ) = 1 := by
    rw [hG, ← Matrix.map_mul, hA, Matrix.map_one _ (map_zero _) (map_one _)]
  exact colIndep_of_inv this

/-- **... and the only one.** If moreover some weighted cross-product matrix
of the design has an inverse (for instance the information matrix) and the
weights are positive, every maximum-likelihood estimate is `log o`. -/
theorem unique_logRational [DecidableEq κ] {w : ι → ℚ} (hw : ∀ i, 0 < w i) {o : κ → ℚ}
    (ho : ∀ j, 0 < o j) {N : ι → κ → ℕ} {y : ι → ℚ}
    (h : ∀ j, scoreAt w (fun i j => (N i j : ℚ)) y (rowProb o N) j = 0)
    {v : ι → ℚ} {A : Matrix κ κ ℚ} (hA : gram v (fun i j => (N i j : ℚ)) * A = 1)
    {b : κ → ℝ}
    (hb : IsMLE (fun i => (w i : ℝ)) (fun i j => (N i j : ℝ)) (fun i => (y i : ℝ)) b) :
    b = fun j => Real.log (o j) := by
  have hc : ColIndep (fun i j => (N i j : ℝ)) := by
    have := colIndep_cast hA
    simpa using this
  exact coef_unique (fun i => by exact_mod_cast hw i) hc hb
    (isMLE_logRational (fun i => (hw i).le) ho h)

/-- The deviance of a 0/1 response:
`-2 Σ w (y log μ + (1 - y) log (1 - μ))`. -/
theorem deviance_binary (w : ι → ℝ) {y : ι → ℝ} (hy : ∀ i, y i = 0 ∨ y i = 1)
    (μ : ι → ℝ) :
    deviance w y μ
      = -2 * ∑ i, w i * (y i * Real.log (μ i) + (1 - y i) * Real.log (1 - μ i)) := by
  unfold deviance
  rw [mul_sum]
  refine sum_congr rfl fun i _ => ?_
  rcases hy i with h | h <;> rw [h] <;> unfold unitDev
  · simp only [lt_irrefl, ite_false, zero_lt_one, ite_true, sub_zero, one_mul, zero_add,
      zero_mul]
    rw [one_div, Real.log_inv]; ring
  · simp only [lt_irrefl, ite_false, zero_lt_one, ite_true, one_mul, add_zero, sub_self,
      zero_mul]
    rw [one_div, Real.log_inv]; ring

theorem fit_cast (X : ι → κ → ℚ) (d : κ → ℚ) (i : ι) :
    fit (fun i j => (X i j : ℝ)) (fun j => (d j : ℝ)) i = ((fit X d i : ℚ) : ℝ) := by
  unfold fit; push_cast; rfl

/-- A separating direction found in rational arithmetic separates the real
data. -/
theorem quasiSep_cast {X : ι → κ → ℚ} {y : ι → ℚ} {d : κ → ℚ} (h : QuasiSep X y d) :
    QuasiSep (fun i j => (X i j : ℝ)) (fun i => (y i : ℝ)) (fun j => (d j : ℝ)) := by
  obtain ⟨h0, i₀, h1⟩ := h
  refine ⟨fun i => ?_, i₀, ?_⟩
  · rw [fit_cast]; show (0 : ℝ) ≤ (2 * (y i : ℝ) - 1) * _; exact_mod_cast h0 i
  · rw [fit_cast]; show (0 : ℝ) < (2 * (y i₀ : ℝ) - 1) * _; exact_mod_cast h1

theorem completeSep_cast {X : ι → κ → ℚ} {y : ι → ℚ} {d : κ → ℚ} (h : CompleteSep X y d) :
    CompleteSep (fun i j => (X i j : ℝ)) (fun i => (y i : ℝ)) (fun j => (d j : ℝ)) := by
  intro i
  rw [fit_cast]; show (0 : ℝ) < (2 * (y i : ℝ) - 1) * _; exact_mod_cast h i

end RR.Logreg
