import RR.Enet.Coord

/-!
# The binomial family: objective, convexity and the Newton (IRLS) step

For `family = "binomial"` `enet()` minimises

  `objL w X y p1 p2 β = Σ i, w i * (log (1 + exp η i) - y i * η i) + penalty`,

with `η i = Σ j, X i j * β j` the linear predictor (the intercept is a column
of ones) and `w` the weights divided by their sum: minus the weighted mean
log-likelihood plus the elastic-net penalty.

The outer loop (`irls()` in `src/enet_path.h`) replaces the log-likelihood at
the current `β` by a weighted least-squares problem with weights
`w i * p i * (1 - p i)` and working response `η i + (y i - p i) / (p i * (1 - p i))`,
where `p i` is the fitted probability, and hands it to coordinate descent.

This file proves

* `softplus_tangent`: `log (1 + exp ·)` lies above its tangents (convexity);
* `logistic_isMin_of_kkt`: the KKT conditions, with the gradient
  `Σ i, w i * X i j * (y i - p i)`, are sufficient for a global optimum of the
  penalised logistic objective;
* `irls_score`: the least-squares problem of the Newton step has, at the
  current `β`, exactly the gradient of the log-likelihood (the code's
  `q_ = w * (y - p)`);
* `irls_fixed_point_isMin`: if `β` solves its own Newton step problem (the
  outer loop has stopped moving), `β` is a global optimum of the penalised
  logistic objective.

The definitions of the working weights and response are over any field; the
objective needs the real numbers.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Enet

open Finset
open RR.Ols (fit resid wrss score gram)

section field

variable {K : Type*} [Field K]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The Newton weights `w * p * (1 - p)` (`w_` in the C++). -/
def irlsW (w p : ι → K) (i : ι) : K := w i * (p i * (1 - p i))

/-- The working response `η + (y - p) / (p * (1 - p))`. -/
def irlsZ (η y p : ι → K) (i : ι) : K := η i + (y i - p i) / (p i * (1 - p i))

/-- **The Newton step problem has the right gradient.** At the `β` where the
working weights and response were formed, the score of the weighted
least-squares problem is `Σ i, w i * X i j * (y i - p i)`: the code's
`g_[j] = x_j . q_` with `q_ = w * (y - p)`. -/
theorem irls_score (w : ι → K) (X : ι → κ → K) (y p : ι → K)
    (hp : ∀ i, p i * (1 - p i) ≠ 0) (β : κ → K) (j : κ) :
    score (irlsW w p) X (irlsZ (fit X β) y p) β j = ∑ i, w i * X i j * (y i - p i) := by
  unfold score resid irlsW irlsZ
  refine sum_congr rfl fun i _ => ?_
  have h := hp i
  have e : fit X β i + (y i - p i) / (p i * (1 - p i)) - fit X β i
      = (y i - p i) / (p i * (1 - p i)) := by ring
  rw [e]
  calc w i * (p i * (1 - p i)) * X i j * ((y i - p i) / (p i * (1 - p i)))
      = w i * X i j * (y i - p i) * ((p i * (1 - p i)) / (p i * (1 - p i))) := by ring
    _ = w i * X i j * (y i - p i) := by rw [div_self h, mul_one]

end field

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The logistic function: the fitted probability at linear predictor `t`. -/
noncomputable def sigmoid (t : ℝ) : ℝ := Real.exp t / (1 + Real.exp t)

/-- `log (1 + exp t)`. -/
noncomputable def softplus (t : ℝ) : ℝ := Real.log (1 + Real.exp t)

theorem sigmoid_pos (t : ℝ) : 0 < sigmoid t := by
  unfold sigmoid; positivity

theorem sigmoid_lt_one (t : ℝ) : sigmoid t < 1 := by
  unfold sigmoid
  rw [div_lt_one (by positivity)]
  linarith [Real.exp_pos t]

/-- **Convexity of the logistic loss**: `log (1 + exp ·)` lies above its
tangent at `a`, whose slope is the fitted probability `sigmoid a`. -/
theorem softplus_tangent (a b : ℝ) : softplus a + sigmoid a * (b - a) ≤ softplus b := by
  set σ := sigmoid a with hσ
  set d := b - a with hd
  have hσ0 := sigmoid_pos a
  have hσ1 := sigmoid_lt_one a
  have hea := Real.exp_pos a
  -- exp (σ d) ≤ (1 - σ) + σ exp d
  have h1 := Real.add_one_le_exp ((1 - σ) * d)
  have h2 := Real.add_one_le_exp (-(σ * d))
  have h3 : 1 ≤ σ * Real.exp ((1 - σ) * d) + (1 - σ) * Real.exp (-(σ * d)) := by
    nlinarith
  have hpos := Real.exp_pos (σ * d)
  have e1 : Real.exp ((1 - σ) * d) * Real.exp (σ * d) = Real.exp d := by
    rw [← Real.exp_add]; congr 1; ring
  have e2 : Real.exp (-(σ * d)) * Real.exp (σ * d) = 1 := by
    rw [← Real.exp_add]; simp
  have h4 : Real.exp (σ * d) ≤ (1 - σ) + σ * Real.exp d := by
    have := mul_le_mul_of_nonneg_right h3 hpos.le
    calc Real.exp (σ * d) = 1 * Real.exp (σ * d) := (one_mul _).symm
      _ ≤ (σ * Real.exp ((1 - σ) * d) + (1 - σ) * Real.exp (-(σ * d))) * Real.exp (σ * d) :=
        this
      _ = σ * (Real.exp ((1 - σ) * d) * Real.exp (σ * d))
          + (1 - σ) * (Real.exp (-(σ * d)) * Real.exp (σ * d)) := by ring
      _ = (1 - σ) + σ * Real.exp d := by rw [e1, e2]; ring
  -- (1 - σ) + σ exp d = (1 + exp b) / (1 + exp a)
  have e3 : (1 - σ) + σ * Real.exp d = (1 + Real.exp b) / (1 + Real.exp a) := by
    have hb : Real.exp b = Real.exp a * Real.exp d := by
      rw [← Real.exp_add]; congr 1; rw [hd]; ring
    rw [hσ, hb]; unfold sigmoid
    field_simp
    ring
  have h5 : σ * d ≤ Real.log ((1 + Real.exp b) / (1 + Real.exp a)) := by
    have := Real.log_le_log hpos h4
    rw [Real.log_exp, e3] at this
    exact this
  rw [Real.log_div (by positivity) (by positivity)] at h5
  unfold softplus
  linarith

/-- Minus the weighted log-likelihood of the logistic model, up to a term
that does not depend on `β`. -/
noncomputable def nll (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ) (β : κ → ℝ) : ℝ :=
  ∑ i, w i * (softplus (fit X β i) - y i * fit X β i)

/-- The penalised logistic objective. -/
noncomputable def objL (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ) (p1 p2 : κ → ℝ)
    (β : κ → ℝ) : ℝ :=
  nll w X y β + pen p1 p2 β

/-- The fitted probabilities. -/
noncomputable def prob (X : ι → κ → ℝ) (β : κ → ℝ) (i : ι) : ℝ := sigmoid (fit X β i)

/-- Minus the derivative of `nll` in coefficient `j`. -/
noncomputable def gradL (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ) (β : κ → ℝ) (j : κ) : ℝ :=
  ∑ i, w i * X i j * (y i - prob X β i)

/-- The KKT conditions of the penalised logistic objective. -/
def KKTL (S : κ → Set ℝ) (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ) (p1 p2 : κ → ℝ)
    (β : κ → ℝ) : Prop :=
  ∀ j, ∀ b ∈ S j, (gradL w X y β j - p2 j * β j) * (b - β j) ≤ p1 j * (|b| - |β j|)

/-- The loss lies above its linear approximation at `β`. -/
theorem nll_lower {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) (X : ι → κ → ℝ) (y : ι → ℝ)
    (β β' : κ → ℝ) :
    nll w X y β - ∑ j, gradL w X y β j * (β' j - β j) ≤ nll w X y β' := by
  have hsw : ∑ j, gradL w X y β j * (β' j - β j)
      = ∑ i, w i * (y i - prob X β i) * (fit X β' i - fit X β i) := by
    unfold gradL
    have : ∀ i, fit X β' i - fit X β i = ∑ j, X i j * (β' j - β j) := by
      intro i; unfold fit; rw [← sum_sub_distrib]
      exact sum_congr rfl fun j _ => by ring
    simp only [this, mul_sum, sum_mul]
    rw [sum_comm]
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
  rw [hsw]
  unfold nll
  rw [← sum_sub_distrib]
  refine sum_le_sum fun i _ => ?_
  have ht := softplus_tangent (fit X β i) (fit X β' i)
  have := mul_le_mul_of_nonneg_left ht (hw i)
  unfold prob
  nlinarith

/-- **The KKT conditions are sufficient for a global optimum of the penalised
logistic objective** (non-negative weights and ridge weights). -/
theorem logistic_isMin_of_kkt {S : κ → Set ℝ} {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i)
    {X : ι → κ → ℝ} {y : ι → ℝ} {p1 p2 : κ → ℝ} (hp2 : ∀ j, 0 ≤ p2 j) {β : κ → ℝ}
    (h : KKTL S w X y p1 p2 β) {β' : κ → ℝ} (hβ' : Feasible S β') :
    objL w X y p1 p2 β ≤ objL w X y p1 p2 β' := by
  have h1 := nll_lower hw X y β β'
  have h2 : ∑ j, ((gradL w X y β j - p2 j * β j) * (β' j - β j))
      ≤ ∑ j, p1 j * (|β' j| - |β j|) := sum_le_sum fun j _ => h j (β' j) (hβ' j)
  have h3 : pen p1 p2 β' - pen p1 p2 β
      ≥ ∑ j, p1 j * (|β' j| - |β j|) + ∑ j, p2 j * β j * (β' j - β j) := by
    unfold pen
    rw [← sum_sub_distrib, ← sum_add_distrib]
    refine sum_le_sum fun j _ => ?_
    nlinarith [mul_nonneg (hp2 j) (sq_nonneg (β' j - β j))]
  have h4 : ∑ j, ((gradL w X y β j - p2 j * β j) * (β' j - β j))
      = ∑ j, gradL w X y β j * (β' j - β j) - ∑ j, p2 j * β j * (β' j - β j) := by
    rw [← sum_sub_distrib]; exact sum_congr rfl fun j _ => by ring
  unfold objL
  linarith

/-- **Where the Newton iteration stops is a global optimum.** If `β` solves
the penalised weighted least-squares problem formed at `β` itself (working
weights `irlsW`, working response `irlsZ`), then `β` minimises the penalised
logistic objective within the limits. -/
theorem irls_fixed_point_isMin {S : κ → Set ℝ} (hS : ∀ j, (S j).OrdConnected) {w : ι → ℝ}
    (hw : ∀ i, 0 ≤ w i) {X : ι → κ → ℝ} {y : ι → ℝ} {p1 p2 : κ → ℝ}
    (hp1 : ∀ j, 0 ≤ p1 j) (hp2 : ∀ j, 0 ≤ p2 j) {β : κ → ℝ}
    (h : IsMin S (irlsW w (prob X β)) X (irlsZ (fit X β) y (prob X β)) p1 p2 β)
    {β' : κ → ℝ} (hβ' : Feasible S β') :
    objL w X y p1 p2 β ≤ objL w X y p1 p2 β' := by
  have hk := kkt_of_isMin hp1 hS h
  refine logistic_isMin_of_kkt hw hp2 (fun j b hb => ?_) hβ'
  have := hk j b hb
  unfold dgrad at this
  rw [irls_score w X y (prob X β) (fun i => by
    have h0 := sigmoid_pos (fit X β i)
    have h1 := sigmoid_lt_one (fit X β i)
    unfold prob
    exact (mul_pos h0 (by linarith)).ne')] at this
  exact this

end RR.Enet
