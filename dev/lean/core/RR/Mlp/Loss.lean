import RR.Mlp.Net
import RR.Enet.Logistic

/-!
# Activations, losses and output transformations

* `relu`, `relu'`: the default hidden activation and the derivative the code
  uses (`0` at the kink); `relu_mul`: `relu (c x) = c relu x` for `c ≥ 0`, so
  hidden units of a ReLU network can be rescaled (`eval_rescale_relu`), and a
  `tanh` network's units can have their signs flipped (`eval_signflip_tanh`).
* `sqLoss`, `binLoss`, `mnLoss`: the loss of one row as a function of the
  output of the network: half the squared error; the logistic loss
  `softplus o - y o`; the softmax cross-entropy `lse o - Σ y o`. With each its
  derivative with respect to the output (`sqDelta`, `binDelta`, `mnDelta`),
  which is "fitted minus observed" in all three cases.
* `softmax`: positive, sums to one (`softmax_pos`, `softmax_sum`), unchanged
  when a constant is added to every output (`softmax_shift`: the code subtracts
  the largest output before exponentiating), ordered like the outputs
  (`softmax_le_iff`: the predicted class is the largest output); the two-class
  case is the logistic model (`softmax_two`, `lse_two`).
* the losses are never negative (`sqLoss_nonneg`, `binLoss_nonneg`,
  `mnLoss_nonneg`), so the objective is bounded below by zero.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Mlp

open Finset
open RR.Enet (sigmoid softplus sigmoid_pos sigmoid_lt_one)

universe u

section Relu

variable {K : Type u} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {n m h : ℕ} {hs : List ℕ}

/-- The rectified linear unit. -/
def relu (x : K) : K := max x 0

/-- The derivative the code uses for it: `1` above zero, `0` at and below. -/
def relu' (x : K) : K := if 0 < x then 1 else 0

theorem relu_nonneg (x : K) : 0 ≤ relu x := le_max_right _ _

theorem relu_mul {c : K} (hc : 0 ≤ c) (x : K) : relu (c * x) = c * relu x := by
  unfold relu
  rw [mul_max_of_nonneg _ _ hc, mul_zero]

/-- **Rescaling the units of a ReLU network**: multiply the weights and bias
going into hidden unit `j` by `c j > 0` and the weights coming out of it by
`1 / c j`; the function does not change. -/
theorem eval_rescale_relu (c : Fin h → K) (hc : ∀ j, 0 < c j) (L : Layer K m h)
    (N : Net K n h hs) (a : Fin m → K) :
    eval relu (.cons (L.outAffine c 0) (inAffine (fun j => (c j)⁻¹) 0 N)) a
      = eval relu (.cons L N) a :=
  eval_rescale relu c _ (fun j => inv_mul_cancel₀ (hc j).ne') (fun j x => relu_mul (hc j).le x)
    L N a

/-- A network is ReLU-smooth at an input when no hidden unit sits exactly at
the kink. -/
def NoKink : {m : ℕ} → {hs : List ℕ} → Net K n m hs → (Fin m → K) → Prop
  | _, _, .out _, _ => True
  | _, _, .cons L N, a => (∀ j, L.lin a j ≠ 0) ∧ NoKink N (fun j => relu (L.lin a j))

/-- Squared-error loss of one row, and its derivative in the output. -/
def sqLoss (o y : Fin n → K) : K := ∑ j, (o j - y j) ^ 2 / 2
def sqDelta (o y : Fin n → K) (j : Fin n) : K := o j - y j

theorem sqLoss_nonneg (o y : Fin n → K) : 0 ≤ sqLoss o y :=
  Finset.sum_nonneg fun j _ => div_nonneg (sq_nonneg _) (by norm_num)

end Relu

variable {n m h : ℕ} {hs : List ℕ}

/-- **Flipping the signs of the units of a `tanh` network.** -/
theorem eval_signflip_tanh (c : Fin h → ℝ) (hc : ∀ j, c j = 1 ∨ c j = -1) (L : Layer ℝ m h)
    (N : Net ℝ n h hs) (a : Fin m → ℝ) :
    eval Real.tanh (.cons (L.outAffine c 0) (inAffine c 0 N)) a = eval Real.tanh (.cons L N) a := by
  refine eval_rescale Real.tanh c c (fun j => ?_) (fun j x => ?_) L N a
  · rcases hc j with h | h <;> simp [h]
  · rcases hc j with h | h <;> simp [h, Real.tanh_neg]

/-! ### Softmax -/

section Softmax

variable {κ : Type*} [Fintype κ]

/-- `log Σ exp`. -/
noncomputable def lse (o : κ → ℝ) : ℝ := Real.log (∑ k, Real.exp (o k))

/-- The softmax: the class probabilities for the outputs `o`. -/
noncomputable def softmax (o : κ → ℝ) (j : κ) : ℝ := Real.exp (o j) / ∑ k, Real.exp (o k)

theorem sumExp_pos [Nonempty κ] (o : κ → ℝ) : 0 < ∑ k, Real.exp (o k) :=
  Finset.sum_pos (fun k _ => Real.exp_pos _) Finset.univ_nonempty

theorem softmax_pos [Nonempty κ] (o : κ → ℝ) (j : κ) : 0 < softmax o j :=
  div_pos (Real.exp_pos _) (sumExp_pos o)

theorem softmax_sum [Nonempty κ] (o : κ → ℝ) : ∑ j, softmax o j = 1 := by
  simp only [softmax, ← Finset.sum_div]
  exact div_self (sumExp_pos o).ne'

theorem softmax_le_one [Nonempty κ] (o : κ → ℝ) (j : κ) : softmax o j ≤ 1 := by
  rw [← softmax_sum o]
  exact Finset.single_le_sum (fun k _ => (softmax_pos o k).le) (Finset.mem_univ j)

/-- Adding a constant to every output changes nothing. -/
theorem softmax_shift [Nonempty κ] (o : κ → ℝ) (c : ℝ) :
    softmax (fun k => o k + c) = softmax o := by
  funext j
  simp only [softmax, Real.exp_add, ← Finset.sum_mul]
  rw [mul_div_mul_right _ _ (Real.exp_pos c).ne']

theorem lse_shift [Nonempty κ] (o : κ → ℝ) (c : ℝ) : lse (fun k => o k + c) = lse o + c := by
  simp only [lse, Real.exp_add, ← Finset.sum_mul]
  rw [Real.log_mul (sumExp_pos o).ne' (Real.exp_pos c).ne', Real.log_exp]

/-- **The most probable class is the one with the largest output.** -/
theorem softmax_le_iff [Nonempty κ] (o : κ → ℝ) (j k : κ) :
    softmax o j ≤ softmax o k ↔ o j ≤ o k := by
  simp only [softmax]
  rw [div_le_div_iff_of_pos_right (sumExp_pos o), Real.exp_le_exp]

theorem le_lse [Nonempty κ] (o : κ → ℝ) (j : κ) : o j ≤ lse o := by
  rw [lse, Real.le_log_iff_exp_le (sumExp_pos o)]
  exact Finset.single_le_sum (f := fun k => Real.exp (o k)) (fun k _ => (Real.exp_pos _).le)
    (Finset.mem_univ j)

theorem log_softmax [Nonempty κ] (o : κ → ℝ) (j : κ) : Real.log (softmax o j) = o j - lse o := by
  rw [softmax, Real.log_div (Real.exp_pos _).ne' (sumExp_pos o).ne', Real.log_exp, lse]

/-- Cross-entropy of one row with outputs `o` and class indicators (or class
shares) `y`, and its derivative in the outputs. -/
noncomputable def mnLoss (o y : κ → ℝ) : ℝ := lse o - ∑ j, y j * o j
noncomputable def mnDelta (o y : κ → ℝ) (j : κ) : ℝ := softmax o j - y j

/-- The cross-entropy is minus the weighted log-probabilities. -/
theorem mnLoss_eq [Nonempty κ] (o y : κ → ℝ) (hy : ∑ j, y j = 1) :
    mnLoss o y = -∑ j, y j * Real.log (softmax o j) := by
  simp only [mnLoss, log_softmax, mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, hy]
  ring

theorem mnLoss_nonneg [Nonempty κ] (o y : κ → ℝ) (hy0 : ∀ j, 0 ≤ y j) (hy : ∑ j, y j = 1) :
    0 ≤ mnLoss o y := by
  have : mnLoss o y = ∑ j, y j * (lse o - o j) := by
    simp only [mnLoss, mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, hy]; ring
  rw [this]
  exact Finset.sum_nonneg fun j _ => mul_nonneg (hy0 j) (sub_nonneg.mpr (le_lse o j))

/-- Two classes with outputs `0` and `η`: the logistic model. -/
theorem softmax_two (η : ℝ) : softmax ![0, η] 1 = sigmoid η := by
  simp [softmax, sigmoid, Fin.sum_univ_two]

theorem lse_two (η : ℝ) : lse ![0, η] = softplus η := by
  simp [lse, softplus, Fin.sum_univ_two]

end Softmax

/-! ### The logistic loss (one output) -/

/-- Logistic loss of one row: minus the log-likelihood of `y` under
probability `sigmoid o`. -/
noncomputable def binLoss (o y : Fin 1 → ℝ) : ℝ := softplus (o 0) - y 0 * o 0
noncomputable def binDelta (o y : Fin 1 → ℝ) (_ : Fin 1) : ℝ := sigmoid (o 0) - y 0

theorem softplus_nonneg (t : ℝ) : 0 ≤ softplus t :=
  Real.log_nonneg (by have := Real.exp_pos t; linarith)

theorem le_softplus (t : ℝ) : t ≤ softplus t := by
  have h : 0 < 1 + Real.exp t := by have := Real.exp_pos t; linarith
  rw [softplus, Real.le_log_iff_exp_le h]; linarith

theorem binLoss_nonneg (o y : Fin 1 → ℝ) (h0 : 0 ≤ y 0) (h1 : y 0 ≤ 1) : 0 ≤ binLoss o y := by
  unfold binLoss
  rcases le_total (o 0) 0 with ho | ho
  · have := softplus_nonneg (o 0)
    have := mul_nonneg h0 (neg_nonneg.mpr ho)
    linarith
  · have := le_softplus (o 0)
    have := mul_le_mul_of_nonneg_right h1 ho
    linarith

/-- The logistic loss is the two-class cross-entropy. -/
theorem binLoss_eq_mnLoss (o y : Fin 1 → ℝ) :
    binLoss o y = mnLoss ![0, o 0] ![1 - y 0, y 0] := by
  simp [binLoss, mnLoss, lse_two, Fin.sum_univ_two]

end RR.Mlp
