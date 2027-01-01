import RR.Mlp.Loss
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp

/-!
# Back-propagation computes the gradient

The main result is `hasDerivAt_obj`: for the objective `obj` of `RR/Mlp/Net.lean`,
any network `N` and any direction `D` (a network of the same shape),

    d/dt obj (N + t D) at t = 0   =   ⟨grad N, D⟩,

where `grad` is what the code accumulates with its backward pass. So `grad N`
is the gradient of the objective: every entry is the partial derivative with
respect to the corresponding weight or bias (take `D` with a single one).

It needs two things. The loss must have the derivative the code uses
(`LossDeriv`), proved here for the three losses (`lossDeriv_sq`,
`lossDeriv_bin`, `lossDeriv_mn`). And the activation must have the derivative
the code uses at every pre-activation that occurs (`Smooth`): always true for
`tanh`, the logistic function and the identity (`smooth_of_forall` with
`hasDerivAt_tanh`, `hasDerivAt_sigmoid`), and true for the ReLU when no hidden
unit is exactly at zero for any row (`smooth_relu`). At a kink the ReLU has no
derivative; the code then uses `0`, which is one of its one-sided derivatives.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Mlp

open Finset
open RR.Enet (sigmoid softplus)

variable {n m h : ℕ} {hs : List ℕ}

/-! ### Activations -/

theorem hasDerivAt_relu {x : ℝ} (hx : x ≠ 0) : HasDerivAt relu (relu' x) x := by
  rcases lt_or_gt_of_ne hx with h | h
  · have : relu' x = 0 := by simp [relu', not_lt.mpr h.le]
    rw [this]
    refine (hasDerivAt_const x (0 : ℝ)).congr_of_eventuallyEq ?_
    filter_upwards [eventually_lt_nhds h] with z hz
    simp [relu, hz.le]
  · have : relu' x = 1 := by simp [relu', h]
    rw [this]
    refine (hasDerivAt_id' x).congr_of_eventuallyEq ?_
    filter_upwards [eventually_gt_nhds h] with z hz
    simp [relu, hz.le]

/-- The derivative of `tanh` as the code computes it from the activation:
`1 - tanh² x`. -/
theorem hasDerivAt_tanh (x : ℝ) : HasDerivAt Real.tanh (1 - Real.tanh x ^ 2) x := by
  have hc : Real.cosh x ≠ 0 := (Real.cosh_pos x).ne'
  have h := (Real.hasDerivAt_sinh x).div (Real.hasDerivAt_cosh x) hc
  have hf : Real.tanh = fun y => Real.sinh y / Real.cosh y := by
    funext y; exact Real.tanh_eq_sinh_div_cosh y
  rw [hf]
  convert h using 1
  show 1 - (Real.sinh x / Real.cosh x) ^ 2 = _
  first | (field_simp; ring) | field_simp

/-- The derivative of the logistic function from the activation:
`s (1 - s)`. -/
theorem hasDerivAt_sigmoid (x : ℝ) : HasDerivAt sigmoid (sigmoid x * (1 - sigmoid x)) x := by
  have hp : (1 + Real.exp x) ≠ 0 := by have := Real.exp_pos x; linarith
  have h := (Real.hasDerivAt_exp x).div ((Real.hasDerivAt_exp x).const_add 1) hp
  have hf : sigmoid = fun y => Real.exp y / (1 + Real.exp y) := rfl
  rw [hf]
  convert h using 1
  first | (field_simp; ring) | field_simp

theorem hasDerivAt_softplus (x : ℝ) : HasDerivAt softplus (sigmoid x) x := by
  have hp : (1 + Real.exp x) ≠ 0 := by have := Real.exp_pos x; linarith
  exact ((Real.hasDerivAt_exp x).const_add 1).log hp

/-- The activation has derivative `σ'` at every hidden pre-activation of the
network for the input `a`. -/
def Smooth (σ σ' : ℝ → ℝ) : {m : ℕ} → {hs : List ℕ} → Net ℝ n m hs → (Fin m → ℝ) → Prop
  | _, _, .out _, _ => True
  | _, _, .cons L N, a =>
      (∀ j, HasDerivAt σ (σ' (L.lin a j)) (L.lin a j)) ∧ Smooth σ σ' N (fun j => σ (L.lin a j))

theorem smooth_of_forall {σ σ' : ℝ → ℝ} (hσ : ∀ x, HasDerivAt σ (σ' x) x) (N : Net ℝ n m hs)
    (a : Fin m → ℝ) : Smooth σ σ' N a := by
  induction N with
  | out L => trivial
  | cons L N ih => exact ⟨fun j => hσ _, ih _⟩

theorem smooth_relu (N : Net ℝ n m hs) (a : Fin m → ℝ) (hk : NoKink N a) :
    Smooth relu relu' N a := by
  induction N with
  | out L => trivial
  | cons L N ih => exact ⟨fun j => hasDerivAt_relu (hk.1 j), ih _ hk.2⟩

/-! ### The forward pass -/

theorem Layer.hasDerivAt_lin (L D : Layer ℝ m h) (a : ℝ → Fin m → ℝ) (da : Fin m → ℝ)
    (ha : ∀ k, HasDerivAt (fun t => a t k) (da k) 0) (j : Fin h) :
    HasDerivAt (fun t => (L.line D t).lin (a t) j) (L.dlin D (a 0) da j) 0 := by
  have h1 : HasDerivAt (fun t : ℝ => L.b j + t * D.b j) (D.b j) 0 := by
    have := ((hasDerivAt_id' (0 : ℝ)).mul_const (D.b j)).const_add (L.b j)
    exact this.congr_deriv (by simp)
  have h2 : ∀ k ∈ (univ : Finset (Fin m)),
      HasDerivAt (fun t => (L.W j k + t * D.W j k) * a t k)
        (D.W j k * a 0 k + L.W j k * da k) 0 := by
    intro k _
    have := (((hasDerivAt_id' (0 : ℝ)).mul_const (D.W j k)).const_add (L.W j k)).mul (ha k)
    exact this.congr_deriv (by simp)
  have h3 := h1.add (HasDerivAt.fun_sum h2)
  refine h3.congr_deriv ?_
  simp only [Layer.dlin, Finset.sum_add_distrib]
  ring

/-- **The forward-mode derivative is the derivative**: when the parameters
move along `D` and the input along a differentiable path, each output has
derivative `tan`. -/
theorem hasDerivAt_eval {σ σ' : ℝ → ℝ} (N D : Net ℝ n m hs) (a : ℝ → Fin m → ℝ)
    (da : Fin m → ℝ) (ha : ∀ k, HasDerivAt (fun t => a t k) (da k) 0)
    (hsm : Smooth σ σ' N (a 0)) (j : Fin n) :
    HasDerivAt (fun t => eval σ (line N D t) (a t) j) (tan σ σ' N D (a 0) da j) 0 := by
  induction N with
  | out L =>
    cases D with
    | out D => exact Layer.hasDerivAt_lin L D a da ha j
  | cons L N ih =>
    cases D with
    | cons D E =>
      obtain ⟨h1, h2⟩ := hsm
      have ha' : ∀ i, HasDerivAt (fun t => σ ((L.line D t).lin (a t) i))
          (σ' (L.lin (a 0) i) * L.dlin D (a 0) da i) 0 := by
        intro i
        have hz := Layer.hasDerivAt_lin L D a da ha i
        have h3 : HasDerivAt σ (σ' (L.lin (a 0) i))
            ((fun t => (L.line D t).lin (a t) i) 0) := by
          simpa using h1 i
        exact HasDerivAt.comp (0 : ℝ) h3 hz
      have h4 := ih E (fun t i => σ ((L.line D t).lin (a t) i)) _ ha' (by simpa using h2)
      simp only [Layer.line_zero] at h4
      exact h4

/-! ### The penalty -/

theorem Layer.hasDerivAt_dotW (L D : Layer ℝ m h) :
    HasDerivAt (fun t => (L.line D t).dotW (L.line D t)) (2 * L.dotW D) 0 := by
  have h1 : ∀ j ∈ (univ : Finset (Fin h)), ∀ k ∈ (univ : Finset (Fin m)),
      HasDerivAt (fun t : ℝ => (L.W j k + t * D.W j k) * (L.W j k + t * D.W j k))
        (2 * (L.W j k * D.W j k)) 0 := by
    intro j _ k _
    have h := ((hasDerivAt_id' (0 : ℝ)).mul_const (D.W j k)).const_add (L.W j k)
    exact (h.mul h).congr_deriv (by simp; ring)
  have h2 := HasDerivAt.fun_sum fun j hj => HasDerivAt.fun_sum (h1 j hj)
  refine h2.congr_deriv ?_
  simp only [Layer.dotW, Finset.mul_sum]

theorem hasDerivAt_sqW (N D : Net ℝ n m hs) :
    HasDerivAt (fun t => sqW (line N D t)) (2 * dotW N D) 0 := by
  induction N with
  | out L =>
    cases D with
    | out D => exact Layer.hasDerivAt_dotW L D
  | cons L N ih =>
    cases D with
    | cons D E =>
      have := (Layer.hasDerivAt_dotW L D).add (ih E)
      refine this.congr_deriv ?_
      simp only [dotW]; ring

/-! ### The losses -/

/-- `dℓ` is the derivative of the loss `ℓ` with respect to the output: along
any differentiable path of outputs. -/
def LossDeriv (ℓ : (Fin n → ℝ) → (Fin n → ℝ) → ℝ)
    (dℓ : (Fin n → ℝ) → (Fin n → ℝ) → Fin n → ℝ) : Prop :=
  ∀ (y : Fin n → ℝ) (p : ℝ → Fin n → ℝ) (dp : Fin n → ℝ),
    (∀ j, HasDerivAt (fun t => p t j) (dp j) 0) →
    HasDerivAt (fun t => ℓ (p t) y) (∑ j, dℓ (p 0) y j * dp j) 0

theorem lossDeriv_sq : LossDeriv (n := n) sqLoss sqDelta := by
  intro y p dp hp
  have h1 : ∀ j ∈ (univ : Finset (Fin n)),
      HasDerivAt (fun t => (p t j - y j) ^ 2 / 2) (sqDelta (p 0) y j * dp j) 0 := by
    intro j _
    have h := (hp j).sub_const (y j)
    have h2 := (h.mul h).div_const 2
    have hf : (fun t => (p t j - y j) ^ 2 / 2) = fun t => (p t j - y j) * (p t j - y j) / 2 := by
      funext t; ring
    rw [hf]
    exact h2.congr_deriv (by simp only [sqDelta]; ring)
  exact HasDerivAt.fun_sum h1

theorem lossDeriv_bin : LossDeriv binLoss binDelta := by
  intro y p dp hp
  have hpos : (1 + Real.exp (p 0 0)) ≠ 0 := by have := Real.exp_pos (p 0 0); linarith
  have h1 : HasDerivAt (fun t => softplus (p t 0)) (sigmoid (p 0 0) * dp 0) 0 := by
    show HasDerivAt (fun t => Real.log (1 + Real.exp (p t 0))) _ 0
    refine (((hp 0).exp.const_add 1).log hpos).congr_deriv ?_
    simp only [sigmoid]; ring
  have h2 := h1.sub ((hp 0).const_mul (y 0))
  refine h2.congr_deriv ?_
  simp only [binDelta, Fin.sum_univ_one]; ring

theorem lossDeriv_mn [NeZero n] : LossDeriv (n := n) mnLoss mnDelta := by
  intro y p dp hp
  have hpos : (∑ k, Real.exp (p 0 k)) ≠ 0 := (sumExp_pos (p 0)).ne'
  have h1 : HasDerivAt (fun t => ∑ k, Real.exp (p t k)) (∑ k, Real.exp (p 0 k) * dp k) 0 :=
    HasDerivAt.fun_sum fun k _ => (hp k).exp
  have h2 : HasDerivAt (fun t => lse (p t)) ((∑ k, Real.exp (p 0 k) * dp k) / ∑ k, Real.exp (p 0 k)) 0 :=
    h1.log hpos
  have h3 : HasDerivAt (fun t => ∑ j, y j * p t j) (∑ j, y j * dp j) 0 :=
    HasDerivAt.fun_sum fun j _ => (hp j).const_mul (y j)
  refine (h2.sub h3).congr_deriv ?_
  simp only [mnDelta, softmax, sub_mul, Finset.sum_sub_distrib, Finset.sum_div, div_mul_eq_mul_div]

/-! ### The objective -/

/-- **The backward pass returns the gradient of the objective.** -/
theorem hasDerivAt_obj {ι : Type*} [Fintype ι] {σ σ' : ℝ → ℝ}
    {ℓ : (Fin n → ℝ) → (Fin n → ℝ) → ℝ} {dℓ : (Fin n → ℝ) → (Fin n → ℝ) → Fin n → ℝ}
    (hℓ : LossDeriv ℓ dℓ) (α : ℝ) (w : ι → ℝ) (x : ι → Fin m → ℝ) (y : ι → Fin n → ℝ)
    (N D : Net ℝ n m hs) (hsm : ∀ i, Smooth σ σ' N (x i)) :
    HasDerivAt (fun t => obj σ ℓ α w x y (line N D t))
      (dot (grad σ σ' dℓ α w x y N) D) 0 := by
  rw [dot_grad]
  have h1 : ∀ i ∈ (univ : Finset ι),
      HasDerivAt (fun t => w i * ℓ (eval σ (line N D t) (x i)) (y i))
        (w i * ∑ j, dℓ (eval σ N (x i)) (y i) j * tan σ σ' N D (x i) 0 j) 0 := by
    intro i _
    have he := fun j => hasDerivAt_eval (σ := σ) (σ' := σ') N D (fun _ => x i) 0
      (fun k => hasDerivAt_const (0 : ℝ) (x i k)) (hsm i) j
    have h := hℓ (y i) (fun t => eval σ (line N D t) (x i)) _ he
    simp only [line_zero] at h
    exact h.const_mul (w i)
  have h2 := (hasDerivAt_sqW N D).const_mul (α / 2)
  have h3 := ((HasDerivAt.fun_sum h1).add h2).div_const (∑ i, w i)
  refine h3.congr_deriv ?_
  ring

/-- The same for the three models `mlp()` fits, with the ReLU. -/
theorem hasDerivAt_obj_relu_sq {ι : Type*} [Fintype ι] (α : ℝ) (w : ι → ℝ) (x : ι → Fin m → ℝ)
    (y : ι → Fin n → ℝ) (N D : Net ℝ n m hs) (hk : ∀ i, NoKink N (x i)) :
    HasDerivAt (fun t => obj relu sqLoss α w x y (line N D t))
      (dot (grad relu relu' sqDelta α w x y N) D) 0 :=
  hasDerivAt_obj lossDeriv_sq α w x y N D fun i => smooth_relu N (x i) (hk i)

theorem hasDerivAt_obj_relu_bin {ι : Type*} [Fintype ι] (α : ℝ) (w : ι → ℝ) (x : ι → Fin m → ℝ)
    (y : ι → Fin 1 → ℝ) (N D : Net ℝ 1 m hs) (hk : ∀ i, NoKink N (x i)) :
    HasDerivAt (fun t => obj relu binLoss α w x y (line N D t))
      (dot (grad relu relu' binDelta α w x y N) D) 0 :=
  hasDerivAt_obj lossDeriv_bin α w x y N D fun i => smooth_relu N (x i) (hk i)

theorem hasDerivAt_obj_relu_mn {ι : Type*} [Fintype ι] [NeZero n] (α : ℝ) (w : ι → ℝ)
    (x : ι → Fin m → ℝ) (y : ι → Fin n → ℝ) (N D : Net ℝ n m hs) (hk : ∀ i, NoKink N (x i)) :
    HasDerivAt (fun t => obj relu mnLoss α w x y (line N D t))
      (dot (grad relu relu' mnDelta α w x y N) D) 0 :=
  hasDerivAt_obj lossDeriv_mn α w x y N D fun i => smooth_relu N (x i) (hk i)

end RR.Mlp
