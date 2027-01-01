import RR.Svm.Smo
import RR.Krls.Kernel

/-!
# Support vector classification (two classes)

`K` is the kernel matrix of the training rows (the kernels are those of
`RR/Krls/Kernel.lean`), `y i` is `1` or `-1`, and `C i` is the cost of row `i`
(`cost` times the class weight times the observation weight).

* `svcQ K y`, entries `y i * y j * K i j`: the matrix the solver is given,
  with `p = -1` and `Δ = 0`. `svcQ_psd`: it is positive semidefinite when `K`
  is.
* `coefs y a = a i * y i`: the coefficients the fit stores. `dec K y a ρ`: the
  decision values on the training rows, `K (coefs) + ρ`.
* `Margin`: `y i * dec i ≥ 1` where `a i < C i`, `≤ 1` where `a i > 0`.
  `kkt_iff_margin`: this is the solver's optimality condition.
* `primal K y C β b`: `β' K β / 2 + Σ C i * hinge (y i * ((K β) i + b))`, the
  regularised hinge loss.
* `weak_duality`: minus the solver's objective at any feasible point is at
  most the primal objective at any `(β, b)`.
* `strong_duality`: at a solution the two are equal. `svc_primal_min`: the fit
  `(coefs y a, ρ)` minimises the regularised hinge loss.
* `linPrimal`, `lin_primal_min`: for the linear kernel, the weights
  `w = X' coefs` minimise `|w|² / 2 + Σ C i * hinge (y i * (x i ' w + b))` over
  all weight vectors.
* `decNew`, `decNew_train`, `decNew_support`: the decision value of a new row
  is a sum over the rows with `a i ≠ 0` only.
* `svc_flip`: exchanging the two classes keeps `a` and changes the sign of `ρ`.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Svm

open Finset Matrix
open RR.Krls (PSD symm_dot kmat linKer dot)

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-! ### Definitions -/

/-- The matrix of the classification problem. -/
def svcQ (K : Matrix ι ι F) (y : ι → F) : Matrix ι ι F := fun i j => y i * y j * K i j

/-- The coefficients of the fit, `a i * y i`. -/
def coefs (y a : ι → F) : ι → F := fun i => a i * y i

/-- Decision values on the training rows. -/
def dec (K : Matrix ι ι F) (y a : ι → F) (ρ : F) : ι → F :=
  fun i => (K *ᵥ coefs y a) i + ρ

/-- The margin conditions of a solution. -/
def Margin (K : Matrix ι ι F) (y C a : ι → F) (ρ : F) : Prop :=
  ∀ i, (a i < C i → 1 ≤ y i * dec K y a ρ i) ∧ (0 < a i → y i * dec K y a ρ i ≤ 1)

/-- The hinge loss of a margin `t`. -/
def hinge (t : F) : F := max 0 (1 - t)

/-- The regularised hinge loss. -/
def primal (K : Matrix ι ι F) (y C β : ι → F) (b : F) : F :=
  (β ⬝ᵥ K *ᵥ β) / 2 + ∑ i, C i * hinge (y i * ((K *ᵥ β) i + b))

/-- Decision value of a new row `x`, given the kernel. -/
def decNew (ker : (κ → F) → (κ → F) → F) (X : ι → κ → F) (y a : ι → F) (ρ : F)
    (x : κ → F) : F := ∑ j, coefs y a j * ker x (X j) + ρ

/-! ### The solver's problem in terms of the kernel matrix -/

theorem svcQ_mulVec (K : Matrix ι ι F) (y a : ι → F) (i : ι) :
    (svcQ K y *ᵥ a) i = y i * (K *ᵥ coefs y a) i := by
  unfold svcQ coefs Matrix.mulVec dotProduct
  rw [mul_sum]; exact sum_congr rfl fun j _ => by ring

theorem svcQ_quad (K : Matrix ι ι F) (y a : ι → F) :
    a ⬝ᵥ svcQ K y *ᵥ a = coefs y a ⬝ᵥ K *ᵥ coefs y a := by
  unfold dotProduct
  exact sum_congr rfl fun i _ => by rw [svcQ_mulVec]; unfold coefs; ring

theorem svcQ_symm {K : Matrix ι ι F} (hK : K.IsSymm) (y : ι → F) : (svcQ K y).IsSymm := by
  ext i j
  have : K j i = K i j := by
    have := congrFun (congrFun hK.eq i) j; simpa [Matrix.transpose_apply] using this
  simp only [Matrix.transpose_apply, svcQ, this]; ring

theorem svcQ_psd {K : Matrix ι ι F} (hK : PSD K) (y : ι → F) : PSD (svcQ K y) :=
  ⟨svcQ_symm hK.1 y, fun d => by rw [svcQ_quad]; exact hK.2 _⟩

theorem grad_svc (K : Matrix ι ι F) (y a : ι → F) (ρ : F) (i : ι) :
    grad (svcQ K y) (fun _ => -1) a i + ρ * y i = y i * dec K y a ρ i - 1 := by
  unfold grad dec; rw [svcQ_mulVec]; ring

/-- The solver's optimality conditions are the margin conditions. -/
theorem kkt_iff_margin (K : Matrix ι ι F) (y C a : ι → F) (ρ : F) :
    KKT (svcQ K y) (fun _ => -1) y C a ρ ↔ Margin K y C a ρ := by
  unfold KKT Margin
  refine forall_congr' fun i => ?_
  rw [grad_svc]
  constructor
  · rintro ⟨h1, h2⟩; exact ⟨fun h => by linarith [h1 h], fun h => by linarith [h2 h]⟩
  · rintro ⟨h1, h2⟩; exact ⟨fun h => by linarith [h1 h], fun h => by linarith [h2 h]⟩

theorem dual_svc (K : Matrix ι ι F) (y a : ι → F) :
    dual (svcQ K y) (fun _ => -1) a = (coefs y a ⬝ᵥ K *ᵥ coefs y a) / 2 - ∑ i, a i := by
  unfold dual; rw [svcQ_quad]
  have : (fun _ : ι => (-1 : F)) ⬝ᵥ a = -∑ i, a i := by
    unfold dotProduct; rw [← sum_neg_distrib]; exact sum_congr rfl fun i _ => by ring
  rw [this]; ring

/-! ### Duality -/

theorem hinge_nonneg (t : F) : 0 ≤ hinge t := le_max_left _ _

theorem hinge_ge (t : F) : 1 - t ≤ hinge t := le_max_right _ _

theorem quad_sub {K : Matrix ι ι F} (hK : K.IsSymm) (β γ : ι → F) :
    (β - γ) ⬝ᵥ K *ᵥ (β - γ) = β ⬝ᵥ K *ᵥ β - 2 * (γ ⬝ᵥ K *ᵥ β) + γ ⬝ᵥ K *ᵥ γ := by
  rw [Matrix.mulVec_sub, dotProduct_sub, sub_dotProduct, sub_dotProduct, symm_dot hK β γ]
  ring

/-- **Weak duality.** Minus the solver's objective at a feasible point never
exceeds the regularised hinge loss of any `(β, b)`. -/
theorem weak_duality {K : Matrix ι ι F} (hK : PSD K) {y C a : ι → F}
    (ha : Feas y C 0 a) (β : ι → F) (b : F) :
    -dual (svcQ K y) (fun _ => -1) a ≤ primal K y C β b := by
  rw [dual_svc]; unfold primal
  set γ := coefs y a with hγ
  have hterm : ∀ i, a i * (1 - y i * ((K *ᵥ β) i + b))
      ≤ C i * hinge (y i * ((K *ᵥ β) i + b)) := by
    intro i
    obtain ⟨h0, hC⟩ := ha.1 i
    have h1 := hinge_nonneg (y i * ((K *ᵥ β) i + b))
    have h2 := hinge_ge (y i * ((K *ᵥ β) i + b))
    nlinarith
  have hsum := sum_le_sum fun i (_ : i ∈ univ) => hterm i
  have hexp : ∑ i, a i * (1 - y i * ((K *ᵥ β) i + b))
      = ∑ i, a i - γ ⬝ᵥ K *ᵥ β - b * (y ⬝ᵥ a) := by
    unfold dotProduct
    rw [mul_sum, ← sum_sub_distrib, ← sum_sub_distrib]
    exact sum_congr rfl fun i _ => by rw [hγ]; unfold coefs; ring
  rw [hexp, ha.2] at hsum
  have hq := hK.2 (β - γ)
  rw [quad_sub hK.1] at hq
  linarith

/-- **Strong duality.** At a solution the regularised hinge loss of the fit
equals minus the solver's objective. -/
theorem strong_duality {K : Matrix ι ι F} {y C a : ι → F} {ρ : F}
    (ha : Feas y C 0 a) (hm : Margin K y C a ρ) :
    primal K y C (coefs y a) ρ = -dual (svcQ K y) (fun _ => -1) a := by
  rw [dual_svc]; unfold primal
  have hterm : ∀ i, C i * hinge (y i * ((K *ᵥ coefs y a) i + ρ))
      = a i * (1 - y i * ((K *ᵥ coefs y a) i + ρ)) := by
    intro i
    obtain ⟨h0, hC⟩ := ha.1 i
    have hd : dec K y a ρ i = (K *ᵥ coefs y a) i + ρ := rfl
    obtain ⟨m1, m2⟩ := hm i
    rw [hd] at m1 m2
    rcases h0.eq_or_lt with hz | hpos
    · rw [← hz, zero_mul]
      rcases hC.eq_or_lt with hCz | hCpos
      · rw [← hCz, ← hz, zero_mul]
      · have := m1 hCpos
        have : hinge (y i * ((K *ᵥ coefs y a) i + ρ)) = 0 := by
          unfold hinge; exact max_eq_left (by linarith)
        rw [this, mul_zero]
    · have h1 := m2 hpos
      have hh : hinge (y i * ((K *ᵥ coefs y a) i + ρ))
          = 1 - y i * ((K *ᵥ coefs y a) i + ρ) := by
        unfold hinge; exact max_eq_right (by linarith)
      rw [hh]
      rcases hC.eq_or_lt with hCe | hClt
      · rw [hCe]
      · have h2 := m1 hClt
        have : 1 - y i * ((K *ᵥ coefs y a) i + ρ) = 0 := by linarith
        rw [this, mul_zero, mul_zero]
  rw [sum_congr rfl fun i _ => hterm i]
  have hexp : ∑ i, a i * (1 - y i * ((K *ᵥ coefs y a) i + ρ))
      = ∑ i, a i - coefs y a ⬝ᵥ K *ᵥ coefs y a - ρ * (y ⬝ᵥ a) := by
    unfold dotProduct
    rw [mul_sum, ← sum_sub_distrib, ← sum_sub_distrib]
    exact sum_congr rfl fun i _ => by unfold coefs; ring
  rw [hexp, ha.2]; ring

/-- **The fit minimises the regularised hinge loss.** -/
theorem svc_primal_min {K : Matrix ι ι F} (hK : PSD K) {y C a : ι → F} {ρ : F}
    (ha : Feas y C 0 a) (hm : Margin K y C a ρ) (β : ι → F) (b : F) :
    primal K y C (coefs y a) ρ ≤ primal K y C β b := by
  rw [strong_duality ha hm]; exact weak_duality hK ha β b

/-- The gap between the primal and the dual objective bounds how far each is
from its optimum: the check the tests make on every fit. -/
theorem gap_bounds {K : Matrix ι ι F} (hK : PSD K) {y C a a' : ι → F}
    (ha : Feas y C 0 a) (ha' : Feas y C 0 a') (β : ι → F) (b : F) :
    dual (svcQ K y) (fun _ => -1) a - dual (svcQ K y) (fun _ => -1) a'
      ≤ primal K y C β b + dual (svcQ K y) (fun _ => -1) a := by
  linarith [weak_duality hK ha' β b]

/-! ### Linear kernel: the weight vector -/

/-- `|w|² / 2 + Σ C i * hinge (y i * (x i ' w + b))`. -/
def linPrimal (X : ι → κ → F) (y C : ι → F) (w : κ → F) (b : F) : F :=
  (∑ k, w k ^ 2) / 2 + ∑ i, C i * hinge (y i * (dot (X i) w + b))

/-- The weight vector of a linear fit, `Σ i, coefs i * x i`. -/
def linW (X : ι → κ → F) (y a : ι → F) : κ → F := fun k => ∑ i, coefs y a i * X i k

theorem lin_dec (X : ι → κ → F) (y a : ι → F) (i : ι) :
    (kmat linKer X *ᵥ coefs y a) i = dot (X i) (linW X y a) := by
  unfold kmat linKer dot linW Matrix.mulVec dotProduct
  simp only [Matrix.of_apply, sum_mul, mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun k _ => sum_congr rfl fun j _ => by ring

theorem lin_quad (X : ι → κ → F) (y a : ι → F) :
    coefs y a ⬝ᵥ kmat linKer X *ᵥ coefs y a = ∑ k, linW X y a k ^ 2 := by
  unfold dotProduct
  simp only [lin_dec]
  unfold dot
  simp only [mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun k _ => ?_
  trans (∑ i, coefs y a i * X i k) * linW X y a k
  · rw [sum_mul]; exact sum_congr rfl fun i _ => by ring
  · rw [pow_two]; rfl

/-- For the linear kernel the weights of the fit minimise the usual
soft-margin objective over every weight vector and intercept. -/
theorem lin_primal_min (X : ι → κ → F) {y C a : ι → F} {ρ : F}
    (ha : Feas y C 0 a) (hm : Margin (kmat linKer X) y C a ρ) (w : κ → F) (b : F) :
    linPrimal X y C (linW X y a) ρ ≤ linPrimal X y C w b := by
  have hs : linPrimal X y C (linW X y a) ρ = primal (kmat linKer X) y C (coefs y a) ρ := by
    unfold linPrimal primal
    rw [lin_quad]; simp only [lin_dec]
  rw [hs, strong_duality ha hm, dual_svc, lin_quad]
  unfold linPrimal
  set v := linW X y a with hv
  have hterm : ∀ i, a i * (1 - y i * (dot (X i) w + b))
      ≤ C i * hinge (y i * (dot (X i) w + b)) := by
    intro i
    obtain ⟨h0, hC⟩ := ha.1 i
    have h1 := hinge_nonneg (y i * (dot (X i) w + b))
    have h2 := hinge_ge (y i * (dot (X i) w + b))
    nlinarith
  have hsum := sum_le_sum fun i (_ : i ∈ univ) => hterm i
  have hexp : ∑ i, a i * (1 - y i * (dot (X i) w + b))
      = ∑ i, a i - ∑ k, v k * w k - b * (y ⬝ᵥ a) := by
    have h1 : ∑ k, v k * w k = ∑ i, coefs y a i * dot (X i) w := by
      rw [hv]; unfold linW dot
      simp only [sum_mul, mul_sum]
      rw [sum_comm]
      exact sum_congr rfl fun i _ => sum_congr rfl fun k _ => by ring
    rw [h1]
    unfold dotProduct
    rw [mul_sum, ← sum_sub_distrib, ← sum_sub_distrib]
    exact sum_congr rfl fun i _ => by unfold coefs; ring
  rw [hexp, ha.2] at hsum
  have hsq : 0 ≤ ∑ k, (w k - v k) ^ 2 := sum_nonneg fun k _ => sq_nonneg _
  have hsq' : ∑ k, (w k - v k) ^ 2 = ∑ k, w k ^ 2 - 2 * ∑ k, v k * w k + ∑ k, v k ^ 2 := by
    rw [mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    exact sum_congr rfl fun k _ => by ring
  linarith

/-! ### Prediction -/

/-- On a training row the decision value of `decNew` is that of `dec`, when
the kernel is symmetric. -/
theorem decNew_train {ker : (κ → F) → (κ → F) → F} (hs : ∀ u v, ker u v = ker v u)
    (X : ι → κ → F) (y a : ι → F) (ρ : F) (i : ι) :
    decNew ker X y a ρ (X i) = dec (kmat ker X) y a ρ i := by
  unfold decNew dec kmat Matrix.mulVec dotProduct
  simp only [Matrix.of_apply]
  congr 1
  exact sum_congr rfl fun j _ => by ring

/-- Only rows with `a j ≠ 0`, the support vectors, enter a decision value. -/
theorem decNew_support [DecidableEq ι] (ker : (κ → F) → (κ → F) → F) (X : ι → κ → F)
    (y a : ι → F) (ρ : F) (x : κ → F) :
    decNew ker X y a ρ x = ∑ j ∈ univ.filter (fun j => a j ≠ 0), coefs y a j * ker x (X j) + ρ := by
  unfold decNew
  congr 1
  rw [sum_filter]
  refine sum_congr rfl fun j _ => ?_
  by_cases h : a j = 0
  · simp [h, coefs]
  · simp [h]

/-! ### Exchanging the classes -/

theorem svcQ_neg (K : Matrix ι ι F) (y : ι → F) : svcQ K (-y) = svcQ K y := by
  ext i j; simp [svcQ]

/-- With the two classes exchanged the same `a` is a solution, with the sign
of `ρ` changed: decision values change sign. -/
theorem svc_flip {K : Matrix ι ι F} {y C a : ι → F} {ρ : F} (hm : Margin K y C a ρ) :
    Margin K (-y) C a (-ρ) := by
  intro i
  have hd : dec K (-y) a (-ρ) i = -dec K y a ρ i := by
    unfold dec
    have : coefs (-y) a = -coefs y a := by funext j; simp [coefs]
    rw [this, Matrix.mulVec_neg]; simp; ring
  rw [hd]
  have : (-y) i * -dec K y a ρ i = y i * dec K y a ρ i := by simp
  rw [this]; exact hm i

theorem feas_flip {y C a : ι → F} (ha : Feas y C 0 a) : Feas (-y) C 0 a :=
  ⟨ha.1, by rw [neg_dotProduct, ha.2, neg_zero]⟩

end RR.Svm
