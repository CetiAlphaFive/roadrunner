import RR.Logreg.Basic
import RR.Ols.Invariance

/-!
# Logistic regression: what the fit does not depend on, and separation

Invariances of minus the log-likelihood `nll` and of its minimisers:

* `nll_rowEquiv`: the order of the rows;
* `nll_fiber`, `isMLE_fiber`: repeated rows are summed weights (how
  `logreg_boot_cpp` treats a bootstrap resample);
* `isMLE_reparam`, `isMLE_colScale`, `isMLE_colPerm`: an invertible linear
  change of the columns (rescaling, reordering, centring on the intercept)
  changes the coefficients by the inverse map and leaves the fitted
  probabilities alone;
* `nll_weightScale`, `isMLE_weightScale`: multiplying all weights by a
  positive constant multiplies the deviance and leaves the fit alone;
* `nll_swap`, `isMLE_swap`, `prob_neg`: exchanging the two classes changes the
  sign of every coefficient.

Separation:

* `nll_add_lt`, `not_isMLE_of_quasiSep`: if some direction `d` has
  `x i · d ≥ 0` for every row with `y = 1`, `≤ 0` for every row with `y = 0`
  and is strict for at least one row, then adding `d` to any `β` lowers the
  deviance, so no maximum-likelihood estimate exists;
* `nll_pos`, `exists_nll_lt_of_completeSep`: under complete separation the
  deviance is positive everywhere and can be made smaller than any positive
  number.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Logreg

open Finset Matrix
open RR.Ols (fit fit_add fit_smul)
open RR.Enet (sigmoid softplus nll prob gradL)

variable {ι κ ι' κ' : Type*} [Fintype ι] [Fintype κ] [Fintype ι'] [Fintype κ']

/-! ### Rows -/

/-- Reordering the rows does not change the loss. -/
theorem nll_rowEquiv (e : ι' ≃ ι) (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ) (β : κ → ℝ) :
    nll (fun i => w (e i)) (fun i => X (e i)) (fun i => y (e i)) β = nll w X y β :=
  Equiv.sum_comp e (fun i => w i * (softplus (fit X β i) - y i * fit X β i))

/-- A data set whose rows are rows of another one (`f` says which), with
weights `w'`, has the same loss as the other data set with each row weighted
by the total weight of its copies. -/
theorem nll_fiber [DecidableEq ι] (f : ι' → ι) (w' : ι' → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ)
    (β : κ → ℝ) :
    nll w' (fun i' => X (f i')) (fun i' => y (f i')) β
      = nll (fun i => ∑ i' ∈ univ.filter (fun i' => f i' = i), w' i') X y β := by
  unfold nll
  rw [← Finset.sum_fiberwise univ f]
  refine sum_congr rfl fun i _ => ?_
  rw [sum_mul]
  refine sum_congr rfl fun i' hi' => ?_
  have hi : f i' = i := (mem_filter.mp hi').2
  have : fit (fun i' => X (f i')) β i' = fit X β i := by rw [← hi]; rfl
  simp only [this, hi]

/-- Repeated rows and summed weights give the same estimates. -/
theorem isMLE_fiber [DecidableEq ι] (f : ι' → ι) (w' : ι' → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ)
    (β : κ → ℝ) :
    IsMLE w' (fun i' => X (f i')) (fun i' => y (f i')) β
      ↔ IsMLE (fun i => ∑ i' ∈ univ.filter (fun i' => f i' = i), w' i') X y β := by
  unfold IsMLE
  simp only [nll_fiber]

/-! ### Columns -/

/-- If the linear predictors of design `X'` are those of `X` after a
surjective change `T` of the coefficients, the estimates correspond. -/
theorem isMLE_congr {X : ι → κ → ℝ} {X' : ι → κ' → ℝ} (T : (κ' → ℝ) → (κ → ℝ))
    (hT : Function.Surjective T) (h : ∀ β i, fit X' β i = fit X (T β) i)
    (w y : ι → ℝ) (β : κ' → ℝ) : IsMLE w X' y β ↔ IsMLE w X y (T β) := by
  have e : ∀ b, nll w X' y b = nll w X y (T b) := by
    intro b; unfold nll; simp only [h]
  constructor
  · intro hm b
    obtain ⟨b', rfl⟩ := hT b
    rw [← e, ← e]; exact hm b'
  · intro hm b
    rw [e, e]; exact hm (T b)

/-- **Invertible linear change of the columns.** `β` is an estimate for the
design `X M` exactly when `M β` is one for `X`; the linear predictors agree. -/
theorem isMLE_reparam [DecidableEq κ] [DecidableEq κ'] (M : Matrix κ κ' ℝ)
    (N : Matrix κ' κ ℝ) (hMN : M * N = 1) (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ)
    (β : κ' → ℝ) :
    IsMLE w (fun i j => ∑ k, X i k * M k j) y β ↔ IsMLE w X y (M *ᵥ β) := by
  refine isMLE_congr (fun b => M *ᵥ b) (fun b => ⟨N *ᵥ b, ?_⟩) (fun b i => ?_) w y β
  · show M *ᵥ (N *ᵥ b) = b
    rw [Matrix.mulVec_mulVec, hMN, Matrix.one_mulVec]
  · unfold fit
    simp only [Matrix.mulVec, dotProduct, sum_mul, mul_sum]
    rw [sum_comm]
    exact sum_congr rfl fun k _ => sum_congr rfl fun j _ => by ring

/-- Multiplying column `j` by `c j ≠ 0` divides its coefficient by `c j`. -/
theorem isMLE_colScale {c : κ → ℝ} (hc : ∀ j, c j ≠ 0) (w : ι → ℝ) (X : ι → κ → ℝ)
    (y : ι → ℝ) (β : κ → ℝ) :
    IsMLE w (fun i j => X i j * c j) y β ↔ IsMLE w X y (fun j => c j * β j) := by
  refine isMLE_congr (fun b j => c j * b j) (fun b => ⟨fun j => b j / c j, ?_⟩)
    (fun b i => RR.Ols.fit_colScale X c b i) w y β
  funext j
  show c j * (b j / c j) = b j
  field_simp [hc j]

/-- Reordering the columns reorders the coefficients. -/
theorem isMLE_colPerm (σ : κ' ≃ κ) (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ) (β : κ → ℝ) :
    IsMLE w (fun i j => X i (σ j)) y (fun j => β (σ j)) ↔ IsMLE w X y β := by
  have h := isMLE_congr (X := X) (X' := fun i j => X i (σ j)) (fun b j => b (σ.symm j))
    (fun b => ⟨fun j => b (σ j), by funext j; simp⟩)
    (fun b i => by
      have := RR.Ols.fit_colPerm σ X (fun j => b (σ.symm j)) i
      simpa using this) w y (fun j => β (σ j))
  simpa using h

/-! ### Weights -/

theorem nll_weightScale (c : ℝ) (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ) (β : κ → ℝ) :
    nll (fun i => c * w i) X y β = c * nll w X y β := by
  unfold nll; rw [mul_sum]; exact sum_congr rfl fun i _ => by ring

/-- Multiplying every weight by the same positive constant does not change
the estimate. -/
theorem isMLE_weightScale {c : ℝ} (hc : 0 < c) (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ)
    (β : κ → ℝ) : IsMLE (fun i => c * w i) X y β ↔ IsMLE w X y β := by
  unfold IsMLE
  simp only [nll_weightScale]
  exact forall_congr' fun b => mul_le_mul_iff_right₀ hc

/-! ### Exchanging the classes -/

theorem softplus_neg (t : ℝ) : softplus (-t) = softplus t - t := by
  unfold softplus
  have h : 1 + Real.exp (-t) = (1 + Real.exp t) / Real.exp t := by
    rw [Real.exp_neg]; field_simp; ring
  rw [h, Real.log_div (by positivity) (Real.exp_pos t).ne', Real.log_exp]

theorem fit_neg (X : ι → κ → ℝ) (β : κ → ℝ) (i : ι) : fit X (-β) i = - fit X β i := by
  unfold fit; simp

/-- With the classes exchanged and all coefficients negated the loss is the
same. -/
theorem nll_swap (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ) (β : κ → ℝ) :
    nll w X (fun i => 1 - y i) (-β) = nll w X y β := by
  unfold nll
  refine sum_congr rfl fun i _ => ?_
  rw [fit_neg, softplus_neg]; ring

/-- **Exchanging the two classes changes the sign of the coefficients.** -/
theorem isMLE_swap (w : ι → ℝ) (X : ι → κ → ℝ) (y : ι → ℝ) (β : κ → ℝ) :
    IsMLE w X (fun i => 1 - y i) (-β) ↔ IsMLE w X y β := by
  constructor
  · intro h b
    have := h (-b)
    rwa [nll_swap, nll_swap] at this
  · intro h b
    have e : nll w X (fun i => 1 - y i) b = nll w X y (-b) := by
      rw [← nll_swap w X y (-b), neg_neg]
    rw [nll_swap, e]
    exact h (-b)

/-- ... and turns every fitted probability `μ` into `1 - μ`. -/
theorem prob_neg (X : ι → κ → ℝ) (β : κ → ℝ) (i : ι) : prob X (-β) i = 1 - prob X β i := by
  unfold prob
  rw [fit_neg, one_sub_sigmoid]
  unfold sigmoid
  rw [Real.exp_neg]
  have := Real.exp_pos (fit X β i)
  field_simp
  ring

/-! ### Separation -/

theorem softplus_strictMono : StrictMono softplus := by
  intro a b hab
  unfold softplus
  exact Real.log_lt_log (by positivity) (by linarith [Real.exp_lt_exp.mpr hab])

theorem softplus_pos (t : ℝ) : 0 < softplus t :=
  Real.log_pos (by linarith [Real.exp_pos t])

theorem softplus_le_exp (t : ℝ) : softplus t ≤ Real.exp t := by
  unfold softplus
  have h := Real.log_le_sub_one_of_pos (show 0 < 1 + Real.exp t by positivity)
  linarith

/-- The loss of one row as a function of its margin: for a 0/1 response it is
`softplus` of minus `(2 y - 1) η`. -/
theorem loss_eq_margin {y : ℝ} (hy : y = 0 ∨ y = 1) (η : ℝ) :
    softplus η - y * η = softplus (-((2 * y - 1) * η)) := by
  rcases hy with rfl | rfl
  · simp
  · rw [show -((2 * (1 : ℝ) - 1) * η) = -η by ring, softplus_neg]; ring

/-- `d` separates the classes at least weakly: every row is on the right side
of the hyperplane `x · d = 0` or on it, and one row is strictly on the right
side. (Complete and quasi-complete separation.) -/
def QuasiSep {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (X : ι → κ → K) (y : ι → K) (d : κ → K) : Prop :=
  (∀ i, 0 ≤ (2 * y i - 1) * fit X d i) ∧ ∃ i, 0 < (2 * y i - 1) * fit X d i

/-- `d` separates the classes completely. -/
def CompleteSep {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
    (X : ι → κ → K) (y : ι → K) (d : κ → K) : Prop :=
  ∀ i, 0 < (2 * y i - 1) * fit X d i

/-- Under (quasi-)separation, moving along the separating direction lowers
the loss, from any starting point. -/
theorem nll_add_lt {w : ι → ℝ} (hw : ∀ i, 0 < w i) {X : ι → κ → ℝ} {y : ι → ℝ}
    (hy : ∀ i, y i = 0 ∨ y i = 1) {d : κ → ℝ} (hd : QuasiSep X y d) (β : κ → ℝ) :
    nll w X y (β + d) < nll w X y β := by
  obtain ⟨h0, i₀, h1⟩ := hd
  unfold nll
  have hterm : ∀ i, softplus (fit X (β + d) i) - y i * fit X (β + d) i
      = softplus (-((2 * y i - 1) * fit X β i) - (2 * y i - 1) * fit X d i) := by
    intro i
    rw [loss_eq_margin (hy i), fit_add]; congr 1; ring
  have hterm0 : ∀ i, softplus (fit X β i) - y i * fit X β i
      = softplus (-((2 * y i - 1) * fit X β i)) := fun i => loss_eq_margin (hy i) _
  simp only [hterm, hterm0]
  apply sum_lt_sum
  · intro i _
    exact mul_le_mul_of_nonneg_left
      (softplus_strictMono.monotone (by linarith [h0 i])) (hw i).le
  · exact ⟨i₀, mem_univ _, mul_lt_mul_of_pos_left
      (softplus_strictMono (by linarith)) (hw i₀)⟩

/-- **Under complete or quasi-complete separation the maximum-likelihood
estimate does not exist**: the deviance has no minimiser. -/
theorem not_isMLE_of_quasiSep {w : ι → ℝ} (hw : ∀ i, 0 < w i) {X : ι → κ → ℝ} {y : ι → ℝ}
    (hy : ∀ i, y i = 0 ∨ y i = 1) {d : κ → ℝ} (hd : QuasiSep X y d) (β : κ → ℝ) :
    ¬ IsMLE w X y β := fun h =>
  absurd (h (β + d)) (not_le.mpr (nll_add_lt hw hy hd β))

/-- The loss (half the deviance) of a 0/1 response is positive at every `β`. -/
theorem nll_pos [Nonempty ι] {w : ι → ℝ} (hw : ∀ i, 0 < w i) (X : ι → κ → ℝ) {y : ι → ℝ}
    (hy : ∀ i, y i = 0 ∨ y i = 1) (β : κ → ℝ) : 0 < nll w X y β := by
  unfold nll
  apply sum_pos
  · intro i _
    rw [loss_eq_margin (hy i)]
    exact mul_pos (hw i) (softplus_pos _)
  · exact univ_nonempty

/-- **Under complete separation the deviance can be made arbitrarily small**
(and by `nll_pos` never reaches zero): its infimum is zero. -/
theorem exists_nll_lt_of_completeSep {w : ι → ℝ} (hw : ∀ i, 0 < w i) {X : ι → κ → ℝ}
    {y : ι → ℝ} (hy : ∀ i, y i = 0 ∨ y i = 1) {d : κ → ℝ} (hd : CompleteSep X y d)
    {ε : ℝ} (hε : 0 < ε) : ∃ t : ℝ, nll w X y (t • d) < ε := by
  rcases isEmpty_or_nonempty ι with hι | hι
  · exact ⟨0, by unfold nll; simpa using hε⟩
  obtain ⟨i₀, -, hmin⟩ := Finset.exists_min_image univ
    (fun i => (2 * y i - 1) * fit X d i) univ_nonempty
  set c := (2 * y i₀ - 1) * fit X d i₀ with hc
  have hcpos : 0 < c := hd i₀
  set W := ∑ i, w i with hW
  have hWpos : 0 < W := sum_pos (fun i _ => hw i) univ_nonempty
  -- choose t ≥ 0 with exp (-(t c)) = min ε 1 / (W + 1)
  set e := min ε 1 with he
  have he0 : 0 < e := lt_min hε one_pos
  have heε : e ≤ ε := min_le_left _ _
  have he1 : e / (W + 1) ≤ 1 := by
    rw [div_le_one (by linarith)]
    linarith [min_le_right ε 1]
  refine ⟨-Real.log (e / (W + 1)) / c, ?_⟩
  set t := -Real.log (e / (W + 1)) / c with ht
  have hexp : Real.exp (-(t * c)) = e / (W + 1) := by
    rw [ht, div_mul_cancel₀ _ hcpos.ne', neg_neg, Real.exp_log (by positivity)]
  have ht0 : 0 ≤ t := by
    rw [ht]
    exact div_nonneg (neg_nonneg.mpr (Real.log_nonpos (by positivity) he1)) hcpos.le
  have hle : nll w X y (t • d) ≤ ∑ i, w i * (e / (W + 1)) := by
    unfold nll
    refine sum_le_sum fun i _ => mul_le_mul_of_nonneg_left ?_ (hw i).le
    rw [← hexp, loss_eq_margin (hy i), fit_smul]
    refine (softplus_le_exp _).trans (Real.exp_le_exp.mpr ?_)
    have := mul_le_mul_of_nonneg_left (hmin i (mem_univ i)) ht0
    linarith
  rw [← sum_mul, ← hW] at hle
  have : W * (e / (W + 1)) < e := by
    rw [mul_div_assoc', div_lt_iff₀ (by linarith)]
    nlinarith
  linarith

end RR.Logreg
