import RR.Prelude

/-!
# Kernel regularised least squares: the problem and its solution

`krls()` works on a kernel matrix `K` (one row and column per observation,
built from the standardised predictors) and the standardised response `y`.
There is no intercept: `y` is centred instead. This file treats `K` as an
arbitrary symmetric positive semidefinite matrix over an ordered field; the
kernels themselves are in `RR/Krls/Kernel.lean`.

* `obj w K y lam c`: `Σ i, w i * (y i - (K c) i)² + lam * c' K c`, the
  objective; `krls()` without weights is `w = 1`.
* `Stat w K y lam c`: `w i * (y i - (K c) i) = lam * c i` for every `i`, the
  condition the code's coefficients satisfy. For `w = 1` it is the linear
  system `(K + lam I) c = y` (`stat_one_iff`), solved by `coef Gi y = Gi y`
  with `Gi = (K + lam I)⁻¹` (`stat_coef`).
* `obj_diff`, `obj_gap`: exact difference of the objective at two coefficient
  vectors; `isMin_of_stat`: the code's coefficients minimise the objective;
  `fit_unique`, `coef_unique`: all minimisers have the same fitted values, and
  they are the same vector when `K` is positive definite; `obj_near`: an
  approximate solution of the linear system is nearly optimal.
* `stat_twist`: the route the code takes for observation weights
  (`D K D` with `D = diag(sqrt w)`) gives coefficients that satisfy `Stat w`.
* `hat_eq`, `fit_eq`, `resid_eq`: the smoother matrix `K Gi` is
  `1 - lam Gi`; fitted values are `y - lam c`.
* `loo_resid`, `looCoef_stat`, `loo_resid_coef`, `loo_hat`: the leave-one-out
  shortcut `c i / Gi i i` is exactly the residual of observation `i` from the
  fit without it; `ginv_diag_pos`: the divisor is positive.
* `postVar_nonneg`: the posterior variance `k(x,x) - k(x)' Gi k(x)` is never
  negative.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Krls

open Finset Matrix

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-! ### Definitions -/

/-- Symmetric and positive semidefinite: `d' K d ≥ 0` for every `d`. -/
def PSD (K : Matrix ι ι F) : Prop := K.IsSymm ∧ ∀ d : ι → F, 0 ≤ d ⬝ᵥ K *ᵥ d

/-- Symmetric and positive definite. -/
def PD (K : Matrix ι ι F) : Prop := K.IsSymm ∧ ∀ d : ι → F, d ≠ 0 → 0 < d ⬝ᵥ K *ᵥ d

/-- The objective: weighted squared error of the fitted values `K c` plus
`lam * c' K c`. -/
def obj (w : ι → F) (K : Matrix ι ι F) (y : ι → F) (lam : F) (c : ι → F) : F :=
  ∑ i, w i * (y i - (K *ᵥ c) i) ^ 2 + lam * (c ⬝ᵥ K *ᵥ c)

/-- What a change `d` of the coefficients adds to the objective at a
stationary point. -/
def curv (w : ι → F) (K : Matrix ι ι F) (lam : F) (d : ι → F) : F :=
  ∑ i, w i * (K *ᵥ d) i ^ 2 + lam * (d ⬝ᵥ K *ᵥ d)

/-- The stationarity condition the code's coefficients satisfy. -/
def Stat (w : ι → F) (K : Matrix ι ι F) (y : ι → F) (lam : F) (c : ι → F) : Prop :=
  ∀ i, w i * (y i - (K *ᵥ c) i) = lam * c i

/-- A global minimiser of the objective. -/
def IsMin (w : ι → F) (K : Matrix ι ι F) (y : ι → F) (lam : F) (c : ι → F) : Prop :=
  ∀ c', obj w K y lam c ≤ obj w K y lam c'

/-- The coefficients, given `Gi = (K + lam I)⁻¹`: `krls_solve_cpp()`'s `coeffs`. -/
def coef (Gi : Matrix ι ι F) (y : ι → F) : ι → F := Gi *ᵥ y

/-- The sum of squared leave-one-out errors as the code computes it
(`Le` in `krls_solve_cpp()`, `krls_loo_loss_cpp()`). -/
def looLoss (Gi : Matrix ι ι F) (y : ι → F) : F := ∑ i, (coef Gi y i / Gi i i) ^ 2

/-- Posterior variance at a new point with kernel values `ks` against the
training rows and `kss` against itself (`krls_posterior_var_cpp()`, before the
floor at zero). -/
def postVar (Gi : Matrix ι ι F) (kss : F) (ks : ι → F) : F := kss - ks ⬝ᵥ Gi *ᵥ ks

/-! ### Small facts about symmetric and semidefinite matrices -/

theorem mulVec_single' [DecidableEq ι] (A : Matrix κ ι F) (i : ι) (δ : F) (j : κ) :
    (A *ᵥ Pi.single i δ) j = A j i * δ := by
  simp [Matrix.mulVec, dotProduct, Pi.single_apply]

theorem symm_dot {K : Matrix ι ι F} (hK : K.IsSymm) (c d : ι → F) :
    c ⬝ᵥ K *ᵥ d = d ⬝ᵥ K *ᵥ c := by
  rw [Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, hK.eq, dotProduct_comm]

theorem PD.psd {K : Matrix ι ι F} (h : PD K) : PSD K :=
  ⟨h.1, fun d => by
    by_cases hd : d = 0
    · subst hd; simp
    · exact (h.2 d hd).le⟩

/-- For a positive semidefinite `K`, `d' K d = 0` only if `K d = 0`. -/
theorem PSD.mulVec_eq_zero {K : Matrix ι ι F} (hK : PSD K) {d : ι → F}
    (h : d ⬝ᵥ K *ᵥ d = 0) : K *ᵥ d = 0 := by
  set e := K *ᵥ d with he
  have key : ∀ t : F, 0 ≤ 2 * t * (e ⬝ᵥ e) + t ^ 2 * (e ⬝ᵥ K *ᵥ e) := by
    intro t
    have h1 := hK.2 (d + t • e)
    have h2 : (d + t • e) ⬝ᵥ K *ᵥ (d + t • e)
        = d ⬝ᵥ K *ᵥ d + 2 * t * (e ⬝ᵥ e) + t ^ 2 * (e ⬝ᵥ K *ᵥ e) := by
      rw [Matrix.mulVec_add, Matrix.mulVec_smul, dotProduct_add, add_dotProduct, add_dotProduct,
        dotProduct_smul, dotProduct_smul, smul_dotProduct, smul_dotProduct,
        symm_dot hK.1 d e, ← he]
      simp only [smul_eq_mul]; ring
    rw [h2, h] at h1; linarith
  have ha : 0 ≤ e ⬝ᵥ e := by
    unfold dotProduct; exact sum_nonneg fun i _ => mul_self_nonneg _
  have hb := hK.2 e
  have hzero : e ⬝ᵥ e = 0 := by
    by_cases hb0 : e ⬝ᵥ K *ᵥ e = 0
    · have := key (-1); rw [hb0] at this; linarith
    · have hbpos : 0 < e ⬝ᵥ K *ᵥ e := lt_of_le_of_ne hb (Ne.symm hb0)
      have := key (-(e ⬝ᵥ e) / (e ⬝ᵥ K *ᵥ e))
      have h3 : 2 * (-(e ⬝ᵥ e) / (e ⬝ᵥ K *ᵥ e)) * (e ⬝ᵥ e)
          + (-(e ⬝ᵥ e) / (e ⬝ᵥ K *ᵥ e)) ^ 2 * (e ⬝ᵥ K *ᵥ e)
          = -((e ⬝ᵥ e) ^ 2 / (e ⬝ᵥ K *ᵥ e)) := by
        field_simp; ring
      rw [h3] at this
      have h4 : 0 ≤ (e ⬝ᵥ e) ^ 2 / (e ⬝ᵥ K *ᵥ e) := div_nonneg (sq_nonneg _) hb
      have h5 : (e ⬝ᵥ e) ^ 2 / (e ⬝ᵥ K *ᵥ e) = 0 := le_antisymm (by linarith) h4
      rcases div_eq_zero_iff.mp h5 with h6 | h6
      · exact pow_eq_zero_iff (two_ne_zero) |>.mp h6
      · exact absurd h6 hb0
  funext i
  have hi : e i * e i ≤ 0 := by
    rw [← hzero]; unfold dotProduct
    exact single_le_sum (f := fun j => e j * e j) (fun j _ => mul_self_nonneg _) (mem_univ i)
  have : e i * e i = 0 := le_antisymm hi (mul_self_nonneg _)
  simpa using mul_self_eq_zero.mp this

/-- `K + lam I` is positive definite when `K` is positive semidefinite and
`lam > 0`. -/
theorem PSD.add_smul_one [DecidableEq ι] {K : Matrix ι ι F} (hK : PSD K) {lam : F}
    (hl : 0 < lam) : PD (K + lam • (1 : Matrix ι ι F)) := by
  refine ⟨?_, fun d hd => ?_⟩
  · unfold Matrix.IsSymm
    rw [Matrix.transpose_add, Matrix.transpose_smul, Matrix.transpose_one, hK.1.eq]
  · rw [Matrix.add_mulVec, dotProduct_add, Matrix.smul_mulVec, Matrix.one_mulVec,
      dotProduct_smul, smul_eq_mul]
    have h1 := hK.2 d
    have h2 : 0 < d ⬝ᵥ d := by
      obtain ⟨i, hi⟩ : ∃ i, d i ≠ 0 := by
        by_contra h; exact hd (funext fun i => not_not.mp fun hi => h ⟨i, hi⟩)
      unfold dotProduct
      exact lt_of_lt_of_le (mul_self_pos.mpr hi)
        (single_le_sum (f := fun j => d j * d j) (fun j _ => mul_self_nonneg _) (mem_univ i))
    have := mul_pos hl h2
    linarith

theorem psd_of_factor_symm [DecidableEq κ] (Q : Matrix ι κ F) (d : κ → F) :
    (Q * Matrix.diagonal d * Qᵀ)ᵀ = Q * Matrix.diagonal d * Qᵀ := by
  rw [Matrix.transpose_mul, Matrix.transpose_mul, Matrix.transpose_transpose,
    Matrix.diagonal_transpose, Matrix.mul_assoc]

/-- `K = Q diag(d) Q'` with `d ≥ 0` is positive semidefinite (`Q` need not be
orthogonal: this also covers a Cholesky or `L D L'` factorisation). -/
theorem psd_of_factor [DecidableEq κ] (Q : Matrix ι κ F) {d : κ → F} (hd : ∀ k, 0 ≤ d k) :
    PSD (Q * Matrix.diagonal d * Qᵀ) := by
  refine ⟨?_, fun v => ?_⟩
  · unfold Matrix.IsSymm
    rw [Matrix.transpose_mul, Matrix.transpose_mul, Matrix.transpose_transpose,
      Matrix.diagonal_transpose, Matrix.mul_assoc]
  · have : v ⬝ᵥ (Q * Matrix.diagonal d * Qᵀ) *ᵥ v = ∑ k, d k * (Qᵀ *ᵥ v) k ^ 2 := by
      rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec,
        ← Matrix.mulVec_transpose]
      unfold dotProduct
      refine sum_congr rfl fun k _ => ?_
      rw [Matrix.mulVec_diagonal]; ring
    rw [this]
    exact sum_nonneg fun k _ => mul_nonneg (hd k) (sq_nonneg _)

/-! ### The objective and its minimiser -/

/-- Exact difference of the objective at `c + d` and at `c`. -/
theorem obj_diff {K : Matrix ι ι F} (hK : K.IsSymm) (w y : ι → F) (lam : F) (c d : ι → F) :
    obj w K y lam (c + d) = obj w K y lam c + curv w K lam d
      + 2 * (d ⬝ᵥ K *ᵥ (fun i => lam * c i - w i * (y i - (K *ᵥ c) i))) := by
  have h1 : d ⬝ᵥ K *ᵥ (fun i => lam * c i - w i * (y i - (K *ᵥ c) i))
      = lam * (d ⬝ᵥ K *ᵥ c) - ∑ i, w i * (y i - (K *ᵥ c) i) * (K *ᵥ d) i := by
    have : (fun i => lam * c i - w i * (y i - (K *ᵥ c) i))
        = lam • c - (fun i => w i * (y i - (K *ᵥ c) i)) := by
      funext i; simp
    rw [this, Matrix.mulVec_sub, dotProduct_sub, Matrix.mulVec_smul, dotProduct_smul, smul_eq_mul,
      symm_dot hK d (fun i => w i * (y i - (K *ᵥ c) i))]
    rfl
  rw [h1]
  unfold obj curv
  rw [Matrix.mulVec_add, dotProduct_add, add_dotProduct, add_dotProduct, symm_dot hK c d]
  have h2 : ∀ i, w i * (y i - (K *ᵥ c + K *ᵥ d) i) ^ 2
      = w i * (y i - (K *ᵥ c) i) ^ 2 + w i * (K *ᵥ d) i ^ 2
        - 2 * (w i * (y i - (K *ᵥ c) i) * (K *ᵥ d) i) := by
    intro i; simp only [Pi.add_apply]; ring
  rw [sum_congr rfl fun i _ => h2 i, sum_sub_distrib, sum_add_distrib, ← mul_sum]
  ring

/-- At a stationary point the objective of any other coefficient vector is
larger by exactly `curv` of the difference. -/
theorem obj_gap {K : Matrix ι ι F} (hK : K.IsSymm) {w y : ι → F} {lam : F} {c : ι → F}
    (hc : Stat w K y lam c) (c' : ι → F) :
    obj w K y lam c' = obj w K y lam c + curv w K lam (c' - c) := by
  have h := obj_diff hK w y lam c (c' - c)
  have hz : (fun i => lam * c i - w i * (y i - (K *ᵥ c) i)) = 0 := by
    funext i; simp [hc i]
  rw [hz, Matrix.mulVec_zero, dotProduct_zero, mul_zero, add_zero, add_sub_cancel] at h
  exact h

theorem curv_nonneg {K : Matrix ι ι F} (hK : PSD K) {w : ι → F} (hw : ∀ i, 0 ≤ w i) {lam : F}
    (hl : 0 ≤ lam) (d : ι → F) : 0 ≤ curv w K lam d :=
  add_nonneg (sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)) (mul_nonneg hl (hK.2 d))

/-- The coefficients the code computes minimise the objective. -/
theorem isMin_of_stat {K : Matrix ι ι F} (hK : PSD K) {w : ι → F} (hw : ∀ i, 0 ≤ w i) {lam : F}
    (hl : 0 ≤ lam) {y c : ι → F} (hc : Stat w K y lam c) : IsMin w K y lam c := by
  intro c'
  rw [obj_gap hK.1 hc c']
  linarith [curv_nonneg hK hw hl (c' - c)]

/-- All minimisers have the same fitted values as the code's coefficients. -/
theorem fit_unique {K : Matrix ι ι F} (hK : PSD K) {w : ι → F} (hw : ∀ i, 0 ≤ w i) {lam : F}
    (hl : 0 < lam) {y c c' : ι → F} (hc : Stat w K y lam c) (hc' : IsMin w K y lam c') :
    K *ᵥ c' = K *ᵥ c := by
  have h1 := obj_gap hK.1 hc c'
  have h2 := hc' c
  have h3 : curv w K lam (c' - c) ≤ 0 := by linarith
  have h4 : 0 ≤ ∑ i, w i * (K *ᵥ (c' - c)) i ^ 2 :=
    sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  have h5 := hK.2 (c' - c)
  have h6 : lam * ((c' - c) ⬝ᵥ K *ᵥ (c' - c)) ≤ 0 := by unfold curv at h3; linarith
  have h7 : (c' - c) ⬝ᵥ K *ᵥ (c' - c) = 0 := by
    apply le_antisymm _ h5
    by_contra h; rw [not_le] at h
    have := mul_pos hl h; linarith
  have h8 := hK.mulVec_eq_zero h7
  rw [Matrix.mulVec_sub, sub_eq_zero] at h8
  exact h8

/-- With a positive definite kernel matrix the minimiser is unique. -/
theorem coef_unique {K : Matrix ι ι F} (hK : PD K) {w : ι → F} (hw : ∀ i, 0 ≤ w i) {lam : F}
    (hl : 0 < lam) {y c c' : ι → F} (hc : Stat w K y lam c) (hc' : IsMin w K y lam c') :
    c' = c := by
  have h8 := fit_unique hK.psd hw hl hc hc'
  by_contra hne
  have hd : c' - c ≠ 0 := sub_ne_zero.mpr hne
  have := hK.2 _ hd
  rw [Matrix.mulVec_sub, h8, sub_self, dotProduct_zero] at this
  exact lt_irrefl _ this

/-- Without weights the stationarity condition is the linear system
`(K + lam I) c = y`. -/
theorem stat_one_iff [DecidableEq ι] (K : Matrix ι ι F) (y : ι → F) (lam : F) (c : ι → F) :
    Stat (fun _ => 1) K y lam c ↔ (K + lam • (1 : Matrix ι ι F)) *ᵥ c = y := by
  rw [Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec]
  constructor
  · intro h; funext i
    have := h i
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]; linarith
  · intro h i
    have := congrFun h i
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul] at this; linarith

/-- With weights it is `(W K + lam I) c = W y`. -/
theorem stat_iff [DecidableEq ι] (w : ι → F) (K : Matrix ι ι F) (y : ι → F) (lam : F)
    (c : ι → F) :
    Stat w K y lam c
      ↔ (Matrix.diagonal w * K + lam • (1 : Matrix ι ι F)) *ᵥ c = fun i => w i * y i := by
  rw [Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, ← Matrix.mulVec_mulVec]
  constructor
  · intro h; funext i
    have := h i
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Matrix.mulVec_diagonal]; linarith
  · intro h i
    have := congrFun h i
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Matrix.mulVec_diagonal] at this
    linarith

/-- The closed form: `Gi y` with `Gi = (K + lam I)⁻¹` is stationary. -/
theorem stat_coef [DecidableEq ι] {K Gi : Matrix ι ι F} {lam : F}
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) :
    Stat (fun _ => 1) K y lam (coef Gi y) := by
  rw [stat_one_iff]; unfold coef
  rw [Matrix.mulVec_mulVec, hG, Matrix.one_mulVec]

/-- The linear system has no other solution. -/
theorem stat_one_iff_eq_coef [DecidableEq ι] {K Gi : Matrix ι ι F} {lam : F}
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (y c : ι → F) :
    Stat (fun _ => 1) K y lam c ↔ c = coef Gi y := by
  constructor
  · intro h
    rw [stat_one_iff] at h
    unfold coef
    rw [← h, Matrix.mulVec_mulVec, mul_eq_one_comm.mp hG, Matrix.one_mulVec]
  · rintro rfl; exact stat_coef hG y

/-- `krls()`'s coefficients minimise `‖y - K c‖² + lam c' K c`. -/
theorem coef_isMin [DecidableEq ι] {K Gi : Matrix ι ι F} (hK : PSD K) {lam : F} (hl : 0 ≤ lam)
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) :
    IsMin (fun _ => 1) K y lam (coef Gi y) :=
  isMin_of_stat hK (fun _ => zero_le_one) hl (stat_coef hG y)

/-- An approximate solution of the linear system is nearly optimal: if
`(K + lam I) c = y + e`, the objective at `c` exceeds its minimum by
`curv` of `Gi e`, which is `e' K Gi e` (`curv_gi`) and at most `e' e`
(`curv_gi_le`). -/
theorem obj_near [DecidableEq ι] {K Gi : Matrix ι ι F} (hK : K.IsSymm) {lam : F}
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (y e : ι → F) :
    obj (fun _ => 1) K y lam (coef Gi (y + e))
      = obj (fun _ => 1) K y lam (coef Gi y)
        + curv (fun _ => 1) K lam (Gi *ᵥ e) := by
  have h := obj_gap hK (stat_coef hG y) (coef Gi (y + e))
  have : coef Gi (y + e) - coef Gi y = Gi *ᵥ e := by
    unfold coef; rw [Matrix.mulVec_add, add_sub_cancel_left]
  rw [this] at h; exact h

/-- `curv` of `Gi e` is `e' Gi K e`. -/
theorem curv_gi [DecidableEq ι] {K Gi : Matrix ι ι F} (hK : K.IsSymm) {lam : F}
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (e : ι → F) :
    curv (fun _ => 1) K lam (Gi *ᵥ e) = e ⬝ᵥ K *ᵥ (Gi *ᵥ e) := by
  set v := Gi *ᵥ e with hv
  have he : e = K *ᵥ v + lam • v := by
    have : (K + lam • (1 : Matrix ι ι F)) *ᵥ v = e := by
      rw [hv, Matrix.mulVec_mulVec, hG, Matrix.one_mulVec]
    rw [← this, Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec]
  unfold curv
  conv_rhs => rw [he, add_dotProduct, smul_dotProduct, smul_eq_mul]
  congr 1
  unfold dotProduct
  exact sum_congr rfl fun i _ => by ring

theorem curv_gi_le [DecidableEq ι] {K Gi : Matrix ι ι F} (hK : PSD K) {lam : F} (hl : 0 ≤ lam)
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (e : ι → F) :
    curv (fun _ => 1) K lam (Gi *ᵥ e) ≤ e ⬝ᵥ e := by
  set v := Gi *ᵥ e with hv
  have he : e = K *ᵥ v + lam • v := by
    have : (K + lam • (1 : Matrix ι ι F)) *ᵥ v = e := by
      rw [hv, Matrix.mulVec_mulVec, hG, Matrix.one_mulVec]
    rw [← this, Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec]
  have h1 : e ⬝ᵥ e = (K *ᵥ v) ⬝ᵥ (K *ᵥ v) + 2 * lam * (v ⬝ᵥ K *ᵥ v) + lam ^ 2 * (v ⬝ᵥ v) := by
    rw [he, add_dotProduct, dotProduct_add, dotProduct_add, smul_dotProduct, smul_dotProduct,
      dotProduct_smul, dotProduct_smul, dotProduct_comm (K *ᵥ v) v]
    simp only [smul_eq_mul]; ring
  have h2 : ∑ i, (1 : F) * (K *ᵥ v) i ^ 2 = (K *ᵥ v) ⬝ᵥ (K *ᵥ v) := by
    unfold dotProduct; exact sum_congr rfl fun i _ => by ring
  have h3 : 0 ≤ v ⬝ᵥ v := by
    unfold dotProduct; exact sum_nonneg fun i _ => mul_self_nonneg _
  unfold curv
  rw [h1, h2]
  nlinarith [mul_nonneg hl (hK.2 v), mul_nonneg (sq_nonneg lam) h3]

/-! ### Observation weights: the `D K D` route -/

/-- The code's route for weights. With `s i ^ 2 = w i`, it solves
`(D K D + lam I) cs = D y` for `D = diag(s)` and reports `c = D cs`. These
coefficients are stationary for the weighted objective. -/
theorem stat_twist [DecidableEq ι] {K : Matrix ι ι F} {w s y cs : ι → F} {lam : F}
    (hs : ∀ i, s i ^ 2 = w i)
    (hcs : (Matrix.diagonal s * K * Matrix.diagonal s + lam • (1 : Matrix ι ι F)) *ᵥ cs
      = fun i => s i * y i) :
    Stat w K y lam (fun i => s i * cs i) := by
  intro i
  have h := congrFun hcs i
  have hD : (fun i => s i * cs i) = Matrix.diagonal s *ᵥ cs := by
    funext j; rw [Matrix.mulVec_diagonal]
  rw [Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, ← Matrix.mulVec_mulVec,
    ← Matrix.mulVec_mulVec, ← hD] at h
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Matrix.mulVec_diagonal] at h
  rw [← hs i]
  linear_combination (-(s i)) * h

/-- The inverse the weighted shortcut needs, from the inverse the code has:
if `T = (D K D + lam I)⁻¹` then `D T D⁻¹ = (W K + lam I)⁻¹`; its diagonal is
that of `T`. -/
theorem twist_inv [DecidableEq ι] {K T : Matrix ι ι F} {w s : ι → F} {lam : F}
    (hs : ∀ i, s i ^ 2 = w i) (hs0 : ∀ i, s i ≠ 0)
    (hT : (Matrix.diagonal s * K * Matrix.diagonal s + lam • (1 : Matrix ι ι F)) * T = 1) :
    (Matrix.diagonal w * K + lam • (1 : Matrix ι ι F))
      * (Matrix.diagonal s * T * Matrix.diagonal (fun i => (s i)⁻¹)) = 1 := by
  have hDDi : Matrix.diagonal s * Matrix.diagonal (fun i => (s i)⁻¹) = (1 : Matrix ι ι F) := by
    rw [Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
    congr 1; funext i; exact mul_inv_cancel₀ (hs0 i)
  have hw : Matrix.diagonal w = Matrix.diagonal s * Matrix.diagonal s := by
    rw [Matrix.diagonal_mul_diagonal]; congr 1; funext i; rw [← hs i]; ring
  have h1 : (Matrix.diagonal w * K + lam • (1 : Matrix ι ι F)) * Matrix.diagonal s
      = Matrix.diagonal s
        * (Matrix.diagonal s * K * Matrix.diagonal s + lam • (1 : Matrix ι ι F)) := by
    rw [hw, Matrix.add_mul, Matrix.mul_add, Matrix.smul_mul, Matrix.mul_smul, Matrix.one_mul,
      Matrix.mul_one]
    simp only [Matrix.mul_assoc]
  calc (Matrix.diagonal w * K + lam • (1 : Matrix ι ι F))
        * (Matrix.diagonal s * T * Matrix.diagonal (fun i => (s i)⁻¹))
      = ((Matrix.diagonal w * K + lam • (1 : Matrix ι ι F)) * Matrix.diagonal s)
        * T * Matrix.diagonal (fun i => (s i)⁻¹) := by simp only [Matrix.mul_assoc]
    _ = Matrix.diagonal s
        * ((Matrix.diagonal s * K * Matrix.diagonal s + lam • (1 : Matrix ι ι F)) * T)
        * Matrix.diagonal (fun i => (s i)⁻¹) := by rw [h1]; simp only [Matrix.mul_assoc]
    _ = 1 := by rw [hT, Matrix.mul_one, hDDi]

theorem twist_inv_diag [DecidableEq ι] (T : Matrix ι ι F) {s : ι → F} (hs0 : ∀ i, s i ≠ 0)
    (i : ι) :
    (Matrix.diagonal s * T * Matrix.diagonal (fun i => (s i)⁻¹)) i i = T i i := by
  rw [Matrix.mul_diagonal, Matrix.diagonal_mul]
  field_simp [hs0 i]

/-! ### Fitted values and the smoother matrix -/

/-- The smoother ("hat") matrix `K (K + lam I)⁻¹` is `1 - lam (K + lam I)⁻¹`. -/
theorem hat_eq [DecidableEq ι] {K Gi : Matrix ι ι F} {lam : F}
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) : K * Gi = 1 - lam • Gi := by
  rw [Matrix.add_mul, Matrix.smul_mul, Matrix.one_mul] at hG
  rw [← hG]; simp

/-- Fitted values are `y - lam c`: the residuals are `lam` times the
coefficients. -/
theorem fit_eq {K : Matrix ι ι F} {y c : ι → F} {lam : F} (hc : Stat (fun _ => 1) K y lam c)
    (i : ι) : (K *ᵥ c) i = y i - lam * c i := by
  have := hc i; linarith

theorem resid_eq {K : Matrix ι ι F} {y c : ι → F} {lam : F} (hc : Stat (fun _ => 1) K y lam c)
    (i : ι) : y i - (K *ᵥ c) i = lam * c i := by
  have := hc i; linarith

/-- The diagonal of the inverse of a positive definite matrix is positive, so
the division in the leave-one-out shortcut is safe. -/
theorem ginv_diag_pos [DecidableEq ι] {G Gi : Matrix ι ι F} (hG : PD G) (hGi : G * Gi = 1)
    (i : ι) : 0 < Gi i i := by
  set v : ι → F := Gi *ᵥ Pi.single i 1 with hv
  have hGv : G *ᵥ v = Pi.single i 1 := by
    rw [hv, Matrix.mulVec_mulVec, hGi, Matrix.one_mulVec]
  have hvi : v i = Gi i i := by rw [hv, mulVec_single', mul_one]
  have hne : v ≠ 0 := by
    intro h0
    rw [h0, Matrix.mulVec_zero] at hGv
    have := congrFun hGv i
    simp at this
  have := hG.2 v hne
  rw [hGv] at this
  simpa [hvi] using this

/-! ### Leave one out -/

/-- **The leave-one-out shortcut.** Let `c` be the fit on all observations
(weights `w`) and `b` the fit with observation `i` given weight zero, that is
the fit without it. With `Hi = (W K + lam I)⁻¹`, the weighted residual of
observation `i` from the fit without it, times `Hi i i`, is `c i`. Without
weights `Hi = Gi` and this is the code's `c i / Gi i i`. -/
theorem loo_resid [DecidableEq ι] {K Hi : Matrix ι ι F} {w : ι → F} {lam : F}
    (hl : lam ≠ 0)
    (hH : (Matrix.diagonal w * K + lam • (1 : Matrix ι ι F)) * Hi = 1) {y c b : ι → F} (i : ι)
    (hc : Stat w K y lam c) (hb : Stat (Function.update w i 0) K y lam b) :
    w i * (y i - (K *ᵥ b) i) * Hi i i = c i := by
  set δ := w i * (y i - (K *ᵥ b) i) with hδ
  have hHi := mul_eq_one_comm.mp hH
  -- `c - b` solves the full system with right-hand side `δ e_i`
  have hsys : (Matrix.diagonal w * K + lam • (1 : Matrix ι ι F)) *ᵥ (c - b)
      = Pi.single i δ := by
    rw [Matrix.mulVec_sub, (stat_iff w K y lam c).mp hc]
    funext j
    have hbj := hb j
    simp only [Pi.sub_apply, Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec,
      ← Matrix.mulVec_mulVec, Pi.add_apply, Pi.smul_apply, smul_eq_mul, Matrix.mulVec_diagonal]
    by_cases hj : j = i
    · subst hj
      simp only [Function.update_self, zero_mul] at hbj
      rw [Pi.single_eq_same, hδ, ← hbj]; ring
    · rw [Function.update_of_ne hj] at hbj
      rw [Pi.single_eq_of_ne hj]; linarith
  have hcb : c - b = Hi *ᵥ Pi.single i δ := by
    rw [← hsys, Matrix.mulVec_mulVec, hHi, Matrix.one_mulVec]
  have hi := congrFun hcb i
  have hbi : lam * b i = 0 := by
    have := hb i; simp only [Function.update_self, zero_mul] at this; exact this.symm
  simp only [Pi.sub_apply, mulVec_single'] at hi
  have hb0 : b i = 0 := (mul_eq_zero.mp hbi).resolve_left hl
  rw [hb0, sub_zero] at hi
  rw [hi]; ring

/-- The fit without observation `i`, written down: `c - (c i / Gi i i) Gi e_i`
(no weights). -/
def looCoef (Gi : Matrix ι ι F) (y : ι → F) (i : ι) : ι → F :=
  fun j => coef Gi y j - coef Gi y i / Gi i i * Gi j i

/-- `looCoef` is the fit with observation `i` left out: it is stationary for
the objective with weight zero on `i` (so it minimises that objective, by
`isMin_of_stat`), and its coefficient `i` is zero. -/
theorem looCoef_stat [DecidableEq ι] {K Gi : Matrix ι ι F} {lam : F}
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) (i : ι) (hii : Gi i i ≠ 0) :
    Stat (Function.update (fun _ => (1 : F)) i 0) K y lam (looCoef Gi y i) := by
  set δ := coef Gi y i / Gi i i with hδ
  have hb : looCoef Gi y i = coef Gi y - Gi *ᵥ Pi.single i δ := by
    funext j
    simp only [looCoef, Pi.sub_apply, mulVec_single']
    rw [← hδ]; ring
  have hsys : (K + lam • (1 : Matrix ι ι F)) *ᵥ looCoef Gi y i = y - Pi.single i δ := by
    rw [hb, Matrix.mulVec_sub, Matrix.mulVec_mulVec, hG, Matrix.one_mulVec]
    unfold coef
    rw [Matrix.mulVec_mulVec, hG, Matrix.one_mulVec]
  have hbi : looCoef Gi y i i = 0 := by
    simp only [looCoef]; rw [div_mul_cancel₀ _ hii, sub_self]
  intro j
  have hj := congrFun hsys j
  simp only [Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, Pi.add_apply,
    Pi.smul_apply, smul_eq_mul, Pi.sub_apply] at hj
  by_cases h : j = i
  · subst h; simp [hbi]
  · rw [Pi.single_eq_of_ne h] at hj
    rw [Function.update_of_ne h]; linarith

/-- The residual of observation `i` from the fit without it is `c i / Gi i i`,
the quantity whose squares the code adds up (`looLoss`). -/
theorem loo_resid_coef [DecidableEq ι] {K Gi : Matrix ι ι F} {lam : F}
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) (i : ι) (hii : Gi i i ≠ 0) :
    y i - (K *ᵥ looCoef Gi y i) i = coef Gi y i / Gi i i := by
  set δ := coef Gi y i / Gi i i with hδ
  have hb : looCoef Gi y i = coef Gi y - Gi *ᵥ Pi.single i δ := by
    funext j
    simp only [looCoef, Pi.sub_apply, mulVec_single']
    rw [← hδ]; ring
  have hsys : (K + lam • (1 : Matrix ι ι F)) *ᵥ looCoef Gi y i = y - Pi.single i δ := by
    rw [hb, Matrix.mulVec_sub, Matrix.mulVec_mulVec, hG, Matrix.one_mulVec]
    unfold coef
    rw [Matrix.mulVec_mulVec, hG, Matrix.one_mulVec]
  have hbi : looCoef Gi y i i = 0 := by
    simp only [looCoef]; rw [div_mul_cancel₀ _ hii, sub_self]
  have hj := congrFun hsys i
  simp only [Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, Pi.add_apply,
    Pi.smul_apply, smul_eq_mul, Pi.sub_apply, Pi.single_eq_same, hbi, mul_zero, add_zero] at hj
  rw [hj]; ring

/-- The same shortcut in its usual form: residual over one minus the diagonal
of the smoother matrix `S = K Gi` (the form `nystrom_loo_loss()` uses). -/
theorem loo_hat [DecidableEq ι] {K Gi : Matrix ι ι F} {lam : F}
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) (i : ι) :
    (y i - ((K * Gi) *ᵥ y) i) * Gi i i = (1 - (K * Gi) i i) * coef Gi y i := by
  rw [hat_eq hG]
  simp only [Matrix.sub_mulVec, Matrix.one_mulVec, Matrix.smul_mulVec, Pi.sub_apply,
    Pi.smul_apply, smul_eq_mul, Matrix.sub_apply, Matrix.one_apply_eq, Matrix.smul_apply, coef]
  ring

/-! ### Posterior variance -/

/-- The posterior variance is never negative, so the code's floor at zero only
absorbs rounding. The hypothesis says that the kernel matrix of the training
rows together with the new point is positive semidefinite. -/
theorem postVar_nonneg [DecidableEq ι] {K Gi : Matrix ι ι F} (hK : K.IsSymm) {lam : F}
    (hl : 0 ≤ lam) (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) {kss : F} {ks : ι → F}
    (hks : ∀ v : ι → F, 0 ≤ v ⬝ᵥ K *ᵥ v - 2 * (v ⬝ᵥ ks) + kss) :
    0 ≤ postVar Gi kss ks := by
  set v := Gi *ᵥ ks with hv
  have hGv : K *ᵥ v + lam • v = ks := by
    have : (K + lam • (1 : Matrix ι ι F)) *ᵥ v = ks := by
      rw [hv, Matrix.mulVec_mulVec, hG, Matrix.one_mulVec]
    rw [← this, Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec]
  have h1 := hks v
  have h2 : v ⬝ᵥ ks = v ⬝ᵥ K *ᵥ v + lam * (v ⬝ᵥ v) := by
    conv_lhs => rw [← hGv, dotProduct_add, dotProduct_smul, smul_eq_mul]
  have h3 : ks ⬝ᵥ Gi *ᵥ ks = v ⬝ᵥ ks := by rw [← hv, dotProduct_comm]
  have h4 : 0 ≤ v ⬝ᵥ v := by
    unfold dotProduct; exact sum_nonneg fun i _ => mul_self_nonneg _
  unfold postVar
  rw [h3]
  nlinarith [mul_nonneg hl h4]

end RR.Krls
