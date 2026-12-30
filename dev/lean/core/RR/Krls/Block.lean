import RR.Krls.Nystrom

/-!
# Leaving a block of rows out: the leave-cluster-out shortcut

`krls(cluster = )` chooses `lambda` by the error of every cluster of rows in
the fit without that cluster. Like the leave-one-out error it needs no refit.
With `Gi = (K + lam I)⁻¹` and `c = Gi y`, the residuals `e` of the rows of a
block `S` in the fit without the rows of `S` solve the small linear system

    Σ k ∈ S, Gi j k * e k = c j        for every j ∈ S,

that is `e_S = (Gi_SS)⁻¹ c_S`. For a block of one row this is `c i / Gi i i`,
the leave-one-out shortcut of `RR/Krls/Basic.lean`.

* `dropW w S`: the weights with those of the rows in `S` set to zero. The fit
  with these weights is the fit without the rows in `S`.
* `lco_resid`: **the block shortcut**, with weights: if `b` is the fit without
  the rows in `S`, the vector `w k * (y k - (K b) k)`, `k ∈ S`, solves the
  system above with `Hi = (W K + lam I)⁻¹` in place of `Gi`. `loo_of_lco` is
  `loo_resid`, the block of one row.
* `IsBlockResid Gi y S e`: the system. `lcoCoef Gi y S e`: the fit without the
  rows in `S`, written down. `lcoCoef_stat`, `lco_resid_coef`: it is that fit,
  and its residuals on `S` are `e`. `isBlockResid_singleton`,
  `lcoCoef_singleton`: for one row these are `c i / Gi i i` and `looCoef`.
* `PD.inv`, `block_unique`: the system has only one solution on `S`, because
  the inverse of a positive definite matrix is positive definite.
* `clusterOf cl j`, `IsLcoResid Gi y cl e`, `lcoLoss e`: the rows of the
  cluster of row `j`; `e` solves the system of every cluster; the loss the
  search minimises. `lco_honest`: each `e j` is the residual of row `j` in the
  fit without its whole cluster. `lco_unique`. `lcoLoss_eq_looLoss`: with one
  row per cluster the loss is `looLoss`.
* `eigGinvBlock`, `eig_ginv_block`: the entries of `Gi` the code builds for a
  block, as sums over the eigenvalues.
* `stat_twist_drop`, `lco_twist`, `lco_twist_sq`: with observation weights the
  code solves the same system for the matrix `(D K D + lam I)⁻¹` it has
  (`D = diag(sqrt w)`). Its solution is `sqrt(w j)` times the residual of row
  `j` in the weighted fit without the block, so its squares are
  `w j * residual²`.
* `lco_hat`, `ridge_lco`: the form `krls(approx = "nystrom")` uses,
  `Σ k ∈ S, (1 - H) j k * e k = y j - fit j` with `H` the smoother matrix of
  ridge regression on the features, is the same system for kernel ridge on
  `Φ Φ'`, the Nystrom kernel matrix `C W⁻¹ C'` (`nys_kernel`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Krls

open Finset Matrix

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι κ γ : Type*} [Fintype ι] [Fintype κ] [DecidableEq ι] [DecidableEq κ] [DecidableEq γ]

/-! ### Definitions -/

/-- The weights with those of the rows in `S` set to zero. -/
def dropW (w : ι → F) (S : Finset ι) : ι → F := fun i => if i ∈ S then 0 else w i

/-- A vector with its entries outside `S` set to zero. -/
def onSet (S : Finset ι) (e : ι → F) : ι → F := fun i => if i ∈ S then e i else 0

/-- `e` solves the block system on `S`: `Σ k ∈ S, Gi j k * e k = c j` for
every `j ∈ S`, with `c = Gi y` (`krls_lco_cpp()`). -/
def IsBlockResid (Gi : Matrix ι ι F) (y : ι → F) (S : Finset ι) (e : ι → F) : Prop :=
  ∀ j ∈ S, ∑ k ∈ S, Gi j k * e k = coef Gi y j

/-- The fit without the rows in `S`, written down: `c - Gi e_S` (no weights). -/
def lcoCoef (Gi : Matrix ι ι F) (y : ι → F) (S : Finset ι) (e : ι → F) : ι → F :=
  coef Gi y - Gi *ᵥ onSet S e

/-- The rows in the cluster of row `j`. -/
def clusterOf (cl : ι → γ) (j : ι) : Finset ι := univ.filter fun k => cl k = cl j

/-- `e` solves the block system of every cluster. -/
def IsLcoResid (Gi : Matrix ι ι F) (y : ι → F) (cl : ι → γ) (e : ι → F) : Prop :=
  ∀ j, IsBlockResid Gi y (clusterOf cl j) e

/-- The sum of squared leave-cluster-out residuals: what the search for
`lambda` minimises with `cluster`. -/
def lcoLoss (e : ι → F) : F := ∑ i, e i ^ 2

/-- An entry of `(K + lam I)⁻¹` by the eigen route, as `krls_lco_cpp()` builds
the block of a cluster. -/
def eigGinvBlock (Q : Matrix ι κ F) (d : κ → F) (lam : F) (j k : ι) : F :=
  ∑ m, Q j m * Q k m / (d m + lam)

/-! ### Small facts -/

theorem dropW_singleton (w : ι → F) (i : ι) : dropW w {i} = Function.update w i 0 := by
  funext j
  unfold dropW
  by_cases h : j = i
  · subst h; simp
  · simp [h]

theorem mulVec_onSet (A : Matrix κ ι F) (S : Finset ι) (e : ι → F) (j : κ) :
    (A *ᵥ onSet S e) j = ∑ k ∈ S, A j k * e k := by
  simp only [Matrix.mulVec, dotProduct, onSet, mul_ite, mul_zero]
  rw [Finset.sum_ite_mem, Finset.univ_inter]

theorem mem_clusterOf (cl : ι → γ) (j : ι) : j ∈ clusterOf cl j := by
  simp [clusterOf]

theorem clusterOf_injective {cl : ι → γ} (hcl : Function.Injective cl) (j : ι) :
    clusterOf cl j = {j} := by
  ext k
  simp only [clusterOf, mem_filter, mem_univ, true_and, mem_singleton]
  exact ⟨fun h => hcl h, fun h => by rw [h]⟩

/-- The inverse of a positive definite matrix is positive definite. -/
theorem PD.inv {G Gi : Matrix ι ι F} (hG : PD G) (hGi : G * Gi = 1) : PD Gi := by
  have hsymm : Gi.IsSymm := by
    unfold Matrix.IsSymm
    have h1 : Giᵀ * G = 1 := by
      have := congrArg Matrix.transpose hGi
      rw [Matrix.transpose_mul, hG.1.eq, Matrix.transpose_one] at this
      exact this
    calc Giᵀ = Giᵀ * (G * Gi) := by rw [hGi, Matrix.mul_one]
      _ = (Giᵀ * G) * Gi := by rw [Matrix.mul_assoc]
      _ = Gi := by rw [h1, Matrix.one_mul]
  refine ⟨hsymm, fun d hd => ?_⟩
  have hGv : G *ᵥ (Gi *ᵥ d) = d := by rw [Matrix.mulVec_mulVec, hGi, Matrix.one_mulVec]
  have hne : Gi *ᵥ d ≠ 0 := by
    intro h0
    rw [h0, Matrix.mulVec_zero] at hGv
    exact hd hGv.symm
  have := hG.2 _ hne
  rw [hGv] at this
  rw [dotProduct_comm]
  exact this

/-! ### The block shortcut -/

/-- **The leave-cluster-out shortcut.** Let `c` be the fit on all observations
(weights `w`) and `b` the fit with the observations in `S` given weight zero,
that is the fit without them. With `Hi = (W K + lam I)⁻¹`, the weighted
residuals `w k * (y k - (K b) k)` of the observations in `S` from the fit
without them solve `Σ k ∈ S, Hi j k * δ k = c j` for every `j ∈ S`. Without
weights `Hi = Gi` and they are the code's `(Gi_SS)⁻¹ c_S`. -/
theorem lco_resid {K Hi : Matrix ι ι F} {w : ι → F} {lam : F} (hl : lam ≠ 0)
    (hH : (Matrix.diagonal w * K + lam • (1 : Matrix ι ι F)) * Hi = 1) {y c b : ι → F}
    (S : Finset ι) (hc : Stat w K y lam c) (hb : Stat (dropW w S) K y lam b) :
    ∀ j ∈ S, ∑ k ∈ S, Hi j k * (w k * (y k - (K *ᵥ b) k)) = c j := by
  have hHi := mul_eq_one_comm.mp hH
  have hb0 : ∀ j ∈ S, b j = 0 := by
    intro j hj
    have := hb j
    simp only [dropW, hj, ↓reduceIte, zero_mul] at this
    exact (mul_eq_zero.mp this.symm).resolve_left hl
  -- `c - b` solves the full system with a right-hand side that is zero outside `S`
  have hsys : (Matrix.diagonal w * K + lam • (1 : Matrix ι ι F)) *ᵥ (c - b)
      = onSet S (fun k => w k * (y k - (K *ᵥ b) k)) := by
    rw [Matrix.mulVec_sub, (stat_iff w K y lam c).mp hc]
    funext j
    have hbj := hb j
    simp only [Pi.sub_apply, Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec,
      ← Matrix.mulVec_mulVec, Pi.add_apply, Pi.smul_apply, smul_eq_mul, Matrix.mulVec_diagonal]
    by_cases hj : j ∈ S
    · simp only [dropW, hj, ↓reduceIte, zero_mul] at hbj
      simp only [onSet, hj, ↓reduceIte]
      linear_combination hbj
    · simp only [dropW, hj, ↓reduceIte] at hbj
      simp only [onSet, hj, ↓reduceIte]
      linear_combination hbj
  have hcb : c - b = Hi *ᵥ onSet S (fun k => w k * (y k - (K *ᵥ b) k)) := by
    rw [← hsys, Matrix.mulVec_mulVec, hHi, Matrix.one_mulVec]
  intro j hj
  have hi := congrFun hcb j
  rw [mulVec_onSet] at hi
  simp only [Pi.sub_apply, hb0 j hj, sub_zero] at hi
  exact hi.symm

/-- The leave-one-out shortcut `loo_resid` is the block of one row. -/
theorem loo_of_lco {K Hi : Matrix ι ι F} {w : ι → F} {lam : F} (hl : lam ≠ 0)
    (hH : (Matrix.diagonal w * K + lam • (1 : Matrix ι ι F)) * Hi = 1) {y c b : ι → F} (i : ι)
    (hc : Stat w K y lam c) (hb : Stat (Function.update w i 0) K y lam b) :
    w i * (y i - (K *ᵥ b) i) * Hi i i = c i := by
  rw [← dropW_singleton] at hb
  have := lco_resid hl hH {i} hc hb i (mem_singleton_self i)
  rw [sum_singleton] at this
  rw [← this]; ring

/-- `lcoCoef` is the fit with the observations in `S` left out: it is
stationary for the objective with weight zero on `S` (so it minimises that
objective, by `isMin_of_stat`). -/
theorem lcoCoef_stat {K Gi : Matrix ι ι F} {lam : F}
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) (S : Finset ι) {e : ι → F}
    (he : IsBlockResid Gi y S e) :
    Stat (dropW (fun _ => (1 : F)) S) K y lam (lcoCoef Gi y S e) := by
  have hsys : (K + lam • (1 : Matrix ι ι F)) *ᵥ lcoCoef Gi y S e = y - onSet S e := by
    unfold lcoCoef coef
    rw [Matrix.mulVec_sub, Matrix.mulVec_mulVec, Matrix.mulVec_mulVec, hG, Matrix.one_mulVec,
      Matrix.one_mulVec]
  have hb0 : ∀ j ∈ S, lcoCoef Gi y S e j = 0 := by
    intro j hj
    simp only [lcoCoef, Pi.sub_apply, mulVec_onSet]
    rw [he j hj, sub_self]
  intro j
  have hj := congrFun hsys j
  simp only [Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, Pi.add_apply,
    Pi.smul_apply, smul_eq_mul, Pi.sub_apply] at hj
  by_cases h : j ∈ S
  · simp only [dropW, h, ↓reduceIte, zero_mul]
    rw [hb0 j h, mul_zero]
  · simp only [onSet, h, ↓reduceIte, sub_zero] at hj
    simp only [dropW, h, ↓reduceIte, one_mul]
    linarith

/-- The residuals of the observations in `S` from the fit without them are the
solution `e` of the block system. -/
theorem lco_resid_coef {K Gi : Matrix ι ι F} {lam : F}
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) (S : Finset ι) {e : ι → F}
    (he : IsBlockResid Gi y S e) :
    ∀ j ∈ S, y j - (K *ᵥ lcoCoef Gi y S e) j = e j := by
  have hsys : (K + lam • (1 : Matrix ι ι F)) *ᵥ lcoCoef Gi y S e = y - onSet S e := by
    unfold lcoCoef coef
    rw [Matrix.mulVec_sub, Matrix.mulVec_mulVec, Matrix.mulVec_mulVec, hG, Matrix.one_mulVec,
      Matrix.one_mulVec]
  have hb0 : ∀ j ∈ S, lcoCoef Gi y S e j = 0 := by
    intro j hj
    simp only [lcoCoef, Pi.sub_apply, mulVec_onSet]
    rw [he j hj, sub_self]
  intro j h
  have hj := congrFun hsys j
  simp only [Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, Pi.add_apply,
    Pi.smul_apply, smul_eq_mul, Pi.sub_apply, onSet, h, ↓reduceIte] at hj
  rw [hb0 j h, mul_zero, add_zero] at hj
  rw [hj]; ring

/-- For one row the block system is `Gi i i * e i = c i`. -/
theorem isBlockResid_singleton (Gi : Matrix ι ι F) (y : ι → F) (i : ι) (e : ι → F) :
    IsBlockResid Gi y {i} e ↔ Gi i i * e i = coef Gi y i := by
  unfold IsBlockResid
  simp

/-- For one row the fit without it is `looCoef`. -/
theorem lcoCoef_singleton (Gi : Matrix ι ι F) (y : ι → F) (i : ι) {e : ι → F}
    (he : e i = coef Gi y i / Gi i i) : lcoCoef Gi y {i} e = looCoef Gi y i := by
  funext j
  simp only [lcoCoef, looCoef, Pi.sub_apply, mulVec_onSet, sum_singleton, he]
  ring

/-- The block system has one solution on `S`. -/
theorem block_unique {Gi : Matrix ι ι F} (hGi : PD Gi) (S : Finset ι) {e e' : ι → F}
    (h : ∀ j ∈ S, ∑ k ∈ S, Gi j k * e k = ∑ k ∈ S, Gi j k * e' k) : ∀ j ∈ S, e j = e' j := by
  have h0 : ∀ j ∈ S, (Gi *ᵥ onSet S (fun k => e k - e' k)) j = 0 := by
    intro j hj
    rw [mulVec_onSet]
    simp only [mul_sub, Finset.sum_sub_distrib]
    rw [h j hj, sub_self]
  have hq : onSet S (fun k => e k - e' k) ⬝ᵥ Gi *ᵥ onSet S (fun k => e k - e' k) = 0 := by
    unfold dotProduct
    apply Finset.sum_eq_zero
    intro j _
    by_cases hj : j ∈ S
    · rw [h0 j hj, mul_zero]
    · have : onSet S (fun k => e k - e' k) j = 0 := by simp [onSet, hj]
      rw [this, zero_mul]
  have hd0 : onSet S (fun k => e k - e' k) = 0 := by
    by_contra hne
    have := hGi.2 _ hne
    rw [hq] at this
    exact lt_irrefl _ this
  intro j hj
  have := congrFun hd0 j
  simp only [onSet, hj, ↓reduceIte, Pi.zero_apply] at this
  exact sub_eq_zero.mp this

/-! ### Clusters -/

/-- **What `krls(cluster = )` minimises is the leave-cluster-out error.** If
`e` solves the block system of every cluster, then for every row `j` the fit
without the whole cluster of `j` (`lcoCoef`, stationary for the objective with
weight zero on that cluster) has residual `e j` at row `j`. -/
theorem lco_honest {K Gi : Matrix ι ι F} {lam : F}
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) (cl : ι → γ) {e : ι → F}
    (he : IsLcoResid Gi y cl e) (j : ι) :
    Stat (dropW (fun _ => (1 : F)) (clusterOf cl j)) K y lam (lcoCoef Gi y (clusterOf cl j) e)
      ∧ y j - (K *ᵥ lcoCoef Gi y (clusterOf cl j) e) j = e j :=
  ⟨lcoCoef_stat hG y _ (he j), lco_resid_coef hG y _ (he j) j (mem_clusterOf cl j)⟩

/-- The residuals are determined: two solutions are equal. -/
theorem lco_unique {K Gi : Matrix ι ι F} {lam : F} (hK : PSD K) (hl : 0 < lam)
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) (cl : ι → γ) {e e' : ι → F}
    (he : IsLcoResid Gi y cl e) (he' : IsLcoResid Gi y cl e') : e = e' := by
  funext j
  refine block_unique ((hK.add_smul_one hl).inv hG) (clusterOf cl j) (fun i hi => ?_) j
    (mem_clusterOf cl j)
  rw [he j i hi, he' j i hi]

/-- With one row per cluster the leave-cluster-out residuals are the
leave-one-out residuals `c i / Gi i i`. -/
theorem lco_eq_loo {Gi : Matrix ι ι F} {y : ι → F} {cl : ι → γ} (hcl : Function.Injective cl)
    (hii : ∀ i, Gi i i ≠ 0) {e : ι → F} (he : IsLcoResid Gi y cl e) (i : ι) :
    e i = coef Gi y i / Gi i i := by
  have h := he i
  rw [clusterOf_injective hcl, isBlockResid_singleton] at h
  rw [← h, mul_div_cancel_left₀ _ (hii i)]

/-- And the loss is `looLoss`. -/
theorem lcoLoss_eq_looLoss {Gi : Matrix ι ι F} {y : ι → F} {cl : ι → γ}
    (hcl : Function.Injective cl) (hii : ∀ i, Gi i i ≠ 0) {e : ι → F}
    (he : IsLcoResid Gi y cl e) : lcoLoss e = looLoss Gi y := by
  unfold lcoLoss looLoss
  exact sum_congr rfl fun i _ => by rw [lco_eq_loo hcl hii he i]

/-- The entries of `(K + lam I)⁻¹` the code builds for a block. -/
theorem eig_ginv_block (Q : Matrix ι ι F) (d : ι → F) (lam : F) (j k : ι) :
    eigM Q (fun m => 1 / (d m + lam)) j k = eigGinvBlock Q d lam j k := by
  rw [eigM_apply]; unfold eigGinvBlock
  exact sum_congr rfl fun m _ => by ring

/-! ### Observation weights: the `D K D` route -/

/-- The `D K D` route for the fit without the rows in `S`: if `bs` is the fit
of the twisted problem (kernel matrix `D K D`, response `D y`, no weights)
without them, `D bs` is the weighted fit without them. -/
theorem stat_twist_drop {K : Matrix ι ι F} {w s y bs : ι → F} {lam : F} (S : Finset ι)
    (hs : ∀ i, s i ^ 2 = w i)
    (hbs : Stat (dropW (fun _ => (1 : F)) S) (Matrix.diagonal s * K * Matrix.diagonal s)
      (fun i => s i * y i) lam bs) :
    Stat (dropW w S) K y lam (fun i => s i * bs i) := by
  intro i
  have h := hbs i
  have hD : (fun i => s i * bs i) = Matrix.diagonal s *ᵥ bs := by
    funext j; rw [Matrix.mulVec_diagonal]
  rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, ← hD] at h
  simp only [Matrix.mulVec_diagonal] at h
  by_cases hi : i ∈ S
  · simp only [dropW, hi, ↓reduceIte, zero_mul] at h ⊢
    linear_combination (s i) * h
  · simp only [dropW, hi, ↓reduceIte, one_mul] at h ⊢
    rw [← hs i]
    linear_combination (s i) * h

/-- **The weighted leave-cluster-out shortcut, as the code computes it.** The
code has `T = (D K D + lam I)⁻¹` with `D = diag(s)`, `s i ^ 2 = w i`, and
solves the block system `Σ k ∈ S, T j k * e k = (T D y) j`. Then `D` times
`lcoCoef` of the twisted problem is the weighted fit without the rows in `S`,
and `e j` is `s j` times the residual of row `j` in that fit. -/
theorem lco_twist {K T : Matrix ι ι F} {w s y : ι → F} {lam : F} (S : Finset ι)
    (hs : ∀ i, s i ^ 2 = w i)
    (hT : (Matrix.diagonal s * K * Matrix.diagonal s + lam • (1 : Matrix ι ι F)) * T = 1)
    {e : ι → F} (he : IsBlockResid T (fun i => s i * y i) S e) :
    Stat (dropW w S) K y lam (fun i => s i * lcoCoef T (fun i => s i * y i) S e i)
      ∧ ∀ j ∈ S,
        s j * (y j - (K *ᵥ fun i => s i * lcoCoef T (fun i => s i * y i) S e i) j) = e j := by
  refine ⟨stat_twist_drop S hs (lcoCoef_stat hT _ S he), fun j hj => ?_⟩
  have h := lco_resid_coef hT (fun i => s i * y i) S he j hj
  have hD : (fun i => s i * lcoCoef T (fun i => s i * y i) S e i)
      = Matrix.diagonal s *ᵥ lcoCoef T (fun i => s i * y i) S e := by
    funext k; rw [Matrix.mulVec_diagonal]
  rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, ← hD] at h
  simp only [Matrix.mulVec_diagonal] at h
  rw [← h]; ring

/-- So the squares the code adds up are `w j` times the squared residuals. -/
theorem lco_twist_sq {K T : Matrix ι ι F} {w s y : ι → F} {lam : F} (S : Finset ι)
    (hs : ∀ i, s i ^ 2 = w i)
    (hT : (Matrix.diagonal s * K * Matrix.diagonal s + lam • (1 : Matrix ι ι F)) * T = 1)
    {e : ι → F} (he : IsBlockResid T (fun i => s i * y i) S e) :
    ∀ j ∈ S, e j ^ 2
      = w j * (y j - (K *ᵥ fun i => s i * lcoCoef T (fun i => s i * y i) S e i) j) ^ 2 := by
  intro j hj
  rw [← (lco_twist S hs hT he).2 j hj, ← hs j]; ring

/-! ### The smoother-matrix form, and the Nystrom route -/

/-- The block system written with the smoother matrix `H = K Gi`:
`Σ k ∈ S, (1 - H) j k * e k = y j - (H y) j` is `lam` times the system with
`Gi`. -/
theorem lco_hat {K Gi : Matrix ι ι F} {lam : F}
    (hG : (K + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) (S : Finset ι) (e : ι → F)
    (j : ι) :
    ∑ k ∈ S, ((1 : Matrix ι ι F) - K * Gi) j k * e k - (y j - ((K * Gi) *ᵥ y) j)
      = lam * (∑ k ∈ S, Gi j k * e k - coef Gi y j) := by
  rw [hat_eq hG]
  have h1 : ∀ k, ((1 : Matrix ι ι F) - (1 - lam • Gi)) j k * e k = lam * (Gi j k * e k) := by
    intro k
    simp only [sub_sub_cancel, Matrix.smul_apply, smul_eq_mul]; ring
  rw [sum_congr rfl fun k _ => h1 k, ← mul_sum]
  simp only [Matrix.sub_mulVec, Matrix.one_mulVec, Matrix.smul_mulVec, Pi.sub_apply,
    Pi.smul_apply, smul_eq_mul, coef]
  ring

/-- **Leave-cluster-out for ridge regression on features**, the form
`nystrom_lco_loss()` uses: with `H = Φ B Φ'` the smoother matrix of the ridge
fit, `e` solves `Σ k ∈ S, (1 - H) j k * e k = y j - fit j` on `S` exactly when
it solves the block system of kernel ridge with kernel matrix `Φ Φ'`. For the
Nystrom features that matrix is `C W⁻¹ C'` (`nys_kernel`), so `e` holds the
residuals of the rows in `S` from the fit without them, with the landmarks
held fixed (`lco_resid_coef`). -/
theorem ridge_lco {Φ : Matrix ι κ F} {lam : F} {B : Matrix κ κ F} {Gi : Matrix ι ι F}
    (hl : lam ≠ 0) (hB : (Φᵀ * Φ + lam • (1 : Matrix κ κ F)) * B = 1)
    (hG : (Φ * Φᵀ + lam • (1 : Matrix ι ι F)) * Gi = 1) (y : ι → F) (S : Finset ι) (e : ι → F) :
    (∀ j ∈ S, ∑ k ∈ S, ((1 : Matrix ι ι F) - Φ * B * Φᵀ) j k * e k
        = y j - (Φ *ᵥ ridgeCoef B Φ y) j)
      ↔ IsBlockResid Gi y S e := by
  have key : ∀ j, ∑ k ∈ S, ((1 : Matrix ι ι F) - Φ * B * Φᵀ) j k * e k
      - (y j - (Φ *ᵥ ridgeCoef B Φ y) j) = lam * (∑ k ∈ S, Gi j k * e k - coef Gi y j) := by
    intro j
    rw [ridge_hat hB hG, ridge_fit_dual hB hG]
    have := lco_hat hG y S e j
    unfold coef at this ⊢
    rw [Matrix.mulVec_mulVec]
    exact this
  unfold IsBlockResid
  constructor
  · intro h j hj
    have := key j
    rw [h j hj, sub_self] at this
    have h2 := (mul_eq_zero.mp this.symm).resolve_left hl
    exact sub_eq_zero.mp h2
  · intro h j hj
    have := key j
    rw [h j hj, sub_self, mul_zero] at this
    exact sub_eq_zero.mp this

end RR.Krls
