import RR.Ols.Basic

/-!
# Cross-fitting: which rows train which model, and what "honest" means

For every nuisance `meep()` fills a matrix of out-of-fold predictions, one
column per learner. For fold `k` and learner `l` the code calls

  `fit_l <- spec$fit(X[tr, ], resp[tr], fam, weights[tr], hp)`
  `OOF[te, l] <- spec$predict(fit_l, X[te, ], fam)`

with `te` the rows of fold `k` and `tr` the rows of the other folds (for the
arm models `mu0`, `mu1`: the rows of the other folds that are in the arm).

A learner is modelled as **any** function from a set of training rows and the
data to a prediction function, with one requirement (`Learner.Local`): the
result depends on the data of the training rows only. That is what calling
`fit` with the subsetted `X[tr, ]`, `resp[tr]`, `weights[tr]` means. For a
randomised learner the random draws are part of the function (`meep()` passes
the same `seed` to every fit). Settings (`hp`) are a parameter of the
learner; see `tunedOof` for what `tune = "once"` does to them.

This file proves

* `oof_honest`: the out-of-fold prediction of row `i` is unchanged when the
  data (responses, predictors, weights, arm membership) of the rows of `i`'s
  own fold are changed in any way; `oofMat_honest`: so is every column of the
  matrix;
* `oof_honest_cluster`: when folds keep clusters together, it does not depend
  on any row of `i`'s cluster; `respectsClusters_iff`, `oof_cluster_leak`:
  what `meep()` checks for a fold vector given together with `cluster`, and
  that the condition is needed;
* `tuned_not_honest`: with settings chosen on all rows (`tune = "once"`) that
  is no longer so in general, as the documentation says;
* `oof_relabel`, `oof_rowEquiv`, `oof_equivariant`: fold labels and the order
  of the rows do not matter; a change of units of the response passes
  through a learner that respects it;
* `sanitize_eq`: the guard against absurd predictions;
* `slope_iff`, `slope_eq`: the residual-on-residual least-squares slope.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Meep

open Finset

variable {ι : Type*} [DecidableEq ι] {φ : Type*} [DecidableEq φ] {D α P : Type*}

/-- A learner: from the training rows `s` and the data `d` (one record per
row: response, predictors, weight) a prediction function on predictor
values. `P` is the type of a prediction (`Option K` when it can be `NA`). -/
abbrev Learner (ι D α P : Type*) := Finset ι → (ι → D) → α → P

/-- The fit uses the data of its training rows only. -/
def Learner.Local (L : Learner ι D α P) : Prop :=
  ∀ s d d', (∀ j ∈ s, d j = d' j) → L s d = L s d'

/-- The training rows for fold `k`: the eligible rows (`rows`: all rows, or
one treatment arm) outside fold `k`. `tr <- which(fold_id != k)`, intersected
with `arm_rows`. -/
def trainRows (f : ι → φ) (rows : Finset ι) (k : φ) : Finset ι :=
  rows.filter fun j => f j ≠ k

/-- The out-of-fold prediction of row `i`: from the model trained without
`i`'s fold, at `i`'s predictors `x i`. `none` (`NA`) when fewer than two
training rows are left. -/
def oof (L : Learner ι D α P) (f : ι → φ) (rows : Finset ι) (d : ι → D) (x : ι → α)
    (i : ι) : Option P :=
  if (trainRows f rows (f i)).card < 2 then none
  else some (L (trainRows f rows (f i)) d (x i))

/-- The out-of-fold matrix: column `l` is learner `l`. -/
def oofMat {κ : Type*} (Ls : κ → Learner ι D α P) (f : ι → φ) (rows : Finset ι)
    (d : ι → D) (x : ι → α) (i : ι) (l : κ) : Option P :=
  oof (Ls l) f rows d x i

theorem mem_trainRows {f : ι → φ} {rows : Finset ι} {k : φ} {j : ι} :
    j ∈ trainRows f rows k ↔ j ∈ rows ∧ f j ≠ k := by
  unfold trainRows; rw [mem_filter]

/-- A row is never among the training rows of its own fold. -/
theorem not_mem_trainRows_self (f : ι → φ) (rows : Finset ι) (i : ι) :
    i ∉ trainRows f rows (f i) := fun h => (mem_trainRows.mp h).2 rfl

/-- **Honesty of a column.** Change the data of the rows in `i`'s fold in
any way (their responses, predictors, weights), and which of them are
eligible; as long as the predictors `x i` at which row `i` is predicted stay
the same, its out-of-fold prediction does not change. In particular it does
not depend on `i`'s own response. -/
theorem oof_honest {L : Learner ι D α P} (hL : L.Local) (f : ι → φ) {rows rows' : Finset ι}
    {d d' : ι → D} (x : ι → α) (i : ι)
    (hd : ∀ j, f j ≠ f i → d j = d' j)
    (hrows : ∀ j, f j ≠ f i → (j ∈ rows ↔ j ∈ rows')) :
    oof L f rows d x i = oof L f rows' d' x i := by
  have ht : trainRows f rows (f i) = trainRows f rows' (f i) := by
    ext j
    rw [mem_trainRows, mem_trainRows]
    constructor
    · rintro ⟨h1, h2⟩; exact ⟨(hrows j h2).mp h1, h2⟩
    · rintro ⟨h1, h2⟩; exact ⟨(hrows j h2).mpr h1, h2⟩
  unfold oof
  rw [← ht, hL _ d d' (fun j hj => hd j (mem_trainRows.mp hj).2)]

/-- **Every column of the out-of-fold matrix is honest.** -/
theorem oofMat_honest {κ : Type*} {Ls : κ → Learner ι D α P} (hL : ∀ l, (Ls l).Local)
    (f : ι → φ) {rows : Finset ι} {d d' : ι → D} (x : ι → α) (i : ι)
    (hd : ∀ j, f j ≠ f i → d j = d' j) (l : κ) :
    oofMat Ls f rows d x i l = oofMat Ls f rows d' x i l :=
  oof_honest (hL l) f x i hd (fun _ _ => Iff.rfl)

/-- Folds keep clusters together. -/
def RespectsClusters {γ : Type*} (cl : ι → γ) (f : ι → φ) : Prop :=
  ∀ i j, cl i = cl j → f i = f j

/-- **Honesty with clusters.** When folds keep clusters together, the
out-of-fold prediction of row `i` does not depend on the data of any row of
`i`'s cluster. -/
theorem oof_honest_cluster {γ : Type*} {L : Learner ι D α P} (hL : L.Local) {cl : ι → γ}
    {f : ι → φ} (hf : RespectsClusters cl f) {rows : Finset ι} {d d' : ι → D} (x : ι → α)
    (i : ι) (hd : ∀ j, cl j ≠ cl i → d j = d' j) :
    oof L f rows d x i = oof L f rows d' x i :=
  oof_honest hL f x i (fun j hj => hd j fun h => hj (hf j i h)) (fun _ _ => Iff.rfl)

/-- **What `meep()` checks when it is given both a fold vector and
`cluster`**: the folds keep clusters together exactly when no row has a row
of its own cluster among the training rows of its fold. -/
theorem respectsClusters_iff [Fintype ι] {γ : Type*} (cl : ι → γ) (f : ι → φ) :
    RespectsClusters cl f ↔ ∀ i j, cl i = cl j → j ∉ trainRows f univ (f i) := by
  unfold RespectsClusters trainRows
  constructor
  · intro h i j hc hj
    exact (mem_filter.mp hj).2 (h j i hc.symm)
  · intro h i j hc
    by_contra hne
    exact h j i hc.symm (mem_filter.mpr ⟨mem_univ i, hne⟩)

/-- The learner that hands back the data of its training rows. -/
def recallL : Learner ι D α (ι → Option D) := fun s d _ j => if j ∈ s then some (d j) else none

theorem recallL_local : (recallL : Learner ι D α (ι → Option D)).Local := fun s d d' h => by
  funext x j
  unfold recallL
  split_ifs with hj
  · rw [h j hj]
  · rfl

/-- **The condition is needed**: when rows `i` and `j` of one cluster are in
different folds (and at least two rows train the model for `i`'s fold), there
is a learner that uses its training rows only whose out-of-fold prediction of
row `i` changes when the data of row `j` alone change. So with folds that
split a cluster the guarantee of `oof_honest_cluster` is lost, and `meep()`
stops instead of going on. -/
theorem oof_cluster_leak [Fintype ι] {γ : Type*} {cl : ι → γ} {f : ι → φ} {i j : ι}
    (hc : cl i = cl j) (hf : f j ≠ f i) (h2 : 2 ≤ (trainRows f univ (f i)).card)
    {d d' : ι → D} (hd : d j ≠ d' j) (x : ι → α) :
    (∀ k, cl k ≠ cl i → d k = d' k) →
      oof (recallL : Learner ι D α (ι → Option D)) f univ d x i
        ≠ oof (recallL : Learner ι D α (ι → Option D)) f univ d' x i := by
  intro _ h
  unfold oof at h
  rw [ite_eq_right (not_lt.mpr h2), ite_eq_right (not_lt.mpr h2)] at h
  have hj : j ∈ trainRows f univ (f i) := mem_filter.mpr ⟨mem_univ j, hf⟩
  have := congrFun (Option.some.inj h) j
  unfold recallL at this
  rw [ite_eq_left hj, ite_eq_left hj] at this
  exact hd (Option.some.inj this)

/-! ### Settings chosen on all rows -/

/-- `tune = "once"`: the settings are chosen from all the data and then
used in every fold. -/
def tunedOof {H : Type*} (Ls : H → Learner ι D α P) (tune : (ι → D) → H) (f : ι → φ)
    (rows : Finset ι) (d : ι → D) (x : ι → α) (i : ι) : Option P :=
  oof (Ls (tune d)) f rows d x i

/-- With the same settings the column is honest. -/
theorem tunedOof_honest {H : Type*} {Ls : H → Learner ι D α P} (hL : ∀ h, (Ls h).Local)
    (tune : (ι → D) → H) (f : ι → φ) {rows : Finset ι} {d d' : ι → D} (x : ι → α) (i : ι)
    (hd : ∀ j, f j ≠ f i → d j = d' j) (ht : tune d = tune d') :
    tunedOof Ls tune f rows d x i = tunedOof Ls tune f rows d' x i := by
  unfold tunedOof; rw [ht]; exact oof_honest (hL _) f x i hd (fun _ _ => Iff.rfl)

/-- **Settings chosen on all rows are a channel from a row's own response to
its out-of-fold prediction.** An example with four rows in two folds: every
learner of the family uses its training rows only, yet changing the response
of row 0 changes row 0's out-of-fold prediction. -/
theorem tuned_not_honest :
    ∃ (Ls : ℚ → Learner (Fin 4) ℚ Unit ℚ) (tune : (Fin 4 → ℚ) → ℚ) (f : Fin 4 → Fin 2)
      (d d' : Fin 4 → ℚ),
      (∀ h, (Ls h).Local) ∧ (∀ j, f j ≠ f 0 → d j = d' j) ∧
      tunedOof Ls tune f univ d (fun _ => ()) 0 ≠ tunedOof Ls tune f univ d' (fun _ => ()) 0 := by
  refine ⟨fun h _ _ _ => h, fun d => d 0, ![0, 0, 1, 1], ![0, 0, 0, 0], ![1, 0, 0, 0],
    fun h s d d' _ => rfl, ?_, ?_⟩
  · decide
  · unfold tunedOof oof; decide

/-! ### Invariances -/

/-- **Fold labels do not matter**: renaming the folds one-to-one gives the
same out-of-fold predictions. -/
theorem oof_relabel {φ' : Type*} [DecidableEq φ'] (L : Learner ι D α P) (f : ι → φ)
    {g : φ → φ'} (hg : Function.Injective g) (rows : Finset ι) (d : ι → D) (x : ι → α)
    (i : ι) : oof L (g ∘ f) rows d x i = oof L f rows d x i := by
  have ht : trainRows (g ∘ f) rows ((g ∘ f) i) = trainRows f rows (f i) := by
    ext j
    rw [mem_trainRows, mem_trainRows]
    simp only [Function.comp_apply, ne_eq, hg.eq_iff]
  unfold oof; rw [ht]

/-- **The order of the rows does not matter**, for a learner that does not
care about it: if `L'` on the reordered rows is `L` on the original ones,
the out-of-fold predictions are the reordered ones. -/
theorem oof_rowEquiv {ι' : Type*} [DecidableEq ι'] (e : ι' ≃ ι) {L : Learner ι D α P}
    {L' : Learner ι' D α P}
    (hL : ∀ (s : Finset ι) (d : ι → D), L' (s.map e.symm.toEmbedding) (d ∘ e) = L s d)
    (f : ι → φ) (rows : Finset ι) (d : ι → D) (x : ι → α) (i : ι') :
    oof L' (f ∘ e) (rows.map e.symm.toEmbedding) (d ∘ e) (x ∘ e) i = oof L f rows d x (e i) := by
  have ht : trainRows (f ∘ e) (rows.map e.symm.toEmbedding) ((f ∘ e) i)
      = (trainRows f rows (f (e i))).map e.symm.toEmbedding := by
    ext j
    simp only [mem_trainRows, mem_map_equiv, Equiv.symm_symm, Function.comp_apply]
  unfold oof
  rw [ht, card_map, hL]
  rfl

/-- **A change of the data that a learner passes through to its predictions**
(for example a change of units of a gaussian response, for `ols`) passes
through to the out-of-fold predictions. -/
theorem oof_equivariant {L : Learner ι D α P} (T : (ι → D) → (ι → D)) (τ : P → P)
    (hL : ∀ s d a, L s (T d) a = τ (L s d a)) (f : ι → φ) (rows : Finset ι) (d : ι → D)
    (x : ι → α) (i : ι) : oof L f rows (T d) x i = (oof L f rows d x i).map τ := by
  unfold oof; split_ifs
  · rfl
  · simp [hL]

/-! ### The guard against absurd predictions, and the residuals -/

section Field

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- An out-of-fold prediction beyond `lim` in absolute value is replaced by
`NA`. In the code `lim` is `1e6 * max(1, max |response|)` over **all** rows
of the nuisance. -/
def sanitize (lim p : K) : Option K := if lim < |p| then none else some p

/-- The guard does not act on a prediction within both limits; so the
sanitised matrix is as honest as the raw one unless a prediction is absurd. -/
theorem sanitize_eq {lim lim' p : K} (h : |p| ≤ lim) (h' : |p| ≤ lim') :
    sanitize lim p = sanitize lim' p := by
  simp [sanitize, not_lt.mpr h, not_lt.mpr h']

variable {ι' : Type*} [Fintype ι']

/-- The residuals returned: `y_resid = y - y_hat_oof`, `d_resid = d - d_hat_oof`. -/
def residual (y yhat : ι' → K) : ι' → K := fun i => y i - yhat i

/-- **The residual-on-residual slope.** `θ` minimises
`Σ (yres i - θ * dres i)²` exactly when `θ * Σ dres² = Σ dres * yres`. -/
theorem slope_iff (yres dres : ι' → K) (θ : K) :
    Ols.IsOLS (fun _ => (1 : K)) (fun i (_ : Unit) => dres i) yres (fun _ => θ)
      ↔ θ * ∑ i, dres i ^ 2 = ∑ i, dres i * yres i := by
  rw [Ols.isOLS_iff_normal (fun _ => zero_le_one)]
  unfold Ols.Normal Ols.score Ols.resid Ols.fit
  simp only [Fintype.sum_unique, forall_const, one_mul]
  have : ∑ i, dres i * (yres i - dres i * θ)
      = ∑ i, dres i * yres i - θ * ∑ i, dres i ^ 2 := by
    rw [mul_sum, ← sum_sub_distrib]; exact sum_congr rfl fun i _ => by ring
  rw [this]
  constructor <;> intro h <;> linarith

/-- So the slope is `Σ dres * yres / Σ dres²`. -/
theorem slope_eq {yres dres : ι' → K} (h : ∑ i, dres i ^ 2 ≠ 0) (θ : K) :
    Ols.IsOLS (fun _ => (1 : K)) (fun i (_ : Unit) => dres i) yres (fun _ => θ)
      ↔ θ = (∑ i, dres i * yres i) / ∑ i, dres i ^ 2 := by
  rw [slope_iff, eq_div_iff h]

end Field

end RR.Meep
