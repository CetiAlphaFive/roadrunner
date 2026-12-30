import RR.Meep.Folds

/-!
# Cross-validation inside a learner, with clusters

Some learners choose a setting by their own cross-validation on the rows they
are given: `bgam()` the number of steps `mstop`, `plda()` the penalty `lambda`
and the number of vectors `K`, `enet()` the penalty `lambda`. Called from
`meep()` they are given the training rows `s` of an outer fold (or all rows,
for the final fits and for `tune = "once"`), and split **those** rows into
inner folds. The inner validation prediction of a row `i ∈ s` is the
prediction of the model fitted on the rows of `s` outside `i`'s inner fold:
`oof L g s d x i` of `Crossfit.lean`, with `rows := s` and `g` the inner folds.

With `cluster`, `meep()` now hands the clusters of the training rows to these
learners, and they deal their inner folds at the cluster level
(`.rr_cluster_folds()`, which calls `build_folds()` on the clusters present
among the rows given). This file proves

* `subFold_respects`, `card_subFold`, `subFold_card_clusters`,
  `subFold_nonempty`: the dealing restricted to a set of rows `s` keeps every
  cluster of `s` in one inner fold; the inner folds hold equally many of the
  clusters present in `s`, up to one; no inner fold is empty when there are at
  least `K` clusters in `s`;
* `inner_honest_cluster`: when the inner folds keep the clusters of `s`
  together, the inner validation prediction of a row does not depend on any
  row of its own cluster;
* `nested_inner_honest`: so, inside outer fold `k`, it depends neither on the
  rows of its own cluster nor on the rows of outer fold `k`;
* `inner_cluster_leak`: the condition is needed. With inner folds that split a
  cluster (row-level folds, what the learners drew before) there is a learner
  that uses its training rows only whose inner validation prediction of a row
  changes with the data of another row of its cluster alone;
* `cvLearner_local`, `nested_oof_honest_cluster`: a learner that chooses its
  setting from its inner validation predictions still uses its training rows
  only, so the outer out-of-fold prediction of the composed procedure is
  honest for clusters as before (`oof_honest_cluster`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Meep

open Finset

variable {ι : Type*} [DecidableEq ι] {φ : Type*} [DecidableEq φ] {D α P : Type*}

/-- Folds keep clusters together among the rows of `s` (the rows a learner is
given). Nothing is asked of the other rows. -/
def RespectsClustersOn {γ : Type*} (s : Finset ι) (cl : ι → γ) (g : ι → φ) : Prop :=
  ∀ i ∈ s, ∀ j ∈ s, cl i = cl j → g i = g j

/-- Folds that keep clusters together do so among any set of rows. -/
theorem RespectsClusters.on {γ : Type*} {cl : ι → γ} {g : ι → φ} (h : RespectsClusters cl g)
    (s : Finset ι) : RespectsClustersOn s cl g := fun i _ j _ hc => h i j hc

/-! ### The dealing restricted to a set of rows -/

/-- The inner fold of row `i` (from zero) when the clusters present among the
rows `s` are dealt into `K` folds: `cpos` is the position of each cluster
present in `s` in the shuffled order of those clusters. Rows outside `s` are
not in the inner cross-validation; the value given to them (zero) is never
used. In the code the learner is called with the rows of `s` only:
`build_folds(length(tr), K, cluster[tr])`. -/
def subFold {γ : Type*} [DecidableEq γ] {m : ℕ} (K : ℕ) (s : Finset ι) (cl : ι → γ)
    (cpos : {c // c ∈ s.image cl} ≃ Fin m) (i : ι) : ℕ :=
  if h : i ∈ s then (cpos ⟨cl i, mem_image_of_mem cl h⟩).val % K else 0

theorem subFold_lt {γ : Type*} [DecidableEq γ] {m : ℕ} {K : ℕ} (hK : 0 < K) (s : Finset ι)
    (cl : ι → γ) (cpos : {c // c ∈ s.image cl} ≃ Fin m) (i : ι) : subFold K s cl cpos i < K := by
  unfold subFold
  split_ifs
  · exact Nat.mod_lt _ hK
  · exact hK

/-- **The restricted dealing keeps the clusters of `s` together.** -/
theorem subFold_respects {γ : Type*} [DecidableEq γ] {m : ℕ} (K : ℕ) (s : Finset ι)
    (cl : ι → γ) (cpos : {c // c ∈ s.image cl} ≃ Fin m) :
    RespectsClustersOn s cl (subFold K s cl cpos) := by
  intro i hi j hj h
  unfold subFold
  rw [dite_eq_left hi, dite_eq_left hj]
  have e : (⟨cl i, mem_image_of_mem cl hi⟩ : {c // c ∈ s.image cl})
      = ⟨cl j, mem_image_of_mem cl hj⟩ := Subtype.ext h
  rw [e]

/-- `m` is the number of clusters present among the rows of `s`. -/
theorem subFold_card_clusters {γ : Type*} [DecidableEq γ] {m : ℕ} (s : Finset ι) (cl : ι → γ)
    (cpos : {c // c ∈ s.image cl} ≃ Fin m) : (s.image cl).card = m := by
  have := Fintype.card_congr cpos
  rwa [Fintype.card_coe, Fintype.card_fin] at this

/-- **Balance at the cluster level**: inner fold `k < K` holds `m / K` of the
`m` clusters present in `s`, plus one if `k < m mod K`. -/
theorem card_subFold {γ : Type*} [DecidableEq γ] {m : ℕ} {K : ℕ} (hK : 0 < K) (s : Finset ι)
    (cl : ι → γ) (cpos : {c // c ∈ s.image cl} ≃ Fin m) {k : ℕ} (hk : k < K) :
    (univ.filter fun c : {c // c ∈ s.image cl} => (cpos c).val % K = k).card
      = m / K + if k < m % K then 1 else 0 :=
  card_clusterFold hK cpos hk

/-- With at least `K` clusters among the rows of `s`, every inner fold holds
a row of `s`. -/
theorem subFold_nonempty {γ : Type*} [DecidableEq γ] {m : ℕ} {K : ℕ} (hK : 0 < K) (hKm : K ≤ m)
    (s : Finset ι) (cl : ι → γ) (cpos : {c // c ∈ s.image cl} ≃ Fin m) {k : ℕ} (hk : k < K) :
    ∃ i ∈ s, subFold K s cl cpos i = k := by
  obtain ⟨c, hc⟩ := dealFold_nonempty hK hKm cpos hk
  obtain ⟨i, hi, hci⟩ := mem_image.mp c.2
  refine ⟨i, hi, ?_⟩
  unfold subFold
  rw [dite_eq_left hi]
  have e : (⟨cl i, mem_image_of_mem cl hi⟩ : {c // c ∈ s.image cl}) = c := Subtype.ext hci
  rw [e]
  exact (mem_filter.mp hc).2

/-! ### Honesty of the inner validation predictions -/

/-- **Inner honesty with clusters.** A learner is given the rows `s` and
splits them into inner folds `g` that keep the clusters of `s` together. Then
the inner validation prediction of a row `i` of `s` does not depend on the
data of any row of `i`'s cluster. This is `oof_honest_cluster` for the split
of `s`, asking of the folds only what concerns the rows of `s`. -/
theorem inner_honest_cluster {γ : Type*} {L : Learner ι D α P} (hL : L.Local) {cl : ι → γ}
    {g : ι → φ} {s : Finset ι} (hg : RespectsClustersOn s cl g) {d d' : ι → D} (x : ι → α)
    {i : ι} (hi : i ∈ s) (hd : ∀ j ∈ s, cl j ≠ cl i → d j = d' j) :
    oof L g s d x i = oof L g s d' x i := by
  have h := hL (trainRows g s (g i)) d d' (fun j hj => by
    obtain ⟨hjs, hne⟩ := mem_trainRows.mp hj
    exact hd j hjs (fun hc => hne (hg j hjs i hi hc)))
  unfold oof
  rw [h]

/-- **Nested cross-fitting.** Outer folds `f`; the learner called for outer
fold `k` is given the rows outside it, `trainRows f rows k`, and validates on
inner folds `g` that keep the clusters of those rows together. The inner
validation prediction of a training row `i` then depends neither on the rows
of `i`'s own cluster nor on the rows of outer fold `k`: it is unchanged when
the data of all of them change in any way. -/
theorem nested_inner_honest {γ ψ : Type*} [DecidableEq ψ] {L : Learner ι D α P} (hL : L.Local)
    {cl : ι → γ} (f : ι → φ) (rows : Finset ι) (k : φ) {g : ι → ψ}
    (hg : RespectsClustersOn (trainRows f rows k) cl g) {d d' : ι → D} (x : ι → α) {i : ι}
    (hi : i ∈ trainRows f rows k) (hd : ∀ j, f j ≠ k → cl j ≠ cl i → d j = d' j) :
    oof L g (trainRows f rows k) d x i = oof L g (trainRows f rows k) d' x i :=
  inner_honest_cluster hL hg x hi (fun j hj hc => hd j (mem_trainRows.mp hj).2 hc)

/-- The same with the inner folds the code deals: the clusters present among
the training rows of outer fold `k`, dealt into `K` inner folds. -/
theorem nested_subFold_honest {γ : Type*} [DecidableEq γ] {L : Learner ι D α P} (hL : L.Local)
    {cl : ι → γ} (f : ι → φ) (rows : Finset ι) (k : φ) {m : ℕ} (K : ℕ)
    (cpos : {c // c ∈ (trainRows f rows k).image cl} ≃ Fin m) {d d' : ι → D} (x : ι → α)
    {i : ι} (hi : i ∈ trainRows f rows k) (hd : ∀ j, f j ≠ k → cl j ≠ cl i → d j = d' j) :
    oof L (subFold K (trainRows f rows k) cl cpos) (trainRows f rows k) d x i
      = oof L (subFold K (trainRows f rows k) cl cpos) (trainRows f rows k) d' x i :=
  nested_inner_honest hL f rows k (subFold_respects K _ cl cpos) x hi hd

/-- **The condition is needed.** When rows `i` and `j` of `s` are of one
cluster and in different inner folds (and at least two rows train the model
for `i`'s inner fold), there is a learner that uses its training rows only
whose inner validation prediction of row `i` changes when the data of row `j`
alone change. Inner folds drawn over the rows, as `bgam()` and `plda()` drew
them before they were given the clusters, split clusters in general. -/
theorem inner_cluster_leak {γ : Type*} {cl : ι → γ} {g : ι → φ} {s : Finset ι} {i j : ι}
    (hj : j ∈ s) (hc : cl i = cl j) (hg : g j ≠ g i) (h2 : 2 ≤ (trainRows g s (g i)).card)
    {d d' : ι → D} (hd : d j ≠ d' j) (x : ι → α) :
    oof (recallL : Learner ι D α (ι → Option D)) g s d x i
      ≠ oof (recallL : Learner ι D α (ι → Option D)) g s d' x i := by
  intro h
  unfold oof at h
  rw [ite_eq_right (not_lt.mpr h2), ite_eq_right (not_lt.mpr h2)] at h
  have hjt : j ∈ trainRows g s (g i) := mem_trainRows.mpr ⟨hj, hg⟩
  have := congrFun (Option.some.inj h) j
  unfold recallL at this
  rw [ite_eq_left hjt, ite_eq_left hjt] at this
  exact hd (Option.some.inj this)

/-! ### The composed procedure -/

/-- A learner that chooses its setting by its own cross-validation. Given the
rows `s` it splits them into inner folds `g s`, computes the inner validation
predictions of every candidate setting `h`, lets `sel` choose a setting from
them and the data, and fits that setting on all of `s`. `x` holds the
predictors of the rows (at which the inner predictions are made). -/
def cvLearner {H ψ : Type*} [DecidableEq ψ] (Ls : H → Learner ι D α P) (g : Finset ι → ι → ψ)
    (x : ι → α) (sel : Finset ι → (H → ι → Option P) → (ι → D) → H) : Learner ι D α P :=
  fun s d => Ls (sel s (fun h i => oof (Ls h) (g s) s d x i) d) s d

/-- The choice looks at the validation predictions and the data of the rows
it was given only (their losses, in the code). -/
def SelLocal {H : Type*} (sel : Finset ι → (H → ι → Option P) → (ι → D) → H) : Prop :=
  ∀ s v v' d d', (∀ h, ∀ j ∈ s, v h j = v' h j) → (∀ j ∈ s, d j = d' j) → sel s v d = sel s v' d'

/-- **A learner with inner cross-validation uses its training rows only**,
whatever its inner folds are. -/
theorem cvLearner_local {H ψ : Type*} [DecidableEq ψ] {Ls : H → Learner ι D α P}
    (hL : ∀ h, (Ls h).Local) (g : Finset ι → ι → ψ) (x : ι → α)
    {sel : Finset ι → (H → ι → Option P) → (ι → D) → H} (hsel : SelLocal sel) :
    (cvLearner Ls g x sel).Local := by
  intro s d d' h
  have hv : ∀ h', ∀ j ∈ s, oof (Ls h') (g s) s d x j = oof (Ls h') (g s) s d' x j := by
    intro h' j _
    have e := hL h' (trainRows (g s) s (g s j)) d d'
      (fun r hr => h r (mem_trainRows.mp hr).1)
    unfold oof
    rw [e]
  unfold cvLearner
  rw [hsel s _ _ d d' hv h, hL _ s d d' h]

/-- **The composed procedure is honest for clusters.** Outer folds that keep
clusters together, and a learner that chooses its setting by inner
cross-validation: the outer out-of-fold prediction of row `i` does not depend
on any row of `i`'s cluster. (This held before the inner folds were given
the clusters; what they add is `nested_inner_honest`, about the inner
validation predictions that drive the choice.) -/
theorem nested_oof_honest_cluster {γ H ψ : Type*} [DecidableEq ψ] {Ls : H → Learner ι D α P}
    (hL : ∀ h, (Ls h).Local) (g : Finset ι → ι → ψ)
    {sel : Finset ι → (H → ι → Option P) → (ι → D) → H} (hsel : SelLocal sel)
    {cl : ι → γ} {f : ι → φ} (hf : RespectsClusters cl f) {rows : Finset ι} {d d' : ι → D}
    (x : ι → α) (i : ι) (hd : ∀ j, cl j ≠ cl i → d j = d' j) :
    oof (cvLearner Ls g x sel) f rows d x i = oof (cvLearner Ls g x sel) f rows d' x i :=
  oof_honest_cluster (cvLearner_local hL g x hsel) hf x i hd

end RR.Meep
