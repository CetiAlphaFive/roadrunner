import RR.Meep.Inner

/-!
# The inner validation of `krls()`: leaving rows, or clusters, out

`krls()` chooses its penalty `lambda` by an inner validation that needs no
refit. By default it is leave-one-out: the inner folds are the rows
themselves. With `cluster` it is leave-cluster-out: the inner folds are the
clusters (`RR/Krls/Block.lean` proves that the number the code computes for a
row is its residual in the fit without its cluster). In the terms of
`Inner.lean` these are `oof L g s d x i` with `g := id` and with `g := cl`.

* `trainRows_cluster`: with the clusters as inner folds, the model that
  predicts row `i` is fitted on the rows of the other clusters;
* `cluster_folds_respect`, `lco_inner_honest`, `nested_lco_honest`: so the
  inner validation prediction of a row does not depend on any row of its own
  cluster, nor, inside `meep()`, on the rows of the outer fold;
* `loo_inner_leak`: leave-one-out does not have this property. With two rows
  of one cluster among the rows given, there is a learner that uses its
  training rows only whose leave-one-out prediction of one changes with the
  data of the other alone. This is what `meep(cluster = )` did with `krls`
  before it passed the clusters on.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Meep

open Finset

variable {ι : Type*} [DecidableEq ι] {φ : Type*} [DecidableEq φ] {D α P : Type*}

/-- The clusters, taken as inner folds, keep clusters together. -/
theorem cluster_folds_respect {γ : Type*} (s : Finset ι) (cl : ι → γ) :
    RespectsClustersOn s cl cl := fun _ _ _ _ h => h

/-- With the clusters as inner folds, the model behind the validation
prediction of row `i` is fitted on the rows of `s` in other clusters. -/
theorem trainRows_cluster {γ : Type*} [DecidableEq γ] (s : Finset ι) (cl : ι → γ) (i : ι) :
    trainRows cl s (cl i) = s.filter fun j => cl j ≠ cl i := by
  ext j
  rw [mem_trainRows, mem_filter]

/-- **Leave-cluster-out is honest for clusters.** The leave-cluster-out
prediction of a row `i` of `s` does not depend on the data of any row of `i`'s
cluster. -/
theorem lco_inner_honest {γ : Type*} [DecidableEq γ] {L : Learner ι D α P} (hL : L.Local)
    {cl : ι → γ} {s : Finset ι} {d d' : ι → D} (x : ι → α) {i : ι} (hi : i ∈ s)
    (hd : ∀ j ∈ s, cl j ≠ cl i → d j = d' j) :
    oof L cl s d x i = oof L cl s d' x i :=
  inner_honest_cluster hL (cluster_folds_respect s cl) x hi hd

/-- Inside `meep()`: for the `krls` fit of outer fold `k`, the
leave-cluster-out prediction of a training row depends neither on the rows of
its own cluster nor on the rows of outer fold `k`. -/
theorem nested_lco_honest {γ : Type*} [DecidableEq γ] {L : Learner ι D α P} (hL : L.Local)
    {cl : ι → γ} (f : ι → φ) (rows : Finset ι) (k : φ) {d d' : ι → D} (x : ι → α) {i : ι}
    (hi : i ∈ trainRows f rows k) (hd : ∀ j, f j ≠ k → cl j ≠ cl i → d j = d' j) :
    oof L cl (trainRows f rows k) d x i = oof L cl (trainRows f rows k) d' x i :=
  nested_inner_honest hL f rows k (cluster_folds_respect _ cl) x hi hd

/-- **Leave-one-out leaks within a cluster.** With the rows as inner folds
and two distinct rows `i`, `j` of one cluster among the rows given (and at
least two rows besides `i`), there is a learner that uses its training rows
only whose leave-one-out prediction of row `i` changes when the data of row
`j` alone change. -/
theorem loo_inner_leak {γ : Type*} {cl : ι → γ} {s : Finset ι} {i j : ι} (hj : j ∈ s)
    (hc : cl i = cl j) (hij : j ≠ i) (h2 : 2 ≤ (trainRows id s (id i)).card) {d d' : ι → D}
    (hd : d j ≠ d' j) (x : ι → α) :
    oof (recallL : Learner ι D α (ι → Option D)) id s d x i
      ≠ oof (recallL : Learner ι D α (ι → Option D)) id s d' x i :=
  inner_cluster_leak (cl := cl) (g := id) hj hc hij h2 hd x

end RR.Meep
