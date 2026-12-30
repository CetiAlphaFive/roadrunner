import RR.Prelude
import Mathlib.Data.Int.CardIntervalMod
import RR.Meep.Crossfit

/-!
# Fold construction

`build_folds(n, K, cluster, seed)` (R/meep.R) draws a random order of the
rows, `ord <- sample.int(n)`, and deals the folds out along it:
`fid[ord] <- rep_len(1:K, n)`. With `cluster` it does the same to the distinct
clusters and gives every row the fold of its cluster. The specification is
deterministic **given the order drawn**: `pos i` is the position of row `i`
in `ord`, counted from zero, and the fold of row `i` is `pos i mod K` (the
code's label is that plus one). How the order is drawn is not modelled.

A fold vector supplied by the user (`folds` of length `n`) is used as it is:
any function from rows to labels. Nothing in this file is needed for the
honesty theorems of `Crossfit.lean`, which hold for every fold assignment.

This file proves

* `card_dealFold`: fold `k` has `n / K` rows, plus one when `k < n mod K`;
* `dealFold_balanced`, `dealFold_nonempty`: fold sizes differ by at most one,
  and no fold is empty when `K ≤ n`;
* `clusterFold_respects`, `card_clusterFold`: with clusters, every cluster
  lies in one fold and the folds hold equally many clusters, up to one.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Meep

open Finset

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The fold of row `i` (from zero) when `pos i` is its position in the
shuffled order: folds are dealt round-robin. -/
def dealFold {n : ℕ} (K : ℕ) (pos : ι ≃ Fin n) (i : ι) : ℕ := (pos i).val % K

/-- The fold of row `i` with clusters: the fold dealt to its cluster, `cpos`
being the position of each distinct cluster in the shuffled cluster order. -/
def clusterFold {γ : Type*} {m : ℕ} (K : ℕ) (cpos : γ ≃ Fin m) (cl : ι → γ) (i : ι) : ℕ :=
  (cpos (cl i)).val % K

theorem dealFold_lt {n : ℕ} {K : ℕ} (hK : 0 < K) (pos : ι ≃ Fin n) (i : ι) :
    dealFold K pos i < K := Nat.mod_lt _ hK

/-- **Fold sizes.** Fold `k < K` has `n / K` rows, plus one if `k < n mod K`. -/
theorem card_dealFold {n : ℕ} {K : ℕ} (hK : 0 < K) (pos : ι ≃ Fin n) {k : ℕ} (hk : k < K) :
    (univ.filter fun i => dealFold K pos i = k).card = n / K + if k < n % K then 1 else 0 := by
  have h1 : (univ.filter fun i => dealFold K pos i = k).card
      = ((range n).filter fun r => r % K = k).card := by
    refine card_bij (fun i _ => (pos i).val) ?_ ?_ ?_
    · intro i hi
      rw [mem_filter] at hi ⊢
      exact ⟨mem_range.mpr (pos i).isLt, hi.2⟩
    · intro i _ j _ h
      exact pos.injective (Fin.ext h)
    · intro r hr
      rw [mem_filter, mem_range] at hr
      refine ⟨pos.symm ⟨r, hr.1⟩, ?_, by simp⟩
      rw [mem_filter]
      exact ⟨mem_univ _, by simp [dealFold, hr.2]⟩
  have h2 : ((range n).filter fun r => r % K = k).card = Nat.count (· ≡ k [MOD K]) n := by
    rw [Nat.count_eq_card_filter_range]
    congr 1
    ext r
    simp only [mem_filter, Nat.ModEq, Nat.mod_eq_of_lt hk]
  rw [h1, h2, Nat.count_modEq_card n hK k, Nat.mod_eq_of_lt hk]

/-- **Balance**: two folds differ in size by at most one. -/
theorem dealFold_balanced {n : ℕ} {K : ℕ} (hK : 0 < K) (pos : ι ≃ Fin n) {k k' : ℕ}
    (hk : k < K) (hk' : k' < K) :
    (univ.filter fun i => dealFold K pos i = k).card
      ≤ (univ.filter fun i => dealFold K pos i = k').card + 1 := by
  rw [card_dealFold hK pos hk, card_dealFold hK pos hk']
  split_ifs <;> omega

/-- With `K ≤ n` (which `build_folds()` requires) no fold is empty. -/
theorem dealFold_nonempty {n : ℕ} {K : ℕ} (hK : 0 < K) (hKn : K ≤ n) (pos : ι ≃ Fin n)
    {k : ℕ} (hk : k < K) : (univ.filter fun i => dealFold K pos i = k).Nonempty := by
  rw [← card_pos, card_dealFold hK pos hk]
  have : 0 < n / K := Nat.div_pos hKn hK
  omega

/-- **With clusters, every cluster lies in one fold.** -/
theorem clusterFold_respects {γ : Type*} {m : ℕ} (K : ℕ) (cpos : γ ≃ Fin m) (cl : ι → γ) :
    RespectsClusters cl (clusterFold K cpos cl) := fun i j h => by
  unfold clusterFold; rw [h]

/-- The folds hold equally many clusters, up to one: fold `k` holds `m / K`
of the `m` clusters, plus one if `k < m mod K`. (The numbers of rows can
differ by more when clusters differ in size.) -/
theorem card_clusterFold {γ : Type*} [Fintype γ] [DecidableEq γ] {m : ℕ} {K : ℕ}
    (hK : 0 < K) (cpos : γ ≃ Fin m) {k : ℕ} (hk : k < K) :
    (univ.filter fun c : γ => (cpos c).val % K = k).card
      = m / K + if k < m % K then 1 else 0 :=
  card_dealFold (ι := γ) hK cpos hk

end RR.Meep
