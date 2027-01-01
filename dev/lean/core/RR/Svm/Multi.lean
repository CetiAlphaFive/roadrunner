import RR.Svm.Classify

/-!
# More than two classes: one classifier per pair, then a vote

For `k` classes `svm()` fits one two-class machine for every pair `c < d`
(on the rows of those two classes, `c` coded `1` and `d` coded `-1`) and a new
row gets the class with the most wins, the first such class in the order of
the factor levels when several tie.

* `votes win c`: the wins of class `c`, where `win c d` (for `c < d`) says
  that the machine of the pair chose `c` (its decision value is positive).
* `IsPred v c`: `c` has the most votes and every earlier class has strictly
  fewer. `isPred_unique`, `exists_isPred`: exactly one class qualifies.
* `votes_le`: no class has more than `k - 1` wins.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Svm

open Finset

/-- Wins of class `c` over the machines of all pairs. -/
def votes {k : ℕ} (win : Fin k → Fin k → Bool) (c : Fin k) : ℕ :=
  (univ.filter fun d => c < d ∧ win c d = true).card
    + (univ.filter fun d => d < c ∧ win d c = false).card

/-- `c` is the predicted class for the votes `v`. -/
def IsPred {k : ℕ} (v : Fin k → ℕ) (c : Fin k) : Prop :=
  (∀ d, v d ≤ v c) ∧ ∀ d, d < c → v d < v c

theorem isPred_unique {k : ℕ} {v : Fin k → ℕ} {c c' : Fin k}
    (h : IsPred v c) (h' : IsPred v c') : c = c' := by
  rcases lt_trichotomy c c' with hlt | heq | hgt
  · exact absurd (h'.2 c hlt) (not_lt.mpr (h.1 c'))
  · exact heq
  · exact absurd (h.2 c' hgt) (not_lt.mpr (h'.1 c))

theorem exists_isPred {k : ℕ} (hk : 0 < k) (v : Fin k → ℕ) : ∃ c, IsPred v c := by
  obtain ⟨m, _, hm⟩ := Finset.exists_max_image univ v ⟨⟨0, hk⟩, mem_univ _⟩
  have hne : (univ.filter fun d => v d = v m).Nonempty := ⟨m, by simp⟩
  refine ⟨(univ.filter fun d => v d = v m).min' hne, ?_, ?_⟩
  · have hmem := Finset.min'_mem _ hne
    rw [(mem_filter.mp hmem).2]; exact fun d => hm d (mem_univ d)
  · intro d hd
    have hmem := Finset.min'_mem _ hne
    rw [(mem_filter.mp hmem).2]
    refine lt_of_le_of_ne (hm d (mem_univ d)) fun heq => ?_
    have := Finset.min'_le (univ.filter fun d => v d = v m) d (mem_filter.mpr ⟨mem_univ d, heq⟩)
    exact absurd hd (not_lt.mpr this)

/-- A class wins at most `k - 1` times. -/
theorem votes_le {k : ℕ} (win : Fin k → Fin k → Bool) (c : Fin k) : votes win c ≤ k - 1 := by
  unfold votes
  have hdisj : Disjoint (univ.filter fun d => c < d ∧ win c d = true)
      (univ.filter fun d => d < c ∧ win d c = false) := by
    rw [Finset.disjoint_filter]
    intro d _ h1 h2; exact absurd h1.1 (not_lt.mpr h2.1.le)
  rw [← Finset.card_union_of_disjoint hdisj]
  have hsub : (univ.filter fun d => c < d ∧ win c d = true)
      ∪ (univ.filter fun d => d < c ∧ win d c = false) ⊆ univ.erase c := by
    intro d hd
    rw [mem_union, mem_filter, mem_filter] at hd
    rw [mem_erase]
    rcases hd with ⟨_, h, _⟩ | ⟨_, h, _⟩
    · exact ⟨h.ne', mem_univ _⟩
    · exact ⟨h.ne, mem_univ _⟩
  have := Finset.card_le_card hsub
  rwa [Finset.card_erase_of_mem (mem_univ c), Finset.card_univ, Fintype.card_fin] at this

end RR.Svm
