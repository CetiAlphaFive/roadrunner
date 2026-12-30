import RR.Ferns.Ensemble

/-!
# Random ferns: what does not change the fit

Throughout, "the same draws" means the same drawn rows for thresholds, the
same masks and the same bags.

* **Strictly increasing transformations of numeric predictors.**
  `eval_mapThr`, `leafIdx_mapThr`: if every numeric column is transformed by
  a strictly increasing function and every threshold by the same function,
  each test gives each row the same outcome, so leaves, counts, scores and
  predictions are unchanged.
  - The threshold of an integer column is the value of a drawn row, so with
    the same drawn row the new threshold *is* the transformed old one
    (`intThr_map`): **the integer test is invariant.**
  - The threshold of a real column is the midpoint of two drawn values, and
    the midpoint of the transformed values is not the transformed midpoint in
    general: **the midpoint test is not invariant** (`midTest_not_invariant`
    is a counterexample with `v ↦ v ^ 3`). It is invariant under increasing
    affine maps (`midThr_map_affine`), and for any strictly increasing map the
    outcome can change only for rows whose value lies strictly between the
    two drawn values (`midTest_outside`).
* **Class labels.** Renaming the classes renames the ratios
  (`leafRatio_relabel`); the predicted class is renamed with them when the
  largest score is unique (`isPred_relabel_of_unique`). Between tied classes
  the first in level order wins, which a renaming can change.
* **Row order and repeated rows.** The fit depends on the training rows only
  through the total multiplicity of each (`Fern.leafRatio_comp`): reordering
  the rows together with the bags, or replacing a row drawn twice by two rows
  drawn once, changes nothing.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Ferns

open Finset

/-! ### Transformations of numeric predictors -/

section mono

variable {P K K' : Type*} [LinearOrder K] [LinearOrder K']

/-- Transform the numeric columns of a row, column by column. -/
def Row.mapNum (φ : P → K → K') (x : Row P K) : Row P K' :=
  ⟨fun j => (x.num j).map (φ j), x.lev⟩

/-- Transform the threshold of a test by the transformation of its column. -/
def Test.mapThr (φ : P → K → K') : Test P K → Test P K'
  | .thr j t => .thr j (t.map (φ j))
  | .sub j m => .sub j m

/-- A strictly increasing transformation applied to the data and to the
threshold leaves the outcome of every test unchanged. -/
theorem eval_mapThr (φ : P → K → K') (hφ : ∀ j, StrictMono (φ j)) (t : Test P K) (x : Row P K) :
    (t.mapThr φ).eval (x.mapNum φ) = t.eval x := by
  cases t with
  | thr j t =>
    cases t with
    | none => rfl
    | some t =>
      cases h : x.num j with
      | none => simp [Test.mapThr, Test.eval, Row.mapNum, h]
      | some v => simp [Test.mapThr, Test.eval, Row.mapNum, h, (hφ j).lt_iff_lt]
  | sub j m => rfl

/-- So every row stays in its leaf. -/
theorem leafIdx_mapThr {D : ℕ} (φ : P → K → K') (hφ : ∀ j, StrictMono (φ j))
    (f : Fin D → Test P K) (x : Row P K) :
    leafIdx (fun d => (f d).mapThr φ) (x.mapNum φ) = leafIdx f x := by
  unfold leafIdx
  congr 1
  funext d
  exact eval_mapThr φ hφ (f d) x

/-- The integer test: the threshold drawn from the transformed data with the
same row is the transformed threshold. -/
theorem intThr_map (φ : P → K → K') (x : Row P K) (j : P) :
    (x.mapNum φ).num j = (x.num j).map (φ j) := rfl

end mono

section mid

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

/-- The midpoint threshold commutes with affine maps. -/
theorem midThr_map_affine (α β : K) (a b : Option K) :
    midThr (a.map fun v => α * v + β) (b.map fun v => α * v + β) =
      (midThr a b).map fun v => α * v + β := by
  cases a <;> cases b <;> simp [midThr]
  ring

/-- The midpoint of a value drawn twice is that value, whatever the
transformation. -/
theorem midThr_self (a : K) : midThr (some a) (some a) = some a := by
  simp [midThr]

/-- For any strictly increasing `φ`, the midpoint test with the same two
drawn rows gives the same outcome on the transformed data for every value
that is not strictly between the two drawn values. -/
theorem midTest_outside {K' : Type*} [Field K'] [LinearOrder K'] [IsStrictOrderedRing K']
    (φ : K → K') (hφ : StrictMono φ) (a b v : K)
    (h : (v ≤ a ∧ v ≤ b) ∨ (a ≤ v ∧ b ≤ v)) :
    φ v < (φ a + φ b) / 2 ↔ v < (a + b) / 2 := by
  have hm := hφ.monotone
  rcases h with ⟨h1, h2⟩ | ⟨h1, h2⟩
  · have e1 : v < (a + b) / 2 ↔ v < a ∨ v < b := by
      constructor
      · intro h
        by_contra hc
        have ha : a ≤ v := le_of_not_gt fun h' => hc (Or.inl h')
        have hb : b ≤ v := le_of_not_gt fun h' => hc (Or.inr h')
        linarith
      · rintro (h | h) <;> linarith
    have e2 : φ v < (φ a + φ b) / 2 ↔ φ v < φ a ∨ φ v < φ b := by
      have h1' := hm h1
      have h2' := hm h2
      constructor
      · intro h
        by_contra hc
        have ha : φ a ≤ φ v := le_of_not_gt fun h' => hc (Or.inl h')
        have hb : φ b ≤ φ v := le_of_not_gt fun h' => hc (Or.inr h')
        linarith
      · rintro (h | h) <;> linarith
    rw [e1, e2, hφ.lt_iff_lt, hφ.lt_iff_lt]
  · have h1' := hm h1
    have h2' := hm h2
    constructor
    · intro h; linarith
    · intro h; linarith

/-- The midpoint test is **not** invariant under strictly increasing
transformations: with drawn values 0 and 2, the value 3/2 fails the test
(`3/2 < 1` is false), but after cubing it passes (`27/8 < 4`). -/
theorem midTest_not_invariant :
    ∃ φ : ℚ → ℚ, StrictMono φ ∧ ∃ a b v : ℚ,
      ¬ (φ v < (φ a + φ b) / 2 ↔ v < (a + b) / 2) := by
  refine ⟨fun v => v ^ 3, Odd.strictMono_pow (by decide), 0, 2, 3 / 2, ?_⟩
  norm_num

end mid

/-! ### Classes and rows -/

section relabel

variable {D : ℕ} {P K ι κ κ' : Type*} [LinearOrder K] [Fintype ι] [Fintype κ] [DecidableEq κ]
  [Fintype κ'] [DecidableEq κ']
variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

/-- Renaming the classes renames the ratios. -/
theorem leafRatio_relabel (π : κ ≃ κ') (f : Fern D P K ι) (X : ι → Row P K) (y : ι → κ)
    (l : ℕ) (k : κ) : (f.leafRatio X (π ∘ y) l (π k) : F) = f.leafRatio X y l k := by
  unfold Fern.leafRatio
  rw [cnt_relabel, clsTot_relabel, Fintype.card_congr π]

/-- If one class scores strictly above all others, its new name is the
predicted class after renaming, whatever the new order of the classes. -/
theorem isPred_relabel_of_unique [LinearOrder κ] [LinearOrder κ'] (π : κ ≃ κ') (s : κ → F)
    (s' : κ' → F) (hs : ∀ k, s' (π k) = s k) (g : κ) (hg : ∀ h, h ≠ g → s h < s g) :
    RR.Lda.IsPred s g ∧ RR.Lda.IsPred s' (π g) := by
  have hmax : ∀ h, s h ≤ s g := fun h => by
    by_cases hh : h = g
    · rw [hh]
    · exact (hg h hh).le
  refine ⟨⟨hmax, fun h hlt => hg h hlt.ne⟩, ?_, ?_⟩
  · intro h'
    obtain ⟨h, rfl⟩ := π.surjective h'
    rw [hs, hs]
    exact hmax h
  · intro h' hlt
    obtain ⟨h, rfl⟩ := π.surjective h'
    rw [hs, hs]
    exact hg h fun e => by rw [e] at hlt; exact lt_irrefl _ hlt

/-- **Rows enter only through their multiplicities.** If the rows `ι'` are
copies of the rows `ι` (`X' = X ∘ σ`, `y' = y ∘ σ`) and in the fern's bag the
multiplicities of the copies of each row add up to that row's multiplicity,
every leaf has the same ratios. With `σ` a bijection: a fit does not depend
on the order of the rows, given the correspondingly reordered bags. -/
theorem Fern.leafRatio_comp {ι' : Type*} [Fintype ι'] [DecidableEq ι] (σ : ι' → ι)
    (tests : Fin D → Test P K) (b : ι → ℕ) (b' : ι' → ℕ)
    (h : ∀ i, (∑ i' with σ i' = i, b' i') = b i) (X : ι → Row P K) (y : ι → κ) (l : ℕ) (k : κ) :
    ((⟨tests, b'⟩ : Fern D P K ι').leafRatio (X ∘ σ) (y ∘ σ) l k : F) =
      (⟨tests, b⟩ : Fern D P K ι).leafRatio X y l k := by
  unfold Fern.leafRatio
  have e := cnt_comp σ (fun i => leafIdx tests (X i)) y b b' h l k
  have e2 := leafTot_comp σ (fun i => leafIdx tests (X i)) b b' h l
  have e3 := clsTot_comp σ y b b' h k
  have e4 := bagTot_comp σ b b' h
  simp only [Function.comp_def, Fern.leafOf] at e e2 e3 ⊢
  rw [e, e2, e3, e4]

end relabel

end RR.Ferns
