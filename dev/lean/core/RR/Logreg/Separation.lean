import RR.Logreg.Newton
import RR.Logreg.Invariance

/-!
# Logistic regression: how `logreg()` detects separation

Under complete or quasi-complete separation no maximum-likelihood estimate
exists (`not_isMLE_of_quasiSep`), yet the iteration stops and returns numbers.
`logreg()` therefore tests the point it returns, with two rules, and reports
the outcome in `$separation`.

* **Complete.** Every row lies strictly on its own side at the returned
  coefficients: `CompleteSep X y β`. This is exactly the hypothesis of the
  theorem, so the rule is a certificate (`not_isMLE_of_completeSep`): it
  cannot hold when an estimate exists. It is also bound to hold once the
  iteration has gone far enough: a deviance below `2 * (smallest weight) * log 2`
  forces it (`completeSep_of_nll_lt`).
* **Quasi-complete.** With `d` the next scoring step from the returned point
  and `m i = (2 y i - 1) * (X d) i` its signed change of the linear predictor,
  `SepRule τ c X y d`: some row has `m ≥ c` and no row has `m` below `-τ` times
  that. The code uses `τ = 1e-6`, `c = 1/2`, and the largest `m`
  (`sepRule_iff_max`). With `τ = 0` this is `QuasiSep X y d`
  (`quasiSep_of_sepRule`, `sepRule_of_quasiSep`) and certifies that no
  estimate exists (`not_isMLE_of_sepRule`). Rounding makes the rows that lie
  on the separating hyperplane come out as tiny numbers of either sign, so the
  code needs `τ > 0`, and then the rule is **a heuristic, not a certificate**:
  for every `τ > 0` there are data with an estimate and a direction that
  passes (`sepRule_not_certificate`). What protects the rule in practice is
  the choice of `d`: at an estimate the scoring step is zero and the rule
  cannot fire, whatever `τ` (`not_sepRule_newton_of_isMLE`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Logreg

open Finset Matrix
open RR.Ols (fit fit_add fit_smul)
open RR.Enet (sigmoid softplus nll prob gradL)

section field

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The signed linear predictor of row `i` along `d`: positive when the row is
on the side of its own class. -/
def margin (X : ι → κ → K) (y : ι → K) (d : κ → K) (i : ι) : K := (2 * y i - 1) * fit X d i

/-- The separation rule with tolerance `τ` and threshold `c`: some row has
margin at least `c` along `d`, and no row has a margin below `-τ` times that
row's. -/
def SepRule (τ c : K) (X : ι → κ → K) (y : ι → K) (d : κ → K) : Prop :=
  ∃ i₀, c ≤ margin X y d i₀ ∧ ∀ i, -(τ * margin X y d i₀) ≤ margin X y d i

/-- The rule as the code evaluates it, with the largest margin. -/
theorem sepRule_iff_max {τ c : K} (hτ : 0 ≤ τ) (X : ι → κ → K) (y : ι → K) (d : κ → K) :
    SepRule τ c X y d ↔
      ∃ i₀, (∀ i, margin X y d i ≤ margin X y d i₀) ∧ c ≤ margin X y d i₀ ∧
        ∀ i, -(τ * margin X y d i₀) ≤ margin X y d i := by
  constructor
  · rintro ⟨i₀, hc, h⟩
    have : Nonempty ι := ⟨i₀⟩
    obtain ⟨m, -, hm⟩ := Finset.exists_max_image univ (margin X y d) univ_nonempty
    refine ⟨m, fun i => hm i (mem_univ i), hc.trans (hm i₀ (mem_univ _)), fun i => ?_⟩
    have := mul_le_mul_of_nonneg_left (hm i₀ (mem_univ _)) hτ
    linarith [h i]
  · rintro ⟨i₀, -, hc, h⟩
    exact ⟨i₀, hc, h⟩

/-- A larger tolerance or a smaller threshold only makes the rule fire more
often. -/
theorem SepRule.mono {τ τ' c c' : K} (hτ : τ ≤ τ') (hc' : c' ≤ c) (hc : 0 ≤ c)
    {X : ι → κ → K} {y : ι → K} {d : κ → K} (h : SepRule τ c X y d) : SepRule τ' c' X y d := by
  obtain ⟨i₀, h0, h1⟩ := h
  refine ⟨i₀, hc'.trans h0, fun i => ?_⟩
  have := mul_le_mul_of_nonneg_right hτ (hc.trans h0)
  linarith [h1 i]

/-- **With tolerance zero the rule is quasi-complete separation.** -/
theorem quasiSep_of_sepRule {c : K} (hc : 0 < c) {X : ι → κ → K} {y : ι → K} {d : κ → K}
    (h : SepRule 0 c X y d) : QuasiSep X y d := by
  obtain ⟨i₀, h0, h1⟩ := h
  refine ⟨fun i => ?_, i₀, lt_of_lt_of_le hc h0⟩
  have := h1 i
  rw [zero_mul, neg_zero] at this
  exact this

theorem sepRule_of_quasiSep {X : ι → κ → K} {y : ι → K} {d : κ → K} (h : QuasiSep X y d) :
    ∃ c, 0 < c ∧ SepRule 0 c X y d := by
  obtain ⟨h0, i₀, h1⟩ := h
  refine ⟨margin X y d i₀, h1, i₀, le_rfl, fun i => ?_⟩
  rw [zero_mul, neg_zero]
  exact h0 i

/-- Complete separation is quasi-complete separation, when there is a row. -/
theorem quasiSep_of_completeSep [Nonempty ι] {X : ι → κ → K} {y : ι → K} {d : κ → K}
    (h : CompleteSep X y d) : QuasiSep X y d :=
  ⟨fun i => (h i).le, Classical.arbitrary ι, h _⟩

/-- The rule never fires for the zero direction. -/
theorem not_sepRule_zero {τ c : K} (hc : 0 < c) (X : ι → κ → K) (y : ι → K) :
    ¬ SepRule τ c X y (0 : κ → K) := by
  rintro ⟨i₀, h, -⟩
  have h0 : margin X y (0 : κ → K) i₀ = 0 := by simp [margin, fit]
  rw [h0] at h
  exact absurd h (not_le.mpr hc)

end field

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- **The rule with tolerance zero is a certificate**: no maximum-likelihood
estimate exists. -/
theorem not_isMLE_of_sepRule {w : ι → ℝ} (hw : ∀ i, 0 < w i) {X : ι → κ → ℝ} {y : ι → ℝ}
    (hy : ∀ i, y i = 0 ∨ y i = 1) {d : κ → ℝ} {c : ℝ} (hc : 0 < c) (hd : SepRule 0 c X y d)
    (β : κ → ℝ) : ¬ IsMLE w X y β :=
  not_isMLE_of_quasiSep hw hy (quasiSep_of_sepRule hc hd) β

/-- **The rule for complete separation is a certificate**: if some coefficient
vector (for instance the one the code returns) puts every row strictly on its
own side, no maximum-likelihood estimate exists. -/
theorem not_isMLE_of_completeSep [Nonempty ι] {w : ι → ℝ} (hw : ∀ i, 0 < w i)
    {X : ι → κ → ℝ} {y : ι → ℝ} (hy : ∀ i, y i = 0 ∨ y i = 1) {b : κ → ℝ}
    (hb : CompleteSep X y b) (β : κ → ℝ) : ¬ IsMLE w X y β :=
  not_isMLE_of_quasiSep hw hy (quasiSep_of_completeSep hb) β

/-- **A small deviance is complete separation.** If the loss at `β` (half the
deviance) is below `log 2` times the smallest weight, `β` puts every row
strictly on its own side. Under complete separation the deviance can be made
that small (`exists_nll_lt_of_completeSep`), so an iteration that drives the
deviance down ends at a point where the rule for complete separation holds. -/
theorem completeSep_of_nll_lt {w : ι → ℝ} {w₀ : ℝ} (hw₀ : 0 < w₀) (hw : ∀ i, w₀ ≤ w i)
    {X : ι → κ → ℝ} {y : ι → ℝ} (hy : ∀ i, y i = 0 ∨ y i = 1) {β : κ → ℝ}
    (h : nll w X y β < w₀ * Real.log 2) : CompleteSep X y β := by
  intro i
  by_contra hneg'
  have hneg := not_lt.mp hneg'
  have hterm : ∀ k, 0 ≤ w k * (softplus (fit X β k) - y k * fit X β k) := fun k => by
    rw [loss_eq_margin (hy k)]
    exact mul_nonneg (hw₀.le.trans (hw k)) (softplus_pos _).le
  have h1 : w i * (softplus (fit X β i) - y i * fit X β i) ≤ nll w X y β := by
    unfold nll
    exact Finset.single_le_sum (fun k _ => hterm k) (mem_univ i)
  rw [loss_eq_margin (hy i)] at h1
  have h0 : softplus 0 = Real.log 2 := by
    unfold softplus; rw [Real.exp_zero]; norm_num
  have h2 : Real.log 2 ≤ softplus (-((2 * y i - 1) * fit X β i)) := by
    rw [← h0]
    exact softplus_strictMono.monotone (by linarith)
  have h3 : w₀ * Real.log 2 ≤ w i * softplus (-((2 * y i - 1) * fit X β i)) :=
    mul_le_mul (hw i) h2 (Real.log_nonneg (by norm_num)) (hw₀.le.trans (hw i))
  linarith

/-- **At an estimate the rule cannot fire on the scoring step**, whatever the
tolerance: the step is zero (`A` is the inverse of the information at `β`). -/
theorem not_sepRule_newton_of_isMLE [DecidableEq κ] {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i)
    {X : ι → κ → ℝ} {A : Matrix κ κ ℝ} {β : κ → ℝ} (hA : info w (prob X β) X * A = 1)
    {y : ι → ℝ} (h : IsMLE w X y β) {τ c : ℝ} (hc : 0 < c) :
    ¬ SepRule τ c X y (newton A w X y (prob X β) β - β) := by
  rw [(newton_fixed_iff_isMLE hw hA y).mpr h, sub_self]
  exact not_sepRule_zero hc X y

/-- Zero is a maximum-likelihood estimate when the score at probabilities
`1/2` is zero. -/
theorem isMLE_zero_of_score {w : ι → ℝ} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → ℝ} {y : ι → ℝ}
    (h : ∀ j, ∑ i, w i * X i j * (y i - 1 / 2) = 0) : IsMLE w X y 0 := by
  refine isMLE_of_score hw fun j => ?_
  unfold gradL
  simp only [prob_zero]
  exact h j

/-- The same from a check in rational arithmetic. -/
theorem isMLE_zero_cast {w : ι → ℚ} (hw : ∀ i, 0 ≤ w i) {X : ι → κ → ℚ} {y : ι → ℚ}
    (h : ∀ j, scoreAt w X y (fun _ => 1 / 2) j = 0) :
    IsMLE (fun i => (w i : ℝ)) (fun i j => (X i j : ℝ)) (fun i => (y i : ℝ)) 0 := by
  refine isMLE_zero_of_score (fun i => by exact_mod_cast hw i) fun j => ?_
  have := congrArg (fun q : ℚ => (q : ℝ)) (h j)
  unfold scoreAt at this
  push_cast at this
  exact this

/-- **With a positive tolerance the rule is not a certificate.** For every
`τ > 0` and every threshold `c` there are four rows with positive weights and
a 0/1 response that have a maximum-likelihood estimate (zero) and a direction
that passes the rule. The rows are `x = 0, n, n + 1, 2 n + 1` with responses
`0, 1, 0, 1` and weights `1, 2 n + 1, 2 n + 1, 1`, for `2 n + 1 > 1 / τ`. -/
theorem sepRule_not_certificate {τ : ℝ} (hτ : 0 < τ) (c : ℝ) :
    ∃ (w : Fin 4 → ℝ) (X : Fin 4 → Fin 2 → ℝ) (y : Fin 4 → ℝ) (d : Fin 2 → ℝ),
      (∀ i, 0 < w i) ∧ (∀ i, y i = 0 ∨ y i = 1) ∧ SepRule τ c X y d ∧ IsMLE w X y 0 := by
  obtain ⟨n, hn⟩ := exists_nat_gt (1 / τ)
  have hn0 : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  obtain ⟨s, hs⟩ : ∃ s : ℝ, s = 2 * n + 1 := ⟨_, rfl⟩
  have hs0 : 0 < s := by rw [hs]; positivity
  have hs1 : 1 ≤ τ * s := by
    have h1 : 1 / τ < s := by rw [hs]; linarith
    rw [div_lt_iff₀ hτ] at h1
    linarith
  obtain ⟨t, ht⟩ : ∃ t : ℝ, t = 1 + |c| := ⟨_, rfl⟩
  have ht0 : 0 < t := by rw [ht]; positivity
  have htc : c ≤ t := by rw [ht]; linarith [le_abs_self c]
  have hts : t ≤ t * s := by nlinarith
  have hkey : t ≤ τ * (t * s) := by nlinarith [mul_nonneg ht0.le (sub_nonneg.mpr hs1)]
  refine ⟨![1, s, s, 1], ![![1, 0], ![1, n], ![1, n + 1], ![1, s]], ![0, 1, 0, 1],
    ![-(t * s), t * 2], ?_, ?_, ?_, ?_⟩
  · intro i; fin_cases i <;> simp [hs0]
  · intro i; fin_cases i <;> simp
  · refine ⟨0, ?_, fun i => ?_⟩
    · simp [margin, fit, Fin.sum_univ_two]; linarith
    · fin_cases i <;> simp [margin, fit, Fin.sum_univ_two] <;> nlinarith
  · refine isMLE_zero_of_score (fun i => ?_) fun j => ?_
    · fin_cases i <;> simp [hs0.le]
    · fin_cases j <;> simp [Fin.sum_univ_four] <;> ring

end RR.Logreg
