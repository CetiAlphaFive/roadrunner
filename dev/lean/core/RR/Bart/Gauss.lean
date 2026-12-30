import RR.Bart.Moves
import RR.Bart.Sigma

/-!
# BART: the Gaussian target

`gaussSetup` is the `Setup` of the sampler for one tree: the marginal
likelihood of a leaf is `marg` of its weight sum and its sum of weighted
partial residuals (RR/Bart/Leaf.lean), at the current residual variance `s2`.

* `fullLik_eq`: the product over the leaves of the *whole* marginal
  likelihoods is the same for every tree up to the factor `common` of all the
  rows, so the target that the code's ratios are built from (`marg`, i.e.
  `bart_logm`) is proportional to the true conditional posterior of the tree.
* `lik_eq_sqrt_exp`: the likelihood of a tree is the square root of a
  rational product times the exponential of a rational sum (for rational
  data), the form in which the worked examples state it.
* `gauss_m_pos`: the marginal likelihoods are positive, as the theorems of
  RR/Bart/Moves.lean require.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bart

open Finset RR.Cart

variable {ι : Type*} {V : Type*}

/-- The target of the Gaussian sampler for one tree, given the residual
variance `s2`, the weights `w` and the partial residuals `r`. -/
noncomputable def gaussSetup (q : ℕ → ℝ) (p maxDepth : ℕ) (x : ι → ℕ → ℕ) (s2 tau : ℝ)
    (w r : ι → ℝ) : Setup ℝ ι :=
  ⟨q, p, maxDepth, x, fun s => marg s2 tau (sw w s) (sr w r s)⟩

theorem gauss_m_pos (q : ℕ → ℝ) (p maxDepth : ℕ) (x : ι → ℕ → ℕ) {s2 tau : ℝ} (hs : 0 < s2)
    (ht : 0 < tau) (w r : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (s : Finset ι) :
    0 < (gaussSetup q p maxDepth x s2 tau w r).m s :=
  marg_pos hs ht (sum_nonneg fun i _ => hw i) _

/-- **The terms `bart_logm` drops are the same for every tree.** The product
over the leaves of the whole marginal likelihoods is `common` of all the rows
times the likelihood built from `marg`. -/
theorem fullLik_eq [DecidableEq ι] (S : Setup ℝ ι) (s2 tau : ℝ) (w r : ι → ℝ)
    (hm : ∀ s, S.m s = marg s2 tau (sw w s) (sr w r s)) (t : BTree V) (s : Finset ι) :
    ({ S with m := fun s => fullMarg s2 tau w r s } : Setup ℝ ι).lik t s
      = common s2 w r s * S.lik t s := by
  induction t generalizing s with
  | leaf v => simp only [Setup.lik, fullMarg, hm]
  | node ρ l r' hl hr =>
    simp only [Setup.lik] at hl hr ⊢
    have hL : ({ S with m := fun s => fullMarg s2 tau w r s } : Setup ℝ ι).rowsL ρ s
        = S.rowsL ρ s := rfl
    have hR : ({ S with m := fun s => fullMarg s2 tau w r s } : Setup ℝ ι).rowsR ρ s
        = S.rowsR ρ s := rfl
    rw [hL, hR, hl, hr]
    conv_rhs => rw [← S.rowsL_union_rowsR ρ s, common_union s2 w r (S.rowsL_disjoint_rowsR ρ s),
      S.rowsL_union_rowsR ρ s]
    ring

/-- **The likelihood of a tree as a square root and an exponential.** If the
marginal likelihood of a leaf is `sqrt(pre) * exp(ex)`, the likelihood of a
tree is `sqrt(product of pre over the leaves) * exp(sum of ex over the
leaves)`. -/
theorem lik_eq_sqrt_exp (S : Setup ℝ ι) (pre ex : Finset ι → ℝ) (hpre : ∀ s, 0 ≤ pre s)
    (hm : ∀ s, S.m s = Real.sqrt (pre s) * Real.exp (ex s)) (t : BTree V) (s : Finset ι) :
    S.lik t s = Real.sqrt (({ S with m := pre } : Setup ℝ ι).lik t s)
      * Real.exp (S.sumLeaves ex t s) := by
  have hnn : ∀ (t : BTree V) (s : Finset ι),
      0 ≤ ({ S with m := pre } : Setup ℝ ι).lik t s := by
    intro t
    induction t with
    | leaf v => intro s; exact hpre s
    | node ρ l r hl hr => intro s; exact mul_nonneg (hl _) (hr _)
  induction t generalizing s with
  | leaf v => simp only [Setup.lik, Setup.sumLeaves, hm]
  | node ρ l r hl hr =>
    simp only [Setup.lik, Setup.sumLeaves]
    have hL : ({ S with m := pre } : Setup ℝ ι).rowsL ρ s = S.rowsL ρ s := rfl
    have hR : ({ S with m := pre } : Setup ℝ ι).rowsR ρ s = S.rowsR ρ s := rfl
    rw [hl, hr, hL, hR, Real.sqrt_mul (by rw [← hL]; exact hnn l _), Real.exp_add]
    ring

/-- The Gaussian likelihood of a tree in that form: `pre = mlPre`, `ex = mlExp`. -/
theorem gauss_lik_eq (q : ℕ → ℝ) (p maxDepth : ℕ) (x : ι → ℕ → ℕ) {s2 tau : ℝ} (hs : 0 < s2)
    (ht : 0 < tau) (w r : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (t : BTree V) (s : Finset ι) :
    (gaussSetup q p maxDepth x s2 tau w r).lik t s
      = Real.sqrt ((⟨q, p, maxDepth, x, fun s => mlPre s2 tau (sw w s)⟩ : Setup ℝ ι).lik t s)
        * Real.exp ((gaussSetup q p maxDepth x s2 tau w r).sumLeaves
            (fun s => mlExp s2 tau (sw w s) (sr w r s)) t s) :=
  lik_eq_sqrt_exp (gaussSetup q p maxDepth x s2 tau w r) (fun s => mlPre s2 tau (sw w s))
    (fun s => mlExp s2 tau (sw w s) (sr w r s))
    (fun s => (mlPre_pos hs ht (sum_nonneg fun i _ => hw i)).le) (fun s => rfl) t s

end RR.Bart
