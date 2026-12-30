import RR.Cart.Tree

/-!
# Split criteria: the gain of a binary split

One algebraic identity is behind both the squared-error criterion of
regression trees and the Gini criterion of classification trees
(`split_gain`): for totals `a`, `b` on the two sides of sizes `nL`, `nR`,

    a² / nL + b² / nR - (a + b)² / (nL + nR) = nL nR / (nL + nR) · (a / nL - b / nR)².

`cart()` (R/cart.R, src/cart.cpp) grows classification trees only, with the
Gini index and no observation weights. The regression statements are here
because later tree learners share them; nothing in `cart()` uses them.

Regression (weights `w`, response `y`, a set of rows `s`)

* `sse_eq`, `wmean_minimises`: the weighted mean is the constant that
  minimises the weighted sum of squares of a leaf;
* `sse_decrease_scan`, `sse_decrease`, `sse_decrease_nonneg`: the decrease of
  the sum of squares by a split, in the running-sums form and as
  `WL WR / (WL + WR) · (meanL - meanR)²`; it is never negative;
* `sse_affine`: shifting and scaling `y`.

Classification (class counts `c k`)

* `giniN_eq`: `n - Σ c k² / n` is `n` times the Gini impurity;
* `giniImprove_eq_score`: maximising the improvement is maximising the score
  `Σ cL k² / nL + Σ cR k² / nR` the code scans with (`make_score`);
* `giniImprove_eq`, `giniImprove_nonneg`, `giniImprove_eq_zero_iff`: the
  improvement is `nL nR / n · Σ k, (pL k - pR k)²`, never negative, and zero
  exactly when both sides have the same class proportions;
* `giniScore_lt_iff`, `giniImprove_pos_iff`: the comparisons in integer
  arithmetic the code uses (`cmp_score`, and the test for a positive
  improvement in `grow`);
* `sq_update_add`, `sq_update_sub`: the running update of the sums of squared
  counts when one row moves from the right side to the left
  (`search_sorted`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Cart

open Finset

variable {α : Type*} [Field α] [LinearOrder α] [IsStrictOrderedRing α]

/-- **The gain of a binary split.** -/
theorem split_gain (a b nL nR : α) (hL : 0 < nL) (hR : 0 < nR) :
    a ^ 2 / nL + b ^ 2 / nR - (a + b) ^ 2 / (nL + nR) =
      nL * nR / (nL + nR) * (a / nL - b / nR) ^ 2 := by
  have h1 := hL.ne'
  have h2 := hR.ne'
  have h3 : nL + nR ≠ 0 := (add_pos hL hR).ne'
  field_simp
  ring

theorem split_gain_nonneg (a b nL nR : α) (hL : 0 < nL) (hR : 0 < nR) :
    0 ≤ a ^ 2 / nL + b ^ 2 / nR - (a + b) ^ 2 / (nL + nR) := by
  rw [split_gain a b nL nR hL hR]
  exact mul_nonneg (div_nonneg (mul_nonneg hL.le hR.le) (add_pos hL hR).le) (sq_nonneg _)

/-! ### Regression: weighted sums of squares -/

section Regression

variable {ι : Type*} [DecidableEq ι]

/-- Total weight of the rows `s`. -/
def wsum (w : ι → α) (s : Finset ι) : α := ∑ i ∈ s, w i

/-- Weighted sum of the response over the rows `s`. -/
def wysum (w y : ι → α) (s : Finset ι) : α := ∑ i ∈ s, w i * y i

/-- Weighted mean of the response over the rows `s`: the value of a
regression leaf. -/
def wmean (w y : ι → α) (s : Finset ι) : α := wysum w y s / wsum w s

/-- Weighted sum of squares of the rows `s` about the constant `c`. -/
def sse (w y : ι → α) (s : Finset ι) (c : α) : α := ∑ i ∈ s, w i * (y i - c) ^ 2

/-- The sum of squares of a node about its own mean. -/
def nodeSSE (w y : ι → α) (s : Finset ι) : α := sse w y s (wmean w y s)

theorem sse_expand (w y : ι → α) (s : Finset ι) (c : α) :
    sse w y s c = ∑ i ∈ s, w i * y i ^ 2 - 2 * c * wysum w y s + c ^ 2 * wsum w s := by
  unfold sse wysum wsum
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- The sum of squares about any constant is the one about the mean plus
`W (c - mean)²`. -/
theorem sse_eq (w y : ι → α) (s : Finset ι) (c : α) (hW : wsum w s ≠ 0) :
    sse w y s c = nodeSSE w y s + wsum w s * (c - wmean w y s) ^ 2 := by
  unfold nodeSSE
  rw [sse_expand, sse_expand]
  unfold wmean
  field_simp
  ring

/-- **The leaf mean minimises the within-leaf sum of squares.** -/
theorem wmean_minimises (w y : ι → α) (s : Finset ι) (c : α) (hW : 0 < wsum w s) :
    nodeSSE w y s ≤ sse w y s c := by
  rw [sse_eq w y s c hW.ne']
  exact le_add_of_nonneg_right (mul_nonneg hW.le (sq_nonneg _))

/-- The sum of squares of a node from its three running sums. -/
theorem nodeSSE_eq (w y : ι → α) (s : Finset ι) (hW : wsum w s ≠ 0) :
    nodeSSE w y s = ∑ i ∈ s, w i * y i ^ 2 - wysum w y s ^ 2 / wsum w s := by
  unfold nodeSSE
  rw [sse_expand]
  unfold wmean
  field_simp
  ring

/-- The decrease of the sum of squares by a split of a node into `L` and `R`,
in the form a scan over sorted rows computes from running sums. -/
theorem sse_decrease_scan (w y : ι → α) (L R : Finset ι) (hd : Disjoint L R)
    (hL : 0 < wsum w L) (hR : 0 < wsum w R) :
    nodeSSE w y (L ∪ R) - nodeSSE w y L - nodeSSE w y R =
      wysum w y L ^ 2 / wsum w L + wysum w y R ^ 2 / wsum w R -
        (wysum w y L + wysum w y R) ^ 2 / (wsum w L + wsum w R) := by
  have hW : wsum w (L ∪ R) = wsum w L + wsum w R := Finset.sum_union hd
  have hS : wysum w y (L ∪ R) = wysum w y L + wysum w y R := Finset.sum_union hd
  have hQ : ∑ i ∈ L ∪ R, w i * y i ^ 2 = ∑ i ∈ L, w i * y i ^ 2 + ∑ i ∈ R, w i * y i ^ 2 :=
    Finset.sum_union hd
  rw [nodeSSE_eq w y L hL.ne', nodeSSE_eq w y R hR.ne',
    nodeSSE_eq w y (L ∪ R) (by rw [hW]; exact (add_pos hL hR).ne'), hW, hS, hQ]
  ring

/-- **The decrease of the sum of squares by a split** is
`WL WR / (WL + WR) · (meanL - meanR)²`. -/
theorem sse_decrease (w y : ι → α) (L R : Finset ι) (hd : Disjoint L R)
    (hL : 0 < wsum w L) (hR : 0 < wsum w R) :
    nodeSSE w y (L ∪ R) - nodeSSE w y L - nodeSSE w y R =
      wsum w L * wsum w R / (wsum w L + wsum w R) * (wmean w y L - wmean w y R) ^ 2 := by
  rw [sse_decrease_scan w y L R hd hL hR, split_gain _ _ _ _ hL hR]
  rfl

/-- A split never increases the sum of squares. -/
theorem sse_decrease_nonneg (w y : ι → α) (L R : Finset ι) (hd : Disjoint L R)
    (hL : 0 < wsum w L) (hR : 0 < wsum w R) :
    nodeSSE w y L + nodeSSE w y R ≤ nodeSSE w y (L ∪ R) := by
  have h := sse_decrease_scan w y L R hd hL hR
  have h2 := split_gain_nonneg (wysum w y L) (wysum w y R) _ _ hL hR
  linarith

/-- Shifting and scaling the response: the sums of squares scale by `a²`. -/
theorem sse_affine (w y : ι → α) (s : Finset ι) (a b c : α) :
    sse w (fun i => a * y i + b) s (a * c + b) = a ^ 2 * sse w y s c := by
  unfold sse
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- Shifting and scaling the response does the same to the leaf mean. -/
theorem wmean_affine (w y : ι → α) (s : Finset ι) (a b : α) (hW : wsum w s ≠ 0) :
    wmean w (fun i => a * y i + b) s = a * wmean w y s + b := by
  have h : wysum w (fun i => a * y i + b) s = a * wysum w y s + b * wsum w s := by
    unfold wysum wsum
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  unfold wmean
  rw [h]
  field_simp

end Regression

/-! ### Classification: the Gini index from class counts -/

section Gini

variable {κ : Type*} [Fintype κ] [DecidableEq κ]

/-- Number of rows, from the class counts. -/
def tot (c : κ → α) : α := ∑ k, c k

/-- Sum of the squared class counts. -/
def sq (c : κ → α) : α := ∑ k, c k ^ 2

/-- Gini impurity `1 - Σ p k²` of a node with class counts `c`. -/
def gini (c : κ → α) : α := 1 - ∑ k, (c k / tot c) ^ 2

/-- `n` times the Gini impurity, as the code holds it. -/
def giniN (c : κ → α) : α := tot c - sq c / tot c

/-- The score of a split with class counts `cL` and `cR` on its two sides
(`make_score` in src/cart.cpp). -/
def giniScore (cL cR : κ → α) : α := sq cL / tot cL + sq cR / tot cR

/-- The Gini improvement of a split: `n I(node) - nL I(left) - nR I(right)`
(the column `improve` of the node table). -/
def giniImprove (cL cR : κ → α) : α := giniN (cL + cR) - giniN cL - giniN cR

theorem tot_add (cL cR : κ → α) : tot (cL + cR) = tot cL + tot cR := by
  simp [tot, Finset.sum_add_distrib]

theorem giniN_eq (c : κ → α) (h : tot c ≠ 0) : giniN c = tot c * gini c := by
  unfold giniN gini sq
  simp only [div_pow, ← Finset.sum_div]
  field_simp

/-- The improvement is the score minus a term that is the same for every
split of the node, so the best split is the one with the largest score. -/
theorem giniImprove_eq_score (cL cR : κ → α) :
    giniImprove cL cR = giniScore cL cR - sq (cL + cR) / (tot cL + tot cR) := by
  unfold giniImprove giniN giniScore
  rw [tot_add]
  ring

/-- **The Gini improvement in closed form**:
`nL nR / (nL + nR) · Σ k, (pL k - pR k)²`. -/
theorem giniImprove_eq (cL cR : κ → α) (hL : 0 < tot cL) (hR : 0 < tot cR) :
    giniImprove cL cR =
      tot cL * tot cR / (tot cL + tot cR) * ∑ k, (cL k / tot cL - cR k / tot cR) ^ 2 := by
  rw [giniImprove_eq_score]
  unfold giniScore sq
  rw [Finset.mul_sum, Finset.sum_div, Finset.sum_div, Finset.sum_div,
    ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [← split_gain _ _ _ _ hL hR]
  simp [Pi.add_apply]

/-- **A split never increases the Gini impurity** (the impurity is concave). -/
theorem giniImprove_nonneg (cL cR : κ → α) (hL : 0 < tot cL) (hR : 0 < tot cR) :
    0 ≤ giniImprove cL cR := by
  rw [giniImprove_eq cL cR hL hR]
  exact mul_nonneg (div_nonneg (mul_nonneg hL.le hR.le) (add_pos hL hR).le)
    (Finset.sum_nonneg fun k _ => sq_nonneg _)

/-- The improvement is zero exactly when the two sides have the same class
proportions. -/
theorem giniImprove_eq_zero_iff (cL cR : κ → α) (hL : 0 < tot cL) (hR : 0 < tot cR) :
    giniImprove cL cR = 0 ↔ ∀ k, cL k / tot cL = cR k / tot cR := by
  rw [giniImprove_eq cL cR hL hR]
  have hpos : 0 < tot cL * tot cR / (tot cL + tot cR) :=
    div_pos (mul_pos hL hR) (add_pos hL hR)
  rw [mul_eq_zero, or_iff_right hpos.ne',
    Finset.sum_eq_zero_iff_of_nonneg (fun k _ => sq_nonneg _)]
  simp [sub_eq_zero]

/-- Comparing two scores without a division, as `cmp_score` does in integer
arithmetic. -/
theorem giniScore_lt_iff (aL aR bL bR : κ → α) (haL : 0 < tot aL) (haR : 0 < tot aR)
    (hbL : 0 < tot bL) (hbR : 0 < tot bR) :
    giniScore aL aR < giniScore bL bR ↔
      (sq aL * tot aR + sq aR * tot aL) * (tot bL * tot bR) <
        (sq bL * tot bR + sq bR * tot bL) * (tot aL * tot aR) := by
  unfold giniScore
  rw [div_add_div _ _ haL.ne' haR.ne', div_add_div _ _ hbL.ne' hbR.ne',
    div_lt_div_iff₀ (mul_pos haL haR) (mul_pos hbL hbR), mul_comm (tot aL) (sq aR),
    mul_comm (tot bL) (sq bR)]

/-- The improvement is positive exactly when the test in `grow` passes:
`(sqL nR + sqR nL) · n > sq(node) · nL nR`. -/
theorem giniImprove_pos_iff (cL cR : κ → α) (hL : 0 < tot cL) (hR : 0 < tot cR) :
    0 < giniImprove cL cR ↔
      sq (cL + cR) * (tot cL * tot cR) <
        (sq cL * tot cR + sq cR * tot cL) * (tot cL + tot cR) := by
  rw [giniImprove_eq_score, sub_pos]
  unfold giniScore
  rw [div_add_div _ _ hL.ne' hR.ne', div_lt_div_iff₀ (add_pos hL hR) (mul_pos hL hR),
    mul_comm (tot cL) (sq cR)]

/-- Running update when a row of class `k` joins a side: the sum of squared
counts grows by `2 c k + 1`. -/
theorem sq_update_add (c : κ → α) (k : κ) :
    sq (Function.update c k (c k + 1)) = sq c + (2 * c k + 1) := by
  unfold sq
  rw [← Finset.add_sum_erase _ _ (Finset.mem_univ k),
    ← Finset.add_sum_erase _ (fun j => c j ^ 2) (Finset.mem_univ k)]
  have h : ∑ j ∈ univ.erase k, Function.update c k (c k + 1) j ^ 2 =
      ∑ j ∈ univ.erase k, c j ^ 2 :=
    Finset.sum_congr rfl fun j hj => by rw [Function.update_of_ne (Finset.ne_of_mem_erase hj)]
  rw [h, Function.update_self]
  ring

/-- Running update when a row of class `k` leaves a side: the sum of squared
counts drops by `2 c k - 1`. -/
theorem sq_update_sub (c : κ → α) (k : κ) :
    sq (Function.update c k (c k - 1)) = sq c - (2 * c k - 1) := by
  unfold sq
  rw [← Finset.add_sum_erase _ _ (Finset.mem_univ k),
    ← Finset.add_sum_erase _ (fun j => c j ^ 2) (Finset.mem_univ k)]
  have h : ∑ j ∈ univ.erase k, Function.update c k (c k - 1) j ^ 2 =
      ∑ j ∈ univ.erase k, c j ^ 2 :=
    Finset.sum_congr rfl fun j hj => by rw [Function.update_of_ne (Finset.ne_of_mem_erase hj)]
  rw [h, Function.update_self]
  ring

end Gini

end RR.Cart
