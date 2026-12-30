import RR.Boost.Basic
import RR.Cart.Impurity

/-!
# Boosted trees: leaf steps, split scores and what they stand for

Rows `i` have weights `w i ≥ 0` and gradients `g i`; the code's gradient is
the **negative** gradient of the loss (`y - F` for squared error, `y - p` for
the logistic loss), so a step is added, not subtracted. A candidate tree
structure sends row `i` to leaf `lf i`. `lam` is the penalty the code uses,
`l2_leaf_reg * (mean weight)` (`lamOf`).

* `leafSum lf f l`: the sum of `f` over the rows of leaf `l`.
* `step lam lf w g l = S / (W + lam)`, with `S` the leaf's sum of `w * g` and
  `W` its sum of `w`: the step a leaf would take if the gradients were fitted
  by penalised weighted least squares.
* `num = Σ_i w g a` and `den = Σ_i w a²`, where `a i` is the step of row
  `i`'s leaf. Per leaf they are `Σ S²/(W + lam)` and `Σ W (S/(W + lam))²`,
  the two sums the code accumulates for every border
  (`num_eq_sum_leaves`, `den_eq_sum_leaves`).
* `score_function = "L2"` maximises `num`. `"Cosine"` (the default) maximises
  `num / sqrt(den)`, which orders candidates as `num² / den` does
  (`cosKey`, `cosScore_lt_iff`).

What the scores stand for:

* `num` is the decrease of the penalised weighted squared error of the
  gradients, `Σ w (g - v)² + lam Σ v²`, from `v = 0` to the best leaf values
  (`obj_eq`, `obj_drop`), and the steps `S/(W + lam)` are those best values
  (`step_minimises`).
* For squared error, adding `eta` times the steps lowers the training loss
  `Σ w (y - F)²` by exactly `2 eta num - eta² den` (`sqLoss_step`); that is
  never negative for `0 ≤ eta ≤ 2` (`sqLoss_step_le`).
* `num² / den` is the largest such decrease over all step sizes
  (`linesearch_le`, `linesearch_eq`): the cosine score rates a structure by
  what its step direction could achieve with the best learning rate.
* Without penalty `den = num`, so the two score functions choose the same
  splits (`cosKey_lam_zero`), and a finer partition never has a lower score
  (`num_mono_refine`). With a penalty a finer partition **can** have a lower
  L2 score (`num_not_mono_of_lam`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Boost

open Finset

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι : Type*} [Fintype ι] {Λ : Type*} [DecidableEq Λ]

/-- The sum of `f` over the rows of leaf `l`. -/
def leafSum (lf : ι → Λ) (f : ι → K) (l : Λ) : K := ∑ i, if lf i = l then f i else 0

/-- The penalty the code uses: `l2_leaf_reg` times the mean weight
(`lambda = P.l2 * wsum / n`). -/
def lamOf (l2 : K) (w : ι → K) : K := l2 * (∑ i, w i) / (Fintype.card ι : K)

/-- The step of a leaf when the gradients are fitted with unit curvature:
`S / (W + lam)`. -/
def step (lam : K) (lf : ι → Λ) (w g : ι → K) (l : Λ) : K :=
  leafSum lf (fun i => w i * g i) l / (leafSum lf w l + lam)

/-- `Σ_i w g a`, `a` being the step of the row's leaf. -/
def num (lam : K) (lf : ι → Λ) (w g : ι → K) : K := ∑ i, w i * g i * step lam lf w g (lf i)

/-- `Σ_i w a²`. -/
def den (lam : K) (lf : ι → Λ) (w g : ι → K) : K := ∑ i, w i * step lam lf w g (lf i) ^ 2

/-- The square of the cosine score, `num² / den` (0 when `den = 0`, as in the
code). -/
def cosKey (lam : K) (lf : ι → Λ) (w g : ι → K) : K := num lam lf w g ^ 2 / den lam lf w g

/-- The cosine score as the code computes it. -/
noncomputable def cosScore (n d : ℝ) : ℝ := if 0 < d then n / Real.sqrt d else 0

/-! ### Sums over leaves -/

/-- A sum over rows, leaf by leaf (over the leaves that hold a row). -/
theorem sum_fiber (lf : ι → Λ) (f : ι → Λ → K) :
    ∑ i, f i (lf i) = ∑ l ∈ univ.image lf, ∑ i, if lf i = l then f i l else 0 := by
  rw [sum_comm]
  refine sum_congr rfl fun i _ => ?_
  rw [sum_ite_eq]
  simp

theorem leafSum_nonneg (lf : ι → Λ) {f : ι → K} (hf : ∀ i, 0 ≤ f i) (l : Λ) : 0 ≤ leafSum lf f l :=
  sum_nonneg fun i _ => by split_ifs <;> simp [hf i]

/-- A leaf of weight zero has gradient sum zero. -/
theorem leafSum_mul_eq_zero (lf : ι → Λ) {w : ι → K} (hw : ∀ i, 0 ≤ w i) (g : ι → K) (l : Λ)
    (h : leafSum lf w l = 0) : leafSum lf (fun i => w i * g i) l = 0 := by
  unfold leafSum at h ⊢
  have h0 := (sum_eq_zero_iff_of_nonneg fun i _ => by split_ifs <;> simp [hw i]).mp h
  refine sum_eq_zero fun i hi => ?_
  have := h0 i hi
  split_ifs with hl
  · simp only [hl, ↓reduceIte] at this; simp [this]
  · rfl

theorem leafSum_add (lf : ι → Λ) (f f' : ι → K) (l : Λ) :
    leafSum lf (fun i => f i + f' i) l = leafSum lf f l + leafSum lf f' l := by
  unfold leafSum
  rw [← sum_add_distrib]
  exact sum_congr rfl fun i _ => by split_ifs <;> simp

theorem leafSum_smul (lf : ι → Λ) (c : K) (f : ι → K) (l : Λ) :
    leafSum lf (fun i => c * f i) l = c * leafSum lf f l := by
  unfold leafSum
  rw [mul_sum]
  exact sum_congr rfl fun i _ => by split_ifs <;> simp

/-- **`num` as the code accumulates it**: the sum over leaves of
`S² / (W + lam)`. -/
theorem num_eq_sum_leaves (lam : K) (lf : ι → Λ) (w g : ι → K) :
    num lam lf w g = ∑ l ∈ univ.image lf,
      leafSum lf (fun i => w i * g i) l ^ 2 / (leafSum lf w l + lam) := by
  unfold num
  rw [sum_fiber lf fun i l => w i * g i * step lam lf w g l]
  refine sum_congr rfl fun l _ => ?_
  have : ∀ i, (if lf i = l then w i * g i * step lam lf w g l else 0)
      = (if lf i = l then w i * g i else 0) * step lam lf w g l := fun i => by split_ifs <;> simp
  simp only [this]
  rw [← sum_mul]
  unfold step leafSum
  ring

/-- **`den` as the code accumulates it**: the sum over leaves of
`W (S / (W + lam))²`. -/
theorem den_eq_sum_leaves (lam : K) (lf : ι → Λ) (w g : ι → K) :
    den lam lf w g = ∑ l ∈ univ.image lf,
      leafSum lf w l * (leafSum lf (fun i => w i * g i) l / (leafSum lf w l + lam)) ^ 2 := by
  unfold den
  rw [sum_fiber lf fun i l => w i * step lam lf w g l ^ 2]
  refine sum_congr rfl fun l _ => ?_
  have : ∀ i, (if lf i = l then w i * step lam lf w g l ^ 2 else 0)
      = (if lf i = l then w i else 0) * step lam lf w g l ^ 2 := fun i => by split_ifs <;> simp
  simp only [this]
  rw [← sum_mul]
  rfl

theorem num_nonneg {lam : K} (hl : 0 ≤ lam) (lf : ι → Λ) {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    (g : ι → K) : 0 ≤ num lam lf w g := by
  rw [num_eq_sum_leaves]
  exact sum_nonneg fun l _ => div_nonneg (sq_nonneg _) (add_nonneg (leafSum_nonneg lf hw l) hl)

theorem den_nonneg (lam : K) (lf : ι → Λ) {w : ι → K} (hw : ∀ i, 0 ≤ w i) (g : ι → K) :
    0 ≤ den lam lf w g :=
  sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)

/-- With a penalty `den ≤ num`. -/
theorem den_le_num {lam : K} (hl : 0 ≤ lam) (lf : ι → Λ) {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    (g : ι → K) : den lam lf w g ≤ num lam lf w g := by
  rw [num_eq_sum_leaves, den_eq_sum_leaves]
  refine sum_le_sum fun l _ => ?_
  have hW := leafSum_nonneg lf hw l
  set W := leafSum lf w l
  set S := leafSum lf (fun i => w i * g i) l
  rcases eq_or_lt_of_le (add_nonneg hW hl) with h0 | hpos
  · rw [← h0]; simp
  · rw [div_pow, ← mul_div_assoc, div_le_div_iff₀ (by positivity) hpos]
    have : W * S ^ 2 * (W + lam) ≤ S ^ 2 * (W + lam) ^ 2 := by
      have h1 : 0 ≤ S ^ 2 * (W + lam) := mul_nonneg (sq_nonneg _) hpos.le
      nlinarith
    exact this

/-- Without a penalty `den = num`. -/
theorem den_eq_num (lf : ι → Λ) (w g : ι → K) : den 0 lf w g = num 0 lf w g := by
  rw [num_eq_sum_leaves, den_eq_sum_leaves]
  refine sum_congr rfl fun l _ => ?_
  simp only [add_zero]
  by_cases h : leafSum lf w l = 0
  · simp [h]
  · field_simp

/-- **Without a penalty the two score functions rank candidates in the same
way**: the square of the cosine score is the L2 score. -/
theorem cosKey_lam_zero (lf : ι → Λ) (w g : ι → K) : cosKey 0 lf w g = num 0 lf w g := by
  unfold cosKey
  rw [den_eq_num]
  by_cases h : num 0 lf w g = 0
  · simp [h]
  · field_simp

/-! ### The cosine score -/

/-- The cosine score is the square root of `num² / den`. -/
theorem cosScore_eq_sqrt {n d : ℝ} (hn : 0 ≤ n) (hd : 0 ≤ d) : cosScore n d = Real.sqrt (n ^ 2 / d) := by
  unfold cosScore
  split_ifs with h
  · rw [Real.sqrt_div (sq_nonneg n), Real.sqrt_sq hn]
  · have : d = 0 := le_antisymm (not_lt.mp h) hd
    simp [this]

/-- **The code's cosine score, `num / sqrt(den)`, orders candidates as the
rational number `num² / den` does.** -/
theorem cosScore_lt_iff {n d n' d' : ℝ} (hn : 0 ≤ n) (hd : 0 ≤ d) (hn' : 0 ≤ n') (hd' : 0 ≤ d') :
    cosScore n d < cosScore n' d' ↔ n ^ 2 / d < n' ^ 2 / d' := by
  rw [cosScore_eq_sqrt hn hd, cosScore_eq_sqrt hn' hd']
  exact Real.sqrt_lt_sqrt_iff (div_nonneg (sq_nonneg _) hd)

/-- The cosine score is the weighted inner product of the gradients with the
steps, over the weighted length of the steps: the length of the gradient
vector times the cosine of its angle with the step vector. -/
theorem cosScore_eq (lam : ℝ) (lf : ι → Λ) (w g : ι → ℝ) (h : 0 < den lam lf w g) :
    cosScore (num lam lf w g) (den lam lf w g)
      = (∑ i, w i * g i * step lam lf w g (lf i)) / Real.sqrt (∑ i, w i * step lam lf w g (lf i) ^ 2) := by
  unfold cosScore
  simp only [h, ↓reduceIte]
  rfl

/-! ### The objective behind the scores -/

/-- The penalised weighted squared error of the gradients for leaf values
`v`, the penalty being on the leaves that hold a row. -/
def obj (lam : K) (lf : ι → Λ) (w g : ι → K) (v : Λ → K) : K :=
  ∑ i, w i * (g i - v (lf i)) ^ 2 + lam * ∑ l ∈ univ.image lf, v l ^ 2

/-- **Completing the square**: the objective is its value without a tree,
less `num`, plus a weighted squared distance of `v` from the steps. -/
theorem obj_eq {lam : K} (hl : 0 ≤ lam) (lf : ι → Λ) {w : ι → K} (hw : ∀ i, 0 ≤ w i) (g : ι → K)
    (v : Λ → K) :
    obj lam lf w g v = ∑ i, w i * g i ^ 2 - num lam lf w g
      + ∑ l ∈ univ.image lf, (leafSum lf w l + lam) * (v l - step lam lf w g l) ^ 2 := by
  unfold obj
  rw [num_eq_sum_leaves, sum_fiber lf fun i l => w i * (g i - v l) ^ 2,
    sum_fiber lf fun i _ => w i * g i ^ 2, mul_sum, ← sum_add_distrib, ← sum_sub_distrib,
    ← sum_add_distrib]
  refine sum_congr rfl fun l _ => ?_
  have e1 : (∑ i, if lf i = l then w i * (g i - v l) ^ 2 else 0)
      = (∑ i, if lf i = l then w i * g i ^ 2 else 0)
        - 2 * v l * leafSum lf (fun i => w i * g i) l + v l ^ 2 * leafSum lf w l := by
    unfold leafSum
    rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    exact sum_congr rfl fun i _ => by split_ifs <;> ring
  rw [e1]
  unfold step
  have hW := leafSum_nonneg lf hw l
  rcases eq_or_lt_of_le (add_nonneg hW hl) with h0 | hpos
  · have hW0 : leafSum lf w l = 0 := by linarith
    have hl0 : lam = 0 := by linarith
    rw [leafSum_mul_eq_zero lf hw g l hW0, hW0, hl0]
    simp
  · field_simp
    ring

/-- **The steps `S / (W + lam)` minimise the objective.** -/
theorem step_minimises {lam : K} (hl : 0 ≤ lam) (lf : ι → Λ) {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    (g : ι → K) (v : Λ → K) : obj lam lf w g (step lam lf w g) ≤ obj lam lf w g v := by
  rw [obj_eq hl lf hw g v, obj_eq hl lf hw g (step lam lf w g)]
  have : 0 ≤ ∑ l ∈ univ.image lf, (leafSum lf w l + lam) * (v l - step lam lf w g l) ^ 2 :=
    sum_nonneg fun l _ => mul_nonneg (add_nonneg (leafSum_nonneg lf hw l) hl) (sq_nonneg _)
  simp only [sub_self, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero,
    sum_const_zero, add_zero]
  linarith

/-- **The L2 score is the decrease of the objective** from no tree (`v = 0`)
to the best leaf values. -/
theorem obj_drop {lam : K} (hl : 0 ≤ lam) (lf : ι → Λ) {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    (g : ι → K) : obj lam lf w g 0 - obj lam lf w g (step lam lf w g) = num lam lf w g := by
  rw [obj_eq hl lf hw g (step lam lf w g)]
  unfold obj
  simp

/-- **Without a penalty a finer partition never has a lower score**: if the
leaves of `lf'` are unions of leaves of `lf`, the score of `lf` is at least
that of `lf'`. -/
theorem num_mono_refine {Λ' : Type*} [DecidableEq Λ'] (lf : ι → Λ) (φ : Λ → Λ') {w : ι → K}
    (hw : ∀ i, 0 ≤ w i) (g : ι → K) : num 0 (fun i => φ (lf i)) w g ≤ num 0 lf w g := by
  have h1 := obj_eq (le_refl (0 : K)) lf hw g fun l => step 0 (fun i => φ (lf i)) w g (φ l)
  have h2 := obj_eq (le_refl (0 : K)) (fun i => φ (lf i)) hw g (step 0 (fun i => φ (lf i)) w g)
  have e : obj 0 lf w g (fun l => step 0 (fun i => φ (lf i)) w g (φ l))
      = obj 0 (fun i => φ (lf i)) w g (step 0 (fun i => φ (lf i)) w g) := by
    unfold obj; simp
  have hnn : 0 ≤ ∑ l ∈ univ.image lf, (leafSum lf w l + 0)
      * (step 0 (fun i => φ (lf i)) w g (φ l) - step 0 lf w g l) ^ 2 :=
    sum_nonneg fun l _ => mul_nonneg (add_nonneg (leafSum_nonneg lf hw l) le_rfl) (sq_nonneg _)
  simp only [sub_self, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero,
    sum_const_zero, add_zero] at h2
  rw [e, h2] at h1
  linarith

/-- **With a penalty a finer partition can have a lower L2 score**: two rows
with weight 1 and gradient 1, penalty 1; together 4/3, apart 1. -/
theorem num_not_mono_of_lam :
    num (1 : ℚ) (fun _ : Fin 2 => ()) (fun _ => 1) (fun _ => 1) = 4 / 3 ∧
      num (1 : ℚ) (fun i : Fin 2 => i) (fun _ => 1) (fun _ => 1) = 1 := by
  decide +kernel

/-! ### The step for squared error -/

/-- **A boosting step for squared error.** With residuals `r = y - F`,
adding `eta` times the leaf steps changes the weighted squared error by
exactly `-(2 eta num - eta² den)`. -/
theorem sqLoss_step (lam eta : K) (lf : ι → Λ) (w r : ι → K) :
    ∑ i, w i * (r i - eta * step lam lf w r (lf i)) ^ 2
      = ∑ i, w i * r i ^ 2 - (2 * eta * num lam lf w r - eta ^ 2 * den lam lf w r) := by
  unfold num den
  rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_sub_distrib]
  exact sum_congr rfl fun i _ => by ring

/-- **The step never increases the training loss for `0 ≤ eta ≤ 2`**, for
every penalty; the loss falls by at least `eta (2 - eta) num`. -/
theorem sqLoss_step_le {lam eta : K} (hl : 0 ≤ lam) (h0 : 0 ≤ eta) (h2 : eta ≤ 2) (lf : ι → Λ)
    {w : ι → K} (hw : ∀ i, 0 ≤ w i) (r : ι → K) :
    ∑ i, w i * (r i - eta * step lam lf w r (lf i)) ^ 2
      ≤ ∑ i, w i * r i ^ 2 - eta * (2 - eta) * num lam lf w r := by
  rw [sqLoss_step]
  have h := den_le_num hl lf hw r
  have : eta ^ 2 * den lam lf w r ≤ eta ^ 2 * num lam lf w r :=
    mul_le_mul_of_nonneg_left h (sq_nonneg _)
  nlinarith

theorem sqLoss_step_le_self {lam eta : K} (hl : 0 ≤ lam) (h0 : 0 ≤ eta) (h2 : eta ≤ 2)
    (lf : ι → Λ) {w : ι → K} (hw : ∀ i, 0 ≤ w i) (r : ι → K) :
    ∑ i, w i * (r i - eta * step lam lf w r (lf i)) ^ 2 ≤ ∑ i, w i * r i ^ 2 := by
  have h := sqLoss_step_le hl h0 h2 lf hw r
  have : 0 ≤ eta * (2 - eta) * num lam lf w r :=
    mul_nonneg (mul_nonneg h0 (by linarith)) (num_nonneg hl lf hw r)
  linarith

/-- Without a penalty and with `eta = 1` the loss falls by exactly the L2
score. -/
theorem sqLoss_step_exact (lf : ι → Λ) (w r : ι → K) :
    ∑ i, w i * (r i - step 0 lf w r (lf i)) ^ 2 = ∑ i, w i * r i ^ 2 - num 0 lf w r := by
  have := sqLoss_step 0 1 lf w r
  rw [den_eq_num] at this
  simp only [one_mul, mul_one, one_pow] at this
  rw [this]; ring

/-- **What the cosine score stands for**: no step size along the tree's
steps lowers the loss by more than `num² / den`. -/
theorem linesearch_le (n eta : K) {d : K} (hd : 0 < d) : 2 * eta * n - eta ^ 2 * d ≤ n ^ 2 / d := by
  rw [le_div_iff₀ hd]
  nlinarith [sq_nonneg (eta * d - n)]

/-- The step size `num / den` achieves it. -/
theorem linesearch_eq (n : K) {d : K} (hd : 0 < d) : 2 * (n / d) * n - (n / d) ^ 2 * d = n ^ 2 / d := by
  field_simp
  ring

/-! ### Leaf values: one Newton step -/

/-- The leaf value before the learning rate: `G / (H + lam)`, with `G` the
leaf's sum of `w * g` and `H` its sum of `w * h` (`sg[l] / (sh[l] + lambda)`).
For squared error `h = 1` and this is `step`. -/
def newton (lam : K) (lf : ι → Λ) (w g h : ι → K) (l : Λ) : K :=
  leafSum lf (fun i => w i * g i) l / (leafSum lf (fun i => w i * h i) l + lam)

theorem newton_one (lam : K) (lf : ι → Λ) (w g : ι → K) (l : Λ) :
    newton lam lf w g (fun _ => 1) l = step lam lf w g l := by
  unfold newton step
  simp

/-- The second-order model of the change of the penalised loss in a leaf
whose rows all move by `v`: `Σ w (-g v + h v²/2) + lam v²/2`. -/
def model (lam : K) (lf : ι → Λ) (w g h : ι → K) (l : Λ) (v : K) : K :=
  leafSum lf (fun i => w i * (-(g i) * v + h i * v ^ 2 / 2)) l + lam * v ^ 2 / 2

theorem model_eq (lam : K) (lf : ι → Λ) (w g h : ι → K) (l : Λ) (v : K) :
    model lam lf w g h l v = -(leafSum lf (fun i => w i * g i) l) * v
      + (leafSum lf (fun i => w i * h i) l + lam) * v ^ 2 / 2 := by
  unfold model leafSum
  rw [neg_mul, sum_mul, add_mul, add_div, sum_mul, sum_div, ← sum_neg_distrib, ← add_assoc,
    ← sum_add_distrib]
  congr 1
  exact sum_congr rfl fun i _ => by split_ifs <;> ring

/-- **The leaf value is the minimiser of the second-order model**: the model
at `v` exceeds the model at the Newton value by `(H + lam) (v - v*)² / 2`. -/
theorem model_newton (lam : K) (lf : ι → Λ) (w g h : ι → K) (l : Λ) (v : K)
    (hH : leafSum lf (fun i => w i * h i) l + lam ≠ 0) :
    model lam lf w g h l v = model lam lf w g h l (newton lam lf w g h l)
      + (leafSum lf (fun i => w i * h i) l + lam) * (v - newton lam lf w g h l) ^ 2 / 2 := by
  rw [model_eq, model_eq]
  unfold newton
  field_simp
  ring

theorem newton_minimises (lam : K) (lf : ι → Λ) (w g h : ι → K) (l : Λ) (v : K)
    (hH : 0 < leafSum lf (fun i => w i * h i) l + lam) :
    model lam lf w g h l (newton lam lf w g h l) ≤ model lam lf w g h l v := by
  rw [model_newton lam lf w g h l v hH.ne']
  have : 0 ≤ (leafSum lf (fun i => w i * h i) l + lam) * (v - newton lam lf w g h l) ^ 2 / 2 := by
    positivity
  linarith

/-- The value of the model at its minimum: `-G² / (2 (H + lam))`. -/
theorem model_min (lam : K) (lf : ι → Λ) (w g h : ι → K) (l : Λ)
    (hH : leafSum lf (fun i => w i * h i) l + lam ≠ 0) :
    model lam lf w g h l (newton lam lf w g h l)
      = -(leafSum lf (fun i => w i * g i) l ^ 2 / (2 * (leafSum lf (fun i => w i * h i) l + lam))) := by
  rw [model_eq]
  unfold newton
  field_simp
  ring

/-! ### The starting value -/

/-- **For squared error the model starts from the weighted mean of the
response, the constant with the least weighted squared error**
(`fit.bias = m / fit.wsum`). For the logistic loss it starts from 0. -/
theorem bias_minimises [DecidableEq ι] (w y : ι → K) (c : K) (hW : 0 < ∑ i, w i) :
    ∑ i, w i * (y i - (∑ i, w i * y i) / ∑ i, w i) ^ 2 ≤ ∑ i, w i * (y i - c) ^ 2 :=
  RR.Cart.wmean_minimises w y univ c hW

end RR.Boost
