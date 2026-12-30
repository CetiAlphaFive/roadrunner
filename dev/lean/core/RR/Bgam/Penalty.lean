import RR.Bgam.Basis

/-!
# The penalty of a `bgam()` base-learner

`bgam_knot_penalty_cpp()` builds `P = D'D`, where `D` takes the coefficients of
a spline to the coefficients of its `dpen`-th derivative: `dpen` rounds of
differences of neighbouring coefficients, each difference divided by the knot
distance it spans over the current degree. The knots are first rescaled so
that the interior knots are one unit apart. (This is not the plain difference
penalty of Eilers and Marx: with the repeated boundary knots the code uses,
the plain one would shrink a straight line.)

* `rescale t nk deg`: the rescaled knots; `dstep`, `dop τ deg l v`: one round
  and `l` rounds of scaled differences of the sequence `v`;
  `pen τ deg dpen K b = Σ (D b)²`, the penalty `b' P b`;
  `penMat τ deg dpen K a c`, entry `(a, c)` of `P`.
* `pen_eq_quad`, `penMat_mulVec`, `penMat_symm`, `pen_nonneg`: `pen` is the
  quadratic form of `penMat`, which is symmetric and positive semidefinite.
* `dop_const`, `dop_greville`, `dop_line`: constants are unpenalised for
  `dpen ≥ 1`; the coefficients `a + b * greville` of a straight line are
  unpenalised for `dpen ≥ 2`.
* `pen_line`, `penMat_line`: the same for the knots and the penalty of
  `bgam()`: `P β = 0` when `β` are the coefficients of the straight line
  `a + b * x` (`line_basis`).
* `rescale_affine`: the penalty does not depend on the units of the predictor.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Bgam

open Finset

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

/-! ### Definitions -/

/-- The knots as the penalty uses them: moved to start at zero and scaled so
that the `K - deg = nk - 2 deg - 1` intervals between the ends have mean
length one (`t = (knots - lo) / range * double(K - degree)`). -/
def rescale (t : ℕ → F) (nk deg : ℕ) (i : ℕ) : F :=
  (t i - t 0) / (t (nk - 1) - t 0) * ((nk - 2 * deg - 1 : ℕ) : F)

/-- Round `l` of the derivative coefficients: differences of neighbours over
`(τ (i + deg + 1) - τ (i + l)) / (deg - l + 1)`. -/
def dstep (τ : ℕ → F) (deg l : ℕ) (v : ℕ → F) (i : ℕ) : F :=
  (v (i + 1) - v i) / ((τ (i + deg + 1) - τ (i + l)) / ((deg + 1 - l : ℕ) : F))

/-- `l` rounds: `dop τ deg l b` are the B-spline coefficients of the `l`-th
derivative of the spline with coefficients `b` (the matrix `D` applied to
`b`). -/
def dop (τ : ℕ → F) (deg : ℕ) : ℕ → (ℕ → F) → ℕ → F
  | 0, v => v
  | l + 1, v => dstep τ deg (l + 1) (dop τ deg l v)

/-- The penalty `b' P b = Σ (D b)²` of a coefficient vector `b 0, ..., b (K - 1)`. -/
def pen (τ : ℕ → F) (deg dpen K : ℕ) (b : ℕ → F) : F :=
  ∑ i ∈ range (K - dpen), dop τ deg dpen b i ^ 2

/-- Entry `(a, c)` of the penalty matrix `P = D'D`
(`bgam_knot_penalty_cpp()`). -/
def penMat (τ : ℕ → F) (deg dpen K a c : ℕ) : F :=
  ∑ i ∈ range (K - dpen), dop τ deg dpen (fun k => ind k a) i * dop τ deg dpen (fun k => ind k c) i

/-! ### `D` is linear and local -/

theorem dop_zero (τ : ℕ → F) (deg l : ℕ) : dop τ deg l (fun _ => 0) = fun _ => 0 := by
  induction l with
  | zero => rfl
  | succ l ih => simp only [dop, ih]; funext i; simp [dstep]

theorem dop_add (τ : ℕ → F) (deg l : ℕ) (v w : ℕ → F) :
    dop τ deg l (fun k => v k + w k) = fun i => dop τ deg l v i + dop τ deg l w i := by
  induction l with
  | zero => rfl
  | succ l ih => simp only [dop, ih]; funext i; simp only [dstep]; ring

theorem dop_smul (τ : ℕ → F) (deg l : ℕ) (c : F) (v : ℕ → F) :
    dop τ deg l (fun k => c * v k) = fun i => c * dop τ deg l v i := by
  induction l with
  | zero => rfl
  | succ l ih => simp only [dop, ih]; funext i; simp only [dstep]; ring

theorem dop_sum (τ : ℕ → F) (deg l K : ℕ) (c : ℕ → F) (v : ℕ → ℕ → F) :
    dop τ deg l (fun k => ∑ a ∈ range K, c a * v a k)
      = fun i => ∑ a ∈ range K, c a * dop τ deg l (v a) i := by
  induction K with
  | zero => simp [dop_zero]
  | succ K ih =>
    simp only [sum_range_succ]
    rw [dop_add, ih, dop_smul]

/-- Entry `i` of `D b` uses `b i, ..., b (i + l)` only. -/
theorem dop_congr (τ : ℕ → F) (deg l : ℕ) {v w : ℕ → F} {i : ℕ}
    (h : ∀ k, i ≤ k → k ≤ i + l → v k = w k) : dop τ deg l v i = dop τ deg l w i := by
  induction l generalizing i with
  | zero => exact h i le_rfl le_rfl
  | succ l ih =>
    simp only [dop, dstep]
    rw [ih (i := i + 1) fun k h1 h2 => h k (by omega) (by omega),
      ih (i := i) fun k h1 h2 => h k h1 (by omega)]

/-- `D b` as a combination of the columns of `D`. -/
theorem dop_expand (τ : ℕ → F) (deg l : ℕ) {K i : ℕ} (hi : i + l < K) (b : ℕ → F) :
    dop τ deg l b i = ∑ a ∈ range K, b a * dop τ deg l (fun k => ind k a) i := by
  have h := congrFun (dop_sum τ deg l K b fun a k => ind k a) i
  rw [← h]
  refine dop_congr τ deg l fun k _ hk => ?_
  have hk' : k < K := by omega
  simp [ind, hk']

/-! ### The quadratic form -/

theorem pen_nonneg (τ : ℕ → F) (deg dpen K : ℕ) (b : ℕ → F) : 0 ≤ pen τ deg dpen K b :=
  sum_nonneg fun i _ => sq_nonneg _

theorem penMat_symm (τ : ℕ → F) (deg dpen K a c : ℕ) :
    penMat τ deg dpen K a c = penMat τ deg dpen K c a := by
  unfold penMat
  exact sum_congr rfl fun i _ => mul_comm _ _

/-- `(P b) a = Σ_i D i a * (D b) i`. -/
theorem penMat_mulVec (τ : ℕ → F) (deg dpen K a : ℕ) (b : ℕ → F) :
    ∑ c ∈ range K, penMat τ deg dpen K a c * b c
      = ∑ i ∈ range (K - dpen), dop τ deg dpen (fun k => ind k a) i * dop τ deg dpen b i := by
  unfold penMat
  simp only [sum_mul]
  rw [sum_comm]
  refine sum_congr rfl fun i hi => ?_
  rw [dop_expand τ deg dpen (K := K) (by have := mem_range.mp hi; omega) b, mul_sum]
  exact sum_congr rfl fun c _ => by ring

/-- **`pen` is the quadratic form of `penMat`**: `Σ (D b)² = b' P b`. -/
theorem pen_eq_quad (τ : ℕ → F) (deg dpen K : ℕ) (b : ℕ → F) :
    pen τ deg dpen K b = ∑ a ∈ range K, b a * ∑ c ∈ range K, penMat τ deg dpen K a c * b c := by
  simp only [penMat_mulVec, mul_sum]
  rw [sum_comm]
  unfold pen
  refine sum_congr rfl fun i hi => ?_
  rw [sq]
  nth_rewrite 1 [dop_expand τ deg dpen (K := K) (by have := mem_range.mp hi; omega) b]
  rw [sum_mul]
  exact sum_congr rfl fun a _ => by ring

/-- If `D b = 0` then `P b = 0`. -/
theorem penMat_mulVec_eq_zero (τ : ℕ → F) (deg dpen K a : ℕ) {b : ℕ → F}
    (h : ∀ i, i < K - dpen → dop τ deg dpen b i = 0) :
    ∑ c ∈ range K, penMat τ deg dpen K a c * b c = 0 := by
  rw [penMat_mulVec]
  exact sum_eq_zero fun i hi => by rw [h i (mem_range.mp hi), mul_zero]

/-! ### What is not penalised -/

/-- A constant is not penalised. -/
theorem dop_const (τ : ℕ → F) (deg : ℕ) {l : ℕ} (hl : 1 ≤ l) (c : F) (i : ℕ) :
    dop τ deg l (fun _ => c) i = 0 := by
  obtain ⟨l, rfl⟩ : ∃ m, l = m + 1 := ⟨l - 1, by omega⟩
  induction l generalizing i with
  | zero => simp [dop, dstep]
  | succ l ih =>
    show dstep τ deg (l + 2) (dop τ deg (l + 1) fun _ => c) i = 0
    unfold dstep
    rw [ih (i := i) (by omega), ih (i := i + 1) (by omega), sub_self, zero_div]

/-- One round of differences of the Greville abscissae is constant one. -/
theorem dop_greville (τ : ℕ → F) {deg : ℕ} (hd : 1 ≤ deg) {i : ℕ}
    (h : τ (i + 1) < τ (i + deg + 1)) : dop τ deg 1 (greville τ deg) i = 1 := by
  have hd0 : (deg : F) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hne : τ (i + deg + 1) - τ (i + 1) ≠ 0 := sub_ne_zero.mpr h.ne'
  simp only [dop, dstep, greville_diff]
  rw [show deg + 1 - 1 = deg by omega]
  exact div_self (div_ne_zero hne hd0)

/-- **Two or more rounds annihilate the Greville abscissae**: a straight line
is not penalised when `dpen ≥ 2`. -/
theorem dop_greville_zero (τ : ℕ → F) {deg : ℕ} (hd : 1 ≤ deg) (l : ℕ) {i : ℕ}
    (h : ∀ k, i ≤ k → k ≤ i + l + 1 → τ (k + 1) < τ (k + deg + 1)) :
    dop τ deg (l + 2) (greville τ deg) i = 0 := by
  induction l generalizing i with
  | zero =>
    have h1 := dop_greville τ hd (h i le_rfl (by omega))
    have h2 := dop_greville τ hd (h (i + 1) (by omega) (by omega))
    show dstep τ deg 2 (dop τ deg 1 (greville τ deg)) i = 0
    unfold dstep
    rw [h1, h2, sub_self, zero_div]
  | succ l ih =>
    have h1 := ih (i := i) fun k hk1 hk2 => h k hk1 (by omega)
    have h2 := ih (i := i + 1) fun k hk1 hk2 => h k (by omega) (by omega)
    show dstep τ deg (l + 3) (dop τ deg (l + 2) (greville τ deg)) i = 0
    unfold dstep
    rw [h1, h2, sub_self, zero_div]

/-- The coefficients `a + b * greville` of a straight line are annihilated. -/
theorem dop_line (τ : ℕ → F) {deg : ℕ} (hd : 1 ≤ deg) (l : ℕ) {i : ℕ}
    (h : ∀ k, i ≤ k → k ≤ i + l + 1 → τ (k + 1) < τ (k + deg + 1)) (a b : F) :
    dop τ deg (l + 2) (fun k => a + b * greville τ deg k) i = 0 := by
  rw [congrFun (dop_add τ deg (l + 2) (fun _ => a) fun k => b * greville τ deg k) i,
    congrFun (dop_smul τ deg (l + 2) b (greville τ deg)) i, dop_const τ deg (by omega),
    dop_greville_zero τ hd l h]
  ring

/-! ### The knots of `bgam()` -/

theorem greville_affine (t : ℕ → F) (a b : F) {d : ℕ} (hd : 1 ≤ d) (j : ℕ) :
    greville (fun i => a * t i + b) d j = a * greville t d j + b := by
  have hd0 : (d : F) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  unfold greville gsum
  rw [sum_add_distrib, ← mul_sum, sum_const, card_range, nsmul_eq_mul]
  field_simp

/-- `rescale` is an affine map of the knots. -/
theorem rescale_eq (t : ℕ → F) (nk deg : ℕ) :
    rescale t nk deg = fun i => ((nk - 2 * deg - 1 : ℕ) : F) / (t (nk - 1) - t 0) * t i
      + -(((nk - 2 * deg - 1 : ℕ) : F) / (t (nk - 1) - t 0) * t 0) := by
  funext i
  unfold rescale
  ring

/-- **The penalty does not depend on the units of the predictor**: the
rescaled knots of `a * x + b` are those of `x`. -/
theorem rescale_affine (t : ℕ → F) {a : F} (ha : a ≠ 0) (b : F) (nk deg : ℕ) :
    rescale (fun i => a * t i + b) nk deg = rescale t nk deg := by
  funext i
  unfold rescale
  rw [show a * t i + b - (a * t 0 + b) = a * (t i - t 0) by ring,
    show a * t (nk - 1) + b - (a * t 0 + b) = a * (t (nk - 1) - t 0) by ring,
    mul_div_mul_left _ _ ha]

/-- **`bgam()` does not penalise a straight line** (`dpen ≥ 2`): for the
knots of `bgam.default()` and the coefficients `a + b * greville` of the line
`a + b * x`, `D β = 0`. -/
theorem dop_knots_line {lo hi : F} (h : lo < hi) (n : ℕ) {deg : ℕ} (hd : 1 ≤ deg) (l : ℕ)
    {i : ℕ} (hi' : i + l + 2 < n + deg + 1) (a b : F) :
    dop (rescale (knots lo hi n deg) (n + 2 * deg + 2) deg) deg (l + 2)
      (fun k => a + b * greville (knots lo hi n deg) deg k) i = 0 := by
  set t := knots lo hi n deg with ht
  set nk := n + 2 * deg + 2 with hnk
  have hcl : Clamped t nk deg := knots_clamped h n hd
  set c : F := ((nk - 2 * deg - 1 : ℕ) : F) / (t (nk - 1) - t 0) with hc
  have hc0 : 0 < c := by
    refine div_pos (Nat.cast_pos.mpr (by omega)) (sub_pos.mpr hcl.lt_ends)
  have hg : ∀ k, greville t deg k
      = t 0 + c⁻¹ * greville (rescale t nk deg) deg k := by
    intro k
    rw [rescale_eq, greville_affine _ _ _ hd]
    field_simp
    ring
  have hfun : (fun k => a + b * greville t deg k)
      = fun k => (a + b * t 0) + (b * c⁻¹) * greville (rescale t nk deg) deg k := by
    funext k; rw [hg k]; ring
  rw [hfun]
  refine dop_line _ hd l (fun k hk1 hk2 => ?_) _ _
  have hlt : t (k + 1) < t (k + deg + 1) := knots_span_pos h (le_refl 1) hd (by omega)
  rw [rescale_eq]
  simp only
  nlinarith

/-- The penalty of a straight line is zero. -/
theorem pen_line {lo hi : F} (h : lo < hi) (n : ℕ) {deg : ℕ} (hd : 1 ≤ deg) {dpen : ℕ}
    (h2 : 2 ≤ dpen) (a b : F) :
    pen (rescale (knots lo hi n deg) (n + 2 * deg + 2) deg) deg dpen (n + deg + 1)
      (fun k => a + b * greville (knots lo hi n deg) deg k) = 0 := by
  obtain ⟨l, rfl⟩ : ∃ m, dpen = m + 2 := ⟨dpen - 2, by omega⟩
  unfold pen
  refine sum_eq_zero fun i hi' => ?_
  rw [dop_knots_line h n hd l (by have := mem_range.mp hi'; omega), zero_pow two_ne_zero]

/-- `P β = 0` for the coefficients of a straight line. -/
theorem penMat_line {lo hi : F} (h : lo < hi) (n : ℕ) {deg : ℕ} (hd : 1 ≤ deg) {dpen : ℕ}
    (h2 : 2 ≤ dpen) (a b : F) (r : ℕ) :
    ∑ c ∈ range (n + deg + 1),
      penMat (rescale (knots lo hi n deg) (n + 2 * deg + 2) deg) deg dpen (n + deg + 1) r c
        * (a + b * greville (knots lo hi n deg) deg c) = 0 := by
  obtain ⟨l, rfl⟩ : ∃ m, dpen = m + 2 := ⟨dpen - 2, by omega⟩
  exact penMat_mulVec_eq_zero _ deg (l + 2) (n + deg + 1) r fun i hi' =>
    dop_knots_line h n hd l (by omega) a b

/-- The coefficients `a + b * greville` give the component `a + b * x`, for
every `x`. -/
theorem line_basis {t : ℕ → F} {nk deg : ℕ} (h : Clamped t nk deg) (a b x : F) :
    ∑ j ∈ range (nk - deg - 1), (a + b * greville t deg j) * basis t nk deg x j = a + b * x := by
  have h1 := basis_sum h x
  have h2 := basis_greville h x
  calc ∑ j ∈ range (nk - deg - 1), (a + b * greville t deg j) * basis t nk deg x j
      = a * ∑ j ∈ range (nk - deg - 1), basis t nk deg x j
        + b * ∑ j ∈ range (nk - deg - 1), greville t deg j * basis t nk deg x j := by
        rw [mul_sum, mul_sum, ← sum_add_distrib]
        exact sum_congr rfl fun j _ => by ring
    _ = a + b * x := by rw [h1, h2, mul_one]

end RR.Bgam
