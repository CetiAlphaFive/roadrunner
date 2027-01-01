import RR.Prelude

/-!
# L-BFGS: the two-loop recursion and the line search

`mlp(solver = "lbfgs")` minimises the objective over the vector of all weights
and biases with the limited-memory BFGS method. The parameters are a vector
`κ → K` here; which entry is which weight does not matter.

The method keeps the last few pairs `(s, y)` (step taken, change in gradient),
newest first, and turns a gradient `q` into a search direction with the
"two-loop recursion" `twoLoop`. This file proves

* `twoLoop_eq`: the recursion computes `H q`, where `H` (`Hop`) is the matrix
  the BFGS formula `H⁺ = (I - ρ s yᵀ) H (I - ρ y sᵀ) + ρ s sᵀ`, `ρ = 1 / yᵀs`,
  builds from the starting matrix `γ I`, without ever forming it;
* `Hop_secant`: `H y = s` for the newest pair;
* `Hop_symm`, `Hop_pos`: `H` is symmetric and, when every kept pair has
  `yᵀs > 0` (the code drops the others) and `γ > 0`, positive definite;
* `descent`: so the direction `-H g` points downhill, `gᵀ(-H g) < 0`, whenever
  the gradient is not zero;
* `armijo_decrease`, `backtrack_spec`: a step accepted by the line search
  lowers the objective, and the line search returns the first trial step that
  passes.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Mlp

open Finset

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {κ : Type*} [Fintype κ]

/-- Inner product of two parameter vectors. -/
def vdot (u v : κ → K) : K := ∑ j, u j * v j

theorem vdot_comm (u v : κ → K) : vdot u v = vdot v u := by
  simp only [vdot, mul_comm]

theorem vdot_add_right (u v w : κ → K) : vdot u (v + w) = vdot u v + vdot u w := by
  simp only [vdot, Pi.add_apply, mul_add, Finset.sum_add_distrib]

theorem vdot_sub_right (u v w : κ → K) : vdot u (v - w) = vdot u v - vdot u w := by
  simp only [vdot, Pi.sub_apply, mul_sub, Finset.sum_sub_distrib]

theorem vdot_smul_right (c : K) (u v : κ → K) : vdot u (c • v) = c * vdot u v := by
  simp only [vdot, Pi.smul_apply, smul_eq_mul, Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => by ring

theorem vdot_add_left (u v w : κ → K) : vdot (u + v) w = vdot u w + vdot v w := by
  rw [vdot_comm, vdot_add_right, vdot_comm w u, vdot_comm w v]

theorem vdot_sub_left (u v w : κ → K) : vdot (u - v) w = vdot u w - vdot v w := by
  rw [vdot_comm, vdot_sub_right, vdot_comm w u, vdot_comm w v]

theorem vdot_smul_left (c : K) (u v : κ → K) : vdot (c • u) v = c * vdot u v := by
  rw [vdot_comm, vdot_smul_right, vdot_comm]

theorem vdot_neg_right (u v : κ → K) : vdot u (-v) = -vdot u v := by
  simp only [vdot, Pi.neg_apply, mul_neg, Finset.sum_neg_distrib]

theorem vdot_self_nonneg (v : κ → K) : 0 ≤ vdot v v :=
  Finset.sum_nonneg fun j _ => mul_self_nonneg (v j)

theorem vdot_self_pos {v : κ → K} (hv : v ≠ 0) : 0 < vdot v v := by
  obtain ⟨j, hj⟩ : ∃ j, v j ≠ 0 := by
    by_contra hne
    exact hv (funext fun j => by simpa using not_exists.mp hne j)
  exact Finset.sum_pos' (fun j _ => mul_self_nonneg (v j)) ⟨j, Finset.mem_univ j, mul_self_pos.mpr hj⟩

/-- The two-loop recursion. `ps` are the kept pairs `(s, y)`, newest first;
`γ` scales the starting matrix `γ I`. -/
def twoLoop (γ : K) : List ((κ → K) × (κ → K)) → (κ → K) → (κ → K)
  | [], q => γ • q
  | (s, y) :: ps, q =>
      let ρ := 1 / vdot y s
      let a := ρ * vdot s q
      let r := twoLoop γ ps (q - a • y)
      r + (a - ρ * vdot y r) • s

/-- The inverse-Hessian approximation of the BFGS formula, as a linear map:
`H⁺ v = Vᵀ H (V v) + ρ (sᵀv) s` with `V v = v - ρ (sᵀv) y`. -/
def Hop (γ : K) : List ((κ → K) × (κ → K)) → (κ → K) → (κ → K)
  | [], v => γ • v
  | (s, y) :: ps, v =>
      let ρ := 1 / vdot y s
      let u := Hop γ ps (v - (ρ * vdot s v) • y)
      (u - (ρ * vdot y u) • s) + (ρ * vdot s v) • s

/-- **The two-loop recursion multiplies by the BFGS matrix.** -/
theorem twoLoop_eq (γ : K) (ps : List ((κ → K) × (κ → K))) (q : κ → K) :
    twoLoop γ ps q = Hop γ ps q := by
  induction ps generalizing q with
  | nil => rfl
  | cons p ps ih =>
    obtain ⟨s, y⟩ := p
    simp only [twoLoop, Hop, ih]
    funext j
    simp only [Pi.add_apply, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
    ring

theorem Hop_add (γ : K) (ps : List ((κ → K) × (κ → K))) (u v : κ → K) :
    Hop γ ps (u + v) = Hop γ ps u + Hop γ ps v := by
  induction ps generalizing u v with
  | nil => simp only [Hop, smul_add]
  | cons p ps ih =>
    obtain ⟨s, y⟩ := p
    simp only [Hop]
    have : u + v - (1 / vdot y s * vdot s (u + v)) • y
        = (u - (1 / vdot y s * vdot s u) • y) + (v - (1 / vdot y s * vdot s v) • y) := by
      funext j
      simp only [vdot_add_right, Pi.add_apply, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]; ring
    rw [this, ih]
    funext j
    simp only [vdot_add_right, Pi.add_apply, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]; ring

theorem Hop_smul (γ : K) (ps : List ((κ → K) × (κ → K))) (c : K) (v : κ → K) :
    Hop γ ps (c • v) = c • Hop γ ps v := by
  induction ps generalizing v with
  | nil => simp only [Hop]; exact smul_comm _ _ _
  | cons p ps ih =>
    obtain ⟨s, y⟩ := p
    simp only [Hop]
    have : c • v - (1 / vdot y s * vdot s (c • v)) • y
        = c • (v - (1 / vdot y s * vdot s v) • y) := by
      funext j
      simp only [vdot_smul_right, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]; ring
    rw [this, ih]
    funext j
    simp only [vdot_smul_right, Pi.add_apply, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]; ring

/-- `H` is symmetric: `uᵀ H v = vᵀ H u`. -/
theorem Hop_symm (γ : K) (ps : List ((κ → K) × (κ → K))) (u v : κ → K) :
    vdot u (Hop γ ps v) = vdot v (Hop γ ps u) := by
  induction ps generalizing u v with
  | nil => simp only [Hop, vdot_smul_right, vdot_comm]
  | cons p ps ih =>
    obtain ⟨s, y⟩ := p
    simp only [Hop, vdot_add_right, vdot_sub_right, vdot_smul_right]
    have h1 := ih (u - (1 / vdot y s * vdot s u) • y) (v - (1 / vdot y s * vdot s v) • y)
    simp only [vdot_sub_left, vdot_smul_left] at h1
    rw [vdot_comm u s, vdot_comm v s]
    linear_combination h1

/-- The quadratic form: `vᵀ H⁺ v = (V v)ᵀ H (V v) + ρ (sᵀv)²`. -/
theorem Hop_quad (γ : K) (s y : κ → K) (ps : List ((κ → K) × (κ → K))) (v : κ → K) :
    vdot v (Hop γ ((s, y) :: ps) v)
      = vdot (v - (1 / vdot y s * vdot s v) • y)
          (Hop γ ps (v - (1 / vdot y s * vdot s v) • y))
        + 1 / vdot y s * vdot s v ^ 2 := by
  simp only [Hop, vdot_add_right, vdot_sub_right, vdot_smul_right, vdot_sub_left,
    vdot_smul_left]
  rw [vdot_comm v s]
  ring

/-- **Positive definite**: with `γ > 0` and `yᵀs > 0` for every kept pair,
`vᵀ H v > 0` for every `v ≠ 0`. -/
theorem Hop_pos {γ : K} (hγ : 0 < γ) {ps : List ((κ → K) × (κ → K))}
    (hps : ∀ p ∈ ps, 0 < vdot p.2 p.1) {v : κ → K} (hv : v ≠ 0) :
    0 < vdot v (Hop γ ps v) := by
  induction ps generalizing v with
  | nil =>
    simp only [Hop, vdot_smul_right]
    exact mul_pos hγ (vdot_self_pos hv)
  | cons p ps ih =>
    obtain ⟨s, y⟩ := p
    have hys : 0 < vdot y s := hps (s, y) (List.mem_cons_self ..)
    have hρ : 0 < 1 / vdot y s := one_div_pos.mpr hys
    have hrest : ∀ p ∈ ps, 0 < vdot p.2 p.1 := fun p hp => hps p (List.mem_cons_of_mem _ hp)
    rw [Hop_quad]
    by_cases hsv : vdot s v = 0
    · have : v - (1 / vdot y s * vdot s v) • y = v := by simp [hsv]
      rw [this, hsv]
      simpa using ih hrest hv
    · have h2 : 0 < 1 / vdot y s * vdot s v ^ 2 := mul_pos hρ (by positivity)
      by_cases hz : v - (1 / vdot y s * vdot s v) • y = 0
      · rw [hz]
        have : Hop γ ps (0 : κ → K) = 0 := by
          have := Hop_smul γ ps (0 : K) (0 : κ → K)
          simpa using this
        simpa [this, vdot] using h2
      · exact add_pos (ih hrest hz) h2

/-- **The secant equation**: the matrix maps the newest change in gradient to
the newest step. -/
theorem Hop_secant (γ : K) (s y : κ → K) (ps : List ((κ → K) × (κ → K)))
    (hys : vdot y s ≠ 0) : Hop γ ((s, y) :: ps) y = s := by
  have h0 : Hop γ ps (0 : κ → K) = 0 := by
    have := Hop_smul γ ps (0 : K) (0 : κ → K)
    simpa using this
  have hz : y - (1 / vdot y s * vdot s y) • y = 0 := by
    funext j
    simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, Pi.zero_apply]
    rw [vdot_comm s y, one_div, inv_mul_cancel₀ hys]; ring
  simp only [Hop, hz, h0]
  have hv0 : vdot y (0 : κ → K) = 0 := by simp [vdot]
  rw [hv0, vdot_comm s y, one_div, inv_mul_cancel₀ hys]
  simp

/-- The search direction of an iteration with gradient `g`. -/
def direction (γ : K) (ps : List ((κ → K) × (κ → K))) (g : κ → K) : κ → K := -twoLoop γ ps g

/-- **The direction points downhill.** -/
theorem descent {γ : K} (hγ : 0 < γ) {ps : List ((κ → K) × (κ → K))}
    (hps : ∀ p ∈ ps, 0 < vdot p.2 p.1) {g : κ → K} (hg : g ≠ 0) :
    vdot g (direction γ ps g) < 0 := by
  rw [direction, twoLoop_eq, vdot_neg_right]
  exact neg_neg_of_pos (Hop_pos hγ hps hg)

/-- The code's scaling of the starting matrix: `γ = sᵀy / yᵀy` for the newest
pair. It is positive for a pair that is kept. -/
theorem gamma_pos {s y : κ → K} (hys : 0 < vdot y s) : 0 < vdot y s / vdot y y := by
  have hy : y ≠ 0 := by
    rintro rfl
    simp [vdot] at hys
  exact div_pos hys (vdot_self_pos hy)

/-- The pairs the code keeps after a step: the new pair goes in front when its
curvature `yᵀs` exceeds `ε yᵀy`, and only the newest `mem` pairs are kept. -/
def push (mem : ℕ) (ε : K) (s y : κ → K) (ps : List ((κ → K) × (κ → K))) :
    List ((κ → K) × (κ → K)) :=
  if ε * vdot y y < vdot y s then ((s, y) :: ps).take mem else ps

/-- Every pair in memory has positive curvature, at every iteration. -/
theorem push_pos {mem : ℕ} {ε : K} (hε : 0 ≤ ε) (s y : κ → K)
    {ps : List ((κ → K) × (κ → K))} (hps : ∀ p ∈ ps, 0 < vdot p.2 p.1) :
    ∀ p ∈ push mem ε s y ps, 0 < vdot p.2 p.1 := by
  intro p hp
  unfold push at hp
  split_ifs at hp with h
  · rcases List.mem_cons.mp (List.mem_of_mem_take hp) with rfl | hp'
    · exact lt_of_le_of_lt (mul_nonneg hε (vdot_self_nonneg y)) h
    · exact hps p hp'
  · exact hps p hp

/-! ### The line search -/

/-- The sufficient-decrease (Armijo) condition for the step `t` along `d`:
`f (x + t d) ≤ f x + c t gᵀd`. -/
def Armijo (f : (κ → K) → K) (x d g : κ → K) (c t : K) : Prop :=
  f (x + t • d) ≤ f x + c * t * vdot g d

/-- **An accepted step lowers the objective** (strictly, along a descent
direction). -/
theorem armijo_decrease {f : (κ → K) → K} {x d g : κ → K} {c t : K} (hc : 0 < c) (ht : 0 < t)
    (hd : vdot g d < 0) (h : Armijo f x d g c t) : f (x + t • d) < f x := by
  have : c * t * vdot g d < 0 := mul_neg_of_pos_of_neg (mul_pos hc ht) hd
  unfold Armijo at h
  linarith

/-- Backtracking: try `t`, `t / 2`, `t / 4`, ... at most `k + 1` times; `none`
when none passes. `ok t` is the test (the Armijo condition in the code). -/
def backtrack (ok : K → Bool) : ℕ → K → Option K
  | 0, t => if ok t then some t else none
  | k + 1, t => if ok t then some t else backtrack ok k (t / 2)

/-- The line search returns a step that passes, it is the first trial step
`t / 2 ^ i` that passes, and every earlier one failed. -/
theorem backtrack_spec (ok : K → Bool) (k : ℕ) (t r : K) (h : backtrack ok k t = some r) :
    ∃ i ≤ k, r = t / 2 ^ i ∧ ok r = true ∧ ∀ j < i, ok (t / 2 ^ j) = false := by
  induction k generalizing t with
  | zero =>
    simp only [backtrack] at h
    split_ifs at h with hok
    obtain rfl := Option.some.inj h
    exact ⟨0, le_rfl, by simp, hok, by simp⟩
  | succ k ih =>
    simp only [backtrack] at h
    split_ifs at h with hok
    · obtain rfl := Option.some.inj h
      exact ⟨0, Nat.zero_le _, by simp, hok, by simp⟩
    · obtain ⟨i, hi, hr, hokr, hprev⟩ := ih (t / 2) h
      refine ⟨i + 1, Nat.succ_le_succ hi, ?_, hokr, ?_⟩
      · rw [hr, pow_succ]; field_simp
      · intro j hj
        rcases j with _ | j
        · simpa using hok
        · have := hprev j (Nat.lt_of_succ_lt_succ hj)
          rw [pow_succ]
          rw [show t / (2 ^ j * 2) = t / 2 / 2 ^ j from by field_simp]
          exact this

/-- When the line search fails, every trial step failed. -/
theorem backtrack_none (ok : K → Bool) (k : ℕ) (t : K) (h : backtrack ok k t = none) :
    ∀ j ≤ k, ok (t / 2 ^ j) = false := by
  induction k generalizing t with
  | zero =>
    intro j hj
    obtain rfl := Nat.le_zero.mp hj
    simp only [backtrack] at h
    split_ifs at h with hok
    simpa using hok
  | succ k ih =>
    simp only [backtrack] at h
    split_ifs at h with hok
    intro j hj
    rcases j with _ | j
    · simpa using hok
    · have := ih (t / 2) h j (Nat.le_of_succ_le_succ hj)
      rw [pow_succ, show t / (2 ^ j * 2) = t / 2 / 2 ^ j from by field_simp]
      exact this

end RR.Mlp
