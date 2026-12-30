import RR.Ols.Basic
import RR.Ares.Hinge

/-!
# Adding columns to a least-squares fit one at a time

The forward pass of `ares()` never refits from scratch. It keeps an orthogonal
basis `Q` of the columns already in the model and the residual `r` of `y`
(`Q1`, `resid` in `mars_fit_cpp`), and

* scores a new column `c` by `(c⊥ · r)² / (c⊥ · c⊥)`, where `c⊥` is `c` minus
  its projection on `Q` (`single_col_gain`);
* scores a pair of columns by doing this twice (the "2-step Gram-Schmidt" of
  `KnotScanner::run`), from five numbers that it gets without forming `c⊥`;
* appends an accepted column by storing `c⊥` and subtracting from `r` its
  projection on `c⊥`; a column that lies in the span of `Q` is rejected
  (`qr_append_col`).

The code normalises the columns of `Q` to length one. Here they are only
orthogonal, so everything stays in the field (no square roots) and runs on the
rationals; each formula of the code is the one below with `q · q = 1`. Inner
products carry the observation weights, `ip w u v = Σ w i * u i * v i`: the
code multiplies every column and `y` by `√w` instead, which gives the same
numbers (`ip_sqrt`).

Main results, for a list `Q` of pairwise orthogonal non-zero columns:

* `rss_le`, `rss_congr`, `rss_mono`: `rss w Q y` (the squared length of
  `perp w Q y`) is the smallest squared distance from `y` to the span of `Q`;
  it depends only on that span and cannot increase when the span grows;
* `normal_of_perp`, `exists_isOLS`: it is the residual sum of squares of the
  least-squares fit (`RR.Ols.IsOLS`) on any design whose columns span the same
  space;
* `orth_push`, `span_push`, `perp_append`, `rss_push`: appending a column keeps
  `Q` orthogonal, adds the column to the span, updates the residual as the code
  does, and lowers the residual sum of squares by exactly `gain`;
* `ip_perp_perp`, `gain1_eq`, `scanGain_eq`: the numbers the knot scan uses
  (`‖c‖² - Σ (q·c)²` and so on) are the inner products of the orthogonalised
  columns, and its pair score equals `pairGain`;
* `pairGain_eq_rss`: the pair score is the drop in the residual sum of squares
  from adding both columns; `pairGain_comm`, `gain_le_pairGain`,
  `gain_smul_col`, `gain_smul_resid` follow;
* `gs_orth`, `gs_span`: Gram-Schmidt on any list of columns.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Ares

open Finset

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {ι : Type*} [Fintype ι]

/-- The weighted inner product `Σ w i * u i * v i`. -/
def ip (w u v : ι → K) : K := ∑ i, w i * u i * v i

theorem ip_comm (w u v : ι → K) : ip w u v = ip w v u :=
  sum_congr rfl fun i _ => by ring

theorem ip_add_left (w u u' v : ι → K) : ip w (u + u') v = ip w u v + ip w u' v := by
  unfold ip; rw [← sum_add_distrib]
  exact sum_congr rfl fun i _ => by simp only [Pi.add_apply]; ring

theorem ip_sub_left (w u u' v : ι → K) : ip w (u - u') v = ip w u v - ip w u' v := by
  unfold ip; rw [← sum_sub_distrib]
  exact sum_congr rfl fun i _ => by simp only [Pi.sub_apply]; ring

theorem ip_smul_left (w : ι → K) (a : K) (u v : ι → K) : ip w (a • u) v = a * ip w u v := by
  unfold ip; rw [mul_sum]
  exact sum_congr rfl fun i _ => by simp only [Pi.smul_apply, smul_eq_mul]; ring

theorem ip_add_right (w u v v' : ι → K) : ip w u (v + v') = ip w u v + ip w u v' := by
  rw [ip_comm, ip_add_left, ip_comm w v, ip_comm w v']

theorem ip_sub_right (w u v v' : ι → K) : ip w u (v - v') = ip w u v - ip w u v' := by
  rw [ip_comm, ip_sub_left, ip_comm w v, ip_comm w v']

theorem ip_smul_right (w : ι → K) (a : K) (u v : ι → K) : ip w u (a • v) = a * ip w u v := by
  rw [ip_comm, ip_smul_left, ip_comm]

@[simp] theorem ip_zero_left (w v : ι → K) : ip w 0 v = 0 := by simp [ip]

@[simp] theorem ip_zero_right (w u : ι → K) : ip w u 0 = 0 := by simp [ip]

theorem ip_self_nonneg {w : ι → K} (hw : ∀ i, 0 ≤ w i) (u : ι → K) : 0 ≤ ip w u u :=
  sum_nonneg fun i _ => by
    rw [mul_assoc]; exact mul_nonneg (hw i) (mul_self_nonneg _)

theorem ip_self_eq_zero {w : ι → K} (hw : ∀ i, 0 < w i) {u : ι → K} (h : ip w u u = 0) :
    u = 0 := by
  funext i
  have h0 : ∀ i ∈ univ, 0 ≤ w i * u i * u i := fun i _ => by
    rw [mul_assoc]; exact mul_nonneg (hw i).le (mul_self_nonneg _)
  have := (sum_eq_zero_iff_of_nonneg h0).mp h i (mem_univ i)
  rw [mul_assoc] at this
  rcases mul_eq_zero.mp this with h1 | h1
  · exact absurd h1 (hw i).ne'
  · exact mul_self_eq_zero.mp h1

/-- The code's route to the weights: multiply both vectors by `√w`. -/
theorem ip_sqrt (w s u v : ι → K) (hs : ∀ i, s i ^ 2 = w i) :
    ip (fun _ => 1) (fun i => s i * u i) (fun i => s i * v i) = ip w u v :=
  sum_congr rfl fun i _ => by rw [← hs i]; ring

/-- The order of the rows does not matter. -/
theorem ip_rowEquiv {ι' : Type*} [Fintype ι'] (e : ι' ≃ ι) (w u v : ι → K) :
    ip (w ∘ e) (u ∘ e) (v ∘ e) = ip w u v :=
  Equiv.sum_comp e fun i => w i * u i * v i

/-! ### Projection on a list of orthogonal columns -/

/-- The projection of `c` on the columns of `Q` (when they are orthogonal). -/
def proj (w : ι → K) (Q : List (ι → K)) (c : ι → K) : ι → K :=
  (Q.map fun q => (ip w q c / ip w q q) • q).sum

/-- `c` minus its projection on `Q`. With `c = y` this is the residual. -/
def perp (w : ι → K) (Q : List (ι → K)) (c : ι → K) : ι → K := c - proj w Q c

/-- The residual sum of squares of `y` after projecting on `Q`. -/
def rss (w : ι → K) (Q : List (ι → K)) (y : ι → K) : K := ip w (perp w Q y) (perp w Q y)

/-- The columns of `Q` are pairwise orthogonal and none has length zero. -/
def Orth (w : ι → K) (Q : List (ι → K)) : Prop :=
  Q.Pairwise (fun a b => ip w a b = 0) ∧ ∀ q ∈ Q, ip w q q ≠ 0

/-- The span of the columns of `Q`. -/
def span (Q : List (ι → K)) : Submodule K (ι → K) := Submodule.span K {v | v ∈ Q}

/-- Append the part of `c` orthogonal to `Q`, unless `c` lies in the span of `Q`
(`qr_append_col`; the code's test is `‖c⊥‖² > 1e-10 ‖c‖²`). -/
def push (w : ι → K) (Q : List (ι → K)) (c : ι → K) : List (ι → K) :=
  if ip w (perp w Q c) (perp w Q c) = 0 then Q else Q ++ [perp w Q c]

/-- The drop in the residual sum of squares from adding column `c`, given the
residual `r`: `(c⊥ · r)² / (c⊥ · c⊥)`, and `0` for a column in the span. -/
def gain (w : ι → K) (Q : List (ι → K)) (r c : ι → K) : K :=
  if ip w (perp w Q c) (perp w Q c) = 0 then 0
  else ip w (perp w Q c) r ^ 2 / ip w (perp w Q c) (perp w Q c)

/-- The drop from adding `cp` and then `cm`. -/
def pairGain (w : ι → K) (Q : List (ι → K)) (r cp cm : ι → K) : K :=
  gain w Q r cp + gain w (push w Q cp) r cm

/-- `a⊥ · b⊥` computed without forming the orthogonalised columns:
`a · b - Σ_q (q · a)(q · b) / (q · q)`. The knot scan gets `‖h+⊥‖²`, `‖h-⊥‖²`
and `h+⊥ · h-⊥` this way (`cp_perp_norm2`, `cm_perp_norm2`,
`cp_perp_dot_cm_perp`). -/
def perpIp (w : ι → K) (Q : List (ι → K)) (a b : ι → K) : K :=
  ip w a b - (Q.map fun q => ip w q a * ip w q b / ip w q q).sum

/-- `single_col_gain`: the score of one column from `c · r` and `‖c⊥‖²`. -/
def gain1 (w : ι → K) (Q : List (ι → K)) (r c : ι → K) : K :=
  if perpIp w Q c c = 0 then 0 else ip w c r ^ 2 / perpIp w Q c c

/-- The pair score of the knot scan from five numbers: `pr = h+ · r`,
`mr = h- · r`, `pp = ‖h+⊥‖²`, `mm = ‖h-⊥‖²`, `pm = h+⊥ · h-⊥`
(`red_p + red_m` in `KnotScanner::run`; the code's tests against tiny
tolerances are `= 0` here). -/
def gs2 (pr mr pp mm pm : K) : K :=
  if pp = 0 then (if mm = 0 then 0 else mr ^ 2 / mm)
  else pr ^ 2 / pp +
    (if mm - pm / pp * pm = 0 then 0 else (mr - pm / pp * pr) ^ 2 / (mm - pm / pp * pm))

/-- The pair score as the knot scan computes it. -/
def scanGain (w : ι → K) (Q : List (ι → K)) (r cp cm : ι → K) : K :=
  gs2 (ip w cp r) (ip w cm r) (perpIp w Q cp cp) (perpIp w Q cm cm) (perpIp w Q cp cm)

/-- Gram-Schmidt: push the columns one after the other. -/
def gs (w : ι → K) (cols : List (ι → K)) : List (ι → K) := cols.foldl (push w) []

/-! ### Linearity -/

theorem ip_list_sum (w u : ι → K) (g : (ι → K) → K) (Q : List (ι → K)) :
    ip w u (Q.map fun q => g q • q).sum = (Q.map fun q => g q * ip w u q).sum := by
  induction Q with
  | nil => simp
  | cons a Q ih => simp only [List.map_cons, List.sum_cons, ip_add_right, ip_smul_right, ih]

theorem ip_proj_right (w : ι → K) (Q : List (ι → K)) (u c : ι → K) :
    ip w u (proj w Q c) = (Q.map fun q => ip w q c / ip w q q * ip w u q).sum :=
  ip_list_sum w u _ Q

theorem proj_add (w : ι → K) (Q : List (ι → K)) (c c' : ι → K) :
    proj w Q (c + c') = proj w Q c + proj w Q c' := by
  unfold proj
  induction Q with
  | nil => simp
  | cons a Q ih =>
    simp only [List.map_cons, List.sum_cons, ih]
    rw [ip_add_right, add_div, add_smul]
    abel

theorem proj_smul (w : ι → K) (Q : List (ι → K)) (a : K) (c : ι → K) :
    proj w Q (a • c) = a • proj w Q c := by
  unfold proj
  induction Q with
  | nil => simp
  | cons b Q ih =>
    simp only [List.map_cons, List.sum_cons, ih]
    rw [ip_smul_right, smul_add, smul_smul, mul_div_assoc]

theorem perp_add (w : ι → K) (Q : List (ι → K)) (c c' : ι → K) :
    perp w Q (c + c') = perp w Q c + perp w Q c' := by
  unfold perp; rw [proj_add]; abel

theorem perp_smul (w : ι → K) (Q : List (ι → K)) (a : K) (c : ι → K) :
    perp w Q (a • c) = a • perp w Q c := by
  unfold perp; rw [proj_smul, smul_sub]

theorem perp_sub (w : ι → K) (Q : List (ι → K)) (c c' : ι → K) :
    perp w Q (c - c') = perp w Q c - perp w Q c' := by
  have h := perp_add w Q c ((-1 : K) • c')
  rw [perp_smul] at h
  simpa [sub_eq_add_neg] using h

/-! ### Orthogonality of the residual -/

theorem mem_span {Q : List (ι → K)} {q : ι → K} (h : q ∈ Q) : q ∈ span Q :=
  Submodule.subset_span h

theorem proj_mem (w : ι → K) (Q : List (ι → K)) (c : ι → K) : proj w Q c ∈ span Q := by
  unfold proj
  refine list_sum_mem fun x hx => ?_
  obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hx
  exact Submodule.smul_mem _ _ (mem_span hq)

/-- The fitted part `c - c⊥` lies in the span of `Q`. -/
theorem sub_perp_mem (w : ι → K) (Q : List (ι → K)) (c : ι → K) : c - perp w Q c ∈ span Q := by
  unfold perp; rw [sub_sub_cancel]; exact proj_mem w Q c

theorem orth_sum {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) {q0 : ι → K} (hq : q0 ∈ Q)
    (g : (ι → K) → K) : (Q.map fun q => g q * ip w q0 q).sum = g q0 * ip w q0 q0 := by
  induction Q with
  | nil => simp at hq
  | cons a Q ih =>
    obtain ⟨hp, hn⟩ := hQ
    rw [List.pairwise_cons] at hp
    have hQ' : Orth w Q := ⟨hp.2, fun q h => hn q (List.mem_cons_of_mem _ h)⟩
    simp only [List.map_cons, List.sum_cons]
    rcases List.mem_cons.mp hq with rfl | hq'
    · have : (Q.map fun q => g q * ip w q0 q).sum = 0 := by
        refine List.sum_eq_zero fun x hx => ?_
        obtain ⟨q, hq1, rfl⟩ := List.mem_map.mp hx
        rw [hp.1 q hq1, mul_zero]
      rw [this, add_zero]
    · rw [ih hQ' hq', ip_comm w q0 a, hp.1 q0 hq', mul_zero, zero_add]

theorem ip_perp_of_mem {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) {q : ι → K} (hq : q ∈ Q)
    (c : ι → K) : ip w q (perp w Q c) = 0 := by
  unfold perp
  rw [ip_sub_right, ip_proj_right, orth_sum hQ hq (fun q => ip w q c / ip w q q),
    div_mul_cancel₀ _ (hQ.2 q hq), sub_self]

/-- The residual is orthogonal to everything in the span. -/
theorem ip_perp_of_span {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) {v : ι → K}
    (hv : v ∈ span Q) (c : ι → K) : ip w v (perp w Q c) = 0 := by
  induction hv using Submodule.span_induction with
  | mem x hx => exact ip_perp_of_mem hQ hx c
  | zero => simp
  | add x y _ _ hx hy => rw [ip_add_left, hx, hy, add_zero]
  | smul a x _ hx => rw [ip_smul_left, hx, mul_zero]

/-! ### The residual sum of squares is the least-squares minimum -/

/-- Squared distance from `y` to any point of the span: the residual sum of
squares plus a non-negative remainder. -/
theorem dist_eq {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) {v : ι → K} (hv : v ∈ span Q)
    (y : ι → K) :
    ip w (y - v) (y - v)
      = rss w Q y + ip w (y - perp w Q y - v) (y - perp w Q y - v) := by
  have hz : y - perp w Q y - v ∈ span Q := Submodule.sub_mem _ (sub_perp_mem w Q y) hv
  have h0 := ip_perp_of_span hQ hz y
  have e : y - v = perp w Q y + (y - perp w Q y - v) := by abel
  unfold rss
  conv_lhs => rw [e]
  rw [ip_add_left, ip_add_right, ip_add_right, h0, ip_comm w (perp w Q y) (y - perp w Q y - v), h0]
  ring

/-- No point of the span is closer to `y` than the projection. -/
theorem rss_le {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Q : List (ι → K)} (hQ : Orth w Q) {v : ι → K}
    (hv : v ∈ span Q) (y : ι → K) : rss w Q y ≤ ip w (y - v) (y - v) := by
  rw [dist_eq hQ hv]
  exact le_add_of_nonneg_right (ip_self_nonneg hw _)

theorem rss_nonneg {w : ι → K} (hw : ∀ i, 0 ≤ w i) (Q : List (ι → K)) (y : ι → K) :
    0 ≤ rss w Q y := ip_self_nonneg hw _

/-- A larger span cannot fit worse: adding terms never raises the residual sum
of squares, removing terms never lowers it. -/
theorem rss_mono {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Q Q' : List (ι → K)} (hQ' : Orth w Q')
    (h : span Q ≤ span Q') (y : ι → K) : rss w Q' y ≤ rss w Q y := by
  have := rss_le hw hQ' (h (sub_perp_mem w Q y)) y
  rwa [sub_sub_cancel] at this

/-- The residual sum of squares depends only on the span of the columns. -/
theorem rss_congr {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Q Q' : List (ι → K)} (hQ : Orth w Q)
    (hQ' : Orth w Q') (h : span Q = span Q') (y : ι → K) : rss w Q y = rss w Q' y :=
  le_antisymm (rss_mono hw hQ h.ge y) (rss_mono hw hQ' h.le y)

/-- The residual is the only vector that differs from `y` by an element of the
span and is orthogonal to the span. -/
theorem perp_unique {w : ι → K} (hw : ∀ i, 0 < w i) {Q : List (ι → K)} (hQ : Orth w Q)
    {y u : ι → K} (h1 : y - u ∈ span Q) (h2 : ∀ v ∈ span Q, ip w v u = 0) :
    u = perp w Q y := by
  have hd : u - perp w Q y ∈ span Q := by
    have := Submodule.sub_mem _ (sub_perp_mem w Q y) h1
    rwa [show y - perp w Q y - (y - u) = u - perp w Q y by abel] at this
  have h0 : ip w (u - perp w Q y) (u - perp w Q y) = 0 := by
    rw [ip_sub_right, h2 _ hd, ip_perp_of_span hQ hd, sub_zero]
  exact sub_eq_zero.mp (ip_self_eq_zero hw h0)

/-- The residual, too, depends only on the span. -/
theorem perp_congr {w : ι → K} (hw : ∀ i, 0 < w i) {Q Q' : List (ι → K)} (hQ : Orth w Q)
    (hQ' : Orth w Q') (h : span Q = span Q') (y : ι → K) : perp w Q y = perp w Q' y :=
  perp_unique hw hQ' (h ▸ sub_perp_mem w Q y) fun v hv => ip_perp_of_span hQ (h ▸ hv) y

theorem perp_of_mem_span {w : ι → K} (hw : ∀ i, 0 < w i) {Q : List (ι → K)} (hQ : Orth w Q)
    {v : ι → K} (hv : v ∈ span Q) : perp w Q v = 0 :=
  (perp_unique hw hQ (by simpa using hv) fun _ _ => ip_zero_right _ _).symm

/-! ### The link to `RR.Ols` -/

theorem ip_one_eq_score (w : ι → K) {κ : Type*} [Fintype κ] (X : ι → κ → K) (y : ι → K)
    (β : κ → K) (j : κ) :
    Ols.score w X y β j = ip w (fun i => X i j) (Ols.resid X y β) := rfl

/-- If the columns of the design `X` lie in the span of `Q` and `β` reproduces
the projection, then `β` solves the normal equations and its weighted residual
sum of squares is `rss w Q y`. -/
theorem normal_of_perp {κ : Type*} [Fintype κ] {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q)
    {X : ι → κ → K} (hX : ∀ j, (fun i => X i j) ∈ span Q) {y : ι → K} {β : κ → K}
    (hβ : ∀ i, Ols.fit X β i = y i - perp w Q y i) :
    Ols.Normal w X y β ∧ Ols.wrss w X y β = rss w Q y := by
  have hr : Ols.resid X y β = perp w Q y := by
    funext i; unfold Ols.resid; rw [hβ i]; ring
  refine ⟨fun j => ?_, ?_⟩
  · rw [ip_one_eq_score, hr]; exact ip_perp_of_span hQ (hX j) y
  · unfold Ols.wrss rss ip; rw [hr]
    exact sum_congr rfl fun i _ => by ring

theorem exists_fit_list {κ : Type*} [Fintype κ] (X : ι → κ → K) (Q : List (ι → K))
    (hQX : ∀ q ∈ Q, ∃ b : κ → K, ∀ i, q i = Ols.fit X b i) (g : (ι → K) → K) :
    ∃ b : κ → K, ∀ i, (Q.map fun q => g q • q).sum i = Ols.fit X b i := by
  induction Q with
  | nil => exact ⟨0, fun i => by simp [Ols.fit]⟩
  | cons a Q ih =>
    obtain ⟨b1, h1⟩ := hQX a List.mem_cons_self
    obtain ⟨b2, h2⟩ := ih fun q hq => hQX q (List.mem_cons_of_mem _ hq)
    refine ⟨g a • b1 + b2, fun i => ?_⟩
    simp only [List.map_cons, List.sum_cons, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    rw [Ols.fit_add, Ols.fit_smul, h1 i, h2 i]

/-- When `Q` and the columns of a design `X` span the same space, the
least-squares fit on `X` exists and has residual sum of squares `rss w Q y`:
what the forward pass tracks is the true minimum over all coefficients. -/
theorem exists_isOLS {κ : Type*} [Fintype κ] {w : ι → K} (hw : ∀ i, 0 ≤ w i)
    {Q : List (ι → K)} (hQ : Orth w Q) {X : ι → κ → K}
    (hX : ∀ j, (fun i => X i j) ∈ span Q)
    (hQX : ∀ q ∈ Q, ∃ b : κ → K, ∀ i, q i = Ols.fit X b i) (y : ι → K) :
    ∃ β : κ → K, Ols.IsOLS w X y β ∧ Ols.wrss w X y β = rss w Q y
      ∧ Ols.resid X y β = perp w Q y := by
  obtain ⟨β, hβ⟩ := exists_fit_list X Q hQX (fun q => ip w q y / ip w q q)
  have hβ' : ∀ i, Ols.fit X β i = y i - perp w Q y i := fun i => by
    rw [← hβ i]; simp [perp, proj]
  obtain ⟨h1, h2⟩ := normal_of_perp hQ hX hβ'
  exact ⟨β, Ols.isOLS_of_normal hw h1, h2, by funext i; unfold Ols.resid; rw [hβ' i]; ring⟩

/-! ### Appending a column -/

theorem orth_append {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) (c : ι → K)
    (h : ip w (perp w Q c) (perp w Q c) ≠ 0) : Orth w (Q ++ [perp w Q c]) := by
  refine ⟨List.pairwise_append.mpr ⟨hQ.1, List.pairwise_singleton _ _, fun a ha b hb => ?_⟩,
    fun q hq => ?_⟩
  · rw [List.mem_singleton.mp hb]; exact ip_perp_of_mem hQ ha c
  · rcases List.mem_append.mp hq with h1 | h1
    · exact hQ.2 q h1
    · rw [List.mem_singleton.mp h1]; exact h

/-- Appending keeps the stored columns orthogonal and non-zero. -/
theorem orth_push {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) (c : ι → K) :
    Orth w (push w Q c) := by
  unfold push; split_ifs with h
  · exact hQ
  · exact orth_append hQ c h

theorem span_append (Q : List (ι → K)) (u : ι → K) :
    span (Q ++ [u]) = span Q ⊔ Submodule.span K {u} := by
  unfold span
  rw [← Submodule.span_union]
  congr 1; ext v; simp [or_comm]

theorem span_le_push (w : ι → K) (Q : List (ι → K)) (c : ι → K) : span Q ≤ span (push w Q c) := by
  unfold push; split_ifs
  · exact le_rfl
  · rw [span_append]; exact le_sup_left

/-- Appending a column adds exactly that column to the span, whether or not it
was accepted. -/
theorem span_push {w : ι → K} (hw : ∀ i, 0 < w i) (Q : List (ι → K)) (c : ι → K) :
    span (push w Q c) = span Q ⊔ Submodule.span K {c} := by
  have hs := sub_perp_mem w Q c
  unfold push; split_ifs with h
  · have h0 := ip_self_eq_zero hw h
    rw [h0, sub_zero] at hs
    exact (sup_eq_left.mpr (Submodule.span_le.mpr (by simpa using hs))).symm
  · rw [span_append]
    apply le_antisymm
    · refine sup_le le_sup_left (Submodule.span_le.mpr ?_)
      intro x hx
      rw [Set.mem_singleton_iff.mp hx, show perp w Q c = c - (c - perp w Q c) by abel]
      exact Submodule.sub_mem _ (Submodule.mem_sup_right (Submodule.mem_span_singleton_self c))
        (Submodule.mem_sup_left hs)
    · refine sup_le le_sup_left (Submodule.span_le.mpr ?_)
      intro x hx
      have hx' : x = perp w Q c + (c - perp w Q c) := by rw [Set.mem_singleton_iff.mp hx]; abel
      rw [hx']
      exact Submodule.add_mem _
        (Submodule.mem_sup_right (Submodule.mem_span_singleton_self _)) (Submodule.mem_sup_left hs)

/-- Orthogonalising against one more column: subtract the projection on it. -/
theorem perp_append (w : ι → K) (Q : List (ι → K)) (u c : ι → K) :
    perp w (Q ++ [u]) c = perp w Q c - (ip w u c / ip w u u) • u := by
  unfold perp proj
  rw [List.map_append, List.sum_append]
  simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, add_zero]
  abel

/-- For a new column `u` orthogonal to `Q`, `u · y = u · r`: the code takes the
new entry of `Q'y` from the residual. -/
theorem ip_perp_resid {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) (c y : ι → K) :
    ip w (perp w Q c) y = ip w (perp w Q c) (perp w Q y) := by
  have h := ip_perp_of_span hQ (sub_perp_mem w Q y) c
  rw [ip_sub_left] at h
  rw [ip_comm w (perp w Q c) y, ip_comm w (perp w Q c) (perp w Q y)]
  exact sub_eq_zero.mp h

/-- The residual update of `qr_append_col`: `r ← r - ((u · r) / (u · u)) u`. -/
theorem perp_push_resid {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) (c y : ι → K) :
    perp w (Q ++ [perp w Q c]) y
      = perp w Q y - (ip w (perp w Q c) (perp w Q y) / ip w (perp w Q c) (perp w Q c))
          • perp w Q c := by
  rw [perp_append, ip_perp_resid hQ]

/-- Appending a column lowers the residual sum of squares by exactly `gain`. -/
theorem rss_push {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) (c y : ι → K) :
    rss w (push w Q c) y = rss w Q y - gain w Q (perp w Q y) c := by
  unfold push gain; split_ifs with h
  · rw [sub_zero]
  · unfold rss
    rw [perp_push_resid hQ]
    set u := perp w Q c
    set r := perp w Q y
    rw [ip_sub_left, ip_sub_right, ip_sub_right, ip_smul_left, ip_smul_right, ip_smul_left,
      ip_smul_right, ip_comm w r u]
    field_simp
    ring

theorem gain_nonneg {w : ι → K} (hw : ∀ i, 0 ≤ w i) (Q : List (ι → K)) (r c : ι → K) :
    0 ≤ gain w Q r c := by
  unfold gain; split_ifs
  · exact le_rfl
  · exact div_nonneg (sq_nonneg _) (ip_self_nonneg hw _)

/-- Appending a column never raises the residual sum of squares. -/
theorem rss_push_le {w : ι → K} (hw : ∀ i, 0 ≤ w i) {Q : List (ι → K)} (hQ : Orth w Q)
    (c y : ι → K) : rss w (push w Q c) y ≤ rss w Q y := by
  rw [rss_push hQ]; exact sub_le_self _ (gain_nonneg hw _ _ _)

/-- The score only looks at the part of the residual orthogonal to `Q`. -/
theorem gain_congr_resid {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) {r r' : ι → K}
    (h : r - r' ∈ span Q) (c : ι → K) : gain w Q r c = gain w Q r' c := by
  have h0 := ip_perp_of_span hQ h c
  rw [ip_sub_left, ip_comm w r, ip_comm w r'] at h0
  unfold gain; rw [sub_eq_zero.mp h0]

/-- Rescaling the column does not change its score. -/
theorem gain_smul_col (w : ι → K) (Q : List (ι → K)) (r c : ι → K) {s : K} (hs : s ≠ 0) :
    gain w Q r (s • c) = gain w Q r c := by
  unfold gain
  rw [perp_smul, ip_smul_left, ip_smul_right, ip_smul_left]
  by_cases h : ip w (perp w Q c) (perp w Q c) = 0
  · simp [h]
  · rw [ite_eq_right h, ite_eq_right (by simp [hs, h])]
    field_simp

/-- Multiplying the residual by `a` multiplies every score by `a²`. -/
theorem gain_smul_resid (w : ι → K) (Q : List (ι → K)) (a : K) (r c : ι → K) :
    gain w Q (a • r) c = a ^ 2 * gain w Q r c := by
  unfold gain; rw [ip_smul_right]
  split_ifs
  · rw [mul_zero]
  · ring

/-! ### The numbers of the knot scan -/

/-- `a⊥ · b⊥ = a · b - Σ_q (q · a)(q · b) / (q · q)`. -/
theorem ip_perp_perp {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) (a b : ι → K) :
    ip w (perp w Q a) (perp w Q b) = perpIp w Q a b := by
  have h1 : ip w (perp w Q a) (perp w Q b) = ip w (perp w Q a) b := by
    have e : perp w Q b = b - proj w Q b := rfl
    rw [e, ip_sub_right, ip_comm w _ (proj w Q b), ip_perp_of_span hQ (proj_mem w Q b), sub_zero]
  have e : perp w Q a = a - proj w Q a := rfl
  rw [h1, e, ip_sub_left, ip_comm w (proj w Q a) b, ip_proj_right, perpIp]
  congr 3
  funext q; rw [ip_comm w b q]; ring

/-- For a residual orthogonal to `Q`, `c⊥ · r = c · r`. -/
theorem ip_perp_orth {w : ι → K} {Q : List (ι → K)} {r : ι → K} (hr : ∀ q ∈ Q, ip w q r = 0)
    (c : ι → K) : ip w (perp w Q c) r = ip w c r := by
  rw [perp, ip_sub_left, ip_comm w (proj w Q c) r, ip_proj_right]
  have : (Q.map fun q => ip w q c / ip w q q * ip w r q).sum = 0 := by
    refine List.sum_eq_zero fun x hx => ?_
    obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hx
    rw [ip_comm w r q, hr q hq, mul_zero]
  rw [this, sub_zero]

/-- `single_col_gain` computes `gain`. -/
theorem gain1_eq {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) {r : ι → K}
    (hr : ∀ q ∈ Q, ip w q r = 0) (c : ι → K) : gain1 w Q r c = gain w Q r c := by
  unfold gain1 gain; rw [ip_perp_perp hQ, ip_perp_orth hr]

/-- The pair score of the knot scan is the score of the first column plus the
score of the second after the first has been appended. -/
theorem scanGain_eq {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) {r : ι → K}
    (hr : ∀ q ∈ Q, ip w q r = 0) (cp cm : ι → K) :
    scanGain w Q r cp cm = pairGain w Q r cp cm := by
  unfold scanGain pairGain gs2
  rw [← ip_perp_perp hQ, ← ip_perp_perp hQ, ← ip_perp_perp hQ, ← ip_perp_orth hr cp,
    ← ip_perp_orth hr cm]
  set u := perp w Q cp with hu
  set um := perp w Q cm with hum
  by_cases hp : ip w u u = 0
  · have hpush : push w Q cp = Q := by unfold push; rw [ite_eq_left hp]
    rw [ite_eq_left hp, hpush]
    unfold gain; rw [ite_eq_left hp, zero_add]
  · have hpush : push w Q cp = Q ++ [u] := by unfold push; rw [ite_eq_right hp]
    rw [ite_eq_right hp, hpush]
    have hucm : ip w u cm = ip w u um := ip_perp_resid hQ cp cm
    have hgp : gain w Q r cp = ip w u r ^ 2 / ip w u u := by unfold gain; rw [ite_eq_right hp]
    have hn : ip w (perp w (Q ++ [u]) cm) (perp w (Q ++ [u]) cm)
        = ip w um um - ip w u um / ip w u u * ip w u um := by
      rw [perp_append, hucm, ip_sub_left, ip_sub_right, ip_sub_right, ip_smul_left,
        ip_smul_right, ip_smul_left, ip_smul_right, ip_comm w um u]
      field_simp
      ring
    have hd : ip w (perp w (Q ++ [u]) cm) r = ip w um r - ip w u um / ip w u u * ip w u r := by
      rw [perp_append, hucm, ip_sub_left, ip_smul_left]
    rw [hgp]
    unfold gain
    rw [hn, hd]

/-! ### What the pair score means -/

/-- The pair score is the drop in the residual sum of squares from adding both
columns to the model. -/
theorem pairGain_eq_rss {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) (y cp cm : ι → K) :
    pairGain w Q (perp w Q y) cp cm = rss w Q y - rss w (push w (push w Q cp) cm) y := by
  rw [rss_push (orth_push hQ cp), rss_push hQ]
  have h : perp w Q y - perp w (push w Q cp) y ∈ span (push w Q cp) := by
    have h1 := span_le_push w Q cp (sub_perp_mem w Q y)
    have h2 := sub_perp_mem w (push w Q cp) y
    have := Submodule.sub_mem _ h2 h1
    rwa [show y - perp w (push w Q cp) y - (y - perp w Q y)
      = perp w Q y - perp w (push w Q cp) y by abel] at this
  unfold pairGain
  rw [gain_congr_resid (orth_push hQ cp) h]
  ring

theorem gain_eq_rss {w : ι → K} {Q : List (ι → K)} (hQ : Orth w Q) (y c : ι → K) :
    gain w Q (perp w Q y) c = rss w Q y - rss w (push w Q c) y := by
  rw [rss_push hQ]; ring

theorem pairGain_nonneg {w : ι → K} (hw : ∀ i, 0 ≤ w i) (Q : List (ι → K)) (r cp cm : ι → K) :
    0 ≤ pairGain w Q r cp cm :=
  add_nonneg (gain_nonneg hw _ _ _) (gain_nonneg hw _ _ _)

/-- The order of the two columns of a pair does not matter. -/
theorem pairGain_comm {w : ι → K} (hw : ∀ i, 0 < w i) {Q : List (ι → K)} (hQ : Orth w Q)
    (y cp cm : ι → K) :
    pairGain w Q (perp w Q y) cp cm = pairGain w Q (perp w Q y) cm cp := by
  rw [pairGain_eq_rss hQ, pairGain_eq_rss hQ]
  congr 1
  refine rss_congr (fun i => (hw i).le) (orth_push (orth_push hQ _) _)
    (orth_push (orth_push hQ _) _) ?_ y
  rw [span_push hw, span_push hw, span_push hw, span_push hw, sup_assoc, sup_assoc,
    sup_comm (Submodule.span K {cp})]

/-- A column that is a combination of the model's columns and the two columns
of a pair cannot score higher than the pair. With the parent in the model this
covers the linear term `parent * x` (`Term.eval_lin`), so the `extra` of the
`auto.linpreds` rule is never negative. -/
theorem gain_le_pairGain {w : ι → K} (hw : ∀ i, 0 < w i) {Q : List (ι → K)} (hQ : Orth w Q)
    (y : ι → K) {c cp cm : ι → K}
    (hc : c ∈ span Q ⊔ Submodule.span K {cp} ⊔ Submodule.span K {cm}) :
    gain w Q (perp w Q y) c ≤ pairGain w Q (perp w Q y) cp cm := by
  rw [gain_eq_rss hQ, pairGain_eq_rss hQ]
  refine sub_le_sub_left (rss_mono (fun i => (hw i).le) (orth_push (orth_push hQ _) _) ?_ y) _
  rw [span_push hw, span_push hw, span_push hw]
  exact sup_le (le_sup_left.trans le_sup_left) (Submodule.span_le.mpr (by simpa using hc))

/-! ### Gram-Schmidt on a list of columns -/

theorem orth_nil (w : ι → K) : Orth w ([] : List (ι → K)) := ⟨List.Pairwise.nil, by simp⟩

theorem foldl_push_orth {w : ι → K} (cols : List (ι → K)) {Q : List (ι → K)} (hQ : Orth w Q) :
    Orth w (cols.foldl (push w) Q) := by
  induction cols generalizing Q with
  | nil => exact hQ
  | cons c cols ih => exact ih (orth_push hQ c)

theorem foldl_push_span {w : ι → K} (hw : ∀ i, 0 < w i) (cols Q : List (ι → K)) :
    span (cols.foldl (push w) Q) = span Q ⊔ span cols := by
  induction cols generalizing Q with
  | nil => simp [span]
  | cons c cols ih =>
    rw [List.foldl_cons, ih, span_push hw, sup_assoc]
    congr 1
    unfold span; rw [← Submodule.span_union]; congr 1; ext v; simp

theorem gs_orth (w : ι → K) (cols : List (ι → K)) : Orth w (gs w cols) :=
  foldl_push_orth cols (orth_nil w)

/-- Gram-Schmidt keeps the span, also when some columns are dependent. -/
theorem gs_span {w : ι → K} (hw : ∀ i, 0 < w i) (cols : List (ι → K)) :
    span (gs w cols) = span cols := by
  unfold gs; rw [foldl_push_span hw]; simp [span]

end RR.Ares
