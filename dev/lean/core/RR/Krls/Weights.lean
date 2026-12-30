import RR.Krls.Kernel

/-!
# Weights in the standardisation; weights and repeated rows

With `weights`, `krls()` centres and scales every column of `X` and the
response by their weighted mean and weighted standard deviation, and then
solves the weighted problem of `Basic.lean`.

* `wnorm`: the weights as the code uses them, rescaled to mean one.
* `wmean`, `wss`, `wvar`: the weighted mean, the weighted sum of squares about
  it and the weighted variance `Σ wnorm i * (x i - m)² / (n - 1)`
  (`wmean_code`, `wvar_code`: the forms the code evaluates).
* `wmean_smul`, `wvar_smul`, `wnorm_smul`: multiplying all weights by the same
  number changes nothing. `wmean_one`, `wvar_one`: with equal weights they are
  the ordinary mean and the variance with divisor `n - 1`.
* `wmean_fiber`, `wss_fiber`, `wvar_fiber`: a data set in which row `i` appears
  `cnt i` times has the mean of the distinct rows weighted by `cnt`, and its
  variance (divisor `N - 1`) is the weighted variance times
  `N (n - 1) / (n (N - 1))`, the same factor for every column (`n` distinct
  rows, `N` rows in all).
* `Fit`: the whole of `krls()` at a given kernel and `lambda`: weighted means
  and standard deviations, weighted stationarity on the standardised data.
* `fit_fiber`: **a fit on repeated rows is the fit on the distinct rows with
  the numbers of copies as weights**: same means, standard deviations smaller
  by the common factor `r`, coefficients of the copies added up, and the same
  prediction at every point, when `lambda` is multiplied by `n / (N t)` and the
  kernel absorbs the factor `r` (`gaussKer_rescale`: for the Gaussian kernel
  `sigma` is multiplied by `r²` and `t = 1`; `linKer_rescale`,
  `polyKer_rescale`: for the others `t = 1 / r² ^ deg` and `poly_c` is
  multiplied by `r²`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Krls

open Finset Matrix

section field

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]
variable {ι ι' κ : Type*} [Fintype ι] [Fintype ι'] [Fintype κ]

/-! ### Definitions -/

/-- The weights as `krls()` uses them: divided by their mean. -/
def wnorm (w : ι → F) : ι → F := fun i => w i * (Fintype.card ι : F) / ∑ j, w j

/-- The weighted mean. -/
def wmean (w x : ι → F) : F := (∑ i, w i * x i) / ∑ i, w i

/-- The weighted sum of squares about the weighted mean. -/
def wss (w x : ι → F) : F := ∑ i, w i * (x i - wmean w x) ^ 2

/-- The weighted variance of `krls()`: with the weights rescaled to mean one,
`Σ w i * (x i - m)² / (n - 1)`. -/
def wvar (w x : ι → F) : F :=
  wss w x / (∑ i, w i) * (Fintype.card ι : F) / ((Fintype.card ι : F) - 1)

/-- Summed weights of the copies of each distinct row. -/
def fiberSum [DecidableEq ι] (g : ι' → ι) (w' : ι' → F) : ι → F :=
  fun i => ∑ i' ∈ univ.filter (fun i' => g i' = i), w' i'

/-- The whole of `krls()` for a kernel `ker` and penalty `lam`: `μ`, `s` are
the weighted means and standard deviations of the columns, `my`, `sy` those of
the response, and `c` satisfies the weighted stationarity condition on the
standardised data, with the weights rescaled to mean one. -/
structure Fit (ker : (κ → F) → (κ → F) → F) (w : ι → F) (X : ι → κ → F) (y : ι → F) (lam : F)
    (μ s : κ → F) (my sy : F) (c : ι → F) : Prop where
  mean_x : ∀ k, μ k = wmean w fun i => X i k
  sd_x : ∀ k, 0 < s k ∧ s k ^ 2 = wvar w fun i => X i k
  mean_y : my = wmean w y
  sd_y : 0 < sy ∧ sy ^ 2 = wvar w y
  stat : Stat (wnorm w) (kmat ker fun i => stdX μ s (X i)) (stdY my sy y) lam c

/-! ### The forms the code evaluates -/

theorem wmean_code {w : ι → F} (hw : ∑ i, w i ≠ 0) (hn : (Fintype.card ι : F) ≠ 0) (x : ι → F) :
    (∑ i, wnorm w i * x i) / (Fintype.card ι : F) = wmean w x := by
  unfold wnorm wmean
  have h : ∑ i, w i * (Fintype.card ι : F) / (∑ j, w j) * x i
      = (Fintype.card ι : F) / (∑ j, w j) * ∑ i, w i * x i := by
    rw [mul_sum]; exact sum_congr rfl fun i _ => by ring
  rw [h]
  field_simp

theorem wvar_code (w x : ι → F) :
    (∑ i, wnorm w i * (x i - wmean w x) ^ 2) / ((Fintype.card ι : F) - 1) = wvar w x := by
  unfold wnorm wvar wss
  have h : ∑ i, w i * (Fintype.card ι : F) / (∑ j, w j) * (x i - wmean w x) ^ 2
      = (∑ i, w i * (x i - wmean w x) ^ 2) / (∑ j, w j) * (Fintype.card ι : F) := by
    rw [div_mul_eq_mul_div, sum_mul, sum_div]
    exact sum_congr rfl fun i _ => by ring
  rw [h]

/-! ### The scale of the weights does not matter -/

theorem wnorm_smul {a : F} (ha : a ≠ 0) (w : ι → F) : wnorm (fun i => a * w i) = wnorm w := by
  funext i
  unfold wnorm
  rw [← mul_sum, mul_assoc, mul_div_mul_left _ _ ha]

theorem wmean_smul {a : F} (ha : a ≠ 0) (w x : ι → F) :
    wmean (fun i => a * w i) x = wmean w x := by
  unfold wmean
  rw [← mul_sum, show ∑ i, a * w i * x i = a * ∑ i, w i * x i by
    rw [mul_sum]; exact sum_congr rfl fun i _ => by ring]
  exact mul_div_mul_left _ _ ha

theorem wvar_smul {a : F} (ha : a ≠ 0) (w x : ι → F) :
    wvar (fun i => a * w i) x = wvar w x := by
  unfold wvar wss
  rw [wmean_smul ha, ← mul_sum,
    show ∑ i, a * w i * (x i - wmean w x) ^ 2 = a * ∑ i, w i * (x i - wmean w x) ^ 2 by
      rw [mul_sum]; exact sum_congr rfl fun i _ => by ring,
    mul_div_mul_left _ _ ha]

/-- With equal weights the weighted mean is the mean. -/
theorem wmean_one (x : ι → F) : wmean (fun _ => (1 : F)) x = (∑ i, x i) / (Fintype.card ι : F) := by
  unfold wmean
  simp

/-- With equal weights the weighted variance is the variance with divisor
`n - 1` (`sd()` squared). -/
theorem wvar_one (hn : (Fintype.card ι : F) ≠ 0) (x : ι → F) :
    wvar (fun _ => (1 : F)) x
      = (∑ i, (x i - (∑ j, x j) / (Fintype.card ι : F)) ^ 2) / ((Fintype.card ι : F) - 1) := by
  unfold wvar wss
  rw [wmean_one]
  simp only [one_mul, sum_const, card_univ, nsmul_eq_mul, mul_one]
  rw [div_mul_cancel₀ _ hn]

/-! ### Repeated rows -/

theorem sum_fiber [DecidableEq ι] (g : ι' → ι) (w' : ι' → F) (f : ι → F) :
    ∑ i', w' i' * f (g i') = ∑ i, fiberSum g w' i * f i := by
  unfold fiberSum
  rw [← Finset.sum_fiberwise univ g]
  refine sum_congr rfl fun i _ => ?_
  rw [sum_mul]
  exact sum_congr rfl fun i' hi' => by rw [(mem_filter.mp hi').2]

theorem sum_fiberSum [DecidableEq ι] (g : ι' → ι) (w' : ι' → F) :
    ∑ i, fiberSum g w' i = ∑ i', w' i' :=
  Finset.sum_fiberwise univ g w'

/-- The mean of the data with repeated rows is the mean of the distinct rows
weighted by the numbers of copies. -/
theorem wmean_fiber [DecidableEq ι] (g : ι' → ι) (w' : ι' → F) (x : ι → F) :
    wmean w' (fun i' => x (g i')) = wmean (fiberSum g w') x := by
  unfold wmean
  rw [sum_fiber g w' x, sum_fiberSum]

theorem wss_fiber [DecidableEq ι] (g : ι' → ι) (w' : ι' → F) (x : ι → F) :
    wss w' (fun i' => x (g i')) = wss (fiberSum g w') x := by
  unfold wss
  rw [wmean_fiber]
  exact sum_fiber g w' fun i => (x i - wmean (fiberSum g w') x) ^ 2

/-- The variance (divisor `N - 1`) of the data with repeated rows is the
weighted variance of the distinct rows times `N (n - 1) / (n (N - 1))`. -/
theorem wvar_fiber [DecidableEq ι] (g : ι' → ι) (hn : 1 < Fintype.card ι)
    (hN : 1 < Fintype.card ι') (x : ι → F) :
    wvar (fun _ : ι' => (1 : F)) (fun i' => x (g i'))
      = wvar (fiberSum g fun _ => (1 : F)) x
        * ((Fintype.card ι' : F) * ((Fintype.card ι : F) - 1)
          / ((Fintype.card ι : F) * ((Fintype.card ι' : F) - 1))) := by
  have hn1 : (1 : F) < (Fintype.card ι : F) := by exact_mod_cast hn
  have hN1 : (1 : F) < (Fintype.card ι' : F) := by exact_mod_cast hN
  have h1 : (Fintype.card ι : F) ≠ 0 := by linarith
  have h2 : (Fintype.card ι : F) - 1 ≠ 0 := by linarith
  have h3 : (Fintype.card ι' : F) ≠ 0 := by linarith
  have h4 : (Fintype.card ι' : F) - 1 ≠ 0 := by linarith
  unfold wvar
  rw [wss_fiber, sum_fiberSum]
  simp only [sum_const, card_univ, nsmul_eq_mul, mul_one]
  field_simp

/-- **Repeated rows are weights, for the whole of `krls()`.** Let the data
`X ∘ g`, `y ∘ g` hold row `i` of `X`, `y` once for every `i'` with `g i' = i`
(`N` rows, `n` distinct ones), and take its fit without weights, with kernel
`ker'` and penalty `lam'`. Let `r > 0` be the common ratio of the standard
deviations, `r² = N (n - 1) / (n (N - 1))`, and `ker` a kernel with
`ker' (a / r) (b / r) = t * ker a b`. Then the distinct rows with the numbers
of copies as weights, kernel `ker` and penalty `lam' * n / (N * t)` have: the
same means; standard deviations `s' / r`; coefficients `t * r` times the summed
coefficients of the copies; and the same prediction at every `x`. -/
theorem fit_fiber [DecidableEq ι] (g : ι' → ι) (hn : 1 < Fintype.card ι)
    (hN : 1 < Fintype.card ι') {ker ker' : (κ → F) → (κ → F) → F} {X : ι → κ → F} {y : ι → F}
    {lam' : F} {μ s' : κ → F} {my sy' : F} {c' : ι' → F} {r t : F} (hr : 0 < r)
    (hr2 : r ^ 2 = (Fintype.card ι' : F) * ((Fintype.card ι : F) - 1)
      / ((Fintype.card ι : F) * ((Fintype.card ι' : F) - 1)))
    (ht : t ≠ 0) (hker : ∀ a b, ker' (fun k => a k / r) (fun k => b k / r) = t * ker a b)
    (h : Fit ker' (fun _ => (1 : F)) (fun i' => X (g i')) (fun i' => y (g i')) lam' μ s' my sy'
      c') :
    Fit ker (fiberSum g fun _ => (1 : F)) X y
        (lam' * (Fintype.card ι : F) / ((Fintype.card ι' : F) * t)) μ (fun k => s' k / r) my
        (sy' / r) (fun i => t * r * fiberSum g c' i)
      ∧ ∀ x, pred ker μ (fun k => s' k / r) my (sy' / r)
            (fun i => stdX μ (fun k => s' k / r) (X i)) (fun i => t * r * fiberSum g c' i) x
          = pred ker' μ s' my sy' (fun i' => stdX μ s' (X (g i'))) c' x := by
  have hn1 : (1 : F) < (Fintype.card ι : F) := by exact_mod_cast hn
  have hN1 : (1 : F) < (Fintype.card ι' : F) := by exact_mod_cast hN
  have h1 : (Fintype.card ι : F) ≠ 0 := by linarith
  have h3 : (Fintype.card ι' : F) ≠ 0 := by linarith
  have hr0 : r ≠ 0 := hr.ne'
  have hr20 : r ^ 2 ≠ 0 := pow_ne_zero 2 hr0
  -- standardising with `s'` is standardising with `s' / r`, divided by `r`
  have hstd : ∀ x : κ → F, stdX μ s' x = fun k => stdX μ (fun k => s' k / r) x k / r := by
    intro x; funext k
    simp only [stdX]
    field_simp
  -- the kernel matrix of the copies
  have hK : ∀ a b : κ → F, ker' (stdX μ s' a) (stdX μ s' b)
      = t * ker (stdX μ (fun k => s' k / r) a) (stdX μ (fun k => s' k / r) b) := by
    intro a b; rw [hstd a, hstd b, hker]
  have hvar : ∀ x : ι → F, wvar (fun _ : ι' => (1 : F)) (fun i' => x (g i')) / r ^ 2
      = wvar (fiberSum g fun _ => (1 : F)) x := by
    intro x
    rw [wvar_fiber g hn hN, ← hr2, mul_div_assoc, div_self hr20, mul_one]
  have hcnt : ∑ i, fiberSum g (fun _ : ι' => (1 : F)) i = (Fintype.card ι' : F) := by
    rw [sum_fiberSum]; simp
  refine ⟨⟨fun k => ?_, fun k => ⟨div_pos (h.sd_x k).1 hr, ?_⟩, ?_, ⟨div_pos h.sd_y.1 hr, ?_⟩,
    fun i => ?_⟩, fun x => ?_⟩
  · rw [h.mean_x k]; exact wmean_fiber g _ fun i => X i k
  · rw [div_pow, (h.sd_x k).2]; exact hvar fun i => X i k
  · rw [h.mean_y]; exact wmean_fiber g _ y
  · rw [div_pow, h.sd_y.2]; exact hvar y
  · -- stationarity: add up the conditions of the copies of row `i`
    have hs : ∀ i', (stdY my sy' (fun i' => y (g i')) i'
        - t * ((kmat ker fun i => stdX μ (fun k => s' k / r) (X i)) *ᵥ fiberSum g c') (g i'))
        = lam' * c' i' := by
      intro i'
      have h0 := h.stat i'
      have hw1 : wnorm (fun _ : ι' => (1 : F)) i' = 1 := by
        unfold wnorm; simp [h3]
      have hKm : (kmat ker' fun i' => stdX μ s' (X (g i')))
          = t • (kmat ker fun i => stdX μ (fun k => s' k / r) (X i)).submatrix g g := by
        ext a b
        simp only [kmat, Matrix.of_apply, Matrix.smul_apply, Matrix.submatrix_apply, smul_eq_mul]
        exact hK _ _
      rw [hw1, one_mul, hKm, Matrix.smul_mulVec, Pi.smul_apply, smul_eq_mul, mulVec_fiber] at h0
      exact h0
    have hsum := sum_congr (s₁ := univ.filter fun i' => g i' = i) rfl fun i' _ => hs i'
    rw [← mul_sum] at hsum
    have hconst : ∀ i' ∈ univ.filter (fun i' => g i' = i),
        (stdY my sy' (fun i' => y (g i')) i'
          - t * ((kmat ker fun i => stdX μ (fun k => s' k / r) (X i)) *ᵥ fiberSum g c') (g i'))
        = (1 : F) * ((y i - my) / sy'
          - t * ((kmat ker fun i => stdX μ (fun k => s' k / r) (X i)) *ᵥ fiberSum g c') i) := by
      intro i' hi'
      simp only [stdY, (mem_filter.mp hi').2, one_mul]
    rw [sum_congr rfl hconst, ← sum_mul] at hsum
    have hc : ((kmat ker fun i => stdX μ (fun k => s' k / r) (X i))
        *ᵥ fun i => t * r * fiberSum g c' i) i
        = t * r * ((kmat ker fun i => stdX μ (fun k => s' k / r) (X i)) *ᵥ fiberSum g c') i := by
      rw [show (fun i => t * r * fiberSum g c' i) = (t * r) • fiberSum g c' from rfl,
        Matrix.mulVec_smul]
      rfl
    have hsy : sy' ≠ 0 := h.sd_y.1.ne'
    change wnorm (fiberSum g fun _ => (1 : F)) i * (stdY my (sy' / r) y i - _) = _
    rw [hc]
    unfold wnorm
    rw [hcnt]
    simp only [stdY]
    change (∑ i' ∈ univ.filter (fun i' => g i' = i), (1 : F)) * _ = lam' * fiberSum g c' i at hsum
    change fiberSum g (fun _ => (1 : F)) i * _ / _ * _ = _
    unfold fiberSum at hsum ⊢
    set q := ∑ i' ∈ univ.filter (fun i' => g i' = i), (1 : F)
    set Cs := ∑ i' ∈ univ.filter (fun i' => g i' = i), c' i'
    set KC := ((kmat ker fun i => stdX μ (fun k => s' k / r) (X i))
      *ᵥ fun i => ∑ i' ∈ univ.filter (fun i' => g i' = i), c' i') i
    have e : q * (Fintype.card ι : F) / (Fintype.card ι' : F) * ((y i - my) / (sy' / r) - t * r * KC)
        = (Fintype.card ι : F) / (Fintype.card ι' : F) * r * (q * ((y i - my) / sy' - t * KC)) := by
      field_simp
    rw [e, hsum]
    field_simp
  · unfold pred
    have hp : predS ker' (fun i' => stdX μ s' (X (g i'))) c' (stdX μ s' x)
        = t * predS ker (fun i => stdX μ (fun k => s' k / r) (X i)) (fiberSum g c')
            (stdX μ (fun k => s' k / r) x) := by
      rw [show predS ker (fun i => stdX μ (fun k => s' k / r) (X i)) (fiberSum g c')
          (stdX μ (fun k => s' k / r) x)
        = predS ker (fun i' => stdX μ (fun k => s' k / r) (X (g i'))) c'
          (stdX μ (fun k => s' k / r) x) from (predS_fiber ker g _ c' _).symm]
      unfold predS
      rw [mul_sum]
      exact sum_congr rfl fun j _ => by rw [hK, mul_assoc]
    rw [hp, predS_smul]
    field_simp

/-- The linear kernel absorbs the common factor `r` of the standardised rows
with `t = 1 / r²`. -/
theorem linKer_rescale {r : F} (hr : r ≠ 0) (a b : κ → F) :
    linKer (fun k => a k / r) (fun k => b k / r) = 1 / r ^ 2 * linKer a b := by
  unfold linKer dot
  rw [mul_sum]
  exact sum_congr rfl fun k _ => by field_simp

/-- The polynomial kernels: `poly_c` is multiplied by `r²` and
`t = 1 / (r²) ^ deg`. -/
theorem polyKer_rescale {r : F} (hr : r ≠ 0) (c : F) (deg : ℕ) (a b : κ → F) :
    polyKer c deg (fun k => a k / r) (fun k => b k / r)
      = 1 / (r ^ 2) ^ deg * polyKer (r ^ 2 * c) deg a b := by
  have h := linKer_rescale hr a b
  unfold linKer at h
  unfold polyKer
  rw [h, show 1 / r ^ 2 * dot a b + c = 1 / r ^ 2 * (dot a b + r ^ 2 * c) by field_simp, mul_pow,
    one_div, one_div, inv_pow]

end field

/-- The Gaussian kernel absorbs the common factor `r` of the standardised rows
in its widths: `sigma` is multiplied by `r²` (and `t = 1`). -/
theorem gaussKer_rescale {κ : Type*} [Fintype κ] {r : ℝ} (hr : r ≠ 0) (σ a b : κ → ℝ) :
    gaussKer σ (fun k => a k / r) (fun k => b k / r) = 1 * gaussKer (fun k => r ^ 2 * σ k) a b := by
  unfold gaussKer
  rw [one_mul]
  congr 2
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [← sub_div, div_pow, div_div]

end RR.Krls
