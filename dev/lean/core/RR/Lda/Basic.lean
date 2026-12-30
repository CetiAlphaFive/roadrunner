import RR.Prelude

/-!
# Discriminant analysis: class means and scatter matrices

`lda()` and `qda()` (R/lda.R, src/lda.cpp) fit plug-in estimates: the mean of
each class, and either one covariance matrix pooled over the classes (`lda`,
divisor `n - K`) or one covariance matrix per class (`qda`, divisor
`n_g - 1`). There are no observation weights and no shrinkage in the code,
and none here.

`X i` is the row of predictors of observation `i` and `y i` its class.

This file proves

* `fiber_centred`: within every class the centred rows add up to zero;
* `scatter_shift`: the scatter about any other set of class centres is the
  within-class scatter plus a between-centres term;
* `total_scatter`: total scatter = within + between;
* `withinSS_le`: the class means minimise the within-class sum of squares
  (they are the least-squares, hence Gaussian maximum-likelihood, centres);
* `classScatter_sum`: the within-class scatter is the sum of the class ones;
* `grandMean_propPrior`: with the default prior (class proportions) the
  prior-weighted mean of the class means is the overall mean;
* `maha_withinScatter_nonneg`, `withinScatter_transpose`: the scatter is
  symmetric and positive semidefinite.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Lda

open Finset Matrix

variable {K : Type*} [Field K] [LinearOrder K] [IsStrictOrderedRing K]
variable {n p ι : Type*} [Fintype n] [Fintype p] [Fintype ι] [DecidableEq ι]

/-- Number of rows of class `g` (`counts`), as an element of the field. -/
def count (y : n → ι) (g : ι) : K := ∑ i, if y i = g then 1 else 0

/-- Sum of the rows of class `g`. -/
def classSum (X : Matrix n p K) (y : n → ι) (g : ι) (j : p) : K :=
  ∑ i, if y i = g then X i j else 0

/-- Class mean (`means`; `class_means()` in src/lda.cpp). -/
def classMean (X : Matrix n p K) (y : n → ι) (g : ι) (j : p) : K :=
  classSum X y g j / count y g

/-- A row minus the mean of its class (the matrix `A` of `lda_fit_cpp` before
it is rescaled). -/
def centred (X : Matrix n p K) (y : n → ι) (i : n) : p → K :=
  X i - classMean X y (y i)

/-- Within-class scatter: `Σ i, (x i - m (y i)) (x i - m (y i))'`. -/
def withinScatter (X : Matrix n p K) (y : n → ι) : Matrix p p K :=
  ∑ i, vecMulVec (centred X y i) (centred X y i)

/-- Scatter of class `g` about its mean. -/
def classScatter (X : Matrix n p K) (y : n → ι) (g : ι) : Matrix p p K :=
  ∑ i, if y i = g then vecMulVec (centred X y i) (centred X y i) else 0

/-- Pooled within-class covariance, divisor `n - K` (what `lda()` whitens). -/
def pooledCov (X : Matrix n p K) (y : n → ι) : Matrix p p K :=
  ((1 : K) / ((Fintype.card n : K) - (Fintype.card ι : K))) • withinScatter X y

/-- Covariance of class `g`, divisor `n_g - 1` (what `qda()` factorises). -/
def classCov (X : Matrix n p K) (y : n → ι) (g : ι) : Matrix p p K :=
  ((1 : K) / (count y g - 1)) • classScatter X y g

/-- The default prior: class proportions (`.da_prior`). -/
def propPrior (y : n → ι) (g : ι) : K := count y g / (Fintype.card n : K)

/-- Prior-weighted mean of the class means (`xbar`). -/
def grandMean (π : ι → K) (m : ι → p → K) (j : p) : K := ∑ g, π g * m g j

/-- The quadratic form `d' P d`; with `P` the inverse covariance this is the
squared Mahalanobis length of `d`. -/
def maha (P : Matrix p p K) (d : p → K) : K := d ⬝ᵥ (P *ᵥ d)

/-! ### Sums over classes -/

/-- A sum over rows is the sum over classes of the sums within each class. -/
theorem sum_fiber (y : n → ι) (f : n → ι → K) :
    ∑ i, f i (y i) = ∑ g, ∑ i, if y i = g then f i g else 0 := by
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp

theorem sum_fiber_mul (y : n → ι) (a : n → K) (b : ι → K) :
    ∑ i, a i * b (y i) = ∑ g, (∑ i, if y i = g then a i else 0) * b g := by
  rw [sum_fiber y (fun i g => a i * b g)]
  refine Finset.sum_congr rfl fun g _ => ?_
  rw [Finset.sum_mul]
  refine Finset.sum_congr rfl fun i _ => ?_
  split_ifs <;> simp

theorem count_nonneg (y : n → ι) (g : ι) : 0 ≤ count (K := K) y g :=
  Finset.sum_nonneg fun i _ => by split_ifs <;> norm_num

/-- The class counts add up to the number of rows. -/
theorem count_sum (y : n → ι) : ∑ g, count (K := K) y g = Fintype.card n := by
  have := sum_fiber (K := K) y (fun _ _ => 1)
  simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one] at this
  rw [this]; rfl

theorem ne_of_count_eq_zero {y : n → ι} {g : ι} (h : count (K := K) y g = 0) (i : n) :
    y i ≠ g := by
  intro hi
  have := (Finset.sum_eq_zero_iff_of_nonneg
    (fun i _ => by split_ifs <;> norm_num)).mp h i (Finset.mem_univ i)
  simp [hi] at this

/-- The class of a row has a nonzero count. -/
theorem count_self_ne_zero (y : n → ι) (i : n) : count (K := K) y (y i) ≠ 0 :=
  fun h => ne_of_count_eq_zero h i rfl

/-- The default prior adds up to one. -/
theorem propPrior_sum [Nonempty n] (y : n → ι) : ∑ g, propPrior (K := K) y g = 1 := by
  unfold propPrior
  rw [← Finset.sum_div, count_sum]
  exact div_self (Nat.cast_ne_zero.mpr Fintype.card_ne_zero)

/-! ### Means and scatter -/

/-- Within every class the centred rows add up to zero. -/
theorem fiber_centred (X : Matrix n p K) (y : n → ι) (g : ι) (j : p) :
    ∑ i, (if y i = g then centred X y i j else 0) = 0 := by
  by_cases h : count (K := K) y g = 0
  · exact Finset.sum_eq_zero fun i _ => ite_eq_right (ne_of_count_eq_zero h i)
  · have e : ∀ i, (if y i = g then centred X y i j else 0)
        = (if y i = g then X i j else 0) - (if y i = g then 1 else 0) * classMean X y g j := by
      intro i
      split_ifs with hi
      · simp [centred, hi]
      · simp
    simp_rw [e]
    rw [Finset.sum_sub_distrib, ← Finset.sum_mul]
    change classSum X y g j - count y g * (classSum X y g j / count y g) = 0
    field_simp
    ring

/-- The scatter about any class centres `c` is the within-class scatter plus
the scatter of the class means about `c`. -/
theorem scatter_shift (X : Matrix n p K) (y : n → ι) (c : ι → p → K) (j k : p) :
    ∑ i, (X i j - c (y i) j) * (X i k - c (y i) k)
      = withinScatter X y j k
        + ∑ g, count y g * ((classMean X y g j - c g j) * (classMean X y g k - c g k)) := by
  have e : ∀ i, (X i j - c (y i) j) * (X i k - c (y i) k)
      = centred X y i j * centred X y i k
        + centred X y i j * (classMean X y (y i) k - c (y i) k)
        + centred X y i k * (classMean X y (y i) j - c (y i) j)
        + 1 * ((classMean X y (y i) j - c (y i) j) * (classMean X y (y i) k - c (y i) k)) := by
    intro i; simp only [centred, Pi.sub_apply]; ring
  simp_rw [e, Finset.sum_add_distrib]
  rw [sum_fiber_mul y (fun i => centred X y i j) (fun g => classMean X y g k - c g k),
    sum_fiber_mul y (fun i => centred X y i k) (fun g => classMean X y g j - c g j),
    sum_fiber_mul y (fun _ => (1 : K))
      (fun g => (classMean X y g j - c g j) * (classMean X y g k - c g k))]
  simp only [fiber_centred, zero_mul, Finset.sum_const_zero, add_zero]
  congr 1
  simp [withinScatter, Matrix.sum_apply, vecMulVec_apply]

/-- Total scatter about any point `a` (for example the overall mean) =
within-class scatter + between-class scatter about `a`. -/
theorem total_scatter (X : Matrix n p K) (y : n → ι) (a : p → K) (j k : p) :
    ∑ i, (X i j - a j) * (X i k - a k)
      = withinScatter X y j k
        + ∑ g, count y g * ((classMean X y g j - a j) * (classMean X y g k - a k)) :=
  scatter_shift X y (fun _ => a) j k

/-- The class means minimise the within-class sum of squares: any other
centres `c` do worse by `Σ g, n_g ‖m g - c g‖²`. -/
theorem withinSS_eq (X : Matrix n p K) (y : n → ι) (c : ι → p → K) :
    ∑ i, ∑ j, (X i j - c (y i) j) ^ 2
      = ∑ j, withinScatter X y j j
        + ∑ g, count y g * ∑ j, (classMean X y g j - c g j) ^ 2 := by
  rw [Finset.sum_comm]
  simp_rw [pow_two, scatter_shift X y c, Finset.sum_add_distrib, Finset.mul_sum]
  congr 1
  rw [Finset.sum_comm]

theorem withinSS_le (X : Matrix n p K) (y : n → ι) (c : ι → p → K) :
    ∑ i, ∑ j, (X i j - classMean X y (y i) j) ^ 2 ≤ ∑ i, ∑ j, (X i j - c (y i) j) ^ 2 := by
  rw [withinSS_eq X y c, withinSS_eq X y (classMean X y)]
  simp only [sub_self, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow,
    Finset.sum_const_zero, mul_zero, add_zero]
  exact le_add_of_nonneg_right (Finset.sum_nonneg fun g _ =>
    mul_nonneg (count_nonneg y g) (Finset.sum_nonneg fun j _ => sq_nonneg _))

/-- The within-class scatter is the sum of the class scatters, so the pooled
covariance is `Σ g, (n_g - 1) classCov g / (n - K)`. -/
theorem classScatter_sum (X : Matrix n p K) (y : n → ι) :
    ∑ g, classScatter X y g = withinScatter X y := by
  unfold classScatter withinScatter
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp

/-- With the default prior, `xbar` is the mean of all rows. -/
theorem grandMean_propPrior (X : Matrix n p K) (y : n → ι) (j : p) :
    grandMean (propPrior y) (classMean X y) j = (∑ i, X i j) / (Fintype.card n : K) := by
  unfold grandMean propPrior
  have e : ∀ g, count (K := K) y g / (Fintype.card n : K) * classMean X y g j
      = classSum X y g j / (Fintype.card n : K) := by
    intro g
    by_cases h : count (K := K) y g = 0
    · have : classSum X y g j = 0 :=
        Finset.sum_eq_zero fun i _ => ite_eq_right (ne_of_count_eq_zero h i)
      simp [h, this]
    · unfold classMean; field_simp
  simp_rw [e]
  rw [← Finset.sum_div]
  congr 1
  have := sum_fiber y (fun i _ => X i j)
  rw [this]; rfl

theorem withinScatter_apply (X : Matrix n p K) (y : n → ι) (j k : p) :
    withinScatter X y j k = ∑ i, centred X y i j * centred X y i k := by
  simp [withinScatter, Matrix.sum_apply, vecMulVec_apply]

theorem withinScatter_transpose (X : Matrix n p K) (y : n → ι) :
    (withinScatter X y)ᵀ = withinScatter X y := by
  ext j k
  simp only [transpose_apply, withinScatter_apply]
  exact Finset.sum_congr rfl fun i _ => mul_comm _ _

/-- `v' W v = Σ i, (v · (x i - m (y i)))²`. -/
theorem maha_withinScatter (X : Matrix n p K) (y : n → ι) (v : p → K) :
    maha (withinScatter X y) v = ∑ i, (v ⬝ᵥ centred X y i) ^ 2 := by
  unfold maha withinScatter
  rw [Matrix.sum_mulVec, dotProduct_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [vecMulVec_mulVec, dotProduct_comm (centred X y i) v]
  simp [pow_two]

/-- The within-class scatter (hence the pooled covariance) is positive
semidefinite. -/
theorem maha_withinScatter_nonneg (X : Matrix n p K) (y : n → ι) (v : p → K) :
    0 ≤ maha (withinScatter X y) v := by
  rw [maha_withinScatter]
  exact Finset.sum_nonneg fun i _ => sq_nonneg _

end RR.Lda
