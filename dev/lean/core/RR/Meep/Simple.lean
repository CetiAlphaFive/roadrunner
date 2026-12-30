import RR.Meep.Crossfit

/-!
# Three simple learners in closed form

The cross-fitting theorems hold for any learner. To run the definitions on
concrete data (the worked examples of `Golden.lean`) this file writes three
learners out in closed form, for one predictor and case weights. A row of
data is `(x, y, w)`: predictor, response, weight.

* `meanL`: the weighted mean of the training responses;
* `originL`: least squares through the origin, `Σ w x y / Σ w x² * x`;
* `olsL`: least squares with an intercept (`ols()` on one predictor).

Each uses the data of its training rows only (`meanL_local`, `originL_local`,
`olsL_local`), so the honesty theorems apply to them.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Meep

open Finset

variable {K : Type*} [Field K] {ι : Type*} [DecidableEq ι]

/-- A row of data: predictor, response, weight. -/
abbrev Row (K : Type*) := K × K × K

def Row.x (r : Row K) : K := r.1
def Row.y (r : Row K) : K := r.2.1
def Row.w (r : Row K) : K := r.2.2

/-- The weighted mean of the training responses. -/
def meanL : Learner ι (Row K) K K := fun s d _ =>
  (∑ j ∈ s, (d j).w * (d j).y) / ∑ j ∈ s, (d j).w

/-- Least squares through the origin. -/
def originL : Learner ι (Row K) K K := fun s d a =>
  (∑ j ∈ s, (d j).w * (d j).x * (d j).y) / (∑ j ∈ s, (d j).w * (d j).x ^ 2) * a

/-- The slope of the least-squares line. -/
def olsSlope (s : Finset ι) (d : ι → Row K) : K :=
  ((∑ j ∈ s, (d j).w) * (∑ j ∈ s, (d j).w * (d j).x * (d j).y)
      - (∑ j ∈ s, (d j).w * (d j).x) * ∑ j ∈ s, (d j).w * (d j).y)
    / ((∑ j ∈ s, (d j).w) * (∑ j ∈ s, (d j).w * (d j).x ^ 2)
      - (∑ j ∈ s, (d j).w * (d j).x) ^ 2)

/-- The intercept of the least-squares line. -/
def olsIcpt (s : Finset ι) (d : ι → Row K) : K :=
  ((∑ j ∈ s, (d j).w * (d j).y) - olsSlope s d * ∑ j ∈ s, (d j).w * (d j).x)
    / ∑ j ∈ s, (d j).w

/-- Least squares with an intercept on one predictor. -/
def olsL : Learner ι (Row K) K K := fun s d a => olsIcpt s d + olsSlope s d * a

theorem sum_local {s : Finset ι} {d d' : ι → Row K} (h : ∀ j ∈ s, d j = d' j)
    (g : Row K → K) : ∑ j ∈ s, g (d j) = ∑ j ∈ s, g (d' j) :=
  sum_congr rfl fun j hj => by rw [h j hj]

theorem meanL_local : (meanL : Learner ι (Row K) K K).Local := fun s d d' h => by
  funext a
  unfold meanL
  rw [sum_local h (fun r => r.w * r.y), sum_local h (fun r => r.w)]

theorem originL_local : (originL : Learner ι (Row K) K K).Local := fun s d d' h => by
  funext a
  unfold originL
  rw [sum_local h (fun r => r.w * r.x * r.y), sum_local h (fun r => r.w * r.x ^ 2)]

theorem olsL_local : (olsL : Learner ι (Row K) K K).Local := fun s d d' h => by
  funext a
  unfold olsL olsIcpt olsSlope
  rw [sum_local h (fun r => r.w * r.x * r.y), sum_local h (fun r => r.w * r.x ^ 2),
    sum_local h (fun r => r.w * r.x), sum_local h (fun r => r.w * r.y),
    sum_local h (fun r => r.w)]

end RR.Meep
