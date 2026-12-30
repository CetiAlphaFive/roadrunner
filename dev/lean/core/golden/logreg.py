"""Worked logistic-regression examples with exact answers.

The maximum-likelihood estimate of a logistic regression is rarely rational.
These examples have designs of non-negative whole numbers and estimates that
are logarithms of rationals (beta_j = log o_j), so the fitted probabilities,
the information matrix, its inverse, the leverages and the robust covariance
matrices are all rational, and the score equations are checked exactly.

Writes RR/Logreg/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-logreg-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/logreg.py
"""
from fractions import Fraction as F
import os

def inv(M):
    n = len(M)
    A = [list(r) + [F(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        piv = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        A[c] = [v / A[c][c] for v in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                A[r] = [a - A[r][c] * b for a, b in zip(A[r], A[c])]
    return [r[n:] for r in A]

def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
            for i in range(len(A))]

def mv(A, v):
    return [sum(a * b for a, b in zip(r, v)) for r in A]

def gram(v, X):
    n, p = len(X), len(X[0])
    return [[sum(v[i] * X[i][j] * X[i][k] for i in range(n)) for k in range(p)] for j in range(p)]

def odds(o, row):
    r = F(1)
    for oj, nj in zip(o, row):
        r *= oj ** nj
    return r

def solve(ex):
    X, y, w, o = ex["X"], ex["y"], ex["w"], ex["o"]
    n, p = len(X), len(X[0])
    od = [odds(o, r) for r in X]
    mu = [v / (1 + v) for v in od]
    score = [sum(w[i] * X[i][j] * (y[i] - mu[i]) for i in range(n)) for j in range(p)]
    assert all(s == 0 for s in score), (ex["name"], score)   # log(o) is the estimate
    W = [w[i] * mu[i] * (1 - mu[i]) for i in range(n)]
    G = gram(W, X)
    A = inv(G)
    hat = [W[i] * sum(X[i][j] * A[j][k] * X[i][k] for j in range(p) for k in range(p))
           for i in range(n)]
    assert sum(hat) == p and all(0 <= h < 1 for h in hat)
    fac = {"HC0": [F(1)] * n, "HC1": [F(n, n - p)] * n,
           "HC2": [1 / (1 - h) for h in hat], "HC3": [1 / (1 - h) ** 2 for h in hat]}
    hc = {t: mm(mm(A, gram([(w[i] * (y[i] - mu[i])) ** 2 * f[i] for i in range(n)], X)), A)
          for t, f in fac.items()}
    # the first scoring step from beta = 0 (all probabilities 1/2)
    A1 = inv(gram([wi / 4 for wi in w], X))
    beta1 = mv(A1, [sum(w[i] * X[i][j] * (y[i] - F(1, 2)) for i in range(n)) for j in range(p)])
    mu0 = sum(a * b for a, b in zip(w, y)) / sum(w)
    onew = [odds(o, r) for r in ex["Xnew"]]
    ex.update(n=n, p=p, mu=mu, G=G, A=A, hat=hat, hc=hc, A1=A1, beta1=beta1, mu0=mu0,
              onew=onew, munew=[v / (1 + v) for v in onew])
    return ex

def ones(rows):
    return [[1] + list(r) for r in rows]

fr = lambda xs: [F(v) for v in xs]
EX = [
    # a 2 x 2 table: intercept and one indicator, no weights
    dict(name="exA", intercept=True, weighted=False,
         X=ones([[0], [0], [0], [1], [1], [1], [1]]), y=fr([1, 0, 0, 1, 1, 1, 0]),
         w=[F(1)] * 7, o=[F(1, 2), F(6)], Xnew=ones([[0], [1], [3]])),
    # not saturated: intercept and two predictors, weights, repeated rows with
    # equal and with different responses
    dict(name="exB", intercept=True, weighted=True,
         X=ones([[0, 0], [0, 1], [1, 0], [1, 1], [2, 0], [2, 1], [3, 0], [3, 1], [1, 0], [2, 1]]),
         y=fr([1, 0, 0, 0, 0, 0, 1, 1, 0, 1]),
         w=[F(2), F(1, 2), F(2), F(1), F(1), F(3), F(3), F(19, 20), F(8, 15), F(13, 7)],
         o=[F(1, 2), F(2), F(1, 3)], Xnew=ones([[0, 0], [4, 1], [1, 2]])),
    # no intercept: three group indicators, weights
    dict(name="exC", intercept=False, weighted=True,
         X=[[1, 0, 0], [1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1], [0, 0, 1], [0, 0, 1]],
         y=fr([1, 0, 1, 0, 0, 1, 1, 0]),
         w=[F(2), F(1), F(1), F(1), F(2), F(1), F(1, 2), F(3, 2)],
         o=[F(2), F(1, 3), F(1)], Xnew=[[1, 0, 0], [0, 1, 0], [1, 1, 2]]),
]
EX = [solve(e) for e in EX]

# separation: x = the second column, classes split at x = 4
SEP = [
    dict(name="exQ", complete=False, x=[1, 2, 3, 4, 4, 6, 7, 8], y=[0, 0, 0, 0, 1, 1, 1, 1],
         d=[F(-4), F(1)]),
    dict(name="exS", complete=True, x=[1, 2, 3, 4, 5, 6, 7, 8], y=[0, 0, 0, 0, 1, 1, 1, 1],
         d=[F(-9, 2), F(1)]),
]
for s in SEP:
    m = [(2 * yi - 1) * (s["d"][0] + s["d"][1] * xi) for xi, yi in zip(s["x"], s["y"])]
    assert all(v >= 0 for v in m) and any(v > 0 for v in m)
    assert all(v > 0 for v in m) == s["complete"]
    assert max(m) >= F(1, 2)      # SepRule 0 (1/2)

# the separation rule with a positive tolerance is not a certificate: rows
# x = 0, n, n + 1, 2 n + 1 with responses 0, 1, 0, 1 and weights 1, 2 n + 1,
# 2 n + 1, 1 have the estimate zero, and d = (-(2 n + 1), 2) passes the rule
# with tolerance tau >= 1 / (2 n + 1)
TN = 500000
TOL = dict(name="exT", x=[0, TN, TN + 1, 2 * TN + 1], y=[0, 1, 0, 1],
           w=[1, 2 * TN + 1, 2 * TN + 1, 1], d=[F(-(2 * TN + 1)), F(2)],
           tau=F(1, 10 ** 6), c=F(1, 2))
_m = [(2 * yi - 1) * (TOL["d"][0] + TOL["d"][1] * xi) for xi, yi in zip(TOL["x"], TOL["y"])]
assert max(_m) >= TOL["c"] and min(_m) >= -TOL["tau"] * max(_m) and min(_m) < 0
assert sum(wi * (yi - F(1, 2)) for wi, yi in zip(TOL["w"], TOL["y"])) == 0
assert sum(wi * xi * (yi - F(1, 2)) for wi, xi, yi in zip(TOL["w"], TOL["x"], TOL["y"])) == 0

q = lambda v: f"{v.numerator}/{v.denominator}" if v.denominator != 1 else f"{v.numerator}"
ql = lambda v: f"({q(v)})" if v < 0 else q(v)
vec = lambda xs: "![" + ", ".join(ql(F(v)) for v in xs) + "]"
mat = lambda M: "![" + ", ".join(vec(r) for r in M) + "]"

HEADER = r"""import RR.Logreg.Exact
import RR.Logreg.Separation

/-!
# Worked logistic-regression examples with exact answers

Three data sets whose maximum-likelihood estimate is the logarithm of rational
numbers (`β j = log (o j)`, see `RR/Logreg/Exact.lean`), and two separated
data sets that have no estimate. For `exA`, `exB`, `exC` this file proves that

* the fitted probabilities at `log o` are the stated rationals `μ`, and the
  score `X'(w (y - μ))` is zero there;
* hence `log o` is a maximum-likelihood estimate (`isMLE`) and the only one
  (`unique`);
* `G` is the Fisher information `X' diag(w μ (1 - μ)) X` and `A` its inverse
  (the classical covariance matrix `$vcov`);
* the leverages and the HC0-HC3 covariance matrices are those of the
  definitions;
* the first scoring step from zero lands on `β1`;
* the weighted mean of `y` (the null model's probability) is `μ0`;
* odds and probabilities at three new rows are as stated.

For `exQ` (quasi-complete separation) and `exS` (complete separation): the
direction `d` separates the classes, so no estimate exists, and `d` passes the
separation rule of `RR/Logreg/Separation.lean` with tolerance zero.

For `exT`: four rows that have the estimate zero, so no direction separates
them, and a direction `d` that nevertheless passes the separation rule with
the tolerance `1e-6` the code uses. A positive tolerance is not a certificate.

The same numbers are in `tests/testthat/data/lean-logreg-golden.R`, and the
package tests require `logreg()` to reproduce them. The file is generated by
`dev/lean/core/golden/logreg.py`; do not edit it by hand.
-/

namespace RR.Logreg

open RR.Ols (HC gram)
open RR.Enet (irlsW)

"""

def lean_example(e):
    nm, n, p = e["name"], e["n"], e["p"]
    m = len(e["Xnew"])
    L = [f"/-! ### Example `{nm}` -/\n"]
    d = lambda what, ty, val: L.append(f"def {nm}.{what} : {ty} := {val}")
    M = f"Matrix (Fin {p}) (Fin {p}) ℚ"
    d("N", f"Fin {n} → Fin {p} → ℕ", mat(e["X"]))
    d("X", f"Fin {n} → Fin {p} → ℚ", mat(e["X"]))
    d("y", f"Fin {n} → ℚ", vec(e["y"]))
    d("w", f"Fin {n} → ℚ", vec(e["w"]))
    d("o", f"Fin {p} → ℚ", vec(e["o"]))
    d("μ", f"Fin {n} → ℚ", vec(e["mu"]))
    d("G", M, mat(e["G"]))
    d("A", M, mat(e["A"]))
    d("h", f"Fin {n} → ℚ", vec(e["hat"]))
    for t in ("HC0", "HC1", "HC2", "HC3"):
        d("V" + t, M, mat(e["hc"][t]))
    d("A1", M, mat(e["A1"]))
    d("β1", f"Fin {p} → ℚ", vec(e["beta1"]))
    d("Nnew", f"Fin {m} → Fin {p} → ℕ", mat(e["Xnew"]))
    d("oddsNew", f"Fin {m} → ℚ", vec(e["onew"]))
    d("μnew", f"Fin {m} → ℚ", vec(e["munew"]))
    a = f"{nm}.w {nm}.X {nm}.y {nm}.μ"
    real = (f"(fun i => ({nm}.w i : ℝ)) (fun i j => ({nm}.N i j : ℝ))\n"
            f"      (fun i => ({nm}.y i : ℝ))")
    L.append(f"""
theorem {nm}.X_eq : (fun i j => ({nm}.N i j : ℚ)) = {nm}.X := by decide +kernel

theorem {nm}.w_pos : ∀ i, 0 < {nm}.w i := by decide +kernel

theorem {nm}.o_pos : ∀ j, 0 < {nm}.o j := by decide +kernel

theorem {nm}.binary : ∀ i, {nm}.y i = 0 ∨ {nm}.y i = 1 := by decide +kernel

theorem {nm}.prob_eq : rowProb {nm}.o {nm}.N = {nm}.μ := by decide +kernel

theorem {nm}.score : ∀ j, scoreAt {a} j = 0 := by decide +kernel

theorem {nm}.info_eq : info {nm}.w {nm}.μ {nm}.X = {nm}.G := by decide +kernel

theorem {nm}.inv : info {nm}.w {nm}.μ {nm}.X * {nm}.A = 1 := by decide +kernel

/-- `log o` is a maximum-likelihood estimate. -/
theorem {nm}.isMLE :
    IsMLE {real}
      (fun j => Real.log ({nm}.o j)) :=
  isMLE_logRational (fun i => ({nm}.w_pos i).le) {nm}.o_pos
    (by rw [{nm}.X_eq, {nm}.prob_eq]; exact {nm}.score)

/-- ... and every maximum-likelihood estimate is `log o`. -/
theorem {nm}.unique {{b : Fin {p} → ℝ}}
    (hb : IsMLE {real} b) :
    b = fun j => Real.log ({nm}.o j) :=
  unique_logRational {nm}.w_pos {nm}.o_pos
    (by rw [{nm}.X_eq, {nm}.prob_eq]; exact {nm}.score)
    (v := irlsW {nm}.w {nm}.μ) (A := {nm}.A) (by rw [{nm}.X_eq]; exact {nm}.inv) hb

/-- The fitted probabilities at the estimate. -/
theorem {nm}.fitted (i : Fin {n}) :
    RR.Enet.prob (fun i j => ({nm}.N i j : ℝ)) (fun j => Real.log ({nm}.o j)) i
      = ({nm}.μ i : ℝ) := by
  rw [prob_log {nm}.o_pos, {nm}.prob_eq]

theorem {nm}.hat_eq : hatv {nm}.A {nm}.w {nm}.μ {nm}.X = {nm}.h := by decide +kernel
""")
    for t in ("HC0", "HC1", "HC2", "HC3"):
        L.append(f"theorem {nm}.vcov{t}_eq : vcovHC .{t} {nm}.A {a} = {nm}.V{t} := by decide +kernel\n")
    L.append(f"""theorem {nm}.first_inv : info {nm}.w (fun _ => 1 / 2) {nm}.X * {nm}.A1 = 1 := by
  decide +kernel

/-- The first scoring step from `β = 0`. -/
theorem {nm}.first_step :
    newton {nm}.A1 {nm}.w {nm}.X {nm}.y (fun _ => 1 / 2) 0 = {nm}.β1 := by decide +kernel

theorem {nm}.wmean_eq : wmean {nm}.w {nm}.y = {q(e['mu0'])} := by decide +kernel

theorem {nm}.oddsNew_eq : rowOdds {nm}.o {nm}.Nnew = {nm}.oddsNew := by decide +kernel

theorem {nm}.probNew_eq : rowProb {nm}.o {nm}.Nnew = {nm}.μnew := by decide +kernel
""")
    return "\n".join(L)

def lean_sep(s):
    nm, n = s["name"], len(s["x"])
    kind = "CompleteSep" if s["complete"] else "QuasiSep"
    out = f"""/-! ### Example `{nm}`: {'complete' if s['complete'] else 'quasi-complete'} separation -/

def {nm}.X : Fin {n} → Fin 2 → ℚ := {mat([[1, v] for v in s['x']])}
def {nm}.y : Fin {n} → ℚ := {vec(s['y'])}
def {nm}.d : Fin 2 → ℚ := {vec(s['d'])}

theorem {nm}.binary : ∀ i, {nm}.y i = 0 ∨ {nm}.y i = 1 := by decide +kernel

theorem {nm}.quasiSep : QuasiSep {nm}.X {nm}.y {nm}.d := by
  unfold QuasiSep; decide +kernel

/-- The separation rule with tolerance zero holds along `d`. -/
theorem {nm}.sepRule : SepRule 0 (1/2) {nm}.X {nm}.y {nm}.d := by
  unfold SepRule margin; decide +kernel
"""
    if s["complete"]:
        out += f"""
theorem {nm}.completeSep : CompleteSep {nm}.X {nm}.y {nm}.d := by
  unfold CompleteSep; decide +kernel
"""
    else:
        out += f"""
/-- No direction separates the classes completely: two rows with the same
predictor value have different responses. -/
theorem {nm}.not_completeSep (d : Fin 2 → ℚ) : ¬ CompleteSep {nm}.X {nm}.y d := by
  intro h
  have h3 := h 3
  have h4 := h 4
  simp [RR.Ols.fit, {nm}.X, {nm}.y, Fin.sum_univ_two] at h3 h4
  linarith
"""
    out += f"""
/-- No maximum-likelihood estimate exists, whatever the positive weights. -/
theorem {nm}.no_mle {{w : Fin {n} → ℝ}} (hw : ∀ i, 0 < w i) (β : Fin 2 → ℝ) :
    ¬ IsMLE w (fun i j => ({nm}.X i j : ℝ)) (fun i => ({nm}.y i : ℝ)) β :=
  not_isMLE_of_quasiSep hw
    (fun i => by rcases {nm}.binary i with h | h <;> simp [h])
    (quasiSep_cast {nm}.quasiSep) β
"""
    return out

def lean_tol(s):
    nm, n = s["name"], len(s["x"])
    return f"""/-! ### Example `{nm}`: an estimate exists, the rule with a tolerance still passes -/

def {nm}.X : Fin {n} → Fin 2 → ℚ := {mat([[1, v] for v in s['x']])}
def {nm}.y : Fin {n} → ℚ := {vec(s['y'])}
def {nm}.w : Fin {n} → ℚ := {vec(s['w'])}
def {nm}.d : Fin 2 → ℚ := {vec(s['d'])}

theorem {nm}.binary : ∀ i, {nm}.y i = 0 ∨ {nm}.y i = 1 := by decide +kernel

theorem {nm}.w_pos : ∀ i, 0 < {nm}.w i := by decide +kernel

theorem {nm}.score : ∀ j, scoreAt {nm}.w {nm}.X {nm}.y (fun _ => 1 / 2) j = 0 := by
  decide +kernel

/-- Zero is a maximum-likelihood estimate. -/
theorem {nm}.isMLE :
    IsMLE (fun i => ({nm}.w i : ℝ)) (fun i j => ({nm}.X i j : ℝ))
      (fun i => ({nm}.y i : ℝ)) 0 :=
  isMLE_zero_cast (fun i => ({nm}.w_pos i).le) {nm}.score

/-- So no direction separates the classes, even weakly. -/
theorem {nm}.not_quasiSep (d : Fin 2 → ℝ) :
    ¬ QuasiSep (fun i j => ({nm}.X i j : ℝ)) (fun i => ({nm}.y i : ℝ)) d := fun h =>
  not_isMLE_of_quasiSep (fun i => by exact_mod_cast {nm}.w_pos i)
    (fun i => by rcases {nm}.binary i with h | h <;> simp [h]) h 0 {nm}.isMLE

/-- Yet `d` passes the rule with tolerance `{q(s['tau'])}` and threshold `{q(s['c'])}`. -/
theorem {nm}.sepRule : SepRule ({q(s['tau'])}) ({q(s['c'])}) {nm}.X {nm}.y {nm}.d := by
  unfold SepRule margin; decide +kernel

/-- It does not pass with tolerance zero. -/
theorem {nm}.not_sepRule_zero : ¬ SepRule 0 ({q(s['c'])}) {nm}.X {nm}.y {nm}.d := by
  unfold SepRule margin; decide +kernel
"""

here = os.path.dirname(os.path.abspath(__file__))
core = os.path.dirname(here)
with open(os.path.join(core, "RR", "Logreg", "Golden.lean"), "w") as f:
    f.write(HEADER + "\n".join(lean_example(e) for e in EX) + "\n"
            + "\n".join(lean_sep(s) for s in SEP) + "\n" + lean_tol(TOL)
            + "\nend RR.Logreg\n")

rv = lambda xs: "c(" + ", ".join(q(F(v)) for v in xs) + ")"
rm = lambda M: f"matrix({rv([v for r in M for v in r])}, {len(M)}, {len(M[0])}, byrow = TRUE)"
R = ["# Generated by dev/lean/core/golden/logreg.py; the same numbers are proved in",
     "# dev/lean/core/RR/Logreg/Golden.lean. Do not edit by hand.",
     "# `x` and `newx` are the predictors without the intercept column. The",
     "# maximum-likelihood estimate is log(odds); `mu` are its fitted probabilities.",
     "list("]
for e in EX:
    off = 1 if e["intercept"] else 0
    R.append(f"  {e['name']} = list(")
    R.append(f"    intercept = {'TRUE' if e['intercept'] else 'FALSE'},")
    R.append(f"    x = {rm([r[off:] for r in e['X']])},")
    R.append(f"    y = {rv(e['y'])},")
    R.append(f"    w = {rv(e['w']) if e['weighted'] else 'NULL'},")
    R.append(f"    odds = {rv(e['o'])},")
    R.append(f"    mu = {rv(e['mu'])},")
    R.append(f"    info = {rm(e['G'])},")
    R.append(f"    XtWXinv = {rm(e['A'])},")
    R.append(f"    hat = {rv(e['hat'])},")
    for t in ("HC0", "HC1", "HC2", "HC3"):
        R.append(f"    {t} = {rm(e['hc'][t])},")
    R.append(f"    beta1 = {rv(e['beta1'])},")
    R.append(f"    mu0 = {q(e['mu0'])},")
    R.append(f"    newx = {rm([r[off:] for r in e['Xnew']])},")
    R.append(f"    odds_new = {rv(e['onew'])},")
    R.append(f"    mu_new = {rv(e['munew'])}")
    R.append("  ),")
for k, s in enumerate(SEP):
    R.append(f"  {s['name']} = list(")
    R.append(f"    x = {rm([[v] for v in s['x']])},")
    R.append(f"    y = {rv(s['y'])},")
    R.append(f"    d = {rv(s['d'])}")
    R.append("  ),")
R.append(f"  {TOL['name']} = list(")
R.append(f"    x = {rm([[v] for v in TOL['x']])},")
R.append(f"    y = {rv(TOL['y'])},")
R.append(f"    w = {rv(TOL['w'])},")
R.append(f"    d = {rv(TOL['d'])},")
R.append(f"    tau = {q(TOL['tau'])},")
R.append(f"    c = {q(TOL['c'])}")
R.append("  )")
R.append(")")
root = os.path.dirname(os.path.dirname(os.path.dirname(core)))
os.makedirs(os.path.join(root, "tests", "testthat", "data"), exist_ok=True)
with open(os.path.join(root, "tests", "testthat", "data", "lean-logreg-golden.R"), "w") as f:
    f.write("\n".join(R) + "\n")
