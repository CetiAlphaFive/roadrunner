"""Worked discriminant-analysis examples with exact rational answers.

Writes RR/Lda/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-lda-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/lda.py

The log prior is not rational, so the scores here are the scores without it
(`c = 0`); with equal priors that is a common shift and changes neither the
predicted class nor the posterior. The half log-determinants of `qda` are not
rational either: the determinants are given instead, and example `exA` is built
so that both class covariances have the same determinant.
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

def det2(M):
    return M[0][0] * M[1][1] - M[0][1] * M[1][0]

def quad(P, d):
    p = len(d)
    return sum(d[j] * P[j][k] * d[k] for j in range(p) for k in range(p))

def argmax_first(s):
    return next(g for g in range(len(s)) if s[g] == max(s))

def solve(ex):
    X, y, K = ex["X"], ex["y"], ex["K"]
    n, p = len(X), len(X[0])
    cnt = [sum(1 for i in range(n) if y[i] == g) for g in range(K)]
    M = [[sum(X[i][j] for i in range(n) if y[i] == g) / cnt[g] for j in range(p)]
         for g in range(K)]
    cen = [[X[i][j] - M[y[i]][j] for j in range(p)] for i in range(n)]
    scat = lambda rows: [[sum(cen[i][j] * cen[i][k] for i in rows) for k in range(p)]
                         for j in range(p)]
    W = scat(range(n))
    C = [[v / (n - K) for v in r] for r in W]
    P = inv(C)
    Cg = [[[v / (cnt[g] - 1) for v in r] for r in scat([i for i in range(n) if y[i] == g])]
          for g in range(K)]
    Pg = [inv(c) for c in Cg]
    dets = [det2(c) for c in Cg]
    coef = [[sum(P[j][k] * M[g][k] for k in range(p)) for j in range(p)] for g in range(K)]
    icpt = [-quad(P, M[g]) / 2 for g in range(K)]
    new = ex["Xnew"]
    lin = [[icpt[g] + sum(coef[g][j] * x[j] for j in range(p)) for g in range(K)] for x in new]
    sub = lambda x, m: [a - b for a, b in zip(x, m)]
    score = [[-quad(P, sub(x, M[g])) / 2 for g in range(K)] for x in new]
    qscore = [[-quad(Pg[g], sub(x, M[g])) / 2 for g in range(K)] for x in new]
    for t in range(len(new)):
        assert all(score[t][g] == lin[t][g] - quad(P, new[t]) / 2 for g in range(K))
    ex.update(n=n, p=p, cnt=cnt, M=M, W=W, C=C, P=P, Cg=Cg, Pg=Pg, dets=dets, coef=coef,
              icpt=icpt, lin=lin, score=score, qscore=qscore,
              pred=[argmax_first(s) for s in score],
              tie=[sorted(s)[-1] == sorted(s)[-2] for s in score],
              qpred=[argmax_first(s) for s in qscore],
              qtie=[sorted(s)[-1] == sorted(s)[-2] for s in qscore])
    return ex

fr = lambda rows: [[F(v) for v in r] for r in rows]
# exA: two classes of four rows. Class 1 is class 0 with the two predictors
# swapped, shifted by (3, 2): the class covariances differ but have the same
# determinant. The third new row is the midpoint of the class means (a tie
# for lda).
A_rows = [[0, 1], [1, 0], [2, 2], [3, 1], [4, 2], [3, 3], [5, 4], [4, 5]]
# exB: three classes with 4, 3 and 3 rows.
B_rows = [[0, 0], [1, 2], [2, 1], [1, 1], [4, 0], [5, 1], [6, 3], [0, 5], [2, 6], [1, 8]]
EX = [
    dict(name="exA", K=2, X=fr(A_rows), y=[0, 0, 0, 0, 1, 1, 1, 1],
         Xnew=fr([[2, 2], [4, 3], [F(11, 4), F(9, 4)], [0, 4], [F(1, 2), 3], [6, 1]])),
    dict(name="exB", K=3, X=fr(B_rows), y=[0, 0, 0, 0, 1, 1, 1, 2, 2, 2],
         Xnew=fr([[1, 1], [5, 2], [1, 6], [3, 3], [2, F(7, 2)], [-1, 3]])),
]
EX = [solve(e) for e in EX]
assert EX[0]["dets"][0] == EX[0]["dets"][1]
assert EX[0]["tie"][2] and EX[0]["pred"][2] == 0

q = lambda v: f"{v.numerator}/{v.denominator}" if v.denominator != 1 else f"{v.numerator}"
ql = lambda v: f"({q(v)})" if v < 0 else q(v)
vec = lambda xs: "![" + ", ".join(ql(v) for v in xs) + "]"
mat = lambda M: "![" + ", ".join(vec(r) for r in M) + "]"
ivec = lambda xs: "![" + ", ".join(str(v) for v in xs) + "]"

HEADER = r"""import RR.Lda.Basic
import RR.Lda.Score
import RR.Lda.Invariance

/-!
# Worked discriminant-analysis examples with exact answers

Two small data sets on the rationals: `exA` (two classes of four rows) and
`exB` (three classes of 4, 3 and 3 rows), two predictors each. For each one
this file proves that the stated

* class counts, class means `M`, within-class scatter `W` and pooled
  covariance `C` (divisor `n - K`) are those of the definitions, and `P` is the
  inverse of `C`;
* coefficients and intercepts of the linear discriminant functions, their
  values and the direct `lda` scores at six new rows are as stated, and the
  predicted classes follow the first-largest rule;
* class covariances `Cg` (divisor `n_g - 1`), their inverses `Pg` and
  determinants, and the `qda` scores without the log-determinant term at the
  new rows are as stated.

All scores are without the log prior (`c = 0`). In `exA` the classes have
equal size and the two class covariances have the same determinant, so the
scores here differ from the ones the code uses by a constant, and the stated
`lda` and `qda` classes are the code's (`isPred_add_const`); its third new
row is the midpoint of the class means, an exact tie, which goes to the first
class. The same numbers are in `tests/testthat/data/lean-lda-golden.R`, and
the package tests require `lda()` and `qda()` to reproduce them. The file is
generated by `dev/lean/core/golden/lda.py`; do not edit it by hand.
-/

namespace RR.Lda

open Matrix

"""

def lean_example(e):
    nm, n, p, K = e["name"], e["n"], e["p"], e["K"]
    T = len(e["Xnew"])
    L = [f"/-! ### Example `{nm}` -/\n"]
    d = lambda what, ty, val: L.append(f"def {nm}.{what} : {ty} := {val}")
    mp = f"Matrix (Fin {p}) (Fin {p}) ℚ"
    d("X", f"Matrix (Fin {n}) (Fin {p}) ℚ", mat(e["X"]))
    d("y", f"Fin {n} → Fin {K}", ivec(e["y"]))
    d("cnt", f"Fin {K} → ℚ", vec([F(c) for c in e["cnt"]]))
    d("M", f"Fin {K} → Fin {p} → ℚ", mat(e["M"]))
    d("W", mp, mat(e["W"]))
    d("C", mp, mat(e["C"]))
    d("P", mp, mat(e["P"]))
    d("coef", f"Fin {K} → Fin {p} → ℚ", mat(e["coef"]))
    d("icpt", f"Fin {K} → ℚ", vec(e["icpt"]))
    d("Xnew", f"Fin {T} → Fin {p} → ℚ", mat(e["Xnew"]))
    d("lin", f"Fin {T} → Fin {K} → ℚ", mat(e["lin"]))
    d("score", f"Fin {T} → Fin {K} → ℚ", mat(e["score"]))
    d("pred", f"Fin {T} → Fin {K}", ivec(e["pred"]))
    d("Cg", f"Fin {K} → {mp}", "![" + ", ".join(mat(c) for c in e["Cg"]) + "]")
    d("Pg", f"Fin {K} → {mp}", "![" + ", ".join(mat(c) for c in e["Pg"]) + "]")
    d("dets", f"Fin {K} → ℚ", vec(e["dets"]))
    d("qscore", f"Fin {T} → Fin {K} → ℚ", mat(e["qscore"]))
    d("qpred", f"Fin {T} → Fin {K}", ivec(e["qpred"]))
    z = f"(fun _ => 0)"
    L.append(f"""
theorem {nm}.count_eq : count {nm}.y = {nm}.cnt := by decide +kernel

theorem {nm}.mean_eq : classMean {nm}.X {nm}.y = {nm}.M := by decide +kernel

theorem {nm}.within_eq : withinScatter {nm}.X {nm}.y = {nm}.W := by decide +kernel

theorem {nm}.pooled_eq : pooledCov {nm}.X {nm}.y = {nm}.C := by decide +kernel

theorem {nm}.inv : {nm}.C * {nm}.P = 1 := by decide +kernel

theorem {nm}.P_symm : {nm}.Pᵀ = {nm}.P := by decide +kernel

theorem {nm}.coef_eq : ldaCoef {nm}.P {nm}.M = {nm}.coef := by decide +kernel

theorem {nm}.icpt_eq : ldaIntercept {nm}.P {nm}.M {z} = {nm}.icpt := by decide +kernel

theorem {nm}.lin_eq : (fun t => linScore {nm}.P {nm}.M {z} ({nm}.Xnew t)) = {nm}.lin := by
  decide +kernel

theorem {nm}.score_eq : (fun t => ldaScore {nm}.P {nm}.M {z} ({nm}.Xnew t)) = {nm}.score := by
  decide +kernel

theorem {nm}.pred_eq : ∀ t, IsPred ({nm}.score t) ({nm}.pred t) := by decide +kernel

/-- The predicted classes, from the definitions. -/
theorem {nm}.isPred : ∀ t, IsPred (ldaScore {nm}.P {nm}.M {z} ({nm}.Xnew t)) ({nm}.pred t) :=
  fun t => by rw [congrFun {nm}.score_eq t]; exact {nm}.pred_eq t

theorem {nm}.classCov_eq : classCov {nm}.X {nm}.y = {nm}.Cg := by decide +kernel

theorem {nm}.qinv : ∀ g, {nm}.Cg g * {nm}.Pg g = 1 := by decide +kernel

theorem {nm}.det_eq : ∀ g, ({nm}.Cg g).det = {nm}.dets g := by
  decide +kernel

theorem {nm}.qscore_eq :
    (fun t => qdaScore {nm}.Pg {nm}.M {z} {z} ({nm}.Xnew t)) = {nm}.qscore := by
  decide +kernel
""")
    if len(set(e["dets"])) == 1:
        L.append(f"""theorem {nm}.dets_equal : ∀ g, {nm}.dets g = {q(e['dets'][0])} := by decide +kernel

/-- The `qda` classes: the determinants are equal, so the scores without the
log-determinant term decide. -/
theorem {nm}.qisPred :
    ∀ t, IsPred (qdaScore {nm}.Pg {nm}.M {z} {z} ({nm}.Xnew t)) ({nm}.qpred t) := by
  have h : ∀ t, IsPred ({nm}.qscore t) ({nm}.qpred t) := by decide +kernel
  exact fun t => by rw [congrFun {nm}.qscore_eq t]; exact h t
""")
    return "\n".join(L)

here = os.path.dirname(os.path.abspath(__file__))
core = os.path.dirname(here)
os.makedirs(os.path.join(core, "RR", "Lda"), exist_ok=True)
with open(os.path.join(core, "RR", "Lda", "Golden.lean"), "w") as f:
    f.write(HEADER + "\n".join(lean_example(e) for e in EX) + "\nend RR.Lda\n")

rv = lambda xs: "c(" + ", ".join(q(v) for v in xs) + ")"
rm = lambda M: f"matrix({rv([v for r in M for v in r])}, {len(M)}, {len(M[0])}, byrow = TRUE)"
rb = lambda xs: "c(" + ", ".join("TRUE" if v else "FALSE" for v in xs) + ")"
R = ["# Generated by dev/lean/core/golden/lda.py; the same numbers are proved in",
     "# dev/lean/core/RR/Lda/Golden.lean. Do not edit by hand.",
     "# Classes are 1-based here (0-based in the Lean); scores are without the log",
     "# prior, and the qda scores also without the half log-determinant.", "list("]
for k, e in enumerate(EX):
    R.append(f"  {e['name']} = list(")
    R.append(f"    x = {rm(e['X'])},")
    R.append(f"    y = c({', '.join(str(v + 1) for v in e['y'])}),")
    R.append(f"    counts = c({', '.join(str(v) for v in e['cnt'])}),")
    R.append(f"    means = {rm(e['M'])},")
    R.append(f"    within = {rm(e['W'])},")
    R.append(f"    pooled = {rm(e['C'])},")
    R.append(f"    prec = {rm(e['P'])},")
    R.append(f"    coef = {rm(e['coef'])},")
    R.append(f"    intercept = {rv(e['icpt'])},")
    R.append(f"    newx = {rm(e['Xnew'])},")
    R.append(f"    lin = {rm(e['lin'])},")
    R.append(f"    score = {rm(e['score'])},")
    R.append(f"    pred = c({', '.join(str(v + 1) for v in e['pred'])}),")
    R.append(f"    tie = {rb(e['tie'])},")
    R.append(f"    class_cov = list({', '.join(rm(c) for c in e['Cg'])}),")
    R.append(f"    class_prec = list({', '.join(rm(c) for c in e['Pg'])}),")
    R.append(f"    dets = {rv(e['dets'])},")
    R.append(f"    qscore = {rm(e['qscore'])},")
    R.append(f"    qpred = c({', '.join(str(v + 1) for v in e['qpred'])}),")
    R.append(f"    qtie = {rb(e['qtie'])}")
    R.append("  )" + ("," if k + 1 < len(EX) else ""))
R.append(")")
root = os.path.dirname(os.path.dirname(os.path.dirname(core)))
os.makedirs(os.path.join(root, "tests", "testthat", "data"), exist_ok=True)
with open(os.path.join(root, "tests", "testthat", "data", "lean-lda-golden.R"), "w") as f:
    f.write("\n".join(R) + "\n")
