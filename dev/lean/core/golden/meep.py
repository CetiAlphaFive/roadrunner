"""Worked cross-fitting and stacking examples with exact rational answers.

Writes RR/Meep/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-meep-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/meep.py
"""
from fractions import Fraction as F
from itertools import combinations
import os

# ---- exact arithmetic -------------------------------------------------------
def solve(A, b):
    n = len(A)
    M = [list(r) + [b[i]] for i, r in enumerate(A)]
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return None
        M[c], M[piv] = M[piv], M[c]
        M[c] = [v / M[c][c] for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                M[r] = [a - M[r][c] * bb for a, bb in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]

def score(Z, y, w, b):
    n, p = len(Z), len(Z[0])
    r = [y[i] - sum(Z[i][j] * b[j] for j in range(p)) for i in range(n)]
    return [sum(w[i] * Z[i][j] * r[i] for i in range(n)) for j in range(p)]

def wrss(Z, y, w, b):
    return sum(w[i] * (y[i] - sum(Z[i][j] * b[j] for j in range(len(b)))) ** 2
               for i in range(len(Z)))

def nnls(Z, y, w):
    """Non-negative least squares by trying every passive set; the answer is
    checked against the optimality conditions."""
    n, p = len(Z), len(Z[0])
    G = [[sum(w[i] * Z[i][j] * Z[i][k] for i in range(n)) for k in range(p)] for j in range(p)]
    c = [sum(w[i] * Z[i][j] * y[i] for i in range(n)) for j in range(p)]
    for r in range(p + 1):
        for P in combinations(range(p), r):
            b = [F(0)] * p
            if P:
                s = solve([[G[j][k] for k in P] for j in P], [c[j] for j in P])
                if s is None or any(v <= 0 for v in s):
                    continue
                for j, v in zip(P, s):
                    b[j] = v
            sc = score(Z, y, w, b)
            if all(v <= 0 for v in sc) and all(sc[j] * b[j] == 0 for j in range(p)):
                return b
    raise ValueError("no solution found")

def stack_w(b):
    s = sum(b)
    return [F(1, len(b))] * len(b) if s <= 0 else [v / s for v in b]

def apply_w(row, v):
    used = [j for j in range(len(v)) if row[j] is not None and v[j] > 0]
    if not used:
        return None
    s = sum(v[j] for j in used)
    return sum(row[j] * (v[j] / s) for j in used)

def mse(w, y, p):
    return sum(a * (b - c) ** 2 for a, b, c in zip(w, y, p)) / sum(w)

# ---- the three simple learners of RR/Meep/Simple.lean ------------------------
def ols_coef(tr, x, y, w):
    sw = sum(w[j] for j in tr); sx = sum(w[j] * x[j] for j in tr)
    sy = sum(w[j] * y[j] for j in tr)
    sxx = sum(w[j] * x[j] ** 2 for j in tr); sxy = sum(w[j] * x[j] * y[j] for j in tr)
    slope = (sw * sxy - sx * sy) / (sw * sxx - sx ** 2)
    return [(sy - slope * sx) / sw, slope]

def crossfit(x, y, w, fold):
    """Out-of-fold matrix (columns ols, mean, origin) and the per-fold ols coefficients."""
    n = len(x)
    K = max(fold) + 1
    coef, Z = [], [[None] * 3 for _ in range(n)]
    for k in range(K):
        tr = [j for j in range(n) if fold[j] != k]
        c = ols_coef(tr, x, y, w)
        m = sum(w[j] * y[j] for j in tr) / sum(w[j] for j in tr)
        o = sum(w[j] * x[j] * y[j] for j in tr) / sum(w[j] * x[j] ** 2 for j in tr)
        coef.append(c)
        for i in range(n):
            if fold[i] == k:
                Z[i] = [c[0] + c[1] * x[i], m, o * x[i]]
    return coef, Z

def stack(Z, y, w):
    b = nnls(Z, y, w)
    v = stack_w(b)
    pred = [apply_w(r, v) for r in Z]
    perf = [mse(w, y, [r[j] for r in Z]) for j in range(len(Z[0]))]
    return dict(Z=Z, beta=b, v=v, pred=pred, res=[a - c for a, c in zip(y, pred)],
                perf=perf, best=min(range(len(perf)), key=lambda j: (perf[j], j)),
                rss_raw=wrss(Z, y, w, b), rss_norm=wrss(Z, y, w, v))

fr = lambda xs: [F(v) for v in xs]

# exA: nine rows in three folds, outcome y and a continuous treatment d
A = dict(x=fr([1, 2, 3, 4, 5, 6, 7, 8, 9]), y=fr([6, 5, 8, 6, 11, 8, 12, 9, 14]),
         d=fr([6, 6, 5, 5, 3, 4, 2, 2, 1]), fold=[0, 1, 2, 1, 2, 0, 2, 0, 1], w=[F(1)] * 9)
# exW: the same rows with case weights, outcome only
W = dict(x=A["x"], y=A["y"], fold=A["fold"], w=fr([1, 2, 1, 3, 1, 2, 2, 1, 1]))
for e, resp in ((A, ("y", "d")), (W, ("y",))):
    for r in resp:
        coef, Z = crossfit(e["x"], e[r], e["w"], e["fold"])
        e[r + "_fit"] = dict(coef=coef, **stack(Z, e[r], e["w"]))
A["theta"] = (sum(a * b for a, b in zip(A["d_fit"]["res"], A["y_fit"]["res"]))
              / sum(a * a for a in A["d_fit"]["res"]))

# exB: a hand-made out-of-fold matrix with case weights; one weight is zero
B = dict(Z=[fr(r) for r in ([1, 2, 0], [2, 1, 1], [3, 3, 1], [4, 2, 3], [5, 6, 2])],
         y=fr([1, 2, 2, 5, 4]), w=fr([1, 2, 1, 1, 3]))
B.update(stack(B["Z"], B["y"], B["w"]))
# exC: the normalised stack is worse than the best single learner
C = dict(Z=[fr([2, 1]), fr([2, 2])], y=fr([1, 1]), w=fr([1, 1]))
C.update(stack(C["Z"], C["y"], C["w"]))
# exD: every learner anti-correlated with the response: all weights zero, so equal weights
D = dict(Z=[fr([-1, -2]), fr([-2, -1]), fr([-1, -1])], y=fr([1, 2, 3]), w=fr([1, 1, 1]))
D.update(stack(D["Z"], D["y"], D["w"]))
# exE: the stacked prediction of a row depends on that row's own response
E = dict(Z=[fr([1, 0]), fr([0, 1])], y=fr([1, 1]), y2=fr([2, 1]), w=fr([1, 1]))
E["a"] = stack(E["Z"], E["y"], E["w"]); E["b"] = stack(E["Z"], E["y2"], E["w"])
# exF: adding a constant to the response and to every prediction changes the weights
Fx = dict(Z=[fr([2, 2]), fr([1, 0]), fr([2, 2])], y=fr([2, 1, 3]), w=fr([1, 1, 1]))
Fx["Z2"] = [[v + 1 for v in r] for r in Fx["Z"]]; Fx["y2"] = [v + 1 for v in Fx["y"]]
Fx["a"] = stack(Fx["Z"], Fx["y"], Fx["w"]); Fx["b"] = stack(Fx["Z2"], Fx["y2"], Fx["w"])
# exG: dealing seven rows into three folds along a shuffled order
G = dict(n=7, K=3, ord=[3, 7, 1, 5, 2, 6, 4])          # ord[p] = row at position p (1-based)
G["pos"] = [G["ord"].index(i + 1) for i in range(7)]   # 0-based position of row i
G["fold"] = [p % 3 for p in G["pos"]]
# exH: a row with a missing prediction
H = dict(row=[F(1), None, F(3)], v=fr([F(1, 2), F(1, 4), F(1, 4)]))
H["pred"] = apply_w(H["row"], H["v"])
# exI: isotonic calibration
I = dict(xs=fr([F(1, 10), F(1, 5), F(2, 5), F(3, 5), F(7, 10), F(9, 10)]), y=fr([0, 1, 0, 0, 1, 1]),
         yf=fr([0, F(1, 3), F(1, 3), F(1, 3), 1, 1]), lo=F(1, 1000), hi=F(999, 1000),
         newp=fr([F(1, 20), F(1, 10), F(3, 10), F(13, 20), F(7, 10), 1]))
def step(xs, yf, p):
    ks = [k for k in range(len(xs)) if xs[k] <= p]
    return yf[max(ks)] if ks else yf[0]
I["cal"] = [min(max(step(I["xs"], I["yf"], p), I["lo"]), I["hi"]) for p in I["newp"]]

# exJ: units. A problem and the same problem in units a million times smaller; the
# tolerance of .meep_nnls()
J = dict(Z=[fr([1, 1]), fr([2, 1]), fr([3, 1])], y=fr([1, 2, 3]), w=fr([1, 1, 1]),
         scale=F(1, 10 ** 6), tol=F(1, 10 ** 10))
J.update(stack(J["Z"], J["y"], J["w"]))
J["Zs"] = [[v * J["scale"] for v in r] for r in J["Z"]]; J["ys"] = [v * J["scale"] for v in J["y"]]
assert nnls(J["Zs"], J["ys"], J["w"]) == J["beta"] == fr([1, 0])
assert all(v <= J["tol"] for v in score(J["Zs"], J["ys"], J["w"], fr([0, 0])))   # the old rule stops at zero
# exK: a fold vector given together with clusters (folds and clusters numbered from 0)
Kx = dict(cl=[0, 0, 1, 1, 2, 2], good=[0, 0, 1, 1, 0, 0], bad=[0, 1, 0, 1, 0, 1])
respects = lambda cl, f: all(f[i] == f[j] for i in range(len(cl)) for j in range(len(cl)) if cl[i] == cl[j])
assert respects(Kx["cl"], Kx["good"]) and not respects(Kx["cl"], Kx["bad"])
# exL: inner folds of a learner called for one outer fold, with clusters. Twelve rows in six
# clusters; outer fold 1 holds clusters 1 and 4. The learner is given the other seven rows
# and deals the four clusters present among them into two inner folds along a shuffled
# order of those clusters. `ord` is R's `set.seed(0); sample.int(4)` (plda() always uses
# seed 0; bgam() with seed.cv = 0), `rord` is `set.seed(1); sample.int(7)`, the order of
# the seven rows that the row-level folds used before were dealt along.
Lx = dict(cl=[0, 0, 1, 1, 1, 2, 3, 3, 4, 4, 5, 5], outer=[0, 0, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0],
          k=1, K=2, ord=[2, 1, 4, 3], rord=[1, 4, 7, 2, 5, 3, 6])
Lx["tr"] = [i for i in range(12) if Lx["outer"][i] != Lx["k"]]
Lx["ucl"] = list(dict.fromkeys(Lx["cl"][i] for i in Lx["tr"]))        # clusters present, first seen first
Lx["m"] = len(Lx["ucl"])
Lx["cpos"] = {Lx["ucl"][o - 1]: p for p, o in enumerate(Lx["ord"])}     # position of each cluster present
Lx["cfold"] = {c: p % Lx["K"] for c, p in Lx["cpos"].items()}
Lx["fold"] = [Lx["cfold"][Lx["cl"][i]] if i in Lx["tr"] else 0 for i in range(12)]   # 0 outside (unused)
Lx["rfold"] = [0] * 12
for p, o in enumerate(Lx["rord"]):
    Lx["rfold"][Lx["tr"][o - 1]] = p % Lx["K"]
on = lambda rows, cl, f: all(f[i] == f[j] for i in rows for j in rows if cl[i] == cl[j])
assert respects(Lx["cl"], Lx["outer"]) and on(Lx["tr"], Lx["cl"], Lx["fold"])
assert not on(Lx["tr"], Lx["cl"], Lx["rfold"])
assert Lx["cl"][0] == Lx["cl"][1] and Lx["rfold"][0] != Lx["rfold"][1]

# ---- output -----------------------------------------------------------------
q = lambda v: f"{v.numerator}/{v.denominator}" if v.denominator != 1 else f"{v.numerator}"
ql = lambda v: f"({q(v)})" if v < 0 else q(v)
vec = lambda xs: "![" + ", ".join(ql(v) for v in xs) + "]"
mat = lambda M: "![" + ", ".join(vec(r) for r in M) + "]"
ivec = lambda xs: "![" + ", ".join(str(v) for v in xs) + "]"

HEADER = r"""import RR.Meep.Crossfit
import RR.Meep.Folds
import RR.Meep.Inner
import RR.Meep.Stack
import RR.Meep.Calibrate
import RR.Meep.Simple

/-!
# Worked cross-fitting and stacking examples with exact answers

* `exA`: nine rows in three folds with an outcome `y` and a continuous
  treatment `d`; three learners (`olsL`, `meanL`, `originL` of `Simple.lean`).
  Proved: the out-of-fold matrix is that of the definition `oof`; its first
  column is the least-squares fit on the training rows of each fold
  (`RR.Ols.IsOLS`); the raw weights solve the non-negative least-squares
  problem; the normalised weights, ensemble predictions, residuals, losses,
  the `"best"` learner and the residual-on-residual slope are as stated.
* `exW`: the same rows with case weights.
* `exB`: a hand-made out-of-fold matrix with case weights and a weight at zero.
* `exC`: normalisation makes the stack worse than the best single learner.
* `exD`: all raw weights zero, so equal weights.
* `exE`: the stacked prediction of a row depends on its own response.
* `exF`: adding a constant to everything changes the weights.
* `exG`: dealing folds along a shuffled order.
* `exH`: a row with a missing prediction.
* `exI`: an isotonic regression and the calibration map.
* `exJ`: a change of units: the relative stopping rule of `.meep_nnls()`
  accepts the solution in both units; an absolute tolerance accepts the zero
  vector in the small units.
* `exK`: a fold vector with clusters: one that keeps them together, one that
  does not.
* `exL`: the inner folds of a learner called for one outer fold, with
  clusters: the clusters present among its training rows dealt into two inner
  folds, and row-level inner folds that split a cluster.

The same numbers are in `tests/testthat/data/lean-meep-golden.R`, and the
package tests require `meep()` and its internal functions to reproduce them.
The file is generated by `dev/lean/core/golden/meep.py`; do not edit it by hand.
-/

namespace RR.Meep

open Finset

"""

def lean_stack(nm, s, y, w, n, p):
    """Definitions and proofs for one stacking problem; `nm.Z`, `y`, `w` name existing defs."""
    L = []
    d = lambda what, ty, val: L.append(f"def {nm}.{what} : {ty} := {val}")
    d("β", f"Fin {p} → ℚ", vec(s["beta"]))
    d("v", f"Fin {p} → ℚ", vec(s["v"]))
    d("pred", f"Fin {n} → ℚ", vec(s["pred"]))
    d("res", f"Fin {n} → ℚ", vec(s["res"]))
    d("perf", f"Fin {p} → ℚ", vec(s["perf"]))
    a = f"{w} {nm}.Z {y}"
    L.append(f"""
theorem {nm}.kkt : NNKKT {a} {nm}.β := by
  unfold NNKKT; decide +kernel

theorem {nm}.isNNLS : IsNNLS {a} {nm}.β :=
  (isNNLS_iff_kkt (by decide +kernel)).mpr {nm}.kkt

theorem {nm}.stackW_eq : stackW univ {nm}.β = {nm}.v := by decide +kernel

theorem {nm}.pred_eq : ∀ i, applyW (fun j => some ({nm}.Z i j)) {nm}.v = some ({nm}.pred i) := by
  decide +kernel

theorem {nm}.fit_eq : Ols.fit {nm}.Z {nm}.v = {nm}.pred := by decide +kernel

theorem {nm}.res_eq : residual {y} {nm}.pred = {nm}.res := by decide +kernel

theorem {nm}.perf_eq : ∀ j, mse {w} {y} (fun i => {nm}.Z i j) = {nm}.perf j := by
  decide +kernel

theorem {nm}.best : IsBest (fun j => (({nm}.perf j : ℚ) : WithTop ℚ)) {s['best']} := by
  unfold IsBest; decide +kernel

theorem {nm}.wrss_raw : Ols.wrss {a} {nm}.β = {q(s['rss_raw'])} := by decide +kernel

theorem {nm}.wrss_norm : Ols.wrss {a} {nm}.v = {q(s['rss_norm'])} := by decide +kernel
""")
    return "\n".join(L)

def lean_crossfit(nm, e, resp, tag):
    """Cross-fitted example: response `resp` of example `nm`; names carry `tag`."""
    n, K = len(e["x"]), max(e["fold"]) + 1
    s = e[resp + "_fit"]
    t = nm + tag
    L = [f"def {t}.dat : Fin {n} → Row ℚ := fun i => ({nm}.x i, {nm}.{resp} i, {nm}.w i)",
         f"def {t}.coef : Fin {K} → Fin 2 → ℚ := {mat(s['coef'])}",
         f"def {t}.Z : Fin {n} → Fin 3 → ℚ := {mat(s['Z'])}",
         f"""
theorem {t}.normal : ∀ k, Ols.Normal ({nm}.trainW k) {nm}.X {nm}.{resp} ({t}.coef k) := by
  unfold Ols.Normal; decide +kernel

/-- The stored coefficients of fold `k` are the least-squares fit on the rows outside it. -/
theorem {t}.isOLS (k : Fin {K}) : Ols.IsOLS ({nm}.trainW k) {nm}.X {nm}.{resp} ({t}.coef k) :=
  Ols.isOLS_of_normal ({nm}.trainW_nonneg k) ({t}.normal k)

theorem {t}.oof_ols_fit : ∀ i, {t}.Z i 0 = Ols.fit {nm}.X ({t}.coef ({nm}.fold i)) i := by
  decide +kernel

theorem {t}.oof_ols : ∀ i, oof olsL {nm}.fold univ {t}.dat {nm}.x i = some ({t}.Z i 0) := by
  decide +kernel

theorem {t}.oof_mean : ∀ i, oof meanL {nm}.fold univ {t}.dat {nm}.x i = some ({t}.Z i 1) := by
  decide +kernel

theorem {t}.oof_origin : ∀ i, oof originL {nm}.fold univ {t}.dat {nm}.x i = some ({t}.Z i 2) := by
  decide +kernel

/-- Honesty at work: whatever is done to the rows of `i`'s fold, the
out-of-fold least-squares prediction of row `i` is the stated one. -/
theorem {t}.honest (i : Fin {n}) (dat' : Fin {n} → Row ℚ)
    (h : ∀ j, {nm}.fold j ≠ {nm}.fold i → {t}.dat j = dat' j) :
    oof olsL {nm}.fold univ dat' {nm}.x i = some ({t}.Z i 0) := by
  rw [← {t}.oof_ols i]
  exact (oof_honest olsL_local _ _ _ h (fun _ _ => Iff.rfl)).symm
""", lean_stack(t, s, f"{nm}.{resp}", f"{nm}.w", n, 3)]
    return "\n".join(L)

def lean_data(nm, e, resps):
    n, K = len(e["x"]), max(e["fold"]) + 1
    L = [f"def {nm}.x : Fin {n} → ℚ := {vec(e['x'])}"]
    for r in resps:
        L.append(f"def {nm}.{r} : Fin {n} → ℚ := {vec(e[r])}")
    L += [f"def {nm}.w : Fin {n} → ℚ := {vec(e['w'])}",
          f"def {nm}.fold : Fin {n} → Fin {K} := {ivec(e['fold'])}",
          f"def {nm}.X : Fin {n} → Fin 2 → ℚ := fun i => ![1, {nm}.x i]",
          f"/-- The case weights of the training rows of fold `k`, zero for the rows of fold `k`. -/",
          f"def {nm}.trainW (k : Fin {K}) : Fin {n} → ℚ := fun i => if {nm}.fold i ≠ k then {nm}.w i else 0",
          f"\ntheorem {nm}.trainW_nonneg : ∀ k i, 0 ≤ {nm}.trainW k i := by decide +kernel\n"]
    return "\n".join(L)

def lean_plain(nm, e, s=None, y="y", Z="Z", tag=""):
    """A hand-made stacking problem."""
    s = e if s is None else s
    n, p = len(e[Z]), len(e[Z][0])
    t = nm + tag
    L = []
    if not tag:
        L.append(f"def {nm}.w : Fin {n} → ℚ := {vec(e['w'])}")
    L += [f"def {t}.Z : Fin {n} → Fin {p} → ℚ := {mat(e[Z])}",
          f"def {t}.y : Fin {n} → ℚ := {vec(e[y])}",
          lean_stack(t, s, f"{t}.y", f"{nm}.w", n, p)]
    return "\n".join(L)

def lean_all():
    L = [HEADER]
    L.append("/-! ### Example `exA`: outcome and treatment, three folds -/\n")
    L.append(lean_data("exA", A, ("y", "d")))
    L.append(lean_crossfit("exA", A, "y", ""))
    L.append("/-! The treatment of `exA`. -/\n")
    L.append(lean_crossfit("exA", A, "d", ".D"))
    L.append(f"""/-- The residual-on-residual slope of `exA`. -/
theorem exA.theta : Ols.IsOLS (fun _ => (1 : ℚ)) (fun i (_ : Unit) => exA.D.res i) exA.res
    (fun _ => {ql(A['theta'])}) :=
  (slope_eq (by decide +kernel) _).mpr (by decide +kernel)
""")
    L.append("/-! ### Example `exW`: case weights -/\n")
    L.append(lean_data("exW", W, ("y",)))
    L.append(lean_crossfit("exW", W, "y", ""))
    L.append("/-! ### Example `exB`: a weight at zero -/\n")
    L.append(lean_plain("exB", B))
    jz = B["beta"].index(0)
    L.append(f"""/-- Learner {jz} sits at the zero bound with a strictly negative score. -/
theorem exB.at_bound : exB.β {jz} = 0 ∧ Ols.score exB.w exB.Z exB.y exB.β {jz} < 0 := by
  decide +kernel
""")
    L.append("/-! ### Example `exC`: normalisation against the best single learner -/\n")
    L.append(lean_plain("exC", C))
    L.append("""/-- **After the code's normalisation the stack can be worse in sample than
the best single learner.** Learner 0 predicts twice the response and gets the
raw weight `1/2` (a perfect fit); normalised, that is weight `1`, with a sum
of squared errors of `2`, while learner 1 alone has `1`. -/
theorem normalised_can_be_worse :
    ∃ (w : Fin 2 → ℚ) (Z : Fin 2 → Fin 2 → ℚ) (y : Fin 2 → ℚ) (β : Fin 2 → ℚ) (j : Fin 2),
      IsNNLS w Z y β ∧ ∑ i, w i * (y i - Z i j) ^ 2 < Ols.wrss w Z y (stackW univ β) :=
  ⟨exC.w, exC.Z, exC.y, exC.β, 1, exC.isNNLS, by decide +kernel⟩
""")
    L.append("/-! ### Example `exD`: all raw weights zero -/\n")
    L.append(lean_plain("exD", D))
    L.append("""theorem exD.equal : stackW univ exD.β = equalW univ := by decide +kernel
""")
    L.append("/-! ### Example `exE`: the stacked prediction is not honest -/\n")
    L.append(lean_plain("exE", E, E["a"]))
    L.append(lean_plain("exE", E, E["b"], y="y2", tag=".b"))
    L.append("""/-- **The stacked combination is not honest**, although every column is.
Two data sets with the same out-of-fold matrix whose responses differ in row
0 only: the stacking weights differ, and so does the ensemble prediction of
row 0. -/
theorem stack_not_honest :
    ∃ (w : Fin 2 → ℚ) (Z : Fin 2 → Fin 2 → ℚ) (y y' : Fin 2 → ℚ) (β β' : Fin 2 → ℚ),
      (∀ i, i ≠ 0 → y i = y' i) ∧ IsNNLS w Z y β ∧ IsNNLS w Z y' β' ∧
      Ols.fit Z (stackW univ β) 0 ≠ Ols.fit Z (stackW univ β') 0 :=
  ⟨exE.w, exE.Z, exE.y, exE.b.y, exE.β, exE.b.β, by decide +kernel, exE.isNNLS,
    by have := exE.b.isNNLS; exact this, by decide +kernel⟩
""")
    L.append("/-! ### Example `exF`: a constant added to everything -/\n")
    L.append(lean_plain("exF", Fx, Fx["a"]))
    L.append(lean_plain("exF", Fx, Fx["b"], y="y2", Z="Z2", tag=".b"))
    L.append("""/-- **The stacking weights are not invariant to adding a constant** to the
response and to every prediction (they are to a change of scale,
`isNNLS_scale`): there is no intercept and no sum-to-one constraint in the
least-squares problem. -/
theorem exF.shift : (∀ i j, exF.b.Z i j = exF.Z i j + 1) ∧ (∀ i, exF.b.y i = exF.y i + 1) ∧
    stackW univ exF.β ≠ stackW univ exF.b.β := by decide +kernel
""")
    L.append("/-! ### Example `exG`: dealing folds -/\n")
    inv = [G["pos"].index(p) for p in range(7)]
    L.append(f"""/-- The position (from zero) of each row in the shuffled order. -/
def exG.pos : Fin 7 ≃ Fin 7 where
  toFun := {ivec(G['pos'])}
  invFun := {ivec(inv)}
  left_inv := by decide +kernel
  right_inv := by decide +kernel

theorem exG.fold_eq : ∀ i, dealFold 3 exG.pos i = ({ivec(G['fold'])} : Fin 7 → ℕ) i := by
  decide +kernel
""")
    L.append("/-! ### Example `exH`: a missing prediction -/\n")
    row = "![" + ", ".join("none" if v is None else f"some ({q(v)})" for v in H["row"]) + "]"
    L.append(f"""theorem exH.pred_eq :
    applyW ({row} : Fin 3 → Option ℚ) ({vec(H['v'])} : Fin 3 → ℚ) = some ({q(H['pred'])}) := by
  decide +kernel
""")
    L.append("/-! ### Example `exI`: isotonic calibration -/\n")
    m = len(I["xs"])
    hints = ", ".join(f"sq_nonneg (g {i} - {ql(I['yf'][i])})" for i in range(m))
    mono = ", ".join(f"hg (show ({i} : Fin {m}) ≤ {i + 1} by decide)" for i in range(m - 1))
    L.append(f"""def exI.xs : Fin {m} → ℚ := {vec(I['xs'])}
def exI.y : Fin {m} → ℚ := {vec(I['y'])}
def exI.yf : Fin {m} → ℚ := {vec(I['yf'])}
def exI.newp : Fin {len(I['newp'])} → ℚ := {vec(I['newp'])}
def exI.cal : Fin {len(I['newp'])} → ℚ := {vec(I['cal'])}

theorem exI.mono : Monotone exI.yf := by unfold Monotone; decide +kernel

/-- `exI.yf` is the isotonic regression of `exI.y`. -/
theorem exI.isIso : IsIso exI.y exI.yf := by
  refine ⟨exI.mono, fun g hg => ?_⟩
  simp only [Fin.sum_univ_six, exI.y, exI.yf]
  norm_num
  nlinarith [{hints},
    {mono}]

theorem exI.cal_eq : ∀ k, calibrate exI.xs exI.yf ({q(I['lo'])}) ({q(I['hi'])}) (exI.newp k) = exI.cal k := by
  decide +kernel
""")
    L.append("/-! ### Example `exJ`: units and the stopping rule -/\n")
    L.append(lean_plain("exJ", J))
    L.append(f"""def exJ.scale : ℚ := {q(J['scale'])}
def exJ.tol : ℚ := {q(J['tol'])}
/-- The same problem in units a million times smaller. -/
def exJ.s.Z : Fin 3 → Fin 2 → ℚ := fun i j => exJ.scale * exJ.Z i j
def exJ.s.y : Fin 3 → ℚ := fun i => exJ.scale * exJ.y i

/-- In the original units the loop stops at the solution, with the relative
tolerance of `.meep_nnls()`. -/
theorem exJ.stop : LHStopRel exJ.tol exJ.w exJ.Z exJ.y {{0}} exJ.β :=
  ⟨⟨by unfold SuppIn; decide +kernel, by decide +kernel⟩, by decide +kernel,
    by unfold RelSmall; decide +kernel⟩

/-- So it does in the small units (`lhStopRel_scale`). -/
theorem exJ.s.stop : LHStopRel exJ.tol exJ.w exJ.s.Z exJ.s.y {{0}} exJ.β :=
  (lhStopRel_scale exJ.tol exJ.w exJ.Z exJ.y {{0}} exJ.β (by decide +kernel)).mpr exJ.stop

/-- The zero vector, with which the loop starts, is not a stopping state in
either units. -/
theorem exJ.zero_not_stop : ¬ LHStopRel exJ.tol exJ.w exJ.Z exJ.y ∅ 0 ∧
    ¬ LHStopRel exJ.tol exJ.w exJ.s.Z exJ.s.y ∅ 0 := by
  refine ⟨fun h => ?_, fun h => ?_⟩
  · have := h.small 0 (by decide)
    revert this; unfold RelSmall; decide +kernel
  · have := h.small 0 (by decide)
    revert this; unfold RelSmall; decide +kernel

/-- **An absolute tolerance depends on units**: with the fixed `1e-10` the
package used before, the zero vector is a stopping state in the small units
(every score is below the tolerance), and it is not in the original units.
`.meep_nnls()` returned zero there and `meep()` fell back to equal weights. -/
theorem exJ.absolute_depends_on_units :
    LHStop exJ.tol exJ.w exJ.s.Z exJ.s.y ∅ 0 ∧ ¬ LHStop exJ.tol exJ.w exJ.Z exJ.y ∅ 0 := by
  refine ⟨⟨⟨by unfold SuppIn; decide +kernel, by decide +kernel⟩, by decide +kernel,
    by decide +kernel⟩, fun h => ?_⟩
  have := h.small 0 (by decide)
  revert this; decide +kernel

/-- The entering column passes the relative test of a coefficient
(`lh_enter_rel`), here checked directly. -/
theorem exJ.relPos : RelPos exJ.tol exJ.w exJ.Z exJ.y exJ.β 0 ∧
    RelPos exJ.tol exJ.w exJ.s.Z exJ.s.y exJ.β 0 := by
  unfold RelPos; decide +kernel
""")
    L.append("/-! ### Example `exK`: a fold vector and clusters -/\n")
    L.append(f"""def exK.cl : Fin 6 → Fin 3 := {ivec(Kx['cl'])}
def exK.good : Fin 6 → Fin 2 := {ivec(Kx['good'])}
def exK.bad : Fin 6 → Fin 2 := {ivec(Kx['bad'])}

/-- These folds keep the clusters together: `meep()` goes on. -/
theorem exK.good_respects : RespectsClusters exK.cl exK.good := by
  unfold RespectsClusters; decide +kernel

/-- These do not (cluster 0 is in both folds): `meep()` stops. -/
theorem exK.bad_splits : ¬ RespectsClusters exK.cl exK.bad := by
  unfold RespectsClusters; decide +kernel

/-- Row 1, of the cluster of row 0, trains the model that predicts row 0. -/
theorem exK.bad_leak : exK.cl 0 = exK.cl 1 ∧ (1 : Fin 6) ∈ trainRows exK.bad univ (exK.bad 0) := by
  decide +kernel
""")
    L.append("/-! ### Example `exL`: inner folds with clusters -/\n")
    m = Lx["m"]
    cposv = [Lx["cpos"].get(c, 0) for c in range(6)]
    inv = sorted(Lx["cpos"], key=Lx["cpos"].get)
    counts = [sum(1 for c in Lx["cfold"] if Lx["cfold"][c] == k) for k in range(Lx["K"])]
    L.append(f"""def exL.cl : Fin 12 → Fin 6 := {ivec(Lx['cl'])}
/-- The outer folds; they keep the clusters together. -/
def exL.outer : Fin 12 → Fin 2 := {ivec(Lx['outer'])}
/-- The rows the learner is given for outer fold {Lx['k']}. -/
abbrev exL.tr : Finset (Fin 12) := trainRows exL.outer univ {Lx['k']}

theorem exL.outer_respects : RespectsClusters exL.cl exL.outer := by
  unfold RespectsClusters; decide +kernel

theorem exL.tr_eq : exL.tr = {{{', '.join(str(i) for i in Lx['tr'])}}} := by decide +kernel

/-- The clusters present among those rows. -/
theorem exL.clusters : exL.tr.image exL.cl = {{{', '.join(str(c) for c in sorted(Lx['ucl']))}}} := by
  decide +kernel

/-- The position (from zero) of each cluster present in the shuffled order of
those clusters (the entries for the two absent clusters are not used). -/
def exL.cpos : {{c // c ∈ exL.tr.image exL.cl}} ≃ Fin {m} where
  toFun c := ({ivec(cposv)} : Fin 6 → Fin {m}) c.1
  invFun := ![{', '.join(f'⟨{c}, by decide +kernel⟩' for c in inv)}]
  left_inv := by decide +kernel
  right_inv := by decide +kernel

/-- The inner folds (zero for the rows of outer fold {Lx['k']}, which are not given). -/
def exL.inner : Fin 12 → ℕ := {ivec(Lx['fold'])}

theorem exL.inner_eq : ∀ i, subFold {Lx['K']} exL.tr exL.cl exL.cpos i = exL.inner i := by
  decide +kernel

/-- They keep the clusters of the training rows together (`subFold_respects`,
here checked directly). -/
theorem exL.inner_respects : RespectsClustersOn exL.tr exL.cl exL.inner := by
  unfold RespectsClustersOn; decide +kernel

/-- Each inner fold holds two of the four clusters (`card_subFold`). -/
theorem exL.inner_counts : ∀ k : Fin {Lx['K']},
    (univ.filter fun c : {{c // c ∈ exL.tr.image exL.cl}} => (exL.cpos c).val % {Lx['K']} = k.val).card
      = ({ivec(counts)} : Fin {Lx['K']} → ℕ) k := by
  decide +kernel

/-- Inner folds dealt over the seven rows, as before the clusters were passed on. -/
def exL.rowFold : Fin 12 → ℕ := {ivec(Lx['rfold'])}

/-- They split a cluster. -/
theorem exL.rowFold_splits : ¬ RespectsClustersOn exL.tr exL.cl exL.rowFold := by
  unfold RespectsClustersOn; decide +kernel

/-- Rows 0 and 1 are of one cluster, and row 1 trains the inner model that
predicts row 0: `inner_cluster_leak` applies. -/
theorem exL.rowFold_leak : exL.cl 0 = exL.cl 1 ∧
    (1 : Fin 12) ∈ trainRows exL.rowFold exL.tr (exL.rowFold 0) ∧
    2 ≤ (trainRows exL.rowFold exL.tr (exL.rowFold 0)).card := by
  decide +kernel

/-- With the cluster-level inner folds, whatever is done to the data of the
rows of row 0's cluster and of the outer fold, the inner validation
prediction of row 0 stays the same, for every learner that uses its training
rows only. -/
theorem exL.honest {{D α P : Type*}} {{L : Learner (Fin 12) D α P}} (hL : L.Local)
    {{d d' : Fin 12 → D}} (x : Fin 12 → α)
    (hd : ∀ j, exL.outer j ≠ {Lx['k']} → exL.cl j ≠ exL.cl 0 → d j = d' j) :
    oof L (subFold {Lx['K']} exL.tr exL.cl exL.cpos) exL.tr d x 0
      = oof L (subFold {Lx['K']} exL.tr exL.cl exL.cpos) exL.tr d' x 0 :=
  nested_subFold_honest hL exL.outer univ {Lx['k']} {Lx['K']} exL.cpos x (by decide +kernel) hd
""")
    L.append("end RR.Meep\n")
    return "\n".join(L)

# ---- R ----------------------------------------------------------------------
rq = lambda v: "NA" if v is None else q(v)
rvec = lambda xs: "c(" + ", ".join(rq(v) for v in xs) + ")"
rmat = lambda M: f"matrix(c({', '.join(rq(v) for r in M for v in r)}), {len(M)}, {len(M[0])}, byrow = TRUE)"

def r_stack(s):
    return (f"Z = {rmat(s['Z'])},\n      beta = {rvec(s['beta'])}, v = {rvec(s['v'])},\n"
            f"      pred = {rvec(s['pred'])},\n      res = {rvec(s['res'])},\n"
            f"      perf = {rvec(s['perf'])}, best = {s['best'] + 1},\n"
            f"      rss_raw = {q(s['rss_raw'])}, rss_norm = {q(s['rss_norm'])}")

def r_cf(s):
    return f"list(\n      coef = {rmat(s['coef'])},\n      {r_stack(s)})"

def r_plain(e, s=None, y="y", Z="Z"):
    s = e if s is None else s
    return f"list(\n      y = {rvec(e[y])}, w = {rvec(e['w'])},\n      {r_stack(s)})"

def r_all():
    return f"""# Generated by dev/lean/core/golden/meep.py; the same numbers are proved in
# dev/lean/core/RR/Meep/Golden.lean. Do not edit by hand.
# Folds are numbered from 1 here and from 0 in the Lean. The columns of the
# out-of-fold matrices of exA and exW are the learners ols, mean, origin.
list(
  exA = list(
    x = {rvec(A['x'])}, y = {rvec(A['y'])}, d = {rvec(A['d'])},
    folds = {rvec([F(k + 1) for k in A['fold']])},
    outcome = {r_cf(A['y_fit'])},
    treatment = {r_cf(A['d_fit'])},
    theta = {q(A['theta'])}
  ),
  exW = list(
    x = {rvec(W['x'])}, y = {rvec(W['y'])}, w = {rvec(W['w'])},
    folds = {rvec([F(k + 1) for k in W['fold']])},
    outcome = {r_cf(W['y_fit'])}
  ),
  exB = {r_plain(B)},
  exC = {r_plain(C)},
  exD = {r_plain(D)},
  exE = list(a = {r_plain(E, E['a'])},
    b = {r_plain(E, E['b'], y='y2')}),
  exF = list(a = {r_plain(Fx, Fx['a'])},
    b = {r_plain(Fx, Fx['b'], y='y2')}),
  exG = list(n = {G['n']}, K = {G['K']}, ord = {rvec([F(v) for v in G['ord']])},
    folds = {rvec([F(k + 1) for k in G['fold']])}),
  exH = list(row = {rvec(H['row'])}, v = {rvec(H['v'])}, pred = {q(H['pred'])}),
  exI = list(p = {rvec(I['xs'])}, y = {rvec(I['y'])}, yf = {rvec(I['yf'])},
    bounds = {rvec([I['lo'], I['hi']])},
    newp = {rvec(I['newp'])}, cal = {rvec(I['cal'])}),
  exJ = list(scale = {q(J['scale'])}, tol = {q(J['tol'])},
    {r_plain(J)[5:]},
  exK = list(cluster = {rvec([F(v + 1) for v in Kx['cl']])},
    good = {rvec([F(v + 1) for v in Kx['good']])}, bad = {rvec([F(v + 1) for v in Kx['bad']])}),
  exL = list(cluster = {rvec([F(v + 1) for v in Lx['cl']])},
    outer = {rvec([F(v + 1) for v in Lx['outer']])}, k = {Lx['k'] + 1}, K = {Lx['K']},
    train = {rvec([F(i + 1) for i in Lx['tr']])},
    ord = {rvec([F(v) for v in Lx['ord']])}, row_ord = {rvec([F(v) for v in Lx['rord']])},
    inner = {rvec([F(Lx['fold'][i] + 1) for i in Lx['tr']])},
    row_inner = {rvec([F(Lx['rfold'][i] + 1) for i in Lx['tr']])})
)
"""

if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "..", "RR", "Meep", "Golden.lean"), "w") as f:
        f.write(lean_all())
    root = os.path.join(here, "..", "..", "..", "..")
    with open(os.path.join(root, "tests", "testthat", "data", "lean-meep-golden.R"), "w") as f:
        f.write(r_all())
    for nm, s in (("exA.y", A["y_fit"]), ("exA.d", A["d_fit"]), ("exW.y", W["y_fit"]), ("exB", B),
                  ("exC", C), ("exD", D)):
        print(nm, "beta", [q(v) for v in s["beta"]], "v", [q(v) for v in s["v"]],
              "perf", [q(v) for v in s["perf"]], "best", s["best"])
