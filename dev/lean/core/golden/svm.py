"""Worked support vector machine examples with exact rational answers.

Writes RR/Svm/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-svm-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/svm.py
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import os

TAU = F(1, 10 ** 12)

# ---- exact linear algebra ---------------------------------------------------
def solve(M, v):
    """Solve M x = v exactly; None when M is singular."""
    n = len(M)
    A = [list(r) + [v[i]] for i, r in enumerate(M)]
    for c in range(n):
        piv = next((r for r in range(c, n) if A[r][c] != 0), None)
        if piv is None:
            return None
        A[c], A[piv] = A[piv], A[c]
        A[c] = [x / A[c][c] for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                A[r] = [a - A[r][c] * b for a, b in zip(A[r], A[c])]
    return [r[n] for r in A]

def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
            for i in range(len(A))]

def mv(A, v):
    return [sum(a * b for a, b in zip(r, v)) for r in A]

def tr(A):
    return [list(r) for r in zip(*A)]

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))

def ldl(K):
    """K = L diag(d) L' with L unit lower triangular (K positive definite)."""
    n = len(K)
    L = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    d = [F(0)] * n
    for j in range(n):
        d[j] = K[j][j] - sum(L[j][k] ** 2 * d[k] for k in range(j))
        assert d[j] > 0
        for i in range(j + 1, n):
            L[i][j] = (K[i][j] - sum(L[i][k] * L[j][k] * d[k] for k in range(j))) / d[j]
    D = [[d[i] if i == j else F(0) for j in range(n)] for i in range(n)]
    assert mm(mm(L, D), tr(L)) == K
    return L, d

def isqrt_frac(v):
    a, b = isqrt(v.numerator), isqrt(v.denominator)
    assert a * a == v.numerator and b * b == v.denominator
    return F(a, b)

def standardise(X):
    n, p = len(X), len(X[0])
    mu = [sum(X[i][k] for i in range(n)) / n for k in range(p)]
    s = [isqrt_frac(sum((X[i][k] - mu[k]) ** 2 for i in range(n)) / (n - 1)) for k in range(p)]
    return mu, s, [[(X[i][k] - mu[k]) / s[k] for k in range(p)] for i in range(n)]

fr = lambda rows: [[F(v) for v in r] for r in rows]

# ---- the solver's problem (RR/Svm/Basic.lean, Smo.lean, Select.lean) ---------
def grad(Q, p, a):
    return [g + pi for g, pi in zip(mv(Q, a), p)]

def dual(Q, p, a):
    return dot(a, mv(Q, a)) / 2 + dot(p, a)

def is_up(y, C, a, i):
    return (y[i] == 1 and a[i] < C[i]) or (y[i] == -1 and a[i] > 0)

def is_low(y, C, a, i):
    return (y[i] == 1 and a[i] > 0) or (y[i] == -1 and a[i] < C[i])

def viol(Q, p, y, a):
    return [-yi * gi for yi, gi in zip(y, grad(Q, p, a))]

def rho_rule(Q, p, y, C, a):
    """The code's intercept: mean of viol over the coordinates strictly between
    their limits, else the midpoint of the two extremes."""
    n = len(a)
    v = viol(Q, p, y, a)
    free = [i for i in range(n) if 0 < a[i] < C[i]]
    if free:
        return sum(v[i] for i in free) / len(free)
    ups = [v[i] for i in range(n) if is_up(y, C, a, i)]
    lows = [v[i] for i in range(n) if is_low(y, C, a, i)]
    if ups and lows:
        return (max(ups) + min(lows)) / 2
    return max(ups) if ups else min(lows)

def kkt(Q, p, y, C, a, rho):
    g = grad(Q, p, a)
    return all((not a[i] < C[i] or g[i] + rho * y[i] >= 0)
               and (not a[i] > 0 or g[i] + rho * y[i] <= 0) for i in range(len(a)))

def solve_qp(Q, p, y, C, delta=F(0)):
    """Exact solution by trying every split into {0, between, C}."""
    n = len(p)
    found = []
    for state in product((0, 1, 2), repeat=n):
        fre = [i for i in range(n) if state[i] == 1]
        a = [C[i] if state[i] == 2 else F(0) for i in range(n)]
        if fre:
            k = len(fre)
            M = [[Q[i][j] for j in fre] + [y[i]] for i in fre] + [[y[j] for j in fre] + [F(0)]]
            rhs = [-(p[i] + sum(Q[i][j] * a[j] for j in range(n))) for i in fre]
            rhs.append(delta - dot(y, a))
            sol = solve(M, rhs)
            if sol is None:
                continue
            for i, v in zip(fre, sol[:k]):
                a[i] = v
            if not all(0 < a[i] < C[i] for i in fre):
                continue
        if dot(y, a) != delta:
            continue
        v = viol(Q, p, y, a)
        ups = [v[i] for i in range(n) if is_up(y, C, a, i)]
        lows = [v[i] for i in range(n) if is_low(y, C, a, i)]
        if ups and lows and max(ups) > min(lows):
            continue
        rho = rho_rule(Q, p, y, C, a)
        assert kkt(Q, p, y, C, a, rho)
        if a not in [f[0] for f in found]:
            found.append((a, rho))
    assert len(found) == 1, found
    return found[0]

def eta(Q, y, i, j):
    return Q[i][i] + Q[j][j] - 2 * y[i] * y[j] * Q[i][j]

def sel_i(Q, p, y, C, a):
    v = viol(Q, p, y, a)
    best = None
    for k in range(len(a)):
        if is_up(y, C, a, k) and (best is None or v[k] > v[best]):
            best = k
    return best

def sel_j(Q, p, y, C, a, i):
    v = viol(Q, p, y, a)
    best, bs = None, None
    for k in range(len(a)):
        if is_low(y, C, a, k) and v[k] < v[i]:
            e = eta(Q, y, i, k)
            sc = (v[i] - v[k]) ** 2 / (e if e > 0 else TAU)
            if best is None or sc > bs:
                best, bs = k, sc
    return best

def smo_step(Q, p, y, C, a, i, j):
    v = viol(Q, p, y, a)
    b, e = v[i] - v[j], eta(Q, y, i, j)
    ru = C[i] - a[i] if y[i] == 1 else a[i]
    rl = a[j] if y[j] == 1 else C[j] - a[j]
    t = min(ru, rl)
    if e > 0:
        t = min(b / e, t)
    out = list(a)
    out[i] += t * y[i]
    out[j] -= t * y[j]
    return out

def trace(Q, p, y, C, steps):
    a = [F(0)] * len(p)
    out = []
    for _ in range(steps):
        v = viol(Q, p, y, a)
        i = sel_i(Q, p, y, C, a)
        j = sel_j(Q, p, y, C, a, i)
        if j is None:
            break
        # the choice must not hang on a near-tie that rounding could flip
        ups = sorted((v[k] for k in range(len(a)) if is_up(y, C, a, k)), reverse=True)
        assert len(ups) < 2 or ups[0] == ups[1] or ups[0] - ups[1] > F(1, 1000)
        a2 = smo_step(Q, p, y, C, a, i, j)
        assert dual(Q, p, a2) < dual(Q, p, a)
        out.append((i, j, a2))
        a = a2
    return out

hinge = lambda t: max(F(0), 1 - t)

def svc(K, y, C):
    n = len(y)
    Q = [[y[i] * y[j] * K[i][j] for j in range(n)] for i in range(n)]
    p = [F(-1)] * n
    a, rho = solve_qp(Q, p, y, C)
    coef = [a[i] * y[i] for i in range(n)]
    dec = [v + rho for v in mv(K, coef)]
    d = dual(Q, p, a)
    pr = dot(coef, mv(K, coef)) / 2 + sum(C[i] * hinge(y[i] * dec[i]) for i in range(n))
    assert pr == -d
    return dict(n=n, K=K, y=y, C=C, Q=Q, p=p, a=a, rho=rho, coef=coef, dec=dec, dual=d)

# ---- exA: two classes, linear kernel, raw data -------------------------------
def ex_a():
    X = fr([[1, 2], [2, 3], [3, 3], [2, 1], [3, 2], [1, 0], [1, 3]])
    y = [F(v) for v in (1, 1, 1, -1, -1, -1, -1)]
    n = len(y)
    C = [F(1)] * n
    K = [[dot(X[i], X[j]) for j in range(n)] for i in range(n)]
    e = svc(K, y, C)
    w = [sum(e["coef"][i] * X[i][k] for i in range(n)) for k in range(2)]
    Xnew = fr([[0, 0], [1, 3], [3, 1], [F(5, 2), F(5, 2)]])
    decnew = [dot(x, w) + e["rho"] for x in Xnew]
    tr_ = trace(e["Q"], e["p"], y, C, 50)
    assert tr_[-1][2] == e["a"] and len(tr_) == 5      # the solver arrives exactly
    e.update(X=X, w=w, Xnew=Xnew, decnew=decnew, trace=tr_)
    return e

# ---- exB: polynomial kernel, scaled data, a cost per row ---------------------
def ex_b():
    X = fr([[1, 2], [1, 0], [3, 1], [5, 2], [5, 0]])
    y = [F(v) for v in (1, -1, 1, -1, -1)]
    cost, cw, wts = F(2), {1: F(3, 2), -1: F(1)}, [F(1), F(1, 2), F(1), F(2), F(1)]
    n = len(y)
    C = [cost * cw[int(y[i])] * wts[i] for i in range(n)]
    mu, s, Xs = standardise(X)
    ker = lambda u, v: (dot(u, v) + 1) ** 2
    K = [[ker(Xs[i], Xs[j]) for j in range(n)] for i in range(n)]
    L, dl = ldl(K)
    e = svc(K, y, C)
    Xnew = fr([[2, 1], [5, 3], [0, F(1, 2)]])
    Xns = [[(x[k] - mu[k]) / s[k] for k in range(2)] for x in Xnew]
    decnew = [sum(e["coef"][j] * ker(x, Xs[j]) for j in range(n)) + e["rho"] for x in Xns]
    e.update(X=X, mu=mu, s=s, Xs=Xs, L=L, dl=dl, cost=cost, cw=[cw[1], cw[-1]], wts=wts,
             Xnew=Xnew, decnew=decnew)
    return e

# ---- exC: regression, linear kernel, raw data --------------------------------
def ex_c():
    X = fr([[0], [1], [2], [3], [4], [5]])
    z = [F(v) for v in (0, 2, 1, 3, 6, 4)]
    n = len(z)
    eps, C = F(1, 2), [F(1, 2)] * n
    K = [[dot(X[i], X[j]) for j in range(n)] for i in range(n)]
    sg = [F(1)] * n + [F(-1)] * n
    Q = [[sg[s] * sg[t] * K[s % n][t % n] for t in range(2 * n)] for s in range(2 * n)]
    p = [eps - v for v in z] + [eps + v for v in z]
    a, rho = solve_qp(Q, p, sg, C + C)
    beta = [a[i] - a[n + i] for i in range(n)]
    fit = [v + rho for v in mv(K, beta)]
    d = dual(Q, p, a)
    pr = dot(beta, mv(K, beta)) / 2 + sum(C[i] * max(F(0), abs(z[i] - fit[i]) - eps)
                                          for i in range(n))
    assert pr == -d
    w = [sum(beta[i] * X[i][0] for i in range(n))]
    Xnew = fr([[-1], [F(5, 2)], [7]])
    pred = [dot(x, w) + rho for x in Xnew]
    return dict(n=n, X=X, z=z, eps=eps, C=C, K=K, al=a[:n], ar=a[n:], rho=rho, beta=beta,
                fit=fit, dual=d, w=w, Xnew=Xnew, pred=pred)

# ---- exD: three classes, one machine per pair, a vote -------------------------
def ex_d():
    X = fr([[0, 0], [1, 0], [0, 1], [4, 0], [5, 1], [4, 1], [2, 4], [3, 5], [2, 5]])
    cls = [0, 0, 0, 1, 1, 1, 2, 2, 2]
    cost = F(1)
    Xnew = fr([[1, 1], [4, 2], [2, 3], [F(11, 4), F(2)], [F(9, 4), F(7, 4)]])
    pairs = {}
    for c, d in ((0, 1), (0, 2), (1, 2)):
        idx = [i for i in range(len(cls)) if cls[i] in (c, d)]
        Xp = [X[i] for i in idx]
        yp = [F(1) if cls[i] == c else F(-1) for i in idx]
        n = len(idx)
        K = [[dot(Xp[i], Xp[j]) for j in range(n)] for i in range(n)]
        e = svc(K, yp, [cost] * n)
        w = [sum(e["coef"][i] * Xp[i][k] for i in range(n)) for k in range(2)]
        e.update(X=Xp, idx=idx, w=w, decnew=[dot(x, w) + e["rho"] for x in Xnew])
        pairs[(c, d)] = e
    win, votes, pred = [], [], []
    for r in range(len(Xnew)):
        W = [[False] * 3 for _ in range(3)]
        for (c, d), e in pairs.items():
            W[c][d] = e["decnew"][r] > 0
        v = [sum(1 for d in range(3) if c < d and W[c][d]) +
             sum(1 for d in range(3) if d < c and not W[d][c]) for c in range(3)]
        win.append(W); votes.append(v); pred.append(v.index(max(v)))
    assert any(v == [1, 1, 1] for v in votes), votes     # a three-way tie is covered
    # no decision value of a new row sits exactly on a boundary
    assert all(v != 0 for e in pairs.values() for v in e["decnew"])
    return dict(X=X, cls=cls, Xnew=Xnew, pairs=pairs, win=win, votes=votes, pred=pred)

A, B, Cx, D = ex_a(), ex_b(), ex_c(), ex_d()

# ---- output ------------------------------------------------------------------
q = lambda v: f"{v.numerator}/{v.denominator}" if v.denominator != 1 else f"{v.numerator}"
ql = lambda v: f"({q(v)})" if v < 0 else q(v)
vec = lambda xs: "![" + ", ".join(ql(v) for v in xs) + "]"
mat = lambda M: "![" + ", ".join(vec(r) for r in M) + "]"

def wrap(s, width=98, indent="  "):
    if len(s) <= width:
        return s
    out, line = [], ""
    for tok in s.split(", "):
        add = tok if not line else line + ", " + tok
        if len(add) > width and line:
            out.append(line + ",")
            line = indent + tok
        else:
            line = add
    out.append(line)
    return "\n".join(out)

L = []
def dv(name, n, xs):
    L.append(wrap(f"def {name} : Fin {n} → ℚ := {vec(xs)}"))
def dm(name, n, m, M):
    L.append(wrap(f"def {name} : Matrix (Fin {n}) (Fin {m}) ℚ := {mat(M)}"))
def df(name, n, m, M):
    L.append(wrap(f"def {name} : Fin {n} → Fin {m} → ℚ := {mat(M)}"))
def ds(name, v):
    L.append(f"def {name} : ℚ := {q(v)}")
def thm(name, stmt, proof="by decide +kernel", doc=None):
    L.append("")
    if doc:
        L.append(f"/-- {doc} -/")
    s = f"theorem {name} : {stmt} := {proof}"
    if len(s) > 100:
        s = f"theorem {name} :\n    {stmt} :=\n  {proof}"
    L.append(s)

HEADER = r"""import RR.Svm.Select

/-!
# Worked support vector machine examples with exact answers

Four small examples on the rationals.

* `exA`: `svm(x, y, kernel = "linear", cost = 1, scale = FALSE)` for two
  classes that overlap: the solution (feasible, margin conditions, hence a
  global minimiser of the solver's problem and of the regularised hinge
  loss), the intercept rule, coefficients, weight vector, decision values on
  the training rows and on new rows, both objective values, and the first
  four steps of the solver from zero, each with the pair the selection rule
  picks.
* `exB`: `svm(x, y, kernel = "polynomial", degree = 2, gamma = 1, coef0 = 1,
  cost = 2, class.weights = , weights = )` with scaled predictors: means and
  standard deviations, the kernel matrix with a factorisation proving it
  positive semidefinite, a different cost for every row, the solution and the
  decision values of new rows.
* `exC`: regression, `svm(x, z, kernel = "linear", cost = 1/2, epsilon = 1/2,
  scale = FALSE)`: the two coordinates per row, the tube conditions,
  optimality for the regularised epsilon-insensitive loss, fitted values and
  predictions.
* `exD`: three classes: the machine of every pair (each proved optimal), the
  decision values of five new rows, who wins each pair, the votes and the
  predicted class, with a three-way tie that goes to the first class.

The same numbers are in `tests/testthat/data/lean-svm-golden.R`, and the
package tests require the code to reproduce them. The file is generated by
`golden/svm.py`; do not edit it by hand.
-/

set_option linter.unusedVariables false
set_option maxRecDepth 100000

namespace RR.Svm

open Matrix
open RR.Krls (PSD kmat linKer polyKer stdX linK_psd psd_of_factor)
"""
L.append(HEADER)

def emit_svc(nm, e, Kdef=True):
    """Definitions and theorems shared by every two-class fit; `nm.K`, `nm.psd`
    must be provided by the caller."""
    n = e["n"]
    dv(f"{nm}.y", n, e["y"]); dv(f"{nm}.C", n, e["C"]); dv(f"{nm}.a", n, e["a"])
    ds(f"{nm}.rho", e["rho"])
    dv(f"{nm}.coef", n, e["coef"]); dv(f"{nm}.decv", n, e["dec"])
    Qs = f"(svcQ {nm}.K {nm}.y)"
    P = "(fun _ => -1)"
    thm(f"{nm}.labels", f"∀ i, {nm}.y i = 1 ∨ {nm}.y i = -1")
    thm(f"{nm}.feas", f"Feas {nm}.y {nm}.C 0 {nm}.a")
    thm(f"{nm}.margin", f"Margin {nm}.K {nm}.y {nm}.C {nm}.a {nm}.rho")
    thm(f"{nm}.isMin", f"IsMin {Qs} {P} {nm}.y {nm}.C 0 {nm}.a",
        f"kkt_isMin (svcQ_psd {nm}.psd _) {nm}.feas ((kkt_iff_margin _ _ _ _ _).mpr {nm}.margin)",
        doc="The solution of the solver's problem.")
    thm(f"{nm}.primal_min",
        f"∀ (β : Fin {n} → ℚ) (b : ℚ), primal {nm}.K {nm}.y {nm}.C (coefs {nm}.y {nm}.a) {nm}.rho\n"
        f"      ≤ primal {nm}.K {nm}.y {nm}.C β b",
        f"svc_primal_min {nm}.psd {nm}.feas {nm}.margin",
        doc="The fit minimises the regularised hinge loss.")
    thm(f"{nm}.rho_rule",
        f"∀ i, 0 < {nm}.a i → {nm}.a i < {nm}.C i → viol {Qs} {P} {nm}.y {nm}.a i = {nm}.rho",
        doc="The intercept is `viol i` at every coordinate strictly between its limits.")
    thm(f"{nm}.coef_eq", f"coefs {nm}.y {nm}.a = {nm}.coef")
    thm(f"{nm}.dec_eq", f"dec {nm}.K {nm}.y {nm}.a {nm}.rho = {nm}.decv")
    thm(f"{nm}.dual_eq", f"dual {Qs} {P} {nm}.a = {ql(e['dual'])}")
    thm(f"{nm}.primal_eq",
        f"primal {nm}.K {nm}.y {nm}.C (coefs {nm}.y {nm}.a) {nm}.rho = {ql(-e['dual'])}")

# exA
e = A
n = e["n"]
L.append("/-! ### Example `exA` -/\n")
df("exA.X", n, 2, e["X"]); dm("exA.K", n, n, e["K"])
thm("exA.K_eq", "kmat linKer exA.X = exA.K")
thm("exA.psd", "PSD exA.K", "exA.K_eq ▸ linK_psd exA.X")
L.append("")
emit_svc("exA", e)
L.append("")
dv("exA.w", 2, e["w"])
df("exA.Xnew", len(e["Xnew"]), 2, e["Xnew"]); dv("exA.decnew", len(e["Xnew"]), e["decnew"])
thm("exA.w_eq", "linW exA.X exA.y exA.a = exA.w")
thm("exA.decNew_eq",
    "(fun r => decNew linKer exA.X exA.y exA.a exA.rho (exA.Xnew r)) = exA.decnew")
thm("exA.lin_min",
    "∀ (w : Fin 2 → ℚ) (b : ℚ), linPrimal exA.X exA.y exA.C (linW exA.X exA.y exA.a) exA.rho\n"
    "      ≤ linPrimal exA.X exA.y exA.C w b",
    "lin_primal_min exA.X exA.feas (by rw [exA.K_eq]; exact exA.margin)",
    doc="The weights minimise the soft-margin objective over all weight vectors.")
L.append("")
L.append("/-! The run of the solver from zero. -/\n")
L.append(f"def exA.tau : ℚ := {q(TAU)}")
dv("exA.a0", n, [F(0)] * n)
QA = "(svcQ exA.K exA.y)"
for s, (i, j, a2) in enumerate(e["trace"], start=1):
    dv(f"exA.a{s}", n, a2)
    prev = f"exA.a{s - 1}"
    thm(f"exA.step{s}_i", f"IsSelI {QA} (fun _ => -1) exA.y exA.C {prev} {i}")
    thm(f"exA.step{s}_j", f"IsSelJ exA.tau {QA} (fun _ => -1) exA.y exA.C {prev} {i} {j}")
    thm(f"exA.step{s}", f"smo {QA} (fun _ => -1) exA.y exA.C {prev} {i} {j} = exA.a{s}")
    thm(f"exA.dual{s}", f"dual {QA} (fun _ => -1) exA.a{s} = {ql(dual(e['Q'], e['p'], a2))}")
thm("exA.arrives", f"exA.a{len(e['trace'])} = exA.a", doc="The run ends at the solution.")

# exB
e = B
n = e["n"]
L.append("\n/-! ### Example `exB` -/\n")
df("exB.X", n, 2, e["X"]); dv("exB.mu", 2, e["mu"]); dv("exB.s", 2, e["s"])
df("exB.Xs", n, 2, e["Xs"]); dm("exB.K", n, n, e["K"])
dm("exB.L", n, n, e["L"]); dv("exB.dl", n, e["dl"])
ds("exB.cost", e["cost"]); dv("exB.wts", n, e["wts"])
thm("exB.mean_x", f"∀ k, {n} * exB.mu k = ∑ i, exB.X i k")
thm("exB.sd_x", f"∀ k, 0 < exB.s k ∧ {n - 1} * exB.s k ^ 2 = ∑ i, (exB.X i k - exB.mu k) ^ 2")
thm("exB.Xs_eq", "(fun i => stdX exB.mu exB.s (exB.X i)) = exB.Xs")
thm("exB.K_eq", "kmat (polyKer 1 2) exB.Xs = exB.K")
thm("exB.K_factor", "exB.L * Matrix.diagonal exB.dl * exB.Lᵀ = exB.K")
thm("exB.dl_nonneg", "∀ k, 0 ≤ exB.dl k")
thm("exB.psd", "PSD exB.K", "exB.K_factor ▸ psd_of_factor exB.L exB.dl_nonneg")
L.append("")
emit_svc("exB", e)
thm("exB.C_eq",
    f"∀ i, exB.C i = exB.cost * (if exB.y i = 1 then {ql(e['cw'][0])} else {ql(e['cw'][1])}) * exB.wts i",
    doc="The cost of a row is `cost` times its class weight times its weight.")
L.append("")
df("exB.Xnew", len(e["Xnew"]), 2, e["Xnew"]); dv("exB.decnew", len(e["Xnew"]), e["decnew"])
thm("exB.decNew_eq",
    "(fun r => decNew (polyKer 1 2) exB.Xs exB.y exB.a exB.rho (stdX exB.mu exB.s (exB.Xnew r)))\n"
    "      = exB.decnew")

# exC
e = Cx
n = e["n"]
L.append("\n/-! ### Example `exC` -/\n")
df("exC.X", n, 1, e["X"]); dm("exC.K", n, n, e["K"]); dv("exC.z", n, e["z"])
dv("exC.C", n, e["C"]); ds("exC.eps", e["eps"])
dv("exC.al", n, e["al"]); dv("exC.ar", n, e["ar"])
L.append(f"def exC.a : Fin {n} ⊕ Fin {n} → ℚ := Sum.elim exC.al exC.ar")
ds("exC.rho", e["rho"]); dv("exC.betav", n, e["beta"]); dv("exC.fit", n, e["fit"])
S = f"(sgn : Fin {n} ⊕ Fin {n} → ℚ)"
thm("exC.K_eq", "kmat linKer exC.X = exC.K")
thm("exC.psd", "PSD exC.K", "exC.K_eq ▸ linK_psd exC.X")
thm("exC.feas", f"Feas {S} (svrC exC.C) 0 exC.a")
thm("exC.tube", "Tube exC.K exC.z exC.eps exC.C exC.a exC.rho")
thm("exC.isMin", f"IsMin (svrQ exC.K) (svrP exC.z exC.eps) {S} (svrC exC.C) 0 exC.a",
    "kkt_isMin (svrQ_psd exC.psd) exC.feas ((kkt_iff_tube _ _ _ _ _ _).mpr exC.tube)",
    doc="The solution of the solver's problem.")
thm("exC.primal_min",
    f"∀ (β : Fin {n} → ℚ) (b : ℚ), primalR exC.K exC.z exC.eps exC.C (beta exC.a) exC.rho\n"
    "      ≤ primalR exC.K exC.z exC.eps exC.C β b",
    "svr_primal_min exC.psd (by decide +kernel) exC.feas exC.tube",
    doc="The fit minimises the regularised epsilon-insensitive loss.")
thm("exC.beta_eq", "beta exC.a = exC.betav")
thm("exC.fit_eq", "(fun i => (exC.K *ᵥ beta exC.a) i + exC.rho) = exC.fit")
thm("exC.dual_eq", f"dual (svrQ exC.K) (svrP exC.z exC.eps) exC.a = {ql(e['dual'])}")
thm("exC.primal_eq",
    f"primalR exC.K exC.z exC.eps exC.C (beta exC.a) exC.rho = {ql(-e['dual'])}")
L.append("")
df("exC.Xnew", len(e["Xnew"]), 1, e["Xnew"]); dv("exC.pred", len(e["Xnew"]), e["pred"])
thm("exC.pred_eq",
    "(fun r => ∑ j, beta exC.a j * linKer (exC.Xnew r) (exC.X j) + exC.rho) = exC.pred")

# exD
e = D
L.append("\n/-! ### Example `exD` -/\n")
nn = len(e["Xnew"])
df("exD.Xnew", nn, 2, e["Xnew"])
for (c, d), pe in e["pairs"].items():
    nm = f"exD{c}{d}"
    n = pe["n"]
    L.append("")
    df(f"{nm}.X", n, 2, pe["X"]); dm(f"{nm}.K", n, n, pe["K"])
    thm(f"{nm}.K_eq", f"kmat linKer {nm}.X = {nm}.K")
    thm(f"{nm}.psd", f"PSD {nm}.K", f"{nm}.K_eq ▸ linK_psd {nm}.X")
    L.append("")
    emit_svc(nm, pe)
    L.append("")
    dv(f"{nm}.decnew", nn, pe["decnew"])
    thm(f"{nm}.decNew_eq",
        f"(fun r => decNew linKer {nm}.X {nm}.y {nm}.a {nm}.rho (exD.Xnew r)) = {nm}.decnew")
L.append("")
bl = lambda b: "true" if b else "false"
L.append(wrap(f"def exD.win : Fin {nn} → Fin 3 → Fin 3 → Bool := ![" + ", ".join(
    "![" + ", ".join("![" + ", ".join(bl(x) for x in r) + "]" for r in W) + "]"
    for W in e["win"]) + "]"))
L.append(wrap(f"def exD.tally : Fin {nn} → Fin 3 → ℕ := ![" + ", ".join(
    "![" + ", ".join(str(x) for x in v) + "]" for v in e["votes"]) + "]"))
L.append(f"def exD.pred : Fin {nn} → Fin 3 := ![" + ", ".join(str(x) for x in e["pred"]) + "]")
thm("exD.win_eq",
    "∀ r, exD.win r 0 1 = decide (0 < exD01.decnew r) ∧ exD.win r 0 2 = decide (0 < exD02.decnew r)\n"
    "      ∧ exD.win r 1 2 = decide (0 < exD12.decnew r)",
    doc="Class `c` wins the pair `(c, d)` when the decision value is positive.")
thm("exD.votes_eq", "∀ r c, votes (exD.win r) c = exD.tally r c")
thm("exD.pred_eq", "∀ r, IsPred (exD.tally r) (exD.pred r)")
L.append("\nend RR.Svm\n")

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "..", "RR", "Svm", "Golden.lean"), "w") as f:
    f.write("\n".join(L))

# ---- R ----------------------------------------------------------------------
rq = q
rv = lambda xs: "c(" + ", ".join(rq(v) for v in xs) + ")"
ri = lambda xs: "c(" + ", ".join(str(int(v)) for v in xs) + ")"
def rm(M):
    return (f"matrix(c({', '.join(rq(v) for r in M for v in r)}), {len(M)}, {len(M[0])}, "
            "byrow = TRUE)")
def rlist(name, items, ind="  "):
    body = ",\n".join(f"{ind}  {k} = {v}" for k, v in items)
    return f"{ind}{name} = list(\n{body}\n{ind})"

def r_svc(e):
    return [("y", rv(e["y"])), ("C", rv(e["C"])), ("K", rm(e["K"])), ("a", rv(e["a"])),
            ("rho", rq(e["rho"])), ("coef", rv(e["coef"])), ("dec", rv(e["dec"])),
            ("dual", rq(e["dual"]))]

R = ["# Generated by dev/lean/core/golden/svm.py; the same numbers are proved in",
     "# dev/lean/core/RR/Svm/Golden.lean. Do not edit by hand.",
     "list("]
e = A
tr_items = ",\n".join(
    f"      list(i = {i + 1}, j = {j + 1}, a = {rv(a2)}, dual = {rq(dual(e['Q'], e['p'], a2))})"
    for i, j, a2 in e["trace"])
ra = rlist("exA", [("x", rm(e["X"]))] + r_svc(e) + [
    ("w", rv(e["w"])), ("newx", rm(e["Xnew"])), ("decnew", rv(e["decnew"])),
    ("trace", "list(\n" + tr_items + "\n    )")])
e = B
rb = rlist("exB", [("x", rm(e["X"])), ("mu", rv(e["mu"])), ("s", rv(e["s"])), ("cost", rq(e["cost"])),
                   ("class_weights", rv(e["cw"])), ("weights", rv(e["wts"]))] + r_svc(e) + [
    ("newx", rm(e["Xnew"])), ("decnew", rv(e["decnew"]))])
e = Cx
rc = rlist("exC", [("x", rm(e["X"])), ("z", rv(e["z"])), ("eps", rq(e["eps"])), ("C", rv(e["C"])),
                   ("K", rm(e["K"])), ("al", rv(e["al"])), ("ar", rv(e["ar"])), ("rho", rq(e["rho"])),
                   ("beta", rv(e["beta"])), ("fit", rv(e["fit"])), ("dual", rq(e["dual"])),
                   ("w", rv(e["w"])), ("newx", rm(e["Xnew"])), ("pred", rv(e["pred"]))])
e = D
pl = ",\n".join(rlist(f"p{c + 1}{d + 1}", [("idx", ri([i + 1 for i in pe["idx"]]))] + r_svc(pe) +
                      [("w", rv(pe["w"])), ("decnew", rv(pe["decnew"]))], ind="      ")
                for (c, d), pe in e["pairs"].items())
rd = rlist("exD", [("x", rm(e["X"])), ("cls", ri([c + 1 for c in e["cls"]])),
                   ("newx", rm(e["Xnew"])), ("pairs", "list(\n" + pl + "\n    )"),
                   ("votes", f"matrix(c({', '.join(str(x) for v in e['votes'] for x in v)}), "
                             f"{len(e['votes'])}, 3, byrow = TRUE)"),
                   ("pred", ri([p + 1 for p in e["pred"]]))])
R.append(",\n".join([ra, rb, rc, rd]))
R.append(")")
with open(os.path.join(here, "..", "..", "..", "..", "tests", "testthat", "data",
                       "lean-svm-golden.R"), "w") as f:
    f.write("\n".join(R) + "\n")
