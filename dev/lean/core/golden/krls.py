"""Worked kernel regularised least squares examples with exact rational answers.

Writes RR/Krls/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-krls-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/krls.py
"""
from fractions import Fraction as F
import os

# ---- exact linear algebra ---------------------------------------------------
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

def tr(A):
    return [list(r) for r in zip(*A)]

def eye(n, t=F(1)):
    return [[t if i == j else F(0) for j in range(n)] for i in range(n)]

def madd(A, B):
    return [[a + b for a, b in zip(r, s)] for r, s in zip(A, B)]

def diag(d):
    return [[d[i] if i == j else F(0) for j in range(len(d))] for i in range(len(d))]

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))

def ldl(K):
    """K = L diag(d) L' with L unit lower triangular (K positive definite)."""
    n = len(K)
    L = eye(n)
    d = [F(0)] * n
    for j in range(n):
        d[j] = K[j][j] - sum(L[j][k] ** 2 * d[k] for k in range(j))
        assert d[j] > 0
        for i in range(j + 1, n):
            L[i][j] = (K[i][j] - sum(L[i][k] * L[j][k] * d[k] for k in range(j))) / d[j]
    assert mm(mm(L, diag(d)), tr(L)) == K
    return L, d

def isqrt_frac(v):
    """Exact square root of a rational that is a square."""
    from math import isqrt
    a, b = isqrt(v.numerator), isqrt(v.denominator)
    assert a * a == v.numerator and b * b == v.denominator
    return F(a, b)

def standardise(X, y):
    n, p = len(X), len(X[0])
    mu = [sum(X[i][k] for i in range(n)) / n for k in range(p)]
    s = [isqrt_frac(sum((X[i][k] - mu[k]) ** 2 for i in range(n)) / (n - 1)) for k in range(p)]
    my = sum(y) / n
    sy = isqrt_frac(sum((v - my) ** 2 for v in y) / (n - 1))
    Xs = [[(X[i][k] - mu[k]) / s[k] for k in range(p)] for i in range(n)]
    ys = [(v - my) / sy for v in y]
    return mu, s, my, sy, Xs, ys

def standardise_w(X, y, w):
    """With weights: weighted means, and standard deviations from the weights
    rescaled to mean one with divisor n - 1 (`wmean`, `wvar` in Weights.lean)."""
    n, p = len(X), len(X[0])
    W = sum(w)
    wm = lambda v: sum(w[i] * v[i] for i in range(n)) / W
    wv = lambda v, m: sum(w[i] * (v[i] - m) ** 2 for i in range(n)) / W * n / (n - 1)
    cols = [[X[i][k] for i in range(n)] for k in range(p)]
    mu = [wm(c) for c in cols]
    s = [isqrt_frac(wv(cols[k], mu[k])) for k in range(p)]
    my = wm(y)
    sy = isqrt_frac(wv(y, my))
    Xs = [[(X[i][k] - mu[k]) / s[k] for k in range(p)] for i in range(n)]
    ys = [(v - my) / sy for v in y]
    return mu, s, my, sy, Xs, ys

fr = lambda rows: [[F(v) for v in r] for r in rows]

# ---- exA: a given kernel matrix, the eigen route -----------------------------
def ex_a():
    n = 4
    Q = [[F(v, 2) for v in r] for r in
         ((1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1))]
    d = [F(2), F(1), F(1, 2), F(1, 2)]
    K = mm(mm(Q, diag(d)), tr(Q))
    assert mm(Q, tr(Q)) == eye(n) and all(K[i][i] == 1 for i in range(n))
    assert all(0 < K[i][j] <= 1 for i in range(n) for j in range(n))
    lam = F(1, 2)
    y = [F(1), F(-1), F(2), F(0)]
    X = fr([[0, 1], [1, 0], [2, 2], [F(1, 2), -1]])
    sigma = F(2)
    Gi = inv(madd(K, eye(n, lam)))
    c = mv(Gi, y)
    fit = mv(K, c)
    loo = [c[i] / Gi[i][i] for i in range(n)]
    # the refit without observation i, done directly, has the same residual
    for i in range(n):
        idx = [j for j in range(n) if j != i]
        Ksub = [[K[a][b] for b in idx] for a in idx]
        b = mv(inv(madd(Ksub, eye(n - 1, lam))), [y[a] for a in idx])
        assert y[i] - sum(K[i][j] * bj for j, bj in zip(idx, b)) == loo[i]
    Le = sum(v ** 2 for v in loo)
    S = mm(K, Gi)
    effdf = sum(S[i][i] for i in range(n))
    assert effdf == sum(dk / (dk + lam) for dk in d)
    rss = sum((y[i] - fit[i]) ** 2 for i in range(n))
    gcv = rss / n / (1 - effdf / n) ** 2
    s2 = rss / n
    Vc = [[s2 * v for v in r] for r in mm(Gi, Gi)]
    Vf = mm(mm(K, Vc), K)
    p = 2
    deriv = [[F(-2) / sigma * sum((X[i][k] - X[j][k]) * K[i][j] * c[j] for j in range(n))
              for k in range(p)] for i in range(n)]
    avg = [sum(deriv[i][k] for i in range(n)) / n for k in range(p)]
    U = [[X[j][k] * sum(K[j]) - sum(K[j][i] * X[i][k] for i in range(n)) for j in range(n)]
         for k in range(p)]
    varavg = [F(4) / sigma ** 2 / n ** 2 * dot(U[k], mv(Vc, U[k])) for k in range(p)]
    for k in range(p):
        a = [2 / (sigma * n) * u for u in U[k]]
        assert dot(a, c) == avg[k] and dot(a, mv(Vc, a)) == varavg[k]
    return dict(n=n, Q=Q, d=d, K=K, lam=lam, y=y, X=X, sigma=sigma, Gi=Gi, c=c, fit=fit,
                loo=loo, Le=Le, effdf=effdf, gcv=gcv, s2=s2, Vc=Vc, Vf=Vf, deriv=deriv,
                avg=avg, varavg=varavg)

# ---- exB: krls(whichkernel = "poly2") end to end -----------------------------
def ex_b():
    X = fr([[1, 2], [1, 0], [3, 1], [5, 2], [5, 0]])
    y = [F(v) for v in (6, -1, -1, 3, 3)]
    Xnew = fr([[2, 1], [5, 3], [0, F(1, 2)]])
    n, p = 5, 2
    c0, deg, lam = F(1), 2, F(1, 2)
    mu, s, my, sy, Xs, ys = standardise(X, y)
    ker = lambda a, b: (dot(a, b) + c0) ** deg
    K = [[ker(Xs[i], Xs[j]) for j in range(n)] for i in range(n)]
    L, dl = ldl(K)
    Gi = inv(madd(K, eye(n, lam)))
    c = mv(Gi, ys)
    fit_s = mv(K, c)
    fitted = [my + sy * v for v in fit_s]
    Le = sum((c[i] / Gi[i][i]) ** 2 for i in range(n))
    Xns = [[(x[k] - mu[k]) / s[k] for k in range(p)] for x in Xnew]
    pred = [my + sy * sum(ker(x, Xs[j]) * c[j] for j in range(n)) for x in Xns]
    deriv = [[sy / s[k] * sum(deg * (dot(Xs[i], Xs[j]) + c0) ** (deg - 1) * Xs[j][k] * c[j]
                              for j in range(n)) for k in range(p)] for i in range(n)]
    avg = [sum(deriv[i][k] for i in range(n)) / n for k in range(p)]
    pv = []
    for x in Xns:
        ks = [ker(x, Xs[j]) for j in range(n)]
        pv.append(ker(x, x) - dot(ks, mv(Gi, ks)))
    assert all(v >= 0 for v in pv)
    s2 = sum((ys[i] - fit_s[i]) ** 2 for i in range(n)) / n
    Vc = [[sy ** 2 * s2 * v for v in r] for r in mm(Gi, Gi)]
    S = mm(K, Gi)
    effdf = sum(S[i][i] for i in range(n))
    return dict(n=n, p=p, X=X, y=y, Xnew=Xnew, c0=c0, deg=deg, lam=lam, mu=mu, s=s, my=my, sy=sy,
                Xs=Xs, ys=ys, K=K, L=L, dl=dl, Gi=Gi, c=c, fitted=fitted, Le=Le, Looe=Le * sy,
                Xns=Xns, pred=pred, deriv=deriv, avg=avg, pv=pv, s2=s2, Vc=Vc, effdf=effdf)

# ---- exC: krls(whichkernel = "linear", weights = ) ---------------------------
def ex_c():
    X = fr([[-3, -2], [-3, -2], [2, -2], [-1, -1], [3, 1]])
    y = [F(v) for v in (-4, -2, 3, 1, 1)]
    wraw = [F(v) for v in (1, 3, 2, 1, 3)]
    Xnew = fr([[1, 0], [3, 2]])
    n, p = 5, 2
    lam = F(1)
    w = [v / (sum(wraw) / n) for v in wraw]
    mu, s, my, sy, Xs, ys = standardise_w(X, y, wraw)
    # the scale of the weights does not matter, and unweighted scales differ
    assert (mu, s, my, sy) == standardise_w(X, y, [7 * v for v in wraw])[:4]
    assert mu != [sum(X[i][k] for i in range(n)) / n for k in range(p)]
    K = [[dot(Xs[i], Xs[j]) for j in range(n)] for i in range(n)]
    Hi = inv(madd(mm(diag(w), K), eye(n, lam)))
    c = mv(Hi, [w[i] * ys[i] for i in range(n)])
    fit_s = mv(K, c)
    fitted = [my + sy * v for v in fit_s]
    looB, loo = [], []
    for i in range(n):
        w0 = [F(0) if j == i else w[j] for j in range(n)]
        b = mv(inv(madd(mm(diag(w0), K), eye(n, lam))), [w0[j] * ys[j] for j in range(n)])
        assert b[i] == 0
        looB.append(b)
        loo.append(ys[i] - dot(K[i], b))
        assert w[i] * loo[i] * Hi[i][i] == c[i]
    Le = sum(w[i] * loo[i] ** 2 for i in range(n))
    slope = [sy / s[k] * sum(Xs[j][k] * c[j] for j in range(n)) for k in range(p)]
    Xns = [[(x[k] - mu[k]) / s[k] for k in range(p)] for x in Xnew]
    pred = [my + sy * sum(dot(x, Xs[j]) * c[j] for j in range(n)) for x in Xns]
    return dict(n=n, p=p, X=X, y=y, wraw=wraw, w=w, Xnew=Xnew, lam=lam, mu=mu, s=s, my=my, sy=sy,
                Xs=Xs, ys=ys, K=K, Hi=Hi, c=c, fitted=fitted, looB=looB, loo=loo, Le=Le,
                Looe=Le * sy, slope=slope, pred=pred)

# ---- exD: the Nystrom algebra -----------------------------------------------
def ex_d():
    n, m = 5, 3
    C = fr([[1, F(1, 2), 0], [F(1, 2), 1, F(1, 4)], [0, F(1, 4), 1], [F(1, 3), F(1, 3), F(1, 3)],
            [F(3, 4), 0, F(1, 2)]])
    U = [[F(v, 3) for v in r] for r in ((1, 2, 2), (2, 1, -2), (2, -2, 1))]
    D = [F(1), F(4), F(1, 4)]
    r = [F(1), F(1, 2), F(2)]
    assert mm(U, tr(U)) == eye(m) and all(D[k] * r[k] ** 2 == 1 for k in range(m))
    lam = F(1, 2)
    y = [F(v) for v in (1, 0, -1, 2, 1)]
    Phi = mm(mm(C, U), diag(r))
    B = inv(madd(mm(tr(Phi), Phi), eye(m, lam)))
    beta = mv(B, mv(tr(Phi), y))
    alpha = mv(U, [r[k] * beta[k] for k in range(m)])
    fit = mv(C, alpha)
    assert fit == mv(Phi, beta)
    Winv = mm(mm(U, diag([v ** 2 for v in r])), tr(U))
    assert mm(mm(mm(U, diag(D)), tr(U)), Winv) == eye(m)
    Kt = mm(mm(C, Winv), tr(C))
    assert Kt == mm(Phi, tr(Phi))
    Gi = inv(madd(Kt, eye(n, lam)))
    c = mv(Gi, y)
    assert mv(Kt, c) == fit and alpha == mv(Winv, mv(tr(C), c))
    S = mm(mm(Phi, B), tr(Phi))
    loo = [(y[i] - fit[i]) / (1 - S[i][i]) for i in range(n)]
    assert loo == [c[i] / Gi[i][i] for i in range(n)]
    kz = [F(1, 2), F(1, 3), F(1, 5)]
    pz = dot(kz, alpha)
    assert pz == dot(mv(mm(C, Winv), kz), c)
    return dict(n=n, m=m, C=C, U=U, D=D, r=r, lam=lam, y=y, Phi=Phi, B=B, beta=beta, alpha=alpha,
                fit=fit, Kt=Kt, Gi=Gi, c=c, loo=loo, Le=sum(v ** 2 for v in loo), kz=kz, pz=pz)

# ---- exE, exF, exG: leaving whole clusters out --------------------------------
def solve(M, v):
    return mv(inv(M), v)

def blocks(cl):
    return [[k for k in range(len(cl)) if cl[k] == cl[j]] for j in range(len(cl))]

def ex_e(a):
    """exA's kernel matrix with rows {0, 2} and {1, 3} as clusters."""
    n, K, lam, y, Gi, c = a["n"], a["K"], a["lam"], a["y"], a["Gi"], a["c"]
    cl = [0, 1, 0, 1]
    e, bs = [None] * n, []
    for j, S in enumerate(blocks(cl)):
        eS = solve([[Gi[a_][b_] for b_ in S] for a_ in S], [c[a_] for a_ in S])
        e[j] = eS[S.index(j)]
        # the refit without the rows of S, done directly
        idx = [k for k in range(n) if k not in S]
        bsub = solve(madd([[K[a_][b_] for b_ in idx] for a_ in idx], eye(len(idx), lam)),
                     [y[a_] for a_ in idx])
        b = [F(0)] * n
        for k, v in zip(idx, bsub):
            b[k] = v
        assert y[j] - dot(K[j], b) == e[j]
        bs.append(b)
    # the entries of Gi from the eigen route
    Q, d = a["Q"], a["d"]
    assert all(Gi[j][k] == sum(Q[j][m] * Q[k][m] / (d[m] + lam) for m in range(n))
               for j in range(n) for k in range(n))
    return dict(n=n, cl=cl, e=e, b=bs, Le=sum(v ** 2 for v in e))

def ex_f(c_):
    """exC (weights, two identical rows) with the identical rows in one cluster."""
    n, K, lam, ys, w, Hi, c = c_["n"], c_["K"], c_["lam"], c_["ys"], c_["w"], c_["Hi"], c_["c"]
    cl = [0, 0, 1, 1, 2]
    r, bs = [None] * n, []
    for j, S in enumerate(blocks(cl)):
        w0 = [F(0) if k in S else w[k] for k in range(n)]
        b = mv(inv(madd(mm(diag(w0), K), eye(n, lam))), [w0[k] * ys[k] for k in range(n)])
        assert all(b[k] == 0 for k in S)
        r[j] = ys[j] - dot(K[j], b)
        bs.append(b)
    for j, S in enumerate(blocks(cl)):
        assert sum(Hi[j][k] * w[k] * r[k] for k in S) == c[j]
    Le = sum(w[i] * r[i] ** 2 for i in range(n))
    return dict(n=n, cl=cl, r=r, b=bs, Le=Le, Looe=Le * c_["sy"])

def ex_g(d_):
    """exD (the Nystrom algebra) with clusters {0, 1}, {2, 3}, {4}."""
    n, Phi, B, y, fit, Gi, c = d_["n"], d_["Phi"], d_["B"], d_["y"], d_["fit"], d_["Gi"], d_["c"]
    cl = [0, 0, 1, 1, 2]
    H = mm(mm(Phi, B), tr(Phi))
    e = [None] * n
    for j, S in enumerate(blocks(cl)):
        eS = solve([[F(int(a_ == b_)) - H[a_][b_] for b_ in S] for a_ in S],
                   [y[a_] - fit[a_] for a_ in S])
        e[j] = eS[S.index(j)]
        assert eS == solve([[Gi[a_][b_] for b_ in S] for a_ in S], [c[a_] for a_ in S])
    return dict(n=n, cl=cl, e=e, Le=sum(v ** 2 for v in e))

A, Bx, Cx, Dx = ex_a(), ex_b(), ex_c(), ex_d()
Ex, Fx, Gx = ex_e(A), ex_f(Cx), ex_g(Dx)

# ---- output ------------------------------------------------------------------
q = lambda v: f"{v.numerator}/{v.denominator}" if v.denominator != 1 else f"{v.numerator}"
ql = lambda v: f"({q(v)})" if v < 0 else q(v)
vec = lambda xs: "![" + ", ".join(ql(v) for v in xs) + "]"
mat = lambda M: "![" + ", ".join(vec(r) for r in M) + "]"

def wrap(s, width=98, indent="  "):
    """Break a long definition line after commas."""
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
def thm(name, stmt, proof="by decide +kernel"):
    L.append("")
    s = f"theorem {name} : {stmt} := {proof}"
    if len(s) > 100:
        s = f"theorem {name} :\n    {stmt} := {proof}"
    L.append(s)

HEADER = r"""import RR.Krls.Basic
import RR.Krls.Eigen
import RR.Krls.Kernel
import RR.Krls.Nystrom
import RR.Krls.Weights
import RR.Krls.Block

/-!
# Worked kernel regularised least squares examples with exact answers

Seven small examples on the rationals.

* `exA`: a `4 x 4` kernel matrix given by its eigendecomposition (unit
  diagonal, entries in `(0, 1]`, like a Gaussian kernel matrix), `lam = 1/2`:
  inverse, coefficients, optimality, fitted values, the leave-one-out residuals
  (each proved to be the residual of the fit without that observation), their
  sum of squares by both routes, effective degrees of freedom, the GCV
  criterion, the two covariance matrices, the Gaussian marginal effects with
  their averages and variances.
* `exB`: `krls(X, y, whichkernel = "poly2", lambda = 1/2)` from the raw data:
  means and standard deviations, the kernel matrix and a factorisation proving
  it positive semidefinite, coefficients, optimality, fitted values and
  predictions on the original scale, `Looe`, marginal effects, posterior
  variances, covariance of the coefficients.
* `exC`: `krls(X, y, whichkernel = "linear", weights = w, lambda = 1)` with two
  identical rows: the weighted means and standard deviations the data are
  standardised with (they differ from the unweighted ones), the whole fit
  (`Fit`), the weighted stationarity condition, optimality, the fit
  without each observation and the weighted leave-one-out shortcut.
* `exD`: the Nystrom algebra for given `C`, `U`, `D`: features, ridge
  coefficients, `α`, fitted values, and their agreement with kernel ridge on
  `C W⁻¹ C'`.
* `exE`, `exF`, `exG`: leaving whole clusters of rows out (`RR/Krls/Block.lean`),
  on the kernel matrix of `exA`, with the weights of `exC` (its two identical
  rows in one cluster) and in the smoother-matrix form of the Nystrom route on
  `exD`: the residuals from the block systems, each proved to be the residual
  of the fit without the cluster, and the loss.

The same numbers are in `tests/testthat/data/lean-krls-golden.R`, and the
package tests require the code to reproduce them. The file is generated by
`dev/lean/core/golden/krls.py`; do not edit it by hand.
-/

set_option maxRecDepth 100000
set_option linter.style.longLine false

namespace RR.Krls

open Finset Matrix
"""
L.append(HEADER)

# exA
e = A; n = e["n"]
L.append("/-! ### Example `exA` -/\n")
dm("exA.Q", n, n, e["Q"]); dv("exA.d", n, e["d"]); dm("exA.K", n, n, e["K"])
ds("exA.lam", e["lam"]); dv("exA.y", n, e["y"]); dm("exA.Gi", n, n, e["Gi"])
dv("exA.c", n, e["c"]); dv("exA.fitted", n, e["fit"]); dv("exA.loo", n, e["loo"])
df("exA.X", n, 2, e["X"]); L.append(f"def exA.σ : Fin 2 → ℚ := fun _ => {q(e['sigma'])}")
ds("exA.s2", e["s2"]); dm("exA.Vc", n, n, e["Vc"]); dm("exA.Vf", n, n, e["Vf"])
df("exA.deriv", n, 2, e["deriv"]); dv("exA.avg", 2, e["avg"]); dv("exA.varavg", 2, e["varavg"])
thm("exA.orth", "exA.Q * exA.Qᵀ = 1")
thm("exA.K_eq", "eigM exA.Q exA.d = exA.K")
thm("exA.d_nonneg", "∀ k, 0 ≤ exA.d k")
thm("exA.psd", "PSD exA.K", "exA.K_eq ▸ eig_psd exA.Q exA.d_nonneg")
thm("exA.inv", "(exA.K + exA.lam • (1 : Matrix (Fin 4) (Fin 4) ℚ)) * exA.Gi = 1")
thm("exA.inv_eig", "eigM exA.Q (fun k => 1 / (exA.d k + exA.lam)) = exA.Gi")
thm("exA.coef_eq", "coef exA.Gi exA.y = exA.c")
thm("exA.eigCoef_eq", "eigCoef exA.Q exA.d exA.lam exA.y = exA.c")
thm("exA.stat", "Stat (fun _ => 1) exA.K exA.y exA.lam exA.c",
    "exA.coef_eq ▸ stat_coef exA.inv exA.y")
thm("exA.isMin", "IsMin (fun _ => 1) exA.K exA.y exA.lam exA.c",
    "exA.coef_eq ▸ coef_isMin exA.psd (by decide +kernel) exA.inv exA.y")
thm("exA.fit_eq", "exA.K *ᵥ exA.c = exA.fitted")
thm("exA.ginv_diag", "eigGinvDiag exA.Q exA.d exA.lam = fun i => exA.Gi i i")
thm("exA.loo_eq", "(fun i => exA.c i / exA.Gi i i) = exA.loo")
thm("exA.loo_refit",
    "∀ i, exA.y i - (exA.K *ᵥ looCoef exA.Gi exA.y i) i = exA.loo i")
thm("exA.loo_refit_stat",
    "∀ i, Stat (Function.update (fun _ => (1 : ℚ)) i 0) exA.K exA.y exA.lam (looCoef exA.Gi exA.y i)",
    "fun i =>\n  looCoef_stat exA.inv exA.y i (by revert i; decide +kernel)")
thm("exA.looLoss_eq", f"looLoss exA.Gi exA.y = {q(e['Le'])}")
thm("exA.eigLooLoss_eq", f"eigLooLoss exA.Q exA.d exA.lam exA.y = {q(e['Le'])}")
thm("exA.effDf_eq", f"effDf exA.d exA.lam = {q(e['effdf'])}")
thm("exA.trace_eq", f"(exA.K * exA.Gi).trace = {q(e['effdf'])}")
thm("exA.gcv_eq", f"gcvLoss exA.Q exA.d exA.lam exA.y = {q(e['gcv'])}")
thm("exA.s2_eq", "(∑ i, (exA.y i - (exA.K *ᵥ exA.c) i) ^ 2) / 4 = exA.s2")
thm("exA.Vc_eq", "exA.s2 • (exA.Gi * exA.Gi) = exA.Vc")
thm("exA.Vc_eig", "eigM exA.Q (fun k => exA.s2 / (exA.d k + exA.lam) ^ 2) = exA.Vc")
thm("exA.Vf_eq", "exA.K * exA.Vc * exA.K = exA.Vf")
thm("exA.deriv_eq", "derivMat exA.σ exA.X exA.K exA.c = exA.deriv")
thm("exA.avg_eq", "avgDeriv exA.σ exA.X exA.K exA.c = exA.avg")
thm("exA.varavg_eq", "varAvgDeriv exA.σ exA.X exA.K exA.Vc = exA.varavg")

# exB
e = Bx; n = e["n"]
ker = "polyKer 1 2"
L.append("\n/-! ### Example `exB` -/\n")
df("exB.X", n, 2, e["X"]); dv("exB.y", n, e["y"]); dv("exB.μ", 2, e["mu"]); dv("exB.s", 2, e["s"])
ds("exB.my", e["my"]); ds("exB.sy", e["sy"]); df("exB.Xs", n, 2, e["Xs"]); dv("exB.ys", n, e["ys"])
dm("exB.K", n, n, e["K"]); dm("exB.L", n, n, e["L"]); dv("exB.dl", n, e["dl"])
ds("exB.lam", e["lam"]); dm("exB.Gi", n, n, e["Gi"]); dv("exB.c", n, e["c"])
dv("exB.fitted", n, e["fitted"]); df("exB.Xnew", 3, 2, e["Xnew"]); dv("exB.predNew", 3, e["pred"])
df("exB.deriv", n, 2, e["deriv"]); dv("exB.avg", 2, e["avg"]); dv("exB.pv", 3, e["pv"])
dm("exB.Vc", n, n, e["Vc"])
thm("exB.mean_x", "∀ k, 5 * exB.μ k = ∑ i, exB.X i k")
thm("exB.sd_x", "∀ k, 0 < exB.s k ∧ 4 * exB.s k ^ 2 = ∑ i, (exB.X i k - exB.μ k) ^ 2")
thm("exB.mean_y", "5 * exB.my = ∑ i, exB.y i")
thm("exB.sd_y", "0 < exB.sy ∧ 4 * exB.sy ^ 2 = ∑ i, (exB.y i - exB.my) ^ 2")
thm("exB.Xs_eq", "(fun i => stdX exB.μ exB.s (exB.X i)) = exB.Xs")
thm("exB.ys_eq", "stdY exB.my exB.sy exB.y = exB.ys")
thm("exB.K_eq", f"kmat ({ker}) exB.Xs = exB.K")
thm("exB.K_factor", "exB.L * Matrix.diagonal exB.dl * exB.Lᵀ = exB.K")
thm("exB.dl_nonneg", "∀ k, 0 ≤ exB.dl k")
thm("exB.psd", "PSD exB.K", "exB.K_factor ▸ psd_of_factor exB.L exB.dl_nonneg")
thm("exB.inv", "(exB.K + exB.lam • (1 : Matrix (Fin 5) (Fin 5) ℚ)) * exB.Gi = 1")
thm("exB.coef_eq", "coef exB.Gi exB.ys = exB.c")
thm("exB.isMin", "IsMin (fun _ => 1) exB.K exB.ys exB.lam exB.c",
    "exB.coef_eq ▸ coef_isMin exB.psd (by decide +kernel) exB.inv exB.ys")
thm("exB.fit_eq", f"(fun i => pred ({ker}) exB.μ exB.s exB.my exB.sy exB.Xs exB.c (exB.X i)) = exB.fitted")
thm("exB.pred_eq", f"(fun i => pred ({ker}) exB.μ exB.s exB.my exB.sy exB.Xs exB.c (exB.Xnew i)) = exB.predNew")
thm("exB.looLoss_eq", f"looLoss exB.Gi exB.ys = {q(e['Le'])}")
thm("exB.Looe_eq", f"looLoss exB.Gi exB.ys * exB.sy = {q(e['Looe'])}")
thm("exB.deriv_eq", "(fun i k => exB.sy / exB.s k * polyGrad 1 2 exB.Xs exB.c (exB.Xs i) k) = exB.deriv")
thm("exB.avg_eq", "(fun k => (∑ i, exB.deriv i k) / 5) = exB.avg")
thm("exB.pv_eq",
    f"(fun i => postVar exB.Gi ({ker} (stdX exB.μ exB.s (exB.Xnew i)) (stdX exB.μ exB.s (exB.Xnew i)))\n"
    f"      (fun j => {ker} (stdX exB.μ exB.s (exB.Xnew i)) (exB.Xs j))) = exB.pv")
thm("exB.Vc_eq",
    "(exB.sy ^ 2 * ((∑ i, (exB.ys i - (exB.K *ᵥ exB.c) i) ^ 2) / 5)) • (exB.Gi * exB.Gi) = exB.Vc")
thm("exB.trace_eq", f"(exB.K * exB.Gi).trace = {q(e['effdf'])}")

# exC
e = Cx; n = e["n"]
L.append("\n/-! ### Example `exC` -/\n")
df("exC.X", n, 2, e["X"]); dv("exC.y", n, e["y"]); dv("exC.wraw", n, e["wraw"]); dv("exC.w", n, e["w"])
dv("exC.μ", 2, e["mu"]); dv("exC.s", 2, e["s"]); ds("exC.my", e["my"]); ds("exC.sy", e["sy"])
df("exC.Xs", n, 2, e["Xs"]); dv("exC.ys", n, e["ys"]); dm("exC.K", n, n, e["K"])
ds("exC.lam", e["lam"]); dm("exC.Hi", n, n, e["Hi"]); dv("exC.c", n, e["c"])
dv("exC.fitted", n, e["fitted"]); df("exC.looB", n, n, e["looB"]); dv("exC.loo", n, e["loo"])
dv("exC.slope", 2, e["slope"]); df("exC.Xnew", 2, 2, e["Xnew"]); dv("exC.predNew", 2, e["pred"])
thm("exC.w_eq", "wnorm exC.wraw = exC.w", "by unfold wnorm; decide +kernel")
thm("exC.mean_x", "∀ k, exC.μ k = wmean exC.wraw fun i => exC.X i k", "by unfold wmean; decide +kernel")
thm("exC.sd_x", "∀ k, 0 < exC.s k ∧ exC.s k ^ 2 = wvar exC.wraw fun i => exC.X i k",
    "by unfold wvar wss wmean; decide +kernel")
thm("exC.mean_y", "exC.my = wmean exC.wraw exC.y", "by unfold wmean; decide +kernel")
thm("exC.sd_y", "0 < exC.sy ∧ exC.sy ^ 2 = wvar exC.wraw exC.y",
    "by unfold wvar wss wmean; decide +kernel")
thm("exC.mean_x_code", "∀ k, 5 * exC.μ k = ∑ i, exC.w i * exC.X i k")
thm("exC.sd_x_code", "∀ k, 4 * exC.s k ^ 2 = ∑ i, exC.w i * (exC.X i k - exC.μ k) ^ 2")
thm("exC.mean_y_code", "5 * exC.my = ∑ i, exC.w i * exC.y i")
thm("exC.sd_y_code", "4 * exC.sy ^ 2 = ∑ i, exC.w i * (exC.y i - exC.my) ^ 2")
thm("exC.unweighted_differs", "5 * exC.μ 0 ≠ ∑ i, exC.X i 0 ∧ 5 * exC.my ≠ ∑ i, exC.y i")
thm("exC.w_pos", "(∀ i, 0 < exC.w i) ∧ ∑ i, exC.w i = 5")
thm("exC.Xs_eq", "(fun i => stdX exC.μ exC.s (exC.X i)) = exC.Xs")
thm("exC.ys_eq", "stdY exC.my exC.sy exC.y = exC.ys")
thm("exC.K_eq", "kmat linKer exC.Xs = exC.K")
thm("exC.psd", "PSD exC.K", "exC.K_eq ▸ linK_psd exC.Xs")
thm("exC.inv", "(Matrix.diagonal exC.w * exC.K + exC.lam • (1 : Matrix (Fin 5) (Fin 5) ℚ)) * exC.Hi = 1")
thm("exC.coef_eq", "exC.Hi *ᵥ (fun i => exC.w i * exC.ys i) = exC.c")
thm("exC.stat", "Stat exC.w exC.K exC.ys exC.lam exC.c", "by unfold Stat; decide +kernel")
thm("exC.fit", "Fit linKer exC.wraw exC.X exC.y exC.lam exC.μ exC.s exC.my exC.sy exC.c",
    "⟨exC.mean_x, exC.sd_x, exC.mean_y, exC.sd_y, by rw [exC.w_eq, exC.Xs_eq, exC.ys_eq, exC.K_eq]; exact exC.stat⟩")
thm("exC.isMin", "IsMin exC.w exC.K exC.ys exC.lam exC.c",
    "isMin_of_stat exC.psd (fun i => (exC.w_pos.1 i).le) (by decide +kernel) exC.stat")
thm("exC.fit_eq", "(fun i => pred linKer exC.μ exC.s exC.my exC.sy exC.Xs exC.c (exC.X i)) = exC.fitted")
thm("exC.pred_eq", "(fun i => pred linKer exC.μ exC.s exC.my exC.sy exC.Xs exC.c (exC.Xnew i)) = exC.predNew")
thm("exC.loo_stat",
    "∀ i, Stat (Function.update exC.w i 0) exC.K exC.ys exC.lam (exC.looB i)",
    "by unfold Stat; decide +kernel")
thm("exC.loo_eq", "(fun i => exC.ys i - (exC.K *ᵥ exC.looB i) i) = exC.loo")
thm("exC.loo_shortcut", "∀ i, exC.w i * exC.loo i * exC.Hi i i = exC.c i")
thm("exC.looLoss_eq", f"∑ i, exC.w i * exC.loo i ^ 2 = {q(e['Le'])}")
thm("exC.slope_eq", "(fun k => exC.sy / exC.s k * ∑ j, exC.Xs j k * exC.c j) = exC.slope")

# exD
e = Dx; n, m = e["n"], e["m"]
L.append("\n/-! ### Example `exD` -/\n")
dm("exD.C", n, m, e["C"]); dm("exD.U", m, m, e["U"]); dv("exD.D", m, e["D"]); dv("exD.r", m, e["r"])
ds("exD.lam", e["lam"]); dv("exD.y", n, e["y"]); dm("exD.Φ", n, m, e["Phi"]); dm("exD.B", m, m, e["B"])
dv("exD.β", m, e["beta"]); dv("exD.α", m, e["alpha"]); dv("exD.fitted", n, e["fit"])
dm("exD.Kt", n, n, e["Kt"]); dm("exD.Gi", n, n, e["Gi"]); dv("exD.c", n, e["c"]); dv("exD.loo", n, e["loo"])
dv("exD.kz", m, e["kz"])
thm("exD.orth", "exD.U * exD.Uᵀ = 1")
thm("exD.r_eq", "∀ k, exD.D k * exD.r k ^ 2 = 1")
thm("exD.Φ_eq", "nysPhi exD.C exD.U exD.r = exD.Φ")
thm("exD.invB", "(exD.Φᵀ * exD.Φ + exD.lam • (1 : Matrix (Fin 3) (Fin 3) ℚ)) * exD.B = 1")
thm("exD.β_eq", "ridgeCoef exD.B exD.Φ exD.y = exD.β")
thm("exD.α_eq", "nysAlpha exD.U exD.r exD.β = exD.α")
thm("exD.fit_eq", "exD.C *ᵥ exD.α = exD.fitted")
thm("exD.Kt_eq", "exD.C * eigM exD.U (fun k => exD.r k ^ 2) * exD.Cᵀ = exD.Kt")
thm("exD.Kt_eq'", "exD.Φ * exD.Φᵀ = exD.Kt")
thm("exD.invG", "(exD.Kt + exD.lam • (1 : Matrix (Fin 5) (Fin 5) ℚ)) * exD.Gi = 1")
thm("exD.coef_eq", "coef exD.Gi exD.y = exD.c")
thm("exD.krls_fit", "exD.Kt *ᵥ exD.c = exD.fitted")
thm("exD.loo_hat",
    "(fun i => (exD.y i - exD.fitted i) / (1 - (exD.Φ * exD.B * exD.Φᵀ) i i)) = exD.loo")
thm("exD.loo_krls", "(fun i => exD.c i / exD.Gi i i) = exD.loo")
thm("exD.looLoss_eq", f"looLoss exD.Gi exD.y = {q(e['Le'])}")
thm("exD.pred_eq", f"exD.kz ⬝ᵥ exD.α = {q(e['pz'])}")
thm("exD.pred_krls",
    f"((exD.C * eigM exD.U (fun k => exD.r k ^ 2)) *ᵥ exD.kz) ⬝ᵥ exD.c = {q(e['pz'])}")

# exE, exF, exG
nat = lambda xs: "![" + ", ".join(str(v) for v in xs) + "]"
e = Ex; n = e["n"]
L.append("\n/-! ### Example `exE`: leaving clusters out (the kernel matrix of `exA`) -/\n")
L.append(f"def exE.cl : Fin {n} → ℕ := {nat(e['cl'])}")
dv("exE.e", n, e["e"]); df("exE.b", n, n, e["b"])
thm("exE.resid", "IsLcoResid exA.Gi exA.y exE.cl exE.e",
    "by unfold IsLcoResid IsBlockResid clusterOf; decide +kernel")
thm("exE.refit_eq", "∀ j, lcoCoef exA.Gi exA.y (clusterOf exE.cl j) exE.e = exE.b j",
    "by unfold lcoCoef clusterOf; decide +kernel")
thm("exE.refit_stat",
    "∀ j, Stat (dropW (fun _ => (1 : ℚ)) (clusterOf exE.cl j)) exA.K exA.y exA.lam (exE.b j)",
    "fun j => exE.refit_eq j ▸ (lco_honest exA.inv exA.y exE.cl exE.resid j).1")
thm("exE.refit_resid", "∀ j, exA.y j - (exA.K *ᵥ exE.b j) j = exE.e j")
thm("exE.block_eig",
    "(Matrix.of fun j k => eigGinvBlock exA.Q exA.d exA.lam j k) = exA.Gi")
thm("exE.lcoLoss_eq", f"lcoLoss exE.e = {q(e['Le'])}", "by unfold lcoLoss; decide +kernel")
thm("exE.differs", "lcoLoss exE.e ≠ looLoss exA.Gi exA.y", "by unfold lcoLoss; decide +kernel")
e = Fx; n = e["n"]
L.append("\n/-! ### Example `exF`: leaving clusters out with weights (the data of `exC`) -/\n")
L.append(f"def exF.cl : Fin {n} → ℕ := {nat(e['cl'])}")
dv("exF.r", n, e["r"]); df("exF.b", n, n, e["b"])
thm("exF.same_rows", "exC.X 0 = exC.X 1 ∧ exF.cl 0 = exF.cl 1")
thm("exF.refit_stat",
    "∀ j, Stat (dropW exC.w (clusterOf exF.cl j)) exC.K exC.ys exC.lam (exF.b j)",
    "by unfold Stat dropW clusterOf; decide +kernel")
thm("exF.refit_resid", "(fun j => exC.ys j - (exC.K *ᵥ exF.b j) j) = exF.r")
thm("exF.shortcut",
    "∀ j, ∀ i ∈ clusterOf exF.cl j, ∑ k ∈ clusterOf exF.cl j, exC.Hi i k * (exC.w k * exF.r k) = exC.c i",
    "by unfold clusterOf; decide +kernel")
thm("exF.lcoLoss_eq", f"∑ i, exC.w i * exF.r i ^ 2 = {q(e['Le'])}")
e = Gx; n = e["n"]
L.append("\n/-! ### Example `exG`: leaving clusters out on the Nystrom route (the algebra of `exD`) -/\n")
L.append(f"def exG.cl : Fin {n} → ℕ := {nat(e['cl'])}")
dv("exG.e", n, e["e"])
thm("exG.hat",
    "∀ j, ∀ i ∈ clusterOf exG.cl j, ∑ k ∈ clusterOf exG.cl j, ((1 : Matrix (Fin 5) (Fin 5) ℚ) - exD.Φ * exD.B * exD.Φᵀ) i k * exG.e k = exD.y i - exD.fitted i",
    "by unfold clusterOf; decide +kernel")
thm("exG.resid", "IsLcoResid exD.Gi exD.y exG.cl exG.e",
    "by unfold IsLcoResid IsBlockResid clusterOf; decide +kernel")
thm("exG.lcoLoss_eq", f"lcoLoss exG.e = {q(e['Le'])}", "by unfold lcoLoss; decide +kernel")

L.append("\nend RR.Krls\n")

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "..", "RR", "Krls", "Golden.lean"), "w") as f:
    f.write("\n".join(L))

# ---- R ----------------------------------------------------------------------
rq = lambda v: (f"{v.numerator}/{v.denominator}" if v.denominator != 1 else f"{v.numerator}")
rv = lambda xs: "c(" + ", ".join(rq(v) for v in xs) + ")"
def rm(M):
    return (f"matrix(c({', '.join(rq(v) for r in M for v in r)}), {len(M)}, {len(M[0])}, "
            "byrow = TRUE)")

def rlist(name, items):
    body = ",\n".join(f"    {k} = {v}" for k, v in items)
    return f"  {name} = list(\n{body}\n  )"

R = ["# Generated by dev/lean/core/golden/krls.py; the same numbers are proved in",
     "# dev/lean/core/RR/Krls/Golden.lean. Do not edit by hand.",
     "list("]
e = A
ra = rlist("exA", [("Q", rm(e["Q"])), ("d", rv(e["d"])), ("K", rm(e["K"])), ("lambda", rq(e["lam"])),
                   ("y", rv(e["y"])), ("Gi", rm(e["Gi"])), ("coef", rv(e["c"])),
                   ("fitted", rv(e["fit"])), ("loo", rv(e["loo"])), ("Le", rq(e["Le"])),
                   ("effdf", rq(e["effdf"])), ("gcv", rq(e["gcv"])), ("s2", rq(e["s2"])),
                   ("Vc", rm(e["Vc"])), ("Vf", rm(e["Vf"])), ("X", rm(e["X"])),
                   ("sigma", rq(e["sigma"])), ("deriv", rm(e["deriv"])), ("avg", rv(e["avg"])),
                   ("varavg", rv(e["varavg"]))])
e = Bx
rb = rlist("exB", [("x", rm(e["X"])), ("y", rv(e["y"])), ("newx", rm(e["Xnew"])),
                   ("poly_c", rq(e["c0"])), ("lambda", rq(e["lam"])), ("mu", rv(e["mu"])),
                   ("s", rv(e["s"])), ("my", rq(e["my"])), ("sy", rq(e["sy"])), ("K", rm(e["K"])),
                   ("coef", rv(e["c"])), ("fitted", rv(e["fitted"])), ("pred", rv(e["pred"])),
                   ("Le", rq(e["Le"])), ("Looe", rq(e["Looe"])), ("deriv", rm(e["deriv"])),
                   ("avg", rv(e["avg"])), ("postvar", rv(e["pv"])), ("Vc", rm(e["Vc"])),
                   ("effdf", rq(e["effdf"]))])
e = Cx
rc = rlist("exC", [("x", rm(e["X"])), ("y", rv(e["y"])), ("weights", rv(e["wraw"])),
                   ("w", rv(e["w"])), ("newx", rm(e["Xnew"])), ("lambda", rq(e["lam"])),
                   ("mu", rv(e["mu"])), ("s", rv(e["s"])), ("my", rq(e["my"])), ("sy", rq(e["sy"])),
                   ("K", rm(e["K"])), ("coef", rv(e["c"])), ("fitted", rv(e["fitted"])),
                   ("looB", rm(e["looB"])), ("loo", rv(e["loo"])), ("Le", rq(e["Le"])),
                   ("Looe", rq(e["Looe"])), ("slope", rv(e["slope"])), ("pred", rv(e["pred"])),
                   ("ys", rv(e["ys"]))])
e = Dx
rd = rlist("exD", [("C", rm(e["C"])), ("U", rm(e["U"])), ("D", rv(e["D"])), ("r", rv(e["r"])),
                   ("lambda", rq(e["lam"])), ("y", rv(e["y"])), ("beta", rv(e["beta"])),
                   ("alpha", rv(e["alpha"])), ("fitted", rv(e["fit"])), ("Kt", rm(e["Kt"])),
                   ("coef", rv(e["c"])), ("loo", rv(e["loo"])), ("Le", rq(e["Le"])),
                   ("kz", rv(e["kz"])), ("pz", rq(e["pz"]))])
ri = lambda xs: "c(" + ", ".join(str(v + 1) for v in xs) + ")"
e = Ex
re_ = rlist("exE", [("cluster", ri(e["cl"])), ("e", rv(e["e"])), ("b", rm(e["b"])), ("Le", rq(e["Le"]))])
e = Fx
rf = rlist("exF", [("cluster", ri(e["cl"])), ("r", rv(e["r"])), ("Le", rq(e["Le"])),
                   ("Looe", rq(e["Looe"]))])
e = Gx
rg = rlist("exG", [("cluster", ri(e["cl"])), ("e", rv(e["e"])), ("Le", rq(e["Le"]))])
R.append(",\n".join([ra, rb, rc, rd, re_, rf, rg]))
R.append(")")
with open(os.path.join(here, "..", "..", "..", "..", "tests", "testthat", "data",
                       "lean-krls-golden.R"), "w") as f:
    f.write("\n".join(R) + "\n")
print("wrote RR/Krls/Golden.lean and tests/testthat/data/lean-krls-golden.R")
