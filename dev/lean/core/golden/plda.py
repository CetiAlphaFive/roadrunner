"""Worked penalised-discriminant examples with exact rational answers.

Writes RR/Plda/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-plda-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/plda.py

Normalising a vector takes a square root, so the examples are built to have
rational answers: the within-class standard deviations are rational, the
leading eigenvectors of the between-class matrices have rational unit length
(`ex4`), and the penalty of `ex2` is chosen so that the fixed point of the
iteration is (3/5, 4/5, 0). Where a normalised vector would be irrational the
vector before normalisation is given instead. Scores are without the log
prior.
"""
from fractions import Fraction as F
import os

def soft(tau, u):
    a = abs(u) - tau
    return (a if u >= 0 else -a) if a > 0 else F(0)

def tv1d(u, lam):
    """Condat (2013), transcribed from tv1d() in src/plda.cpp, in exact arithmetic."""
    N = len(u)
    x = [None] * N
    if lam <= 0:
        return list(u)
    k = k0 = kplus = kminus = 0
    vmin, vmax = u[0] - lam, u[0] + lam
    umin, umax = lam, -lam
    while True:
        if k == N - 1:
            x[k] = vmin + umin
            break
        if u[k + 1] + umin < vmin - lam:
            for i in range(k0, kminus + 1): x[i] = vmin
            k = k0 = kminus = kplus = kminus + 1
            vmin, vmax = u[k], u[k] + 2 * lam
            umin, umax = lam, -lam
        elif u[k + 1] + umax > vmax + lam:
            for i in range(k0, kplus + 1): x[i] = vmax
            k = k0 = kminus = kplus = kplus + 1
            vmin, vmax = u[k] - 2 * lam, u[k]
            umin, umax = lam, -lam
        else:
            k += 1
            umin += u[k] - vmin
            umax += u[k] - vmax
            if umin >= lam:
                vmin += (umin - lam) / (k - k0 + 1); umin = lam; kminus = k
            if umax <= -lam:
                vmax += (umax + lam) / (k - k0 + 1); umax = -lam; kplus = k
        if k == N - 1:
            if umin < 0:
                for i in range(k0, kminus + 1): x[i] = vmin
                k = k0 = kminus = kminus + 1
                vmin = u[k]; umin = lam; umax = u[k] + lam - vmax
            elif umax > 0:
                for i in range(k0, kplus + 1): x[i] = vmax
                k = k0 = kplus = kplus + 1
                vmax = u[k]; umax = -lam; umin = u[k] - lam - vmin
            else:
                for i in range(k0, N): x[i] = vmin + umin / (k - k0 + 1)
                break
    return x

def tv_cert(u, z, lam):
    """The certificate t of RR.Plda.TVCert for the chain: u = z + lam * D' t,
    (D' t)_j = t_{j-1} - t_j, so t_j = (sum_{i <= j} (z_i - u_i)) / lam."""
    N = len(u)
    t, acc = [], F(0)
    for j in range(N - 1):
        acc += z[j] - u[j]
        t.append(acc / lam)
    assert acc + z[N - 1] - u[N - 1] == 0
    for j in range(N - 1):
        dz = z[j + 1] - z[j]
        assert abs(t[j]) <= 1 and t[j] * dz == abs(dz)
    return t

dot = lambda a, b: sum(x * y for x, y in zip(a, b))
mv = lambda A, b: [dot(r, b) for r in A]

def prep(X, y, G, sd):
    n, p = len(X), len(X[0])
    cnt = [sum(1 for i in range(n) if y[i] == g) for g in range(G)]
    cm = [[sum(X[i][j] for i in range(n) if y[i] == g) / cnt[g] for j in range(p)] for g in range(G)]
    mu = [sum(X[i][j] for i in range(n)) / n for j in range(p)]
    wvar = [sum((X[i][j] - cm[y[i]][j]) ** 2 for i in range(n)) / n for j in range(p)]
    assert all(s > 0 and s * s == w for s, w in zip(sd, wvar))
    M = [[(cm[g][j] - mu[j]) / sd[j] for j in range(p)] for g in range(G)]
    pi = [F(c, n) for c in cnt]
    A = [[sum(pi[g] * M[g][j] * M[g][k] for g in range(G)) for k in range(p)] for j in range(p)]
    return dict(n=n, p=p, G=G, cnt=cnt, mu=mu, sd=sd, M=M, pi=pi, A=A)

def scores(D, M, mu, sd, Xnew):
    """-(squared distance to each class mean in the projected space) / 2."""
    K = len(D[0]); p = len(D)
    pr = lambda z: [sum(z[j] * D[j][k] for j in range(p)) for k in range(K)]
    out = []
    for x in Xnew:
        z = pr([(x[j] - mu[j]) / sd[j] for j in range(p)])
        out.append([-sum((a - b) ** 2 for a, b in zip(z, pr(m))) / 2 for m in M])
    return out

argmax_first = lambda s: next(g for g in range(len(s)) if s[g] == max(s))
is_tie = lambda s: sorted(s)[-1] == sorted(s)[-2]
fr = lambda rows: [[F(v) for v in r] for r in rows]

# ---- ex2: two classes of 2 and 6 rows; the fixed point is (3/5, 4/5, 0) ------
e = [1, 2, 1]                       # within-class standard deviations
m0, m1 = [5, 10, 3], [1, 0, 2]      # class means; (m0 - m1) / e = (4, 5, 1)
pat0 = [(1, -1, 1), (-1, 1, -1)]
pat1 = [(1, 1, 1), (-1, -1, -1), (1, -1, 1), (-1, 1, -1), (1, 1, -1), (-1, -1, 1)]
X2 = fr([[m0[j] + s[j] * e[j] for j in range(3)] for s in pat0] +
        [[m1[j] + s[j] * e[j] for j in range(3)] for s in pat1])
ex2 = prep(X2, [0, 0, 1, 1, 1, 1, 1, 1], 2, [F(v) for v in e])
ex2["X"], ex2["y"] = X2, [0, 0, 1, 1, 1, 1, 1, 1]
delta = [a - b for a, b in zip(ex2["M"][0], ex2["M"][1])]
assert delta == [4, 5, 1]
kappa = ex2["pi"][0] * ex2["pi"][1]
ex2["delta"], ex2["kappa"] = delta, kappa
ex2["d"] = kappa * dot(delta, delta)
assert mv(ex2["A"], delta) == [ex2["d"] * v for v in delta]
ex2["b"] = [F(3, 5), F(4, 5), F(0)]
ex2["lam"] = F(32, 105)
tau = ex2["d"] * ex2["lam"] / 2
q = [soft(tau, v) for v in mv(ex2["A"], ex2["b"])]
ex2["c"] = F(6)
assert q == [ex2["c"] * v for v in ex2["b"]] and dot(ex2["b"], ex2["b"]) == 1
ex2["crit"] = dot(ex2["b"], mv(ex2["A"], ex2["b"])) - ex2["d"] * ex2["lam"] * sum(abs(v) for v in ex2["b"])
ex2["Xnew"] = fr([[5, 10, 3], [1, 0, 2], [3, 5, 0], [2, 6, 9], [4, 1, 1], [F(7, 2), F(9, 2), 2]])
ex2["D"] = [[v] for v in ex2["b"]]
ex2["score"] = scores(ex2["D"], ex2["M"], ex2["mu"], ex2["sd"], ex2["Xnew"])

# ---- ex4: four classes of two rows; orthonormal rational eigenvectors --------
v1 = [F(2, 7), F(3, 7), F(6, 7)]
v2 = [F(3, 7), F(-6, 7), F(2, 7)]
v3 = [F(6, 7), F(2, 7), F(-3, 7)]
Mstd = [[7 * v for v in v1], [-7 * v for v in v1], [F(7, 2) * v for v in v2], [F(-7, 2) * v for v in v2]]
e4 = [2, 1, 3]
mu4 = [1, -2, 0]
pat = [(1, -1, 1), (1, 1, -1), (1, 1, 1), (-1, 1, 1)]
X4, y4 = [], []
for g in range(4):
    for sgn in (1, -1):
        X4.append([mu4[j] + Mstd[g][j] * e4[j] + sgn * pat[g][j] * e4[j] for j in range(3)])
        y4.append(g)
ex4 = prep(X4, y4, 4, [F(v) for v in e4])
ex4["X"], ex4["y"] = X4, y4
assert ex4["M"] == Mstd
A = ex4["A"]
d1, d2 = F(49, 2), F(49, 8)
assert mv(A, v1) == [d1 * v for v in v1] and mv(A, v2) == [d2 * v for v in v2] and mv(A, v3) == [0, 0, 0]
ex4.update(v1=v1, d1=d1, d2=d2, v3=v3)
ex4["v2"] = [-v for v in v2]        # sign convention: the entry largest in size is positive
# one pass from v1 with the lasso penalty
ex4["lam"] = F(2, 7)
ex4["q1"] = [soft(d1 * ex4["lam"] / 2, v) for v in mv(A, v1)]
# one pass from v1 with the fused penalty
ex4["lam2"] = F(3, 7)
u = mv(A, v1)
ex4["zf"] = tv1d(u, d1 * ex4["lam2"] / 2)
ex4["tf"] = tv_cert(u, ex4["zf"], d1 * ex4["lam2"] / 2)
ex4["qf"] = [soft(d1 * ex4["lam"] / 2, v) for v in ex4["zf"]]
assert ex4["zf"][0] == ex4["zf"][1] != ex4["zf"][2]
assert all(soft(d1 * 2 / 2, v) == 0 for v in u)
# deflation
Av = mv(A, v1)
ex4["A2"] = [[A[j][k] - Av[j] * Av[k] / dot(v1, Av) for k in range(3)] for j in range(3)]
assert mv(ex4["A2"], ex4["v2"]) == [d2 * v for v in ex4["v2"]]
ex4["B"] = [[F(1, 2) * v for v in r] for r in Mstd]
ex4["D1"] = [[v] for v in v1]
ex4["D2"] = [[a, b] for a, b in zip(v1, ex4["v2"])]
ex4["Xnew"] = fr([[5, 1, 18], [-3, -5, -18], [4, -5, 3], [-2, 1, -3], [1, -2, 0], [3, 0, 6],
                  [0, 0, 0], [2, -4, 10]])
ex4["score1"] = scores(ex4["D1"], ex4["M"], ex4["mu"], ex4["sd"], ex4["Xnew"])
ex4["score2"] = scores(ex4["D2"], ex4["M"], ex4["mu"], ex4["sd"], ex4["Xnew"])
for nm in ("score1", "score2"):
    ex4["pred" + nm[-1]] = [argmax_first(s) for s in ex4[nm]]
    ex4["tie" + nm[-1]] = [is_tie(s) for s in ex4[nm]]

# ---- ex1: one predictor, three classes of 2, 8 and 8 rows ---------------------
# The case where the comparisons of the solver are equalities: at lambda = 2
# the only entry of A b equals the threshold d, and the between-class matrix
# has rank one, so nothing is left for a second vector.
m1c = [4, 1, -2]
X1 = fr([[m1c[0] + s] for s in (1, -1)] + [[m1c[g] + s] for g in (1, 2) for s in (1, -1) * 4])
y1 = [0, 0] + [1] * 8 + [2] * 8
ex1 = prep(X1, y1, 3, [F(1)])
ex1["X"], ex1["y"] = X1, y1
assert ex1["mu"] == [0] and ex1["M"] == [[4], [1], [-2]] and ex1["A"] == [[4]]
ex1["d"] = F(4)
ex1["v"] = [F(1)]
ex1["rt"] = [F(1, 3), F(2, 3), F(2, 3)]
assert all(r * r == q for r, q in zip(ex1["rt"], ex1["pi"]))
ex1["B"] = [[r * v for v in row] for r, row in zip(ex1["rt"], ex1["M"])]
assert mv(ex1["A"], ex1["v"]) == [ex1["d"]]                      # |A b| = d exactly
assert soft(ex1["d"] * 2 / 2, mv(ex1["A"], ex1["v"])[0]) == 0
ex1["Xnew"] = fr([[5], [3], [F(5, 2)], [1], [F(-1, 2)], [-3]])
ex1["D1"] = [[F(1)]]
ex1["D2"] = [[F(1), F(0)]]
ex1["score"] = scores(ex1["D1"], ex1["M"], ex1["mu"], ex1["sd"], ex1["Xnew"])
assert ex1["score"] == scores(ex1["D2"], ex1["M"], ex1["mu"], ex1["sd"], ex1["Xnew"])

# ---- fusion step examples ------------------------------------------------------
TV = []
for name, u, lam, lam1 in [("tvA", [1, 3, 2, 6, 5, 0], F(1), F(3, 2)),
                           ("tvB", [1, 3, 2, 6, 5, 0], F(5, 2), F(1)),
                           ("tvC", [-4, 0, 3, 3, -5, 7, 8], F(2), F(1, 2)),
                           ("tvD", [2, -1, 4, 0], F(10), F(1))]:
    u = [F(v) for v in u]
    z = tv1d(u, lam)
    TV.append(dict(name=name, u=u, lam=lam, z=z, t=tv_cert(u, z, lam), lam1=lam1,
                   q=[soft(lam1, v) for v in z]))
assert len(set(TV[3]["z"])) == 1    # everything fused: the mean

# ---- output ---------------------------------------------------------------------
q_ = lambda v: f"{v.numerator}/{v.denominator}" if v.denominator != 1 else f"{v.numerator}"
ql = lambda v: f"({q_(v)})" if v < 0 else q_(v)
vec = lambda xs: "![" + ", ".join(ql(F(v)) for v in xs) + "]"
mat = lambda M: "![" + ", ".join(vec(r) for r in M) + "]"
ivec = lambda xs: "![" + ", ".join(str(v) for v in xs) + "]"

HEADER = r"""import RR.Plda.Basic
import RR.Plda.Step
import RR.Plda.Deflate
import RR.Plda.Rank
import RR.Plda.Classify

/-!
# Worked penalised-discriminant examples with exact answers

Generated by `dev/lean/core/golden/plda.py`; do not edit by hand. The same
numbers are in `tests/testthat/data/lean-plda-golden.R`, and the package tests
require `plda()` and its engine to reproduce them.

* `ex2`: two classes of 2 and 6 rows, three predictors. Proved: the overall
  means, within-class standard deviations, standardised class means, class
  proportions and the between-class matrix; its leading eigenpair
  (`d = 63/8`, direction `(4, 5, 1)`); that for `lambda = 32/105` the vector
  `(3/5, 4/5, 0)` is a fixed point of the iteration (`ex2.fixed`), hence
  stationary (`ex2.stationary`); the criterion there; the scores of six new
  rows.
* `ex4`: four classes of two rows, three predictors, with between-class matrix
  `49/2 v₁ v₁' + 49/8 v₂ v₂'` for orthonormal rational `v₁, v₂`. Proved: the
  same quantities; the leading eigenpair and the sign convention; with
  `lambda = 0` the first vector is `v₁` (`ex4.fixed0`); the vector before
  normalisation after one pass with `lambda = 2/7` (`ex4.pass_l1`) and with
  the fused penalty `lambda2 = 3/7` (`ex4.pass_fused`, with the certificate of
  the fusion step); for `lambda = 2` the pass gives zero (`ex4.pass_zero`); the
  deflated matrix for the second vector, its leading eigenpair and the second
  vector for `lambda = 0`; that nothing is left for a third vector
  (`ex4.nothing_left`); the scores and predicted classes of eight new rows
  with one and with two discriminant vectors.
* `ex1`: three classes of 2, 8 and 8 rows, one predictor: the case where the
  comparisons of the solver are equalities. Proved: the same quantities
  (`A = (4)`, `d = 4`); that the only entry of `A b` equals the threshold at
  `lambda = 2` (`ex1.at_threshold`) and the pass gives zero for every
  `lambda ≥ 2` and either penalty (`ex1.zero`, `ex1.zero_fused`); that `B` has
  rank at most one (`ex1.rank_le`), so that after the first vector nothing is
  left (`ex1.nothing_left`, by the rank rule); that a zero second vector does
  not change the scores (`ex1.score_eq`, `ex1.score2_eq`).
* `tvA` … `tvD`: inputs and outputs of the fusion step (1-D total-variation
  denoising) with their certificates, and the fused-lasso signal approximation
  obtained by soft-thresholding the output.

Scores are without the log prior (`c = 0`); in `ex4` the classes have equal
size, so the proved classes are the ones `predict()` returns.
-/

namespace RR.Plda

open Matrix
open RR.Lda (maha propPrior IsPred)

"""

def common(nm, e, n, p, G):
    L = [f"/-! ### Example `{nm}` -/\n"]
    d = lambda what, ty, val: L.append(f"def {nm}.{what} : {ty} := {val}")
    d("X", f"Matrix (Fin {n}) (Fin {p}) ℚ", mat(e["X"]))
    d("y", f"Fin {n} → Fin {G}", ivec(e["y"]))
    d("mean", f"Fin {p} → ℚ", vec(e["mu"]))
    d("sd", f"Fin {p} → ℚ", vec(e["sd"]))
    d("pi", f"Fin {G} → ℚ", vec(e["pi"]))
    d("M", f"Fin {G} → Fin {p} → ℚ", mat(e["M"]))
    d("A", f"Matrix (Fin {p}) (Fin {p}) ℚ", mat(e["A"]))
    L.append(f"""
theorem {nm}.mu_eq : mu {nm}.X = {nm}.mean := by decide +kernel

theorem {nm}.sd_ok : IsSd {nm}.X {nm}.y {nm}.sd := by unfold IsSd; decide +kernel

theorem {nm}.prior_eq : propPrior {nm}.y = {nm}.pi := by decide +kernel

theorem {nm}.M_eq : stdMean {nm}.X {nm}.y {nm}.sd = {nm}.M := by decide +kernel

theorem {nm}.A_eq : between {nm}.pi {nm}.M = {nm}.A := by decide +kernel

theorem {nm}.A_symm : {nm}.Aᵀ = {nm}.A := by decide +kernel

theorem {nm}.A_psd : ∀ v, 0 ≤ maha {nm}.A v := fun v => by
  rw [← {nm}.A_eq]; exact maha_between_nonneg _ (by decide +kernel) _ v
""")
    return L

def lean_ex2(e):
    nm = "ex2"
    L = common(nm, e, 8, 3, 2)
    T = len(e["Xnew"])
    L.append(f"""def ex2.delta : Fin 3 → ℚ := {vec(e['delta'])}
def ex2.d : ℚ := {q_(e['d'])}
def ex2.lam : ℚ := {q_(e['lam'])}
def ex2.b : Fin 3 → ℚ := {vec(e['b'])}
def ex2.D : Matrix (Fin 3) (Fin 1) ℚ := {mat(e['D'])}
def ex2.Xnew : Fin {T} → Fin 3 → ℚ := {mat(e['Xnew'])}
def ex2.sc : Fin {T} → Fin 2 → ℚ := {mat(e['score'])}

theorem ex2.delta_eq : ex2.M 0 - ex2.M 1 = ex2.delta := by decide +kernel

/-- The between-class matrix has rank one. -/
theorem ex2.A_rank_one : ex2.A = ({q_(e['kappa'])} : ℚ) • vecMulVec ex2.delta ex2.delta := by
  decide +kernel

/-- `d` is the largest eigenvalue, with eigenvector `delta` (the starting
direction is `delta / √42`). -/
theorem ex2.eig : ex2.A *ᵥ ex2.delta = ex2.d • ex2.delta := by decide +kernel

theorem ex2.top : ∀ x, maha ex2.A x ≤ ex2.d * (x ⬝ᵥ x) := fun x => by
  have h := rank_one_top ({q_(e['kappa'])} : ℚ) (by norm_num) ex2.delta x
  rw [← ex2.A_rank_one] at h
  have e : ({q_(e['kappa'])} : ℚ) * (ex2.delta ⬝ᵥ ex2.delta) = ex2.d := by decide +kernel
  rwa [e] at h

theorem ex2.b_unit : ex2.b ⬝ᵥ ex2.b = 1 := by decide +kernel

theorem ex2.soft_eq :
    softv (ex2.d * ex2.lam / 2) (ex2.A *ᵥ ex2.b) = ({q_(e['c'])} : ℚ) • ex2.b := by decide +kernel

/-- **`b = (3/5, 4/5, 0)` is a fixed point of the iteration** for
`lambda = {q_(e['lam'])}`. -/
theorem ex2.fixed : IsStepL1 ex2.A ex2.d ex2.lam ex2.b ex2.b :=
  Or.inr ⟨{q_(e['c'])}, by norm_num, ex2.soft_eq, ex2.b_unit⟩

/-- Hence no vector of the unit ball improves the minorised criterion. -/
theorem ex2.stationary (β : Fin 3 → ℚ) (hβ : β ⬝ᵥ β ≤ 1) :
    2 * ((β - ex2.b) ⬝ᵥ ex2.A *ᵥ ex2.b) ≤ ex2.d * (ex2.lam * l1 β - ex2.lam * l1 ex2.b) := by
  have h := fixed_stationary (lo := fun k : Fin 0 => k.elim0) (hi := fun k : Fin 0 => k.elim0)
    (d := ex2.d) (lam := ex2.lam) (lam2 := 0) (by decide +kernel) (by decide +kernel) le_rfl
    (isStep_of_l1 _ _ ex2.fixed) β hβ
  simpa [pen] using h

theorem ex2.crit_eq : critL1 ex2.A ex2.d ex2.lam ex2.b = {q_(e['crit'])} := by decide +kernel

/-- For `lambda ≥ 2` the pass from any vector of the unit ball gives zero. -/
theorem ex2.zero {{lam : ℚ}} (hlam : 2 ≤ lam) {{b b' : Fin 3 → ℚ}} (hb : b ⬝ᵥ b ≤ 1) :
    IsStepL1 ex2.A ex2.d lam b b' ↔ b' = 0 :=
  isStepL1_zero_of_two_le ex2.A_symm ex2.A_psd ex2.top hlam hb

theorem ex2.score_eq :
    (fun t => score ex2.D ex2.M (fun _ => 0) (zscore ex2.mean ex2.sd (ex2.Xnew t))) = ex2.sc := by
  decide +kernel
""")
    return "\n".join(L)

def lean_ex4(e):
    nm = "ex4"
    L = common(nm, e, 8, 3, 4)
    T = len(e["Xnew"])
    d1, d2 = e["d1"], e["d2"]
    L.append(f"""def ex4.v1 : Fin 3 → ℚ := {vec(e['v1'])}
def ex4.v2 : Fin 3 → ℚ := {vec(e['v2'])}
def ex4.v3 : Fin 3 → ℚ := {vec(e['v3'])}
def ex4.d1 : ℚ := {q_(d1)}
def ex4.d2 : ℚ := {q_(d2)}
def ex4.lam : ℚ := {q_(e['lam'])}
def ex4.lam2 : ℚ := {q_(e['lam2'])}
def ex4.q1 : Fin 3 → ℚ := {vec(e['q1'])}
def ex4.zf : Fin 3 → ℚ := {vec(e['zf'])}
def ex4.tf : Fin 2 → ℚ := {vec(e['tf'])}
def ex4.qf : Fin 3 → ℚ := {vec(e['qf'])}
def ex4.B : Matrix (Fin 4) (Fin 3) ℚ := {mat(e['B'])}
def ex4.A2 : Matrix (Fin 3) (Fin 3) ℚ := {mat(e['A2'])}
def ex4.D1 : Matrix (Fin 3) (Fin 1) ℚ := {mat(e['D1'])}
def ex4.D2 : Matrix (Fin 3) (Fin 2) ℚ := {mat(e['D2'])}
def ex4.Xnew : Fin {T} → Fin 3 → ℚ := {mat(e['Xnew'])}
def ex4.sc1 : Fin {T} → Fin 4 → ℚ := {mat(e['score1'])}
def ex4.sc2 : Fin {T} → Fin 4 → ℚ := {mat(e['score2'])}
def ex4.pred1 : Fin {T} → Fin 4 := {ivec(e['pred1'])}
def ex4.pred2 : Fin {T} → Fin 4 := {ivec(e['pred2'])}

/-- The leading eigenpair of the between-class matrix. -/
theorem ex4.lead : IsLead ex4.A ex4.d1 ex4.v1 :=
  ⟨by decide +kernel, by decide +kernel,
    top_of_between (![{q_(d1)}, {q_(d1 - d2)}] : Fin 2 → ℚ) ![ex4.v3, ex4.v2] (by decide +kernel)
      (by decide +kernel)⟩

/-- The starting direction has the sign the code gives it. -/
theorem ex4.sign1 : SignOK ex4.v1 := by unfold SignOK; decide +kernel

/-- With `lambda = 0` the first discriminant vector is `v1`. -/
theorem ex4.fixed0 : IsStepL1 ex4.A ex4.d1 0 ex4.v1 ex4.v1 := lead_step ex4.lead (by decide +kernel)

/-- One pass from `v1` with `lambda = {q_(e['lam'])}`, before normalisation. -/
theorem ex4.pass_l1 : softv (ex4.d1 * ex4.lam / 2) (ex4.A *ᵥ ex4.v1) = ex4.q1 := by decide +kernel

/-- With `lambda = 2` everything is thresholded away. -/
theorem ex4.pass_zero : softv (ex4.d1 * 2 / 2) (ex4.A *ᵥ ex4.v1) = 0 := by decide +kernel

/-- One pass from `v1` with the fused penalty: the fusion step (weight
`d lambda2 / 2`) fuses the first two entries ... -/
theorem ex4.pass_fused_cert :
    TVCert Fin.castSucc Fin.succ (ex4.d1 * ex4.lam2 / 2) (ex4.A *ᵥ ex4.v1) ex4.zf ex4.tf :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel⟩

/-- ... and the threshold gives the vector before normalisation. -/
theorem ex4.pass_fused : softv (ex4.d1 * ex4.lam / 2) ex4.zf = ex4.qf := by decide +kernel

theorem ex4.B_eq : bmat (fun _ => 1 / 2) ex4.M = ex4.B := by decide +kernel

theorem ex4.BtB : ex4.Bᵀ * ex4.B = ex4.A := by decide +kernel

/-- The matrix the iteration runs on for the second vector, after `v1`. -/
theorem ex4.A2_eq : deflated ex4.B (fun _ : Unit => ex4.B *ᵥ ex4.v1) = ex4.A2 := by
  rw [deflated_one, ex4.BtB]
  decide +kernel

theorem ex4.lead2 : IsLead ex4.A2 ex4.d2 ex4.v2 :=
  ⟨by decide +kernel, by decide +kernel,
    top_of_between (![{q_(d2)}, {q_(d2)}] : Fin 2 → ℚ) ![ex4.v1, ex4.v3] (by decide +kernel)
      (by decide +kernel)⟩

/-- The second direction is `-(3, -6, 2)/7`: its entry largest in size is made
positive. -/
theorem ex4.sign2 : SignOK ex4.v2 := by unfold SignOK; decide +kernel

/-- With `lambda = 0` the second discriminant vector is `v2`. -/
theorem ex4.fixed0_2 : IsStepL1 ex4.A2 ex4.d2 0 ex4.v2 ex4.v2 :=
  lead_step ex4.lead2 (by decide +kernel)

/-- After two vectors nothing is left (the between-class matrix has rank two):
in exact arithmetic a third discriminant vector is zero. -/
theorem ex4.orth : Orth ![ex4.B *ᵥ ex4.v1, ex4.B *ᵥ ex4.v2] := by unfold Orth; decide +kernel

theorem ex4.nothing_left : deflated ex4.B ![ex4.B *ᵥ ex4.v1, ex4.B *ᵥ ex4.v2] = 0 := by
  rw [deflated_eq, ex4.BtB]
  decide +kernel

theorem ex4.score1_eq :
    (fun t => score ex4.D1 ex4.M (fun _ => 0) (zscore ex4.mean ex4.sd (ex4.Xnew t))) = ex4.sc1 := by
  decide +kernel

theorem ex4.score2_eq :
    (fun t => score ex4.D2 ex4.M (fun _ => 0) (zscore ex4.mean ex4.sd (ex4.Xnew t))) = ex4.sc2 := by
  decide +kernel

/-- The predicted classes with one and with two discriminant vectors. -/
theorem ex4.pred1_ok : ∀ t, IsPred (ex4.sc1 t) (ex4.pred1 t) := by decide +kernel

theorem ex4.pred2_ok : ∀ t, IsPred (ex4.sc2 t) (ex4.pred2 t) := by decide +kernel
""")
    return "\n".join(L)

def lean_ex1(e):
    T = len(e["Xnew"])
    L = common("ex1", e, 18, 1, 3)
    L.append(f"""
def ex1.d : ℚ := {q_(e['d'])}
def ex1.v : Fin 1 → ℚ := {vec(e['v'])}
def ex1.rt : Fin 3 → ℚ := {vec(e['rt'])}
def ex1.B : Matrix (Fin 3) (Fin 1) ℚ := {mat(e['B'])}
def ex1.D1 : Matrix (Fin 1) (Fin 1) ℚ := {mat(e['D1'])}
def ex1.D2 : Matrix (Fin 1) (Fin 2) ℚ := {mat(e['D2'])}
def ex1.Xnew : Fin {T} → Fin 1 → ℚ := {mat(e['Xnew'])}
def ex1.sc : Fin {T} → Fin 3 → ℚ := {mat(e['score'])}

/-- The leading eigenpair: with one predictor the unit vector is `(1)`. -/
theorem ex1.lead : IsLead ex1.A ex1.d ex1.v :=
  ⟨by decide +kernel, by decide +kernel,
    top_of_between (![0] : Fin 1 → ℚ) ![![0]] (by decide +kernel) (by decide +kernel)⟩

theorem ex1.sign : SignOK ex1.v := by unfold SignOK; decide +kernel

/-- At `lambda = 2` the entry of `A b` equals the threshold `d * lambda / 2`
exactly: the comparison rounding used to decide. -/
theorem ex1.at_threshold : (ex1.A *ᵥ ex1.v) 0 = ex1.d * 2 / 2 := by decide +kernel

theorem ex1.pass_zero : softv (ex1.d * 2 / 2) (ex1.A *ᵥ ex1.v) = 0 := by decide +kernel

/-- For `lambda ≥ 2` the pass ends at zero (the general theorem applied). -/
theorem ex1.zero {{lam : ℚ}} (hlam : 2 ≤ lam) {{b b' : Fin 1 → ℚ}} (hb : b ⬝ᵥ b ≤ 1) :
    IsStepL1 ex1.A ex1.d lam b b' ↔ b' = 0 :=
  isStepL1_zero_of_two_le ex1.A_symm ex1.A_psd ex1.lead.top hlam hb

/-- ... and with the fused penalty, whatever the pairs. -/
theorem ex1.zero_fused {{r : Type}} [Fintype r] {{lo hi : r → Fin 1}} {{lam lam2 : ℚ}}
    (hlam : 2 ≤ lam) (hlam2 : 0 ≤ lam2) {{b b' : Fin 1 → ℚ}} (hb : b ⬝ᵥ b ≤ 1)
    (h : IsStep ex1.A lo hi ex1.d lam lam2 b b') : b' = 0 :=
  isStep_zero_of_two_le ex1.A_symm ex1.A_psd ex1.lead.top hlam hlam2 hb h

theorem ex1.rt_sq : ∀ g, ex1.rt g ^ 2 = ex1.pi g := by decide +kernel

theorem ex1.B_eq : bmat ex1.rt ex1.M = ex1.B := by decide +kernel

theorem ex1.BtB : ex1.Bᵀ * ex1.B = ex1.A := by decide +kernel

/-- One predictor: `B` has rank at most one (it is also below the number of
classes, `rank_bmat_lt_card`). -/
theorem ex1.rank_le : ex1.B.rank ≤ 1 := by
  rw [← ex1.B_eq]; exact rank_bmat_le_card _ _

theorem ex1.rank_lt : ex1.B.rank < 3 := by
  rw [← ex1.B_eq]
  exact rank_bmat_lt_card ex1.rt ex1.pi ex1.rt_sq _ (by decide +kernel) (by decide +kernel)

/-- After the first vector nothing is left, by the rank rule: a second
discriminant vector is zero. -/
theorem ex1.nothing_left : deflated ex1.B (fun _ : Unit => ex1.B *ᵥ ex1.v) = 0 :=
  deflated_eq_zero_of_rank ex1.B (fun k l h => absurd rfl h) (fun _ => by decide +kernel)
    (fun _ => ⟨ex1.v, rfl⟩) (by simpa using ex1.rank_le)

theorem ex1.score_eq :
    (fun t => score ex1.D1 ex1.M (fun _ => 0) (zscore ex1.mean ex1.sd (ex1.Xnew t))) = ex1.sc := by
  decide +kernel

/-- A zero second vector changes no score. -/
theorem ex1.score2_eq :
    (fun t => score ex1.D2 ex1.M (fun _ => 0) (zscore ex1.mean ex1.sd (ex1.Xnew t))) = ex1.sc := by
  decide +kernel
""")
    return "\n".join(L)

def lean_tv(e):
    nm, N = e["name"], len(e["u"])
    return f"""/-! ### Fusion step `{nm}` -/

def {nm}.u : Fin {N} → ℚ := {vec(e['u'])}
def {nm}.z : Fin {N} → ℚ := {vec(e['z'])}
def {nm}.t : Fin {N - 1} → ℚ := {vec(e['t'])}
def {nm}.q : Fin {N} → ℚ := {vec(e['q'])}

/-- `z` is the output of the fusion step for input `u` and weight `{q_(e['lam'])}`. -/
theorem {nm}.cert : TVCert Fin.castSucc Fin.succ ({q_(e['lam'])} : ℚ) {nm}.u {nm}.z {nm}.t :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel⟩

/-- Soft-thresholded at `{q_(e['lam1'])}` it is the fused-lasso signal approximation
(`flsa_min` with `{nm}.cert`). -/
theorem {nm}.soft_eq : softv ({q_(e['lam1'])} : ℚ) {nm}.z = {nm}.q := by decide +kernel
"""

here = os.path.dirname(os.path.abspath(__file__))
core = os.path.dirname(here)
os.makedirs(os.path.join(core, "RR", "Plda"), exist_ok=True)
with open(os.path.join(core, "RR", "Plda", "Golden.lean"), "w") as f:
    f.write(HEADER + lean_ex2(ex2) + "\n" + lean_ex4(ex4) + "\n" + lean_ex1(ex1) + "\n" +
            "\n".join(lean_tv(e) for e in TV) + "\nend RR.Plda\n")

rv = lambda xs: "c(" + ", ".join(q_(F(v)) for v in xs) + ")"
rm = lambda M: f"matrix({rv([v for r in M for v in r])}, {len(M)}, {len(M[0])}, byrow = TRUE)"
rb = lambda xs: "c(" + ", ".join("TRUE" if v else "FALSE" for v in xs) + ")"
ri = lambda xs: "c(" + ", ".join(str(v + 1) for v in xs) + ")"
R = ["# Generated by dev/lean/core/golden/plda.py; the same numbers are proved in",
     "# dev/lean/core/RR/Plda/Golden.lean. Do not edit by hand.",
     "# Classes are 1-based here (0-based in the Lean); scores are without the log prior.",
     "list("]
def rcommon(e):
    return [f"    x = {rm(e['X'])},", f"    y = {ri(e['y'])},", f"    mu = {rv(e['mu'])},",
            f"    sdw = {rv(e['sd'])},", f"    prior = {rv(e['pi'])},",
            f"    cmeans = {rm(e['M'])},", f"    between = {rm(e['A'])},"]
R.append("  ex2 = list(")
R += rcommon(ex2)
R += [f"    delta = {rv(ex2['delta'])},", f"    d = {q_(ex2['d'])},", f"    lambda = {q_(ex2['lam'])},",
      f"    b = {rv(ex2['b'])},", f"    c = {q_(ex2['c'])},", f"    crit = {q_(ex2['crit'])},",
      f"    newx = {rm(ex2['Xnew'])},", f"    score = {rm(ex2['score'])}", "  ),"]
R.append("  ex4 = list(")
R += rcommon(ex4)
R += [f"    v1 = {rv(ex4['v1'])},", f"    v2 = {rv(ex4['v2'])},", f"    d1 = {q_(ex4['d1'])},",
      f"    d2 = {q_(ex4['d2'])},", f"    lambda = {q_(ex4['lam'])},", f"    lambda2 = {q_(ex4['lam2'])},",
      f"    q1 = {rv(ex4['q1'])},", f"    zf = {rv(ex4['zf'])},", f"    tf = {rv(ex4['tf'])},",
      f"    qf = {rv(ex4['qf'])},", f"    between2 = {rm(ex4['A2'])},",
      f"    newx = {rm(ex4['Xnew'])},", f"    score1 = {rm(ex4['score1'])},",
      f"    score2 = {rm(ex4['score2'])},", f"    pred1 = {ri(ex4['pred1'])},",
      f"    pred2 = {ri(ex4['pred2'])},", f"    tie1 = {rb(ex4['tie1'])},",
      f"    tie2 = {rb(ex4['tie2'])}", "  ),"]
R.append("  ex1 = list(")
R += rcommon(ex1)
R += [f"    d = {q_(ex1['d'])},", f"    newx = {rm(ex1['Xnew'])},", f"    score = {rm(ex1['score'])}", "  ),"]
R.append("  tv = list(")
for k, e in enumerate(TV):
    R.append(f"    {e['name']} = list(u = {rv(e['u'])}, lambda = {q_(e['lam'])}, z = {rv(e['z'])}, "
             f"t = {rv(e['t'])}, lambda1 = {q_(e['lam1'])}, q = {rv(e['q'])})" +
             ("," if k + 1 < len(TV) else ""))
R.append("  )")
R.append(")")
root = os.path.dirname(os.path.dirname(os.path.dirname(core)))
with open(os.path.join(root, "tests", "testthat", "data", "lean-plda-golden.R"), "w") as f:
    f.write("\n".join(R) + "\n")
