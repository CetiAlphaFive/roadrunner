"""Worked component-wise P-spline boosting examples with exact rational answers.

Writes RR/Bgam/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-bgam-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/bgam.py
"""
from fractions import Fraction as F
import os

# ---- the definitions of RR/Bgam, on exact rationals ---------------------------
def knots(lo, hi, n, deg):                         # RR.Bgam.knots
    return [lo + (hi - lo) * F(min(max(i - deg, 0), n + 1), n + 1)
            for i in range(n + 2 * deg + 2)]

def wl(a, b, x):
    return (x - a) / (b - a) if a < b else F(0)

def wr(a, b, x):
    return (b - x) / (b - a) if a < b else F(0)

def bsp(t, s, d, j, x):                            # RR.Bgam.bsp
    if d == 0:
        return F(int(j == s))
    return (wl(t[j], t[j + d], x) * bsp(t, s, d - 1, j, x)
            + wr(t[j + 1], t[j + d + 1], x) * bsp(t, s, d - 1, j + 1, x))

def span_idx(t, x):                                # RR.Bgam.spanIdx
    nk = len(t)
    if t[nk - 1] <= x:
        return max([j for j in range(nk - 1) if t[j] < t[j + 1]] + [0])
    return max([j for j in range(nk) if t[j] <= x] + [0])

def basis_row(t, deg, x):                          # RR.Bgam.basis
    nk = len(t)
    K = nk - deg - 1
    xc = max(t[0], min(t[nk - 1], x))
    s = span_idx(t, xc)
    row = [bsp(t, s, deg, j, xc) for j in range(K)]
    if x < t[0]:
        h = deg * (x - t[0]) / (t[deg + 1] - t[1])
        row[1] += h
        row[0] -= h
    elif t[nk - 1] < x:
        h = deg * (x - t[nk - 1]) / (t[nk - 2] - t[nk - 2 - deg])
        row[K - 1] += h
        row[K - 2] -= h
    return row

def rescale(t, deg):                               # RR.Bgam.rescale
    nk = len(t)
    return [(v - t[0]) / (t[nk - 1] - t[0]) * (nk - 2 * deg - 1) for v in t]

def dop(tau, deg, l, v):                           # RR.Bgam.dop (as far as v reaches)
    for r in range(1, l + 1):
        v = [(v[i + 1] - v[i]) / ((tau[i + deg + 1] - tau[i + r]) / (deg + 1 - r))
             for i in range(len(v) - 1)]
    return v

def pen_mat(tau, deg, dpen, K):                    # RR.Bgam.penMat
    cols = [dop(tau, deg, dpen, [F(int(k == a)) for k in range(K)]) for a in range(K)]
    return [[sum(x * y for x, y in zip(cols[a], cols[c])) for c in range(K)] for a in range(K)]

def greville(t, deg, j):
    return sum(t[j + 1 + k] for k in range(deg)) / deg

# ---- exact linear algebra ------------------------------------------------------
def solve(A, b):
    n = len(A)
    M = [list(r) + [v] for r, v in zip(A, b)]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        M[c] = [v / M[c][c] for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                M[r] = [a - M[r][c] * bb for a, bb in zip(M[r], M[c])]
    return [r[n] for r in M]

def mv(A, v):
    return [sum(a * b for a, b in zip(r, v)) for r in A]

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))

def gram(w, B):
    K = len(B[0])
    return [[sum(wi * r[a] * r[c] for wi, r in zip(w, B)) for c in range(K)] for a in range(K)]

def xty(w, B, u):
    return [sum(wi * r[a] * ui for wi, r, ui in zip(w, B, u)) for a in range(len(B[0]))]

fr = lambda xs: [F(v) for v in xs]

# ---- one example ---------------------------------------------------------------
def run(name, X, y, w, kinds, nknots, deg, dpen, lam, nu, mstop, family, newx):
    """kinds[j] is "spline" or "linear". w are the weights after rescaling to mean one."""
    n, p = len(y), len(X)
    assert sum(w) == n
    learners = []
    for j in range(p):
        xj = X[j]
        if kinds[j] == "linear":
            c = dot(w, xj) / sum(w)        # the weighted mean
            B = [[v - c] for v in xj]
            learners.append(dict(kind="linear", center=c, B=B, P=[[F(0)]], K=1,
                                 Bnew=[[v - c] for v in newx[j]]))
        else:
            t = knots(min(xj), max(xj), nknots, deg)
            K = nknots + deg + 1
            B = [basis_row(t, deg, v) for v in xj]
            P = pen_mat(rescale(t, deg), deg, dpen, K)
            assert all(sum(r) == 1 for r in B)
            learners.append(dict(kind="spline", lo=min(xj), hi=max(xj), t=t, B=B, P=P, K=K,
                                 Bnew=[basis_row(t, deg, v) for v in newx[j]],
                                 grev=[greville(t, deg, k) for k in range(K)]))
    m0 = dot(w, y) / sum(w)
    if family == "gaussian":
        F0 = m0
    else:
        F0 = None          # log(m0 / (1 - m0)); sigmoid(F0) = m0
    Fv = [F0] * n
    acc = [[F(0)] * l["K"] for l in learners]
    steps = []
    for m in range(mstop):
        if family == "gaussian":
            u = [yi - fi for yi, fi in zip(y, Fv)]
        else:
            assert m == 0
            u = [4 * (yi - m0) for yi in y]
        betas, gains = [], []
        for j, l in enumerate(learners):
            G = gram(w, l["B"])
            r = xty(w, l["B"], u)
            A = [[G[a][c] + lam[j] * l["P"][a][c] for c in range(l["K"])] for a in range(l["K"])]
            beta = solve(A, r)
            betas.append(beta)
            gains.append(2 * dot(beta, r) - dot(beta, mv(G, beta)))
        best = max(range(p), key=lambda j: (gains[j], -j))
        acc[best] = [a + nu * b for a, b in zip(acc[best], betas[best])]
        st = dict(u=u, betas=betas, gains=gains, sel=best)
        if family == "gaussian":
            Fv = [f + nu * v for f, v in zip(Fv, mv(learners[best]["B"], betas[best]))]
            st["F"] = Fv
            # $loss_path: the weighted mean squared error
            st["loss"] = sum(wi * (yi - fi) ** 2 for wi, yi, fi in zip(w, y, Fv)) / sum(w)
            st["wrss"] = sum(wi * (yi - fi) ** 2 for wi, yi, fi in zip(w, y, Fv))
        else:
            st["dF"] = [nu * v for v in mv(learners[best]["B"], betas[best])]
        steps.append(st)
    if family == "gaussian":
        pred = [F0 + sum(dot(l["Bnew"][i], acc[j]) for j, l in enumerate(learners))
                for i in range(len(newx[0]))]
    else:                  # the part of the prediction added to F0
        pred = [sum(dot(l["Bnew"][i], acc[j]) for j, l in enumerate(learners))
                for i in range(len(newx[0]))]
    return dict(name=name, n=n, p=p, X=X, y=y, w=w, kinds=kinds, nknots=nknots, deg=deg,
                dpen=dpen, lam=lam, nu=nu, mstop=mstop, family=family, newx=newx,
                learners=learners, m0=m0, F0=F0, steps=steps, acc=acc, pred=pred)

x1 = fr([0, F(1, 2), 1, F(3, 2), 2, F(5, 2), 3, F(1, 4), F(7, 4), F(11, 4)])
x2 = fr([-1, 1, 0, F(1, 2), F(-1, 2), F(1, 4), F(-3, 4), F(3, 4), F(-1, 4), 0])

# exA: gaussian, three quadratic splines (the third predictor repeats the first).
exA = run("exA", [x1, x2, x1], fr([6, 5, 0, 1, 1, 1, 5, 4, 0, 2]), fr([1] * 10),
          ["spline"] * 3, 2, 2, 2, fr([1, F(1, 2), 1]), F(1, 2), 3, "gaussian",
          [fr([F(1, 3), F(7, 2), -1]), fr([F(1, 5), F(-3, 2), 2]), fr([F(8, 3), F(-1, 2), 4])])

# exB: gaussian with weights, a piecewise-linear spline with a first-order
# penalty and an unpenalised linear base-learner.
exB = run("exB", [x1, x2], fr([-1, 3, 0, 2, 0, 2, 1, 2, 0, 2]),
          fr([F(1, 2), F(3, 2), 1, 1, 2, F(1, 2), F(1, 2), 1, 1, 1]),
          ["spline", "linear"], 2, 1, 1, fr([2, 5]), F(1), 2, "gaussian",
          [fr([F(2, 3), 5, F(-1, 2)]), fr([F(1, 3), 2, -3])])

# exC: binomial, the first step (the later ones are not rational).
exC = run("exC", [x2, x1], fr([0, 1, 0, 1, 0, 0, 0, 1, 0, 1]), fr([1] * 10),
          ["spline"] * 2, 1, 2, 1, fr([1, 1]), F(1, 2), 1, "binomial",
          [fr([F(1, 3), -2]), fr([F(2, 3), 4])])

for e in (exA, exB, exC):
    print(e["name"], "selected", [s["sel"] + 1 for s in e["steps"]],
          "gains", [[float(g) for g in s["gains"]] for s in e["steps"]])

# ---- Lean ----------------------------------------------------------------------
def q(v):
    v = F(v)
    s = str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
    return f"({s})" if v < 0 else s

def vec(xs):
    return "![" + ", ".join(q(v) for v in xs) + "]"

def mat(M):
    return "![" + ", ".join(vec(r) for r in M) + "]"

def wrap(s, width=98, indent="  "):
    out, line = [], ""
    for tok in s.replace("decide +kernel", "decide\x00+kernel").split(" "):
        if line and len(line) + 1 + len(tok) > width:
            out.append(line)
            line = indent + tok
        else:
            line = tok if not line else line + " " + tok
    out.append(line)
    return "\n".join(out).replace("\x00", " ")

L = []
def dv(name, n, xs):
    L.append(wrap(f"def {name} : Fin {n} → ℚ := {vec(xs)}"))
def dm(name, n, m, M):
    L.append(wrap(f"def {name} : Matrix (Fin {n}) (Fin {m}) ℚ := {mat(M)}"))
def dfn(name, n, m, M):
    L.append(wrap(f"def {name} : Fin {n} → Fin {m} → ℚ := {mat(M)}"))
def ds(name, v):
    L.append(f"def {name} : ℚ := {q(v)}")
def thm(name, stmt, proof="by decide +kernel", nowrap=False):
    L.append("")
    if nowrap:             # a tactic block that must stay on one line
        proof = proof.replace(" ", "\x00")
    body = wrap(f"{stmt} := {proof}", width=94, indent="  ")
    L.append(f"theorem {name} :\n" + "\n".join("    " + ln for ln in body.split("\n")))

def emit(e):
    nm, n, p = e["name"], e["n"], e["p"]
    deg, dpen, nkn = e["deg"], e["dpen"], e["nknots"]
    nk = nkn + 2 * deg + 2
    L.append("")
    L.append(f"/-! ### Example `{nm}` -/")
    L.append("")
    dv(f"{nm}.y", n, e["y"]); dv(f"{nm}.w", n, e["w"])
    ds(f"{nm}.nu", e["nu"])
    for j, l in enumerate(e["learners"]):
        J = j + 1
        dv(f"{nm}.x{J}", n, e["X"][j])
        ds(f"{nm}.lam{J}", e["lam"][j])
        dfn(f"{nm}.B{J}", n, l["K"], l["B"])
        dm(f"{nm}.P{J}", l["K"], l["K"], l["P"])
        dfn(f"{nm}.Bnew{J}", len(e["newx"][j]), l["K"], l["Bnew"])
        dv(f"{nm}.xnew{J}", len(e["newx"][j]), e["newx"][j])
        dv(f"{nm}.acc{J}", l["K"], e["acc"][j])
        if l["kind"] == "spline":
            dv(f"{nm}.t{J}", nk, l["t"])
            ds(f"{nm}.lo{J}", l["lo"]); ds(f"{nm}.hi{J}", l["hi"])
    if e["family"] == "gaussian":
        ds(f"{nm}.F0", e["F0"])
    else:
        ds(f"{nm}.mu0", e["m0"])
    for m, st in enumerate(e["steps"]):
        M = m + 1
        dv(f"{nm}.u{M}", n, st["u"])
        for j, l in enumerate(e["learners"]):
            dv(f"{nm}.beta{M}_{j + 1}", l["K"], st["betas"][j])
        dv(f"{nm}.gain{M}", p, st["gains"])
        if e["family"] == "gaussian":
            dv(f"{nm}.F{M}", n, st["F"])
    # the basis, the knots, the penalty
    for j, l in enumerate(e["learners"]):
        J = j + 1
        if l["kind"] == "spline":
            kn = f"(knots {nm}.lo{J} {nm}.hi{J} {nkn} {deg})"
            thm(f"{nm}.range{J}", f"(∀ i, {nm}.lo{J} ≤ {nm}.x{J} i ∧ {nm}.x{J} i ≤ {nm}.hi{J}) ∧ (∃ i, {nm}.x{J} i = {nm}.lo{J}) ∧ ∃ i, {nm}.x{J} i = {nm}.hi{J}")
            thm(f"{nm}.knots{J}", f"∀ i : Fin {nk}, knots {nm}.lo{J} {nm}.hi{J} {nkn} {deg} i = {nm}.t{J} i")
            thm(f"{nm}.basis{J}", f"design {kn} {nk} {deg} {l['K']} {nm}.x{J} = {nm}.B{J}")
            thm(f"{nm}.basisNew{J}", f"design {kn} {nk} {deg} {l['K']} {nm}.xnew{J} = {nm}.Bnew{J}")
            thm(f"{nm}.pen{J}", f"penMatrix (rescale {kn} {nk} {deg}) {deg} {dpen} {l['K']} = {nm}.P{J}")
            thm(f"{nm}.psd{J}", f"RR.Krls.PSD {nm}.P{J}", f"{nm}.pen{J} ▸ penMatrix_psd _ _ _ _")
        else:
            thm(f"{nm}.basis{J}", f"∀ i k, {nm}.B{J} i k = {nm}.x{J} i - RR.Krls.wmean {nm}.w {nm}.x{J}", "by unfold RR.Krls.wmean; decide +kernel", nowrap=True)
            thm(f"{nm}.basisNew{J}", f"∀ i k, {nm}.Bnew{J} i k = {nm}.xnew{J} i - RR.Krls.wmean {nm}.w {nm}.x{J}", "by unfold RR.Krls.wmean; decide +kernel", nowrap=True)
            thm(f"{nm}.psd{J}", f"RR.Krls.PSD {nm}.P{J}", f"⟨by decide +kernel, fun d => by simp [{nm}.P{J}, Matrix.mulVec, dotProduct]⟩")
    thm(f"{nm}.w_nonneg", f"∀ i, 0 ≤ {nm}.w i")
    thm(f"{nm}.w_mean", f"∑ i, {nm}.w i = {n}")
    if e["family"] == "gaussian":
        thm(f"{nm}.F0_eq", f"{nm}.F0 = (∑ i, {nm}.w i * {nm}.y i) / ∑ i, {nm}.w i")
    else:
        thm(f"{nm}.mu0_eq", f"{nm}.mu0 = (∑ i, {nm}.w i * {nm}.y i) / ∑ i, {nm}.w i")
    for m, st in enumerate(e["steps"]):
        M = m + 1
        sel = st["sel"] + 1
        if e["family"] == "gaussian":
            prev = f"{nm}.F{m} i" if m > 0 else f"{nm}.F0"
            thm(f"{nm}.resid{M}", f"∀ i, {nm}.u{M} i = {nm}.y i - {prev}")
        else:
            thm(f"{nm}.resid{M}", f"∀ i, {nm}.u{M} i = 4 * ({nm}.y i - {nm}.mu0)")
        for j, l in enumerate(e["learners"]):
            J = j + 1
            thm(f"{nm}.normal{M}_{J}", f"NormalP {nm}.w {nm}.B{J} {nm}.P{J} {nm}.u{M} {nm}.lam{J} {nm}.beta{M}_{J}", "by unfold NormalP; decide +kernel")
            thm(f"{nm}.isMin{M}_{J}", f"∀ b, pobj {nm}.w {nm}.B{J} {nm}.P{J} {nm}.u{M} {nm}.lam{J} {nm}.beta{M}_{J} ≤ pobj {nm}.w {nm}.B{J} {nm}.P{J} {nm}.u{M} {nm}.lam{J} b",
                f"pobj_isMin {nm}.w_nonneg {nm}.psd{J} (by decide +kernel) {nm}.normal{M}_{J}")
            thm(f"{nm}.gain{M}_{J}", f"gain {nm}.w {nm}.B{J} {nm}.u{M} {nm}.beta{M}_{J} = {nm}.gain{M} {j}")
        thm(f"{nm}.best{M}", f"IsBest {nm}.gain{M} {st['sel']}", "by unfold IsBest; decide +kernel")
        thm(f"{nm}.select{M}", f"select {nm}.gain{M} = some {st['sel']}")
        if e["family"] == "gaussian":
            prev = f"{nm}.F{m} i" if m > 0 else f"{nm}.F0"
            thm(f"{nm}.fitted{M}", f"∀ i, {nm}.F{M} i = {prev} + {nm}.nu * RR.Ols.fit {nm}.B{sel} {nm}.beta{M}_{sel} i")
            thm(f"{nm}.loss{M}", f"RR.Krls.wmean {nm}.w (fun i => ({nm}.y i - {nm}.F{M} i) ^ 2) = {q(st['loss'])}", "by unfold RR.Krls.wmean; decide +kernel", nowrap=True)
            if m > 0:
                # the cross-product route: B_k'Wu of this step from that of the last one
                ps = e["steps"][m - 1]["sel"] + 1
                for j, l in enumerate(e["learners"]):
                    J = j + 1
                    thm(f"{nm}.cross{M}_{J}", f"∀ a, xty {nm}.w {nm}.B{J} {nm}.u{M} a = xty {nm}.w {nm}.B{J} {nm}.u{m} a - {nm}.nu * (cross {nm}.w {nm}.B{J} {nm}.B{ps} *ᵥ {nm}.beta{m}_{ps}) a",
                        f"fun a => by rw [show {nm}.u{M} = fun i => {nm}.u{m} i - {nm}.nu * RR.Ols.fit {nm}.B{ps} {nm}.beta{m}_{ps} i from by decide +kernel]; exact xty_cross_update _ _ _ _ _ _ a", nowrap=True)
            thm(f"{nm}.wrss{M}", f"∑ i, {nm}.w i * ({nm}.y i - {nm}.F{M} i) ^ 2 = {q(st['wrss'])}")
    # accumulated coefficients
    for j, l in enumerate(e["learners"]):
        J = j + 1
        used = [f"{nm}.beta{m + 1}_{J}" for m, st in enumerate(e["steps"]) if st["sel"] == j]
        rhs = f"{nm}.nu • (" + " + ".join(used) + ")" if used else "0"
        thm(f"{nm}.acc{J}_eq", f"{nm}.acc{J} = {rhs}")
    nnew = len(e["newx"][0])
    comp = " + ".join(f"∑ k, {nm}.Bnew{j + 1} i k * {nm}.acc{j + 1} k" for j in range(p))
    start = f"{nm}.F0 + " if e["family"] == "gaussian" else ""
    L.append("")
    dv(f"{nm}.pred", nnew, e["pred"])
    thm(f"{nm}.pred_eq", f"∀ i, {nm}.pred i = {start}{comp}")
    if e["family"] == "gaussian":
        last = len(e["steps"])
        comp = " + ".join(f"RR.Ols.fit {nm}.B{j + 1} {nm}.acc{j + 1} i" for j in range(p))
        thm(f"{nm}.fitted_eq", f"∀ i, {nm}.F{last} i = {nm}.F0 + ({comp})")

HEADER = '''import RR.Bgam.Fit
import RR.Bgam.Df
import RR.Bgam.Weights

/-!
# Worked `bgam()` examples with exact answers

Three small examples on the rationals, each a call of `bgam()` with
`lambda_method = "fixed"` (so that no root search is involved) and ten
observations (the fewest `bgam()` accepts).

* `exA`: `family = "gaussian"`, three predictors of which the third repeats
  the first, quadratic splines with two interior knots (`K = 5`), second-order
  penalty, `lambda = (1, 1/2, 1)`, `nu = 1/2`, three steps. Predictors 1 and 3
  have equal gains in every step; the lower index is kept.
* `exB`: gaussian with weights, a piecewise-linear spline with a first-order
  penalty (`lambda = 2`) and an unpenalised linear base-learner (centred by
  the weighted mean of its predictor), `nu = 1`, two steps.
* `exC`: `family = "binomial"`, the first step (`nu = 1/2`), where the
  probabilities are still the mean of `y`; later steps are not rational.

For each: the knots, the design matrices at the training rows and at new
points (inside the range, below it and above it), the penalty matrices, and
for every step the pseudo-residuals, the coefficients of every base-learner
(with the penalised normal equations and optimality), the gains, the
base-learner kept, the fitted values and the loss (`$loss_path`: the weighted
mean squared error); from the second step on also that the right-hand sides
`B_k'Wu` are those of the step before less `nu` times the cross-product block
times the coefficients just added (the `gram` route of the engine); then the
stored coefficients and the predictions.

The same numbers are in `tests/testthat/data/lean-bgam-golden.R`, and the
package tests require the code to reproduce them. The file is generated by
`dev/lean/core/golden/bgam.py`; do not edit it by hand.
-/

set_option maxRecDepth 100000
set_option linter.style.longLine false

namespace RR.Bgam

open Finset Matrix
open RR.Ols (xty)
'''
for e in (exA, exB, exC):
    emit(e)

# a spectrum for the degrees of freedom
L.append("")
L.append("/-! ### Degrees of freedom from a joint spectrum -/")
L.append("")
mu = fr([1, 1, F(1, 2), F(1, 5), 0])
dv("exD.mu", 5, mu)
dfv = lambda lam: sum(m / (m + lam * (1 - m)) for m in mu if m != 0)
thm("exD.df0", f"dfPencil exD.mu 0 = {q(dfv(F(0)))}")
thm("exD.df1", f"dfPencil exD.mu 1 = {q(dfv(F(1)))}")
thm("exD.df4", f"dfPencil exD.mu 4 = {q(dfv(F(4)))}")
thm("exD.unique", "∀ lam : ℚ, 0 ≤ lam → dfPencil exD.mu lam = dfPencil exD.mu 4 → lam = 4",
    "fun lam h0 h => dfPencil_inj (by decide +kernel) (by decide +kernel) ⟨2, by decide +kernel⟩ h0 (by norm_num) h")

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "..", "RR", "Bgam", "Golden.lean"), "w") as f:
    f.write(HEADER + "\n".join(L) + "\n\nend RR.Bgam\n")

# ---- R -------------------------------------------------------------------------
def rq(v):
    v = F(v)
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
def rv(xs):
    return "c(" + ", ".join(rq(v) for v in xs) + ")"
def rm(M):
    return (f"matrix(c({', '.join(rq(v) for r in M for v in r)}), {len(M)}, {len(M[0])}, "
            "byrow = TRUE)")
def rl(items, ind):
    pad = " " * ind
    return "list(\n" + ",\n".join(f"{pad}  {k} = {v}" for k, v in items) + f"\n{pad})"

def rex(e):
    items = [("family", f'"{e["family"]}"'),
             ("x", rm([list(r) for r in zip(*e["X"])])), ("y", rv(e["y"])), ("w", rv(e["w"])),
             ("kinds", "c(" + ", ".join(f'"{k}"' for k in e["kinds"]) + ")"),
             ("nknots", str(e["nknots"])), ("degree", str(e["deg"])), ("dpen", str(e["dpen"])),
             ("lambda", rv(e["lam"])), ("nu", rq(e["nu"])), ("mstop", str(e["mstop"])),
             ("newx", rm([list(r) for r in zip(*e["newx"])])),
             ("mean_y", rq(e["m0"]))]
    ls = []
    for l in e["learners"]:
        it = [("B", rm(l["B"])), ("P", rm(l["P"])), ("Bnew", rm(l["Bnew"]))]
        if l["kind"] == "spline":
            it += [("knots", rv(l["t"])), ("greville", rv(l["grev"]))]
        else:
            it += [("center", rq(l["center"]))]
        ls.append(rl(it, 6))
    items.append(("learners", "list(\n      " + ",\n      ".join(ls) + "\n    )"))
    ss = []
    for st in e["steps"]:
        it = [("u", rv(st["u"])),
              ("betas", "list(" + ", ".join(rv(b) for b in st["betas"]) + ")"),
              ("gains", rv(st["gains"])), ("sel", str(st["sel"] + 1))]
        if e["family"] == "gaussian":
            it += [("fitted", rv(st["F"])), ("loss", rq(st["loss"])), ("wrss", rq(st["wrss"]))]
        else:
            it += [("dF", rv(st["dF"]))]
        ss.append(rl(it, 6))
    items.append(("steps", "list(\n      " + ",\n      ".join(ss) + "\n    )"))
    items.append(("coef", "list(" + ", ".join(rv(a) for a in e["acc"]) + ")"))
    items.append(("pred", rv(e["pred"])))
    return rl(items, 2)

R = ["# Generated by dev/lean/core/golden/bgam.py; the same numbers are proved in",
     "# dev/lean/core/RR/Bgam/Golden.lean. Do not edit by hand.",
     "list(",
     ",\n".join(f"  {e['name']} = {rex(e)}" for e in (exA, exB, exC)) + ",",
     f"  exD = list(mu = {rv(mu)}, df0 = {rq(dfv(F(0)))}, df1 = {rq(dfv(F(1)))}, df4 = {rq(dfv(F(4)))})",
     ")"]
with open(os.path.join(here, "..", "..", "..", "..", "tests", "testthat", "data",
                       "lean-bgam-golden.R"), "w") as f:
    f.write("\n".join(R) + "\n")
