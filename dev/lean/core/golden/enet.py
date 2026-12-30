"""Worked elastic-net examples with exact rational answers.

Writes RR/Enet/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-enet-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/enet.py

The data are chosen so that the weighted standard deviations the fit needs
(of the predictors when standardize = TRUE, of y when alpha < 1) are rational.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import os

def rsqrt(v):
    a, b = v.numerator, v.denominator
    ra, rb = isqrt(a), isqrt(b)
    assert ra * ra == a and rb * rb == b, f"{v} has no rational square root"
    return F(ra, rb)

def lin_solve(M, r):
    n = len(M)
    A = [list(row) + [r[i]] for i, row in enumerate(M)]
    for c in range(n):
        piv = next((k for k in range(c, n) if A[k][c] != 0), None)
        if piv is None:
            return None
        A[c], A[piv] = A[piv], A[c]
        A[c] = [v / A[c][c] for v in A[c]]
        for k in range(n):
            if k != c and A[k][c] != 0:
                A[k] = [a - A[k][c] * b for a, b in zip(A[k], A[c])]
    return [row[n] for row in A]

def inv(M):
    n = len(M)
    cols = [lin_solve(M, [F(int(i == j)) for i in range(n)]) for j in range(n)]
    return [[cols[j][i] for j in range(n)] for i in range(n)]

def update1(lo, hi, p, c, u):
    """RR.Enet.update1 (update() in src/enet_path.h)."""
    au = abs(u) - p
    if not au > 0:
        return F(0)
    b = (au if u >= 0 else -au) / c
    if hi is not None and hi < b:
        return hi
    if lo is not None and b < lo:
        return lo
    return b

class Problem:
    """The problem on the original scale of the predictors: design X (with the
    column of ones), normalised weights, lasso weights p1, ridge weights p2."""
    def __init__(self, e):
        x, y, w = e["x"], e["y"], e["w"]
        n, p = len(x), len(x[0])
        sw = sum(w)
        wn = [a / sw for a in w]
        icpt, alpha, lam = e["intercept"], e["alpha"], e["lam"]
        mean = [sum(wn[i] * x[i][j] for i in range(n)) for j in range(p)]
        var = [sum(wn[i] * (x[i][j] - mean[j]) ** 2 for i in range(n)) for j in range(p)]
        s = [rsqrt(v) for v in var] if e["standardize"] else [F(1)] * p
        b0 = sum(wn[i] * y[i] for i in range(n)) if icpt else F(0)
        nulldev = sum(wn[i] * (y[i] - b0) ** 2 for i in range(n))
        sy = rsqrt(nulldev) if alpha < 1 else F(1)
        pf = e.get("pf") or [F(1)] * p
        v = [a * p / sum(pf) for a in pf] if any(a != 1 for a in pf) else list(pf)
        off = 1 if icpt else 0
        self.n, self.P, self.off = n, p + off, off
        self.X = [([F(1)] if icpt else []) + list(r) for r in x]
        self.y, self.wn = y, wn
        self.v = [F(0)] * off + v
        self.s = [F(1)] * off + s
        self.sy, self.nulldev, self.b0 = sy, nulldev, b0
        self.p1 = [alpha * lam * a * b for a, b in zip(self.v, self.s)]
        self.p2 = [(1 - alpha) * lam / sy * a * b ** 2 for a, b in zip(self.v, self.s)]
        self.lo = [None] * off + list(e.get("lo") or [None] * p)
        self.hi = [None] * off + list(e.get("hi") or [None] * p)
        P = self.P
        self.G = [[sum(wn[i] * self.X[i][j] * self.X[i][k] for i in range(n)) for k in range(P)]
                  for j in range(P)]
        self.c = [sum(wn[i] * self.X[i][j] * y[i] for i in range(n)) for j in range(P)]

    def score(self, b):
        return [self.c[j] - sum(self.G[j][k] * b[k] for k in range(self.P)) for j in range(self.P)]

    def cd_new(self, b, j):
        """RR.Enet.cdNew."""
        g = self.score(b)[j]
        return update1(self.lo[j], self.hi[j], self.p1[j], self.G[j][j] + self.p2[j],
                       g + self.G[j][j] * b[j])

    def fit(self, b):
        return [sum(self.X[i][j] * b[j] for j in range(self.P)) for i in range(self.n)]

    def wrss(self, b):
        f = self.fit(b)
        return sum(self.wn[i] * (self.y[i] - f[i]) ** 2 for i in range(self.n))

    def obj(self, b):
        return self.wrss(b) / 2 + sum(self.p1[j] * abs(b[j]) + self.p2[j] / 2 * b[j] ** 2
                                      for j in range(self.P))

    def solve(self):
        """The exact minimiser: try every pattern (zero, positive, negative, on a
        limit), solve its linear equations and keep the one that coordinate
        descent leaves unchanged (RR.Enet.isMin_iff_cd_fixed)."""
        P = self.P
        states = []
        for j in range(P):
            st = ["free"] if self.p1[j] == 0 else ["zero", "pos", "neg"]
            if self.lo[j] is not None: st.append("lo")
            if self.hi[j] is not None: st.append("hi")
            states.append(st)
        found = []
        for pat in product(*states):
            fixed = {j: (F(0) if t == "zero" else self.lo[j] if t == "lo" else self.hi[j])
                     for j, t in enumerate(pat) if t in ("zero", "lo", "hi")}
            fr = [j for j in range(P) if j not in fixed]
            b = [fixed.get(j, F(0)) for j in range(P)]
            if fr:
                sign = {"free": 0, "pos": 1, "neg": -1}
                M = [[self.G[j][k] + (self.p2[j] if j == k else 0) for k in fr] for j in fr]
                r = [self.c[j] - self.p1[j] * sign[pat[j]]
                     - sum(self.G[j][k] * b[k] for k in fixed) for j in fr]
                sol = lin_solve(M, r)
                if sol is None:
                    continue
                for j, val in zip(fr, sol):
                    b[j] = val
            if all(self.cd_new(b, j) == b[j] for j in range(P)) and b not in found:
                found.append(b)
        assert len(found) == 1, found
        return found[0]

def ex(name, x, y, w=None, **kw):
    e = dict(name=name, x=[[F(v) for v in r] for r in x], y=[F(v) for v in y],
             weighted=w is not None, intercept=True, standardize=True, alpha=F(1))
    e["w"] = [F(v) for v in w] if w is not None else [F(1)] * len(y)
    e.update(kw)
    return e

cols = lambda *c: [list(r) for r in zip(*c)]
EX = [
    # lasso, predictors as they are
    ex("exA", cols((0, 1, 2, 3, 4, 5), (1, 0, 2, 1, 3, 0), (2, 2, 0, 1, 1, 3)),
       (1, 3, 2, 6, 5, 7), standardize=False, lam=F(1, 4)),
    # elastic net, weights, standardised predictors, penalty factors
    ex("exB", cols((5, -2, -3, 4, -1, 0), (0, -2, -1, -2, 3, -3), (1, 1, 0, 0, 3, 5)),
       (4, 3, 4, -3, 1, -3), w=(1, 2, 3, 1, 2, 3), alpha=F(1, 2), lam=F(1, 2),
       pf=[F(1), F(2), F(3)]),
    # no intercept: the scale is still the centred standard deviation
    ex("exC", cols((3, -3, 1, 0, 4, 4), (0, 0, -1, 0, 5, 2)), (6, 2, -1, -3, 0, -2),
       intercept=False, alpha=F(1, 2), lam=F(1, 3)),
    # coefficient limits
    ex("exD", cols((3, -3, 1, 0, 4, 4), (-2, -3, 0, -3, 1, 4), (0, 0, -1, 0, 5, 2)),
       (2, -4, 1, -1, 6, -3), lam=F(1, 10), lo=[None, F(0), None], hi=[F(1, 2), None, None]),
    # ridge
    ex("exE", cols((0, 1, 2, 3, 4, 5), (1, 0, 2, 1, 3, 0)), (1, 3, 4, -3, 4, -3),
       standardize=False, alpha=F(0), lam=F(3, 2)),
]
for e in EX:
    pr = Problem(e)
    b = pr.solve()
    e.update(pr=pr, beta=b, fit=pr.fit(b), wrss=pr.wrss(b), obj=pr.obj(b),
             devratio=1 - pr.wrss(b) / pr.nulldev)

# exA: the null model, lambda_max and one cycle of coordinate descent
eA = EX[0]
prA = eA["pr"]
null = [prA.b0] + [F(0)] * 3
gnull = prA.score(null)
assert gnull[0] == 0
gmax = max(abs(g) for g in gnull[1:])
cyc = [null]
for j in (1, 2, 3, 0):
    b = list(cyc[-1])
    b[j] = prA.cd_new(b, j)
    cyc.append(b)
eA.update(null=null, gmax=gmax, cyc=cyc[1:], cycobj=[prA.obj(b) for b in cyc])
assert all(a >= b for a, b in zip(eA["cycobj"], eA["cycobj"][1:]))
# exE: the closed form
eE = EX[4]
prE = eE["pr"]
eE["A"] = inv([[prE.G[j][k] + (prE.p2[j] if j == k else 0) for k in range(prE.P)]
               for j in range(prE.P)])

q = lambda v: f"{v.numerator}/{v.denominator}" if v.denominator != 1 else f"{v.numerator}"
ql = lambda v: f"({q(v)})" if v < 0 else q(v)
vec = lambda xs: "![" + ", ".join(ql(v) for v in xs) + "]"
mat = lambda M: "![" + ", ".join(vec(r) for r in M) + "]"
ovec = lambda xs: "![" + ", ".join("none" if v is None else f"some ({q(v)})" for v in xs) + "]"

HEADER = r"""import RR.Enet.Basic
import RR.Enet.Coord
import RR.Enet.Path
import RR.Enet.Scale

/-!
# Worked elastic-net examples with exact answers

Five small data sets on the rationals. Each is stated on the original scale of
the predictors: `X` is the design (with the column of ones first when there is
an intercept), `w` the weights divided by their sum, and `p1`, `p2` the lasso
and ridge weights of every coefficient, which this file proves to be
`alpha * lambda * v j * s j` and `(1 - alpha) * lambda / sy * v j * s j ^ 2`
for the penalty factors `v` (rescaled as `enet()` does, zero for the
intercept), the column scales `s` and the scale `sy` of the response
(`RR.Enet.obj_unstd` says why). For each example it proves that the stated

* scales are the weighted standard deviations;
* `β` is left unchanged by every coordinate-descent update and is the global
  optimum (`isMin`);
* fitted values, residual sum of squares and objective are those of the
  definitions.

`exA` also has the null model, `lambda_max` and one cycle of coordinate
descent; `exD` has coefficient limits; `exE` is ridge regression with its
closed form.

The same numbers are in `tests/testthat/data/lean-enet-golden.R`, and the
package tests require `enet()` to reproduce them. The file is generated by
`dev/lean/core/golden/enet.py`; do not edit it by hand.
-/

namespace RR.Enet

open Matrix
open RR.Ols (fit resid wrss score gram xty)

"""

def lean_example(e):
    nm, pr = e["name"], e["pr"]
    n, P = pr.n, pr.P
    al, lam = e["alpha"], e["lam"]
    limits = any(v is not None for v in pr.lo + pr.hi)
    L = [f"/-! ### Example `{nm}` -/\n"]
    d = lambda what, ty, val: L.append(f"def {nm}.{what} : {ty} := {val}")
    d("X", f"Fin {n} → Fin {P} → ℚ", mat(pr.X))
    d("y", f"Fin {n} → ℚ", vec(pr.y))
    d("w", f"Fin {n} → ℚ", vec(pr.wn))
    d("v", f"Fin {P} → ℚ", vec(pr.v))
    d("s", f"Fin {P} → ℚ", vec(pr.s))
    d("p1", f"Fin {P} → ℚ", vec(pr.p1))
    d("p2", f"Fin {P} → ℚ", vec(pr.p2))
    d("lo", f"Fin {P} → Option ℚ", ovec(pr.lo))
    d("hi", f"Fin {P} → Option ℚ", ovec(pr.hi))
    d("β", f"Fin {P} → ℚ", vec(e["beta"]))
    d("fitted", f"Fin {n} → ℚ", vec(e["fit"]))
    a = f"{nm}.w {nm}.X {nm}.y {nm}.p1 {nm}.p2"
    L.append(f"""
theorem {nm}.w_nonneg : ∀ i, 0 ≤ {nm}.w i := by decide +kernel

theorem {nm}.w_sum : ∑ i, {nm}.w i = 1 := by decide +kernel

theorem {nm}.p1_eq : {nm}.p1 = fun j => {ql(al)} * {ql(lam)} * {nm}.v j * {nm}.s j := by
  decide +kernel

theorem {nm}.p2_eq :
    {nm}.p2 = fun j => (1 - {ql(al)}) * {ql(lam)} / {ql(pr.sy)} * {nm}.v j * {nm}.s j ^ 2 := by
  decide +kernel

theorem {nm}.p1_nonneg : ∀ j, 0 ≤ {nm}.p1 j := by decide +kernel

theorem {nm}.p2_nonneg : ∀ j, 0 ≤ {nm}.p2 j := by decide +kernel
""")
    if e["standardize"]:
        cond = "j ≠ 0 → " if e["intercept"] else ""
        L.append(f"""theorem {nm}.s_sq : ∀ j, {cond}{nm}.s j ^ 2 = wvar {nm}.w (fun i => {nm}.X i j) := by
  decide +kernel
""")
    if al < 1:
        rhs = f"wvar {nm}.w {nm}.y" if e["intercept"] else f"∑ i, {nm}.w i * {nm}.y i ^ 2"
        L.append(f"""theorem {nm}.sy_sq : ({ql(pr.sy)} : ℚ) ^ 2 = {rhs} := by decide +kernel
""")
    L.append(f"""theorem {nm}.cd_fixed : ∀ j, cdNew {nm}.lo {nm}.hi {a} {nm}.β j = {nm}.β j := by
  decide +kernel
""")
    if limits:
        L.append(f"""theorem {nm}.isMin : IsMin (fun j => box ({nm}.lo j) ({nm}.hi j)) {a} {nm}.β :=
  (isMin_iff_cd_fixed {nm}.w_nonneg (by decide +kernel) (by decide +kernel) {nm}.p1_nonneg
    {nm}.p2_nonneg (by decide +kernel) {nm}.β).mpr {nm}.cd_fixed
""")
    else:
        L.append(f"""theorem {nm}.kkt0 : KKT0 {a} {nm}.β := by
  unfold KKT0; decide +kernel

theorem {nm}.isMin : IsMin (fun _ => Set.univ) {a} {nm}.β :=
  (isMin_iff_kkt0 {nm}.w_nonneg {nm}.p1_nonneg {nm}.p2_nonneg).mpr {nm}.kkt0
""")
    L.append(f"""theorem {nm}.fit_eq : fit {nm}.X {nm}.β = {nm}.fitted := by decide +kernel

theorem {nm}.wrss_eq : wrss {nm}.w {nm}.X {nm}.y {nm}.β = {q(e['wrss'])} := by decide +kernel

theorem {nm}.obj_eq : obj {a} {nm}.β = {q(e['obj'])} := by decide +kernel
""")
    return "\n".join(L)

c1, c2, c3, c4 = eA["cyc"]
o0, o1, o2, o3, o4 = eA["cycobj"]
argsA = "exA.lo exA.hi exA.w exA.X exA.y exA.p1 exA.p2"
TAIL = f"""/-! ### `exA`: the null model, `lambda_max` and one cycle of coordinate descent -/

/-- The null model: the weighted mean of `y` as intercept, zeros elsewhere. -/
def exA.β0 : Fin 4 → ℚ := {vec(eA['null'])}
def exA.g0 : Fin 4 → ℚ := {vec(gnull)}

theorem exA.score_null : score exA.w exA.X exA.y exA.β0 = exA.g0 := by decide +kernel

/-- The predictors of `exA` are not standardised and its penalty factors are
one, so `enetP1` is the lasso weight. The null model is optimal exactly from
`lambda_max = {q(gmax)}` on, the largest absolute gradient entry. -/
theorem exA.lamMax {{lam : ℚ}} (hl : 0 ≤ lam) :
    IsMin (fun _ => Set.univ) exA.w exA.X exA.y (enetP1 1 lam exA.v) (enetP2 1 lam 1 exA.v)
      exA.β0 ↔ {q(gmax)} ≤ lam := by
  have h := lamMax_spec (α := 1) (sy := 1) (lam := lam) (X := exA.X) (y := exA.y) exA.w_nonneg one_pos
    le_rfl hl one_pos (v := exA.v) (by decide +kernel) (β := exA.β0) (by decide +kernel)
    (by decide +kernel) (gmax := {q(gmax)}) (by decide +kernel) (by decide +kernel)
  simpa using h

/-- One cycle from the null model at `lambda = {q(eA['lam'])}`: coefficients 1, 2, 3,
then the intercept. -/
def exA.c1 : Fin 4 → ℚ := {vec(c1)}
def exA.c2 : Fin 4 → ℚ := {vec(c2)}
def exA.c3 : Fin 4 → ℚ := {vec(c3)}
def exA.c4 : Fin 4 → ℚ := {vec(c4)}

theorem exA.step1 : cdStep {argsA} exA.β0 1 = exA.c1 := by decide +kernel

theorem exA.step2 : cdStep {argsA} exA.c1 2 = exA.c2 := by decide +kernel

theorem exA.step3 : cdStep {argsA} exA.c2 3 = exA.c3 := by decide +kernel

theorem exA.step4 : cdStep {argsA} exA.c3 0 = exA.c4 := by decide +kernel

/-- The objective goes down at every step. -/
theorem exA.cycle_obj :
    obj exA.w exA.X exA.y exA.p1 exA.p2 exA.β0 = {q(o0)}
      ∧ obj exA.w exA.X exA.y exA.p1 exA.p2 exA.c1 = {q(o1)}
      ∧ obj exA.w exA.X exA.y exA.p1 exA.p2 exA.c2 = {q(o2)}
      ∧ obj exA.w exA.X exA.y exA.p1 exA.p2 exA.c3 = {q(o3)}
      ∧ obj exA.w exA.X exA.y exA.p1 exA.p2 exA.c4 = {q(o4)} := by decide +kernel

/-! ### `exE`: the ridge closed form -/

def exE.A : Matrix (Fin 3) (Fin 3) ℚ := {mat(eE['A'])}

theorem exE.p1_zero : exE.p1 = fun _ => 0 := by decide +kernel

theorem exE.inv : (gram exE.w exE.X + diagonal exE.p2) * exE.A = 1 := by decide +kernel

theorem exE.coef_eq : exE.β = exE.A *ᵥ xty exE.w exE.X exE.y := by decide +kernel

/-- The same optimum from the closed form `(X'WX + diag(p2))⁻¹ X'Wy`. -/
theorem exE.isMin_ridge :
    IsMin (fun _ => Set.univ) exE.w exE.X exE.y (fun _ => 0) exE.p2 exE.β :=
  (ridge_isMin_iff_eq exE.w_nonneg exE.p2_nonneg exE.inv).mpr exE.coef_eq

end RR.Enet
"""

here = os.path.dirname(os.path.abspath(__file__))
core = os.path.dirname(here)
with open(os.path.join(core, "RR", "Enet", "Golden.lean"), "w") as f:
    f.write(HEADER + "\n".join(lean_example(e) for e in EX) + "\n" + TAIL)

rv = lambda xs: "c(" + ", ".join(q(v) for v in xs) + ")"
rm = lambda M: f"matrix({rv([v for r in M for v in r])}, {len(M)}, {len(M[0])}, byrow = TRUE)"
rlim = lambda xs, inf: "c(" + ", ".join(inf if v is None else q(v) for v in xs) + ")"
tf = lambda b: "TRUE" if b else "FALSE"
R = ["# Generated by dev/lean/core/golden/enet.py; the same numbers are proved in",
     "# dev/lean/core/RR/Enet/Golden.lean. Do not edit by hand.",
     "# `x` is the predictors without the column of ones; `coef`, `p1`, `p2`, `scale`",
     "# and `v` have the intercept first when there is one. `w` are the weights as",
     "# given to enet() (Lean has them divided by their sum).", "list("]
for e in EX:
    pr = e["pr"]
    off = pr.off
    R.append(f"  {e['name']} = list(")
    R.append(f"    intercept = {tf(e['intercept'])}, standardize = {tf(e['standardize'])},")
    R.append(f"    alpha = {q(e['alpha'])}, lambda = {q(e['lam'])},")
    R.append(f"    x = {rm(e['x'])},")
    R.append(f"    y = {rv(e['y'])},")
    R.append(f"    w = {rv(e['w']) if e['weighted'] else 'NULL'},")
    R.append(f"    penalty.factor = {rv(e['pf']) if e.get('pf') else 'NULL'},")
    R.append(f"    lower.limits = {rlim(pr.lo[off:], '-Inf')}, upper.limits = {rlim(pr.hi[off:], 'Inf')},")
    R.append(f"    v = {rv(pr.v)}, scale = {rv(pr.s)}, sy = {q(pr.sy)},")
    R.append(f"    p1 = {rv(pr.p1)},")
    R.append(f"    p2 = {rv(pr.p2)},")
    R.append(f"    coef = {rv(e['beta'])},")
    R.append(f"    fitted = {rv(e['fit'])},")
    R.append(f"    wrss = {q(e['wrss'])}, obj = {q(e['obj'])}, dev.ratio = {q(e['devratio'])}")
    R.append("  ),")
R.append("  # exA: the null model, lambda_max and one cycle of coordinate descent")
R.append("  exA_path = list(")
R.append(f"    null = {rv(eA['null'])}, score_null = {rv(gnull)}, lambda_max = {q(gmax)},")
R.append(f"    order = c(1, 2, 3, 0),")
R.append(f"    cycle = {rm(eA['cyc'])},")
R.append(f"    obj = {rv(eA['cycobj'])}")
R.append("  ),")
R.append("  # exE: the inverse of X'WX + diag(p2)")
R.append(f"  exE_ridge = list(A = {rm(eE['A'])})")
R.append(")")
root = os.path.dirname(os.path.dirname(os.path.dirname(core)))
os.makedirs(os.path.join(root, "tests", "testthat", "data"), exist_ok=True)
with open(os.path.join(root, "tests", "testthat", "data", "lean-enet-golden.R"), "w") as f:
    f.write("\n".join(R) + "\n")
