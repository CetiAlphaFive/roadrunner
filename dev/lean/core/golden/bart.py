"""Worked BART examples with exact rational answers.

Writes RR/Bart/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-bart-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/bart.py

bart() is a sampler, so there is no fit to reproduce. The examples are the
exact quantities every step of the sampler is built from: the conditional
distribution and marginal likelihood of a leaf, the likelihood ratio of a
split, the scaling of the response and the prior settings, and, for a tiny
problem with one tree (8 rows, 2 predictors, max.depth = 2, min.leaf = 2),
the prior, the likelihood and the move counts of every tree the sampler can
reach, and the acceptance ratio of some grow moves. A Gaussian quantity is
given as a rational prefactor (whose square root is meant) and a rational
exponent. The functions below are a transcription of the Lean definitions in
RR/Bart/*.lean; Lean checks every number (`decide +kernel`).
"""
from fractions import Fraction as F
import os

# ---- the specification (same names as in the Lean) --------------------------
def sw(w, s): return sum((w[i] for i in s), F(0))
def sr(w, r, s): return sum((w[i] * r[i] for i in s), F(0))
def srr(w, r, s): return sum((w[i] * r[i] ** 2 for i in s), F(0))
def quad(s2, tau, w, r, s, mu): return sum((w[i] * (r[i] - mu) ** 2 for i in s), F(0)) / s2 + mu ** 2 / tau
def mu_mean(s2, tau, W, B): return tau * B / (s2 + tau * W)
def mu_var(s2, tau, W): return s2 * tau / (s2 + tau * W)
def ml_pre(s2, tau, W): return s2 / (s2 + tau * W)
def ml_exp(s2, tau, W, B): return tau * B ** 2 / (2 * s2 * (s2 + tau * W))
def split_exp(s2, tau, WL, BL, WR, BR):
    return ml_exp(s2, tau, WL, BL) + ml_exp(s2, tau, WR, BR) - ml_exp(s2, tau, WL + WR, BL + BR)
def split_pre(s2, tau, WL, WR): return ml_pre(s2, tau, WL) * ml_pre(s2, tau, WR) / ml_pre(s2, tau, WL + WR)

def y_scale(lo, hi): return hi - lo if hi - lo > 0 else F(1)
def y_shift(lo, hi): return lo + F(1, 2) * y_scale(lo, hi)
def to_scaled(shift, scale, y): return (y - shift) / scale
def from_scaled(shift, scale, f): return shift + scale * f
def leaf_var(c, k, m): return (c / k) ** 2 / m
def post_scale(nu, lam, n, sse): return (nu * lam + sse) / (nu + n)
def draw_s2(nu, lam, sse, c): return (nu * lam + sse) / c

# trees: None is a leaf, (v, c, left, right) a split; a box is (lo, hi)
class Setup:
    def __init__(self, q, p, max_depth, x, m): self.q, self.p, self.max_depth, self.x, self.m = q, p, max_depth, x, m
def box_left(b, v, c): lo, hi = b; hi = list(hi); hi[v] = min(hi[v], c); return (lo, tuple(hi))
def box_right(b, v, c): lo, hi = b; lo = list(lo); lo[v] = max(lo[v], c + 1); return (tuple(lo), hi)
def navail(p, b): return sum(1 for v in range(p) if b[0][v] < b[1][v])
def ncuts(b, v): return b[1][v] - b[0][v]
def growable(S, b, d): return navail(S.p, b) > 0 and d < S.max_depth
def leaf_prior(S, b, d): return 1 - S.q(d) if growable(S, b, d) else F(1)
def rule_prior(S, b, v): return F(1, navail(S.p, b)) * F(1, ncuts(b, v))
def prior(S, t, b, d):
    if t is None: return leaf_prior(S, b, d)
    v, c, l, r = t
    return S.q(d) * rule_prior(S, b, v) * prior(S, l, box_left(b, v, c), d + 1) * prior(S, r, box_right(b, v, c), d + 1)
def rows_l(S, v, c, s): return [i for i in s if S.x[i][v] <= c]
def rows_r(S, v, c, s): return [i for i in s if not S.x[i][v] <= c]
def lik(S, t, s):
    if t is None: return S.m(s)
    v, c, l, r = t
    return lik(S, l, rows_l(S, v, c, s)) * lik(S, r, rows_r(S, v, c, s))
def sum_leaves(S, f, t, s):
    if t is None: return f(s)
    v, c, l, r = t
    return sum_leaves(S, f, l, rows_l(S, v, c, s)) + sum_leaves(S, f, r, rows_r(S, v, c, s))
def num_grow(S, t, b, d):
    if t is None: return 1 if growable(S, b, d) else 0
    v, c, l, r = t
    return num_grow(S, l, box_left(b, v, c), d + 1) + num_grow(S, r, box_right(b, v, c), d + 1)
def is_nog(t): return t is not None and t[2] is None and t[3] is None
def num_nog(t): return 0 if t is None else (1 if is_nog(t) else 0) + num_nog(t[2]) + num_nog(t[3])
def sub_at(t, pi):
    for b in pi: t = t[2] if b else t[3]
    return t
def replace_at(t, pi, u):
    if not pi: return u
    v, c, l, r = t
    return (v, c, replace_at(l, pi[1:], u), r) if pi[0] else (v, c, l, replace_at(r, pi[1:], u))
def box_at(t, pi, b):
    for s in pi:
        v, c, l, r = t
        b, t = (box_left(b, v, c), l) if s else (box_right(b, v, c), r)
    return b
def rows_at(S, t, pi, s):
    for st in pi:
        v, c, l, r = t
        s, t = (rows_l(S, v, c, s), l) if st else (rows_r(S, v, c, s), r)
    return s
def split_w(S, b, d, s, v, c):
    return (leaf_prior(S, box_left(b, v, c), d + 1) * leaf_prior(S, box_right(b, v, c), d + 1)
            * (S.m(rows_l(S, v, c, s)) * S.m(rows_r(S, v, c, s))))
def size_ok(S, min_leaf, s, v, c): return min_leaf <= len(rows_l(S, v, c, s)) and min_leaf <= len(rows_r(S, v, c, s))
def cut_w(S, min_leaf, b, d, s, v, c): return split_w(S, b, d, s, v, c) if size_ok(S, min_leaf, s, v, c) else F(0)
def p_fwd(p_grow, t): return F(1) if num_nog(t) == 0 else p_grow
def grow_ratio(p_prune, pf, nG, nWnew, qd, W, mP): return p_prune / nWnew / pf * nG * (qd / (1 - qd)) * (W / mP)
def prune_ratio(p_rev, p_prune, nGnew, nW, qd, W, mP): return p_rev / nGnew / p_prune * nW * ((1 - qd) / qd) * (mP / W)

# ---- the examples -------------------------------------------------------------
EXL = dict(w=[F(1), F(2), F(1), F(1, 2), F(3)], r=[F(1, 2), F(-1, 4), F(3, 4), F(1), F(0)],
           s2=F(1, 4), tau=F(1, 9), mu0=F(1, 3))
EXP = dict(bins=[0, 0, 1, 2, 2, 3], r=[F(-2, 5), F(-1, 5), F(-3, 10), F(1, 5), F(2, 5), F(1, 2)],
           cut=1, s2=F(1, 10), tau=F(1, 16))
EXS = dict(y=[F(3), F(7, 2), F(5), F(11), F(8)], a=F(2), b=F(-1), nu=F(3), lam=F(1, 10), sse=F(7, 5), chi=F(6))
EXT = dict(xb=[[0, 0], [0, 1], [1, 0], [1, 1], [2, 1], [2, 0], [3, 1], [3, 0]],
           ys=[F(-1, 2), F(-3, 10), F(-2, 5), F(0), F(1, 10), F(3, 10), F(1, 5), F(1, 2)],
           ncut=[3, 1], s2=F(1, 9), tau=F(1, 16), base=F(19, 20), power=2, max_depth=2, min_leaf=2,
           p_grow=F(1, 4), p_prune=F(1, 4))

EXU = dict(xb=[[0, 0], [0, 0], [0, 1], [0, 1], [1, 0], [1, 0], [1, 1], [1, 1]],
           ys=[F(-1, 2), F(-1, 5), F(1, 10), F(0), F(1, 5), F(1, 2), F(-1, 10), F(3, 10)],
           ncut=[1, 1], s2=F(1, 9), tau=F(1, 16), base=F(19, 20), power=2, max_depth=3, min_leaf=1,
           p_grow=F(1, 4), p_prune=F(1, 4))

def ext_setups(e=EXT):
    one = [F(1)] * 8
    q = lambda d: e["base"] / (1 + d) ** e["power"]
    S = Setup(q, 2, e["max_depth"], e["xb"], lambda s: ml_pre(e["s2"], e["tau"], sw(one, s)))
    S1 = Setup(q, 2, e["max_depth"], e["xb"], lambda s: F(1))
    ex = lambda s: ml_exp(e["s2"], e["tau"], sw(one, s), sr(one, e["ys"], s))
    return S, S1, ex

def enum_trees(S, b, d, s, min_leaf):
    out = [None]
    if growable(S, b, d):
        for v in range(S.p):
            for c in range(b[0][v], b[1][v]):
                if not size_ok(S, min_leaf, s, v, c): continue
                for l in enum_trees(S, box_left(b, v, c), d + 1, rows_l(S, v, c, s), min_leaf):
                    for r in enum_trees(S, box_right(b, v, c), d + 1, rows_r(S, v, c, s), min_leaf):
                        out.append((v, c, l, r))
    return out
def code(t): return [-1] if t is None else [t[0] * 256 + t[1]] + code(t[2]) + code(t[3])

# ---- Lean output ----------------------------------------------------------------
def q(v):
    v = F(v)
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
def qp(v):
    s = q(v)
    return f"({s})" if s.startswith("-") or "/" in s else s
def vec(v, f=q): return "![" + ", ".join(f(a) for a in v) + "]"
def ltree(t): return "(.leaf ())" if t is None else f"(.node ({t[0]}, {t[1]}) {ltree(t[2])} {ltree(t[3])})"
def lpath(pi): return "[" + ", ".join("true" if b else "false" for b in pi) + "]"

HEADER = '''import RR.Bart.Gauss

/-!
# Worked BART examples with exact answers

`bart()` is a sampler, so there is no fit to reproduce. These are the exact
quantities every step is built from, on the rationals. A Gaussian quantity is
given by a rational prefactor (its square root is meant) and a rational
exponent.

* `exL`: one leaf with 5 weighted rows: its sums, the mean and variance of the
  conditional distribution of its value, the prefactor and exponent of its
  marginal likelihood, and both sides of the completed square at one value.
* `exP`: a leaf of 6 rows split by a cut: the log marginal-likelihood ratio of
  the split as (half the log of) `splitPre` and the rational `splitExp`.
* `exS`: the scaling of a response to `[-1/2, 1/2]` and back, its invariance
  under `y -> 2 y - 1`, the leaf variances of the defaults and one draw of the
  residual variance.
* `exT`: the whole state space of a tiny problem: 8 rows, 2 predictors (3 cuts
  and 1 cut), one tree, `max.depth = 2`, `min.leaf = 2`, `base = 0.95`,
  `power = 2` (so `q d = (19/20) / (1 + d)^2`), `k = 2` (`tau = 1/16`), residual
  variance `1/9`. For each of the 22 trees whose leaves all hold two rows: the
  prior, the likelihood as (prefactor, exponent), the number of leaves that can
  be split and of parents of two leaves. Then the weights of the cuts of
  predictor 0 at the root, and the acceptance ratio of three grow moves with
  the ratio of the reverse prune.

* `exU`: 8 rows, 2 predictors with one cut each, `max.depth = 3`, `min.leaf = 1`: the 9
  trees. A leaf below a split on each predictor has no predictor left, cannot be split,
  and has prior factor 1 although it is above the depth limit.

The same numbers are in `tests/testthat/data/lean-bart-golden.R`. The package
tests require R copies of the definitions to reproduce them and then compare
the C++ sampler, run on `exT` and `exU`, with the chain these numbers define. The file
is generated by `dev/lean/core/golden/bart.py`; do not edit it by hand.
-/

namespace RR.Bart

open Finset
'''

def lean():
    o = [HEADER]
    A = o.append
    # exL
    e = EXL; n = len(e["w"]); s = range(n)
    W, B, Q = sw(e["w"], s), sr(e["w"], e["r"], s), srr(e["w"], e["r"], s)
    m, v = mu_mean(e["s2"], e["tau"], W, B), mu_var(e["s2"], e["tau"], W)
    e.update(sw=W, sr=B, srr=Q, mean=m, var=v, pre=ml_pre(e["s2"], e["tau"], W),
             ex=ml_exp(e["s2"], e["tau"], W, B), quad=quad(e["s2"], e["tau"], e["w"], e["r"], s, e["mu0"]))
    assert e["quad"] == (e["mu0"] - m) ** 2 / v + Q / e["s2"] - 2 * e["ex"]
    A("/-! ### Example `exL`: one leaf -/\n")
    A(f"def exL.w : Fin {n} → ℚ := {vec(e['w'])}\ndef exL.r : Fin {n} → ℚ := {vec(e['r'])}")
    A(f"def exL.s2 : ℚ := {q(e['s2'])}\ndef exL.tau : ℚ := {q(e['tau'])}\n")
    A(f"theorem exL.sums : sw exL.w univ = {q(W)} ∧ sr exL.w exL.r univ = {q(B)} ∧ srr exL.w exL.r univ = {q(Q)} := by\n  decide +kernel\n")
    A("/-- The conditional distribution of the leaf value: mean and variance. -/")
    A(f"theorem exL.post : muMean exL.s2 exL.tau {qp(W)} {qp(B)} = {q(m)} ∧ muVar exL.s2 exL.tau {qp(W)} = {q(v)} := by\n  decide +kernel\n")
    A("/-- The marginal likelihood is `sqrt(pre) * exp(ex)`. -/")
    A(f"theorem exL.marg : mlPre exL.s2 exL.tau {qp(W)} = {q(e['pre'])} ∧ mlExp exL.s2 exL.tau {qp(W)} {qp(B)} = {q(e['ex'])} := by\n  decide +kernel\n")
    A(f"/-- Both sides of `complete_square` at `mu = {q(e['mu0'])}`. -/")
    A(f"theorem exL.square : quad exL.s2 exL.tau exL.w exL.r univ {qp(e['mu0'])} = {q(e['quad'])} ∧\n"
      f"    ({qp(e['mu0'])} - {qp(m)} : ℚ) ^ 2 / {qp(v)} + {qp(Q)} / exL.s2 - 2 * {qp(e['ex'])} = {q(e['quad'])} := by\n  decide +kernel\n")
    # exP
    e = EXP; n = len(e["r"]); one = [F(1)] * n
    L = [i for i in range(n) if e["bins"][i] <= e["cut"]]; R = [i for i in range(n) if not e["bins"][i] <= e["cut"]]
    WL, BL, WR, BR = sw(one, L), sr(one, e["r"], L), sw(one, R), sr(one, e["r"], R)
    e.update(swL=WL, srL=BL, swR=WR, srR=BR, pre=split_pre(e["s2"], e["tau"], WL, WR),
             ex=split_exp(e["s2"], e["tau"], WL, BL, WR, BR),
             meanL=mu_mean(e["s2"], e["tau"], WL, BL), meanR=mu_mean(e["s2"], e["tau"], WR, BR),
             varL=mu_var(e["s2"], e["tau"], WL), varR=mu_var(e["s2"], e["tau"], WR))
    A("/-! ### Example `exP`: the likelihood ratio of a split -/\n")
    A(f"def exP.bins : Fin {n} → ℕ := {vec(e['bins'], str)}\ndef exP.r : Fin {n} → ℚ := {vec(e['r'])}")
    A(f"def exP.s2 : ℚ := {q(e['s2'])}\ndef exP.tau : ℚ := {q(e['tau'])}")
    A(f"def exP.L : Finset (Fin {n}) := univ.filter fun i => exP.bins i ≤ {e['cut']}")
    A(f"def exP.R : Finset (Fin {n}) := univ.filter fun i => ¬ exP.bins i ≤ {e['cut']}\n")
    A(f"theorem exP.sums : sw (fun _ => 1) exP.L = ({q(WL)} : ℚ) ∧ sr (fun _ => 1) exP.r exP.L = {q(BL)} ∧\n"
      f"    sw (fun _ => 1) exP.R = ({q(WR)} : ℚ) ∧ sr (fun _ => 1) exP.r exP.R = {q(BR)} := by\n  decide +kernel\n")
    A("/-- The values the two new leaves are drawn around, and their variances. -/")
    A(f"theorem exP.post : muMean exP.s2 exP.tau {qp(WL)} {qp(BL)} = {q(e['meanL'])} ∧ muVar exP.s2 exP.tau {qp(WL)} = {q(e['varL'])} ∧\n"
      f"    muMean exP.s2 exP.tau {qp(WR)} {qp(BR)} = {q(e['meanR'])} ∧ muVar exP.s2 exP.tau {qp(WR)} = {q(e['varR'])} := by\n  decide +kernel\n")
    A("/-- `logm(left) + logm(right) - logm(leaf) = 1/2 * log(splitPre) + splitExp`\n(`log_split_ratio`). -/")
    A(f"theorem exP.ratio : splitPre exP.s2 exP.tau {qp(WL)} {qp(WR)} = {q(e['pre'])} ∧\n"
      f"    splitExp exP.s2 exP.tau {qp(WL)} {qp(BL)} {qp(WR)} {qp(BR)} = {q(e['ex'])} := by\n  decide +kernel\n")
    # exS
    e = EXS; lo, hi = min(e["y"]), max(e["y"]); sc, sh = y_scale(lo, hi), y_shift(lo, hi)
    e.update(lo=lo, hi=hi, scale=sc, shift=sh, ys=[to_scaled(sh, sc, y) for y in e["y"]])
    lo2, hi2 = e["a"] * lo + e["b"], e["a"] * hi + e["b"]
    e.update(scale2=y_scale(lo2, hi2), shift2=y_shift(lo2, hi2))
    assert [to_scaled(e["shift2"], e["scale2"], e["a"] * y + e["b"]) for y in e["y"]] == e["ys"]
    e.update(tau_g=leaf_var(F(1, 2), F(2), F(200)), tau_b=leaf_var(F(3), F(2), F(200)),
             pscale=post_scale(e["nu"], e["lam"], F(len(e["y"])), e["sse"]),
             draw=draw_s2(e["nu"], e["lam"], e["sse"], e["chi"]))
    n = len(e["y"])
    A("/-! ### Example `exS`: scaling and prior settings -/\n")
    A(f"def exS.y : Fin {n} → ℚ := {vec(e['y'])}\n")
    A(f"theorem exS.scale : yScale ({q(lo)} : ℚ) {qp(hi)} = {q(sc)} ∧ yShift ({q(lo)} : ℚ) {qp(hi)} = {q(sh)} := by\n  decide +kernel\n")
    A(f"theorem exS.scaled : (fun i => toScaled {qp(sh)} {qp(sc)} (exS.y i)) = {vec(e['ys'])} := by\n  decide +kernel\n")
    A(f"theorem exS.back : (fun i => fromScaled {qp(sh)} {qp(sc)} (({vec(e['ys'])} : Fin {n} → ℚ) i)) = exS.y := by\n  decide +kernel\n")
    A(f"/-- The response `{q(e['a'])} y + ({q(e['b'])})` gives the sampler the same numbers. -/")
    A(f"theorem exS.affine : yScale ({q(lo2)} : ℚ) {qp(hi2)} = {q(e['scale2'])} ∧ yShift ({q(lo2)} : ℚ) {qp(hi2)} = {q(e['shift2'])} ∧\n"
      f"    (fun i => toScaled {qp(e['shift2'])} {qp(e['scale2'])} ({qp(e['a'])} * exS.y i + {qp(e['b'])})) = {vec(e['ys'])} := by\n  decide +kernel\n")
    A("/-- The leaf variance of the defaults (`k = 2`, 200 trees): gaussian and binomial. -/")
    A(f"theorem exS.leafVar : leafVar (1/2 : ℚ) 2 200 = {q(e['tau_g'])} ∧ leafVar (3 : ℚ) 2 200 = {q(e['tau_b'])} := by\n  decide +kernel\n")
    A(f"/-- A draw of the residual variance: `nu = {q(e['nu'])}`, `lambda = {q(e['lam'])}`, {n} rows with `sse = {q(e['sse'])}`,\nchi-squared draw `{q(e['chi'])}`. -/")
    A(f"theorem exS.sigma : postScale ({q(e['nu'])} : ℚ) {qp(e['lam'])} {n} {qp(e['sse'])} = {q(e['pscale'])} ∧\n"
      f"    drawS2 ({q(e['nu'])} : ℚ) {qp(e['lam'])} {qp(e['sse'])} {qp(e['chi'])} = {q(e['draw'])} := by\n  decide +kernel\n")
    # exT, exU
    def tree_example(nm, e, title):
        S, S1, ex = ext_setups(e); root = ((0, 0), tuple(e["ncut"])); allrows = list(range(8))
        trees = enum_trees(S, root, 0, allrows, e["min_leaf"])
        e["trees"] = [dict(t=t, code=code(t), prior=prior(S, t, root, 0), likpre=lik(S, t, allrows),
                           likexp=sum_leaves(S, ex, t, allrows), nG=num_grow(S, t, root, 0), nW=num_nog(t))
                      for t in trees]
        A(f"/-! ### Example `{nm}`: {title} -/\n")
        A(f"def {nm}.xb : Fin 8 → ℕ → ℕ := fun i v =>\n  if v = 0 then ({vec([r[0] for r in e['xb']], str)} : Fin 8 → ℕ) i\n"
          f"  else if v = 1 then ({vec([r[1] for r in e['xb']], str)} : Fin 8 → ℕ) i else 0")
        A(f"def {nm}.ys : Fin 8 → ℚ := {vec(e['ys'])}")
        A(f"def {nm}.ncut : ℕ → ℕ := fun v => if v = 0 then {e['ncut'][0]} else if v = 1 then {e['ncut'][1]} else 0")
        A(f"def {nm}.s2 : ℚ := {q(e['s2'])}\ndef {nm}.tau : ℚ := {q(e['tau'])}")
        A("/-- The setup with the prefactor of the marginal likelihood as `m`. -/")
        A(f"def {nm}.S : Setup ℚ (Fin 8) :=\n  ⟨fun d => {q(e['base'])} / (1 + (d : ℚ)) ^ {e['power']}, 2, {e['max_depth']}, {nm}.xb,\n"
          f"    fun s => mlPre {nm}.s2 {nm}.tau (sw (fun _ => 1) s)⟩")
        A("/-- The same with `m = 1`: the prior parts only. -/")
        A(f"def {nm}.S1 : Setup ℚ (Fin 8) := {{ {nm}.S with m := fun _ => 1 }}")
        A("/-- The exponent of the marginal likelihood of a leaf. -/")
        A(f"def {nm}.ex (s : Finset (Fin 8)) : ℚ :=\n  mlExp {nm}.s2 {nm}.tau (sw (fun _ => 1) s) (sr (fun _ => 1) {nm}.ys s)\n")
        A("/-! For each tree: prior, prefactor and exponent of the likelihood (the likelihood is\n`sqrt(prefactor) * exp(exponent)`, `gauss_lik_eq`), `nG`, `nW`. -/\n")
        for k, d in enumerate(e["trees"]):
            A(f"def {nm}.t{k} : BTree Unit := {ltree(d['t'])[1:-1] if d['t'] is not None else '.leaf ()'}")
            A(f"theorem {nm}.t{k}_eq :\n    {nm}.S.prior {nm}.t{k} (Box.root {nm}.ncut) 0 = {q(d['prior'])} ∧\n"
              f"    {nm}.S.lik {nm}.t{k} univ = {q(d['likpre'])} ∧\n"
              f"    {nm}.S.sumLeaves {nm}.ex {nm}.t{k} univ = {q(d['likexp'])} ∧\n"
              f"    {nm}.S.numGrow {nm}.t{k} (Box.root {nm}.ncut) 0 = {d['nG']} ∧ numNog {nm}.t{k} = {d['nW']} := by\n  decide +kernel\n")
    tree_example("exU", EXU, "two predictors with one cut each, every tree")
    tree_example("exT", EXT, "a tiny problem, every tree")
    e = EXT; S, S1, ex = ext_setups(); root = ((0, 0), tuple(e["ncut"])); allrows = list(range(8))
    # root cuts of predictor 0
    rc = []
    for c in range(e["ncut"][0]):
        rc.append(dict(ok=size_ok(S, e["min_leaf"], allrows, 0, c), w=cut_w(S, e["min_leaf"], root, 0, allrows, 0, c),
                       prior=cut_w(S1, e["min_leaf"], root, 0, allrows, 0, c),
                       ex=ex(rows_l(S, 0, c, allrows)) + ex(rows_r(S, 0, c, allrows))))
    e["root_cuts"] = rc
    A("/-- **The weights of the cuts of predictor 0 at the root** (`cutW`): the prior that the\nchildren stay leaves, that times the prefactors of the two marginal likelihoods, and the\nexponent. -/")
    A("theorem exT.root_cuts :\n    (fun c : Fin 3 => exT.S1.cutW 2 (Box.root exT.ncut) 0 univ (0, (c : ℕ))) = "
      + vec([d["prior"] for d in rc]) + " ∧\n    (fun c : Fin 3 => exT.S.cutW 2 (Box.root exT.ncut) 0 univ (0, (c : ℕ))) = "
      + vec([d["w"] for d in rc]) + " ∧\n    (fun c : Fin 3 => exT.ex (exT.S.rowsL (0, (c : ℕ)) univ) + exT.ex (exT.S.rowsR (0, (c : ℕ)) univ)) = "
      + vec([d["ex"] for d in rc]) + " := by\n  decide +kernel\n")
    # grow moves
    grows = []
    for (t, pi, v, c) in [(None, [], 0, 1), ((0, 1, None, None), [True], 1, 0), ((1, 0, None, None), [False], 0, 1),
                          ((0, 1, None, (1, 0, None, None)), [True], 0, 0)]:
        b, d, s = box_at(t, pi, root), len(pi), rows_at(S, t, pi, allrows)
        t2 = replace_at(t, pi, (v, c, None, None))
        assert size_ok(S, e["min_leaf"], s, v, c) and growable(S, b, d)
        one = [F(1)] * 8
        L, R = rows_l(S, v, c, s), rows_r(S, v, c, s)
        g = grow_ratio(e["p_prune"], p_fwd(e["p_grow"], t), num_grow(S, t, root, 0), num_nog(t2), S.q(d),
                       split_w(S1, b, d, s, v, c), F(1))
        pr = prune_ratio(F(1) if not pi else e["p_grow"], e["p_prune"], num_grow(S, t, root, 0), num_nog(t2), S.q(d),
                         split_w(S1, b, d, s, v, c), F(1))
        assert g * pr == 1
        grows.append(dict(t=t, code=code(t), pi=pi, v=v, c=c, t2=t2, code2=code(t2), rat=g, prune=pr,
                          pre=split_pre(e["s2"], e["tau"], sw(one, L), sw(one, R)),
                          ex=split_exp(e["s2"], e["tau"], sw(one, L), sr(one, e["ys"], L), sw(one, R), sr(one, e["ys"], R)),
                          nrow=len(s)))
    e["grows"] = grows
    A("/-! Grow moves (`p_grow = p_prune = 1/4`). The acceptance ratio of the classical grow is\n"
      "`rat * sqrt(pre) * exp(ex)`: `rat` is `growRatio` with the prior part of the weight and\n"
      "`m = 1`, and `sqrt(pre) * exp(ex)` the ratio of marginal likelihoods (`exP`). The ratio of\n"
      "the prune that undoes it is the reciprocal. -/\n")
    for k, g in enumerate(grows):
        tl = ltree(g["t"]); pl = lpath(g["pi"]); t2 = ltree(g["t2"]); d = len(g["pi"])
        B = f"(boxAt (V := Unit) {tl} {pl} (Box.root exT.ncut))"
        Rw = f"(exT.S.rowsAt (V := Unit) {tl} {pl} univ)"
        nG = f"((exT.S.numGrow (V := Unit) {tl} (Box.root exT.ncut) 0 : ℕ) : ℚ)"
        A(f"theorem exT.grow{k} :\n"
          f"    growRatio (1/4 : ℚ) (pFwd (1/4) (V := Unit) {tl}) {nG}\n"
          f"        ((numNog (replaceAt (V := Unit) {tl} {pl} (.node ({g['v']}, {g['c']}) (.leaf ()) (.leaf ()))) : ℕ) : ℚ) (exT.S.q {d})\n"
          f"        (exT.S1.splitW {B} {d} {Rw} ({g['v']}, {g['c']})) 1 = {q(g['rat'])} ∧\n"
          f"    pruneRatio ({'1' if d == 0 else '1/4'} : ℚ) (1/4) {nG}\n"
          f"        ((numNog (V := Unit) {t2} : ℕ) : ℚ) (exT.S.q {d})\n"
          f"        (exT.S1.splitW {B} {d} {Rw} ({g['v']}, {g['c']})) 1 = {q(g['prune'])} ∧\n"
          f"    splitPre exT.s2 exT.tau (sw (fun _ => 1) (exT.S.rowsL ({g['v']}, {g['c']}) {Rw})) (sw (fun _ => 1) (exT.S.rowsR ({g['v']}, {g['c']}) {Rw})) = {q(g['pre'])} ∧\n"
          f"    exT.ex (exT.S.rowsL ({g['v']}, {g['c']}) {Rw}) + exT.ex (exT.S.rowsR ({g['v']}, {g['c']}) {Rw}) - exT.ex {Rw} = {q(g['ex'])} := by\n  decide +kernel\n")
    A("end RR.Bart")
    return "\n".join(o) + "\n"

# ---- R output -------------------------------------------------------------------
def rq(v):
    if isinstance(v, bool): return "TRUE" if v else "FALSE"
    v = F(v)
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
def rc(v, f=rq): return "c(" + ", ".join(f(a) for a in v) + ")"
def ri(v): return "c(" + ", ".join(f"{a}L" for a in v) + ")" if len(v) else "integer(0)"

def rfile():
    o = []
    e = EXL
    o.append("  exL = list(\n"
             f"    w = {rc(e['w'])}, r = {rc(e['r'])}, s2 = {rq(e['s2'])}, tau = {rq(e['tau'])}, mu0 = {rq(e['mu0'])},\n"
             f"    sw = {rq(e['sw'])}, sr = {rq(e['sr'])}, srr = {rq(e['srr'])}, mean = {rq(e['mean'])}, var = {rq(e['var'])},\n"
             f"    pre = {rq(e['pre'])}, ex = {rq(e['ex'])}, quad = {rq(e['quad'])}\n  )")
    e = EXP
    o.append("  exP = list(\n"
             f"    bins = {ri(e['bins'])}, r = {rc(e['r'])}, cut = {e['cut']}L, s2 = {rq(e['s2'])}, tau = {rq(e['tau'])},\n"
             f"    swL = {rq(e['swL'])}, srL = {rq(e['srL'])}, swR = {rq(e['swR'])}, srR = {rq(e['srR'])},\n"
             f"    meanL = {rq(e['meanL'])}, varL = {rq(e['varL'])}, meanR = {rq(e['meanR'])}, varR = {rq(e['varR'])},\n"
             f"    pre = {rq(e['pre'])}, ex = {rq(e['ex'])}\n  )")
    e = EXS
    o.append("  exS = list(\n"
             f"    y = {rc(e['y'])}, scale = {rq(e['scale'])}, shift = {rq(e['shift'])}, ys = {rc(e['ys'])},\n"
             f"    a = {rq(e['a'])}, b = {rq(e['b'])}, scale2 = {rq(e['scale2'])}, shift2 = {rq(e['shift2'])},\n"
             f"    tau_gaussian = {rq(e['tau_g'])}, tau_binomial = {rq(e['tau_b'])},\n"
             f"    nu = {rq(e['nu'])}, lambda = {rq(e['lam'])}, sse = {rq(e['sse'])}, chi = {rq(e['chi'])},\n"
             f"    post_scale = {rq(e['pscale'])}, draw = {rq(e['draw'])}\n  )")
    def r_tree_example(nm, e, extra=""):
        tr = ",\n      ".join(
            f"list(code = {ri(d['code'])}, prior = {rq(d['prior'])}, likpre = {rq(d['likpre'])}, likexp = {rq(d['likexp'])}, "
            f"nG = {d['nG']}L, nW = {d['nW']}L)" for d in e["trees"])
        return (f"  {nm} = list(\n"
                "    # bins (0-based) of the 8 rows by predictor; the scaled response; cuts per predictor\n"
                f"    xb = matrix({ri([a for r in e['xb'] for a in r])}, nrow = 8, byrow = TRUE), ys = {rc(e['ys'])},\n"
                f"    ncut = {ri(e['ncut'])}, s2 = {rq(e['s2'])}, tau = {rq(e['tau'])}, base = {rq(e['base'])}, power = {e['power']},\n"
                f"    max.depth = {e['max_depth']}L, min.leaf = {e['min_leaf']}L, p.grow = {rq(e['p_grow'])}, p.prune = {rq(e['p_prune'])},\n"
                "    # trees in preorder: var * 256 + cut for a split, -1 for a leaf (as fit$trees$code)\n"
                f"    trees = list({tr}){extra}\n  )")
    e = EXT
    gr = ",\n      ".join(
        f"list(code = {ri(g['code'])}, path = {'c(' + ', '.join('TRUE' if b else 'FALSE' for b in g['pi']) + ')' if g['pi'] else 'logical(0)'}, "
        f"var = {g['v']}L, cut = {g['c']}L, code2 = {ri(g['code2'])}, rat = {rq(g['rat'])}, prune = {rq(g['prune'])}, "
        f"pre = {rq(g['pre'])}, ex = {rq(g['ex'])})" for g in e["grows"])
    cuts = e["root_cuts"]
    o.append(r_tree_example("exT", EXT,
             f",\n    root_cuts = list(ok = {rc([d['ok'] for d in cuts])}, prior = {rc([d['prior'] for d in cuts])}, "
             f"w = {rc([d['w'] for d in cuts])}, ex = {rc([d['ex'] for d in cuts])}),\n"
             f"    grows = list({gr})"))
    o.append(r_tree_example("exU", EXU))
    return ("# Generated by dev/lean/core/golden/bart.py; do not edit by hand.\n"
            "# Exact answers proved in dev/lean/core/RR/Bart/Golden.lean.\n"
            "# Predictors, cuts and bins are numbered from 0, as in the C++ and in fit$trees.\n"
            "lean_bart_golden <- list(\n" + ",\n".join(o) + "\n)\n")

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    text = lean()
    with open(os.path.join(here, "..", "RR", "Bart", "Golden.lean"), "w") as fh: fh.write(text)
    with open(os.path.join(here, "..", "..", "..", "..", "tests", "testthat", "data", "lean-bart-golden.R"), "w") as fh:
        fh.write(rfile())
    print("exU:", len(EXU["trees"]), "trees; exT:", len(EXT["trees"]), "trees;", "grow ratios", [str(g["rat"]) for g in EXT["grows"]])

if __name__ == "__main__":
    main()
