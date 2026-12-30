"""Worked MARS fits with exact rational answers.

Writes RR/Ares/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-ares-golden.R (the same numbers for the R tests).
The functions below are copies of the Lean definitions of RR/Ares (same names
in snake case), run on Python fractions.
Run: python3 dev/lean/core/golden/ares.py
"""
from fractions import Fraction as F
import os

# ---- RR/Ares/Hinge.lean -----------------------------------------------------
NONE = ("none",)
pos = lambda t: ("pos", F(t))
neg = lambda t: ("neg", F(t))
lin = lambda t: ("lin", F(t))

def factor_eval(f, x):
    if f[0] == "none":
        return F(1)
    if f[0] == "pos":
        return max(F(0), x - f[1])
    if f[0] == "neg":
        return max(F(0), f[1] - x)
    return x - f[1]

def term_eval(T, x):
    v = F(1)
    for f, xj in zip(T, x):
        v *= factor_eval(f, xj)
    return v

degree = lambda T: sum(f[0] != "none" for f in T)
update = lambda T, v, f: tuple(f if j == v else g for j, g in enumerate(T))

# ---- RR/Ares/Project.lean ---------------------------------------------------
ip = lambda w, u, v: sum(a * b * c for a, b, c in zip(w, u, v))

def perp(w, Q, c):
    out = list(c)
    for q in Q:
        a = ip(w, q, c) / ip(w, q, q)
        out = [o - a * qi for o, qi in zip(out, q)]
    return out

def perp_ip(w, Q, a, b):
    return ip(w, a, b) - sum(ip(w, q, a) * ip(w, q, b) / ip(w, q, q) for q in Q)

def gain1(w, Q, r, c):
    d = perp_ip(w, Q, c, c)
    return F(0) if d == 0 else ip(w, c, r) ** 2 / d

def gs2(pr, mr, pp, mm, pm):
    if pp == 0:
        return F(0) if mm == 0 else mr ** 2 / mm
    e = mm - pm / pp * pm
    return pr ** 2 / pp + (F(0) if e == 0 else (mr - pm / pp * pr) ** 2 / e)

def scan_gain(w, Q, r, cp, cm):
    return gs2(ip(w, cp, r), ip(w, cm, r), perp_ip(w, Q, cp, cp), perp_ip(w, Q, cm, cm),
               perp_ip(w, Q, cp, cm))

# ---- RR/Ares/Forward.lean ---------------------------------------------------
def first_best(lt, l):
    if not l:
        return None
    b = l[0]
    for c in l[1:]:
        if lt(c, b):
            b = c
    return b

def better(a, b):
    return b["red"] < a["red"] or (a["red"] == b["red"] and (
        a["var"] < b["var"] or (a["var"] == b["var"] and (
            a["cut"] < b["cut"] or (a["cut"] == b["cut"] and a["parent"] < b["parent"])))))

def tie_floor(tol, M):
    return M - tol * abs(M)

def max_red(l):
    return max(c["red"] for c in l) if l else F(0)

def prefer(a, b):
    return a["var"] < b["var"] or (a["var"] == b["var"] and (
        a["cut"] < b["cut"] or (a["cut"] == b["cut"] and a["parent"] < b["parent"])))

def band_best(tol, l):
    fl = tie_floor(tol, max_red(l))
    return first_best(prefer, [c for c in l if fl <= c["red"]])

def knot_pos(xs, es, ms):
    if len(xs) < 2 * es + 3:
        return []
    xmax, out, last = xs[-1], [], None
    for k in range(es, len(xs) - es):
        if last is None:
            out.append(k); last = k
        elif k - last < ms:
            continue
        elif xs[k] == xs[last]:
            continue
        elif xs[k] == xmax:
            break
        else:
            out.append(k); last = k
    return out

knots = lambda xs, es, ms: [xs[k] for k in knot_pos(xs, es, ms)]
col = lambda X, T: [term_eval(T, x) for x in X]
elig_vals = lambda X, par, v: sorted(x[v] for x, pv in zip(X, par) if pv != 0)

def scan_pair(w, X, S, m, T, v, es, ms):
    par = col(X, T)
    ks = knots(elig_vals(X, par, v), es, ms)
    return [dict(red=scan_gain(w, S["Q"], S["r"],
                               [pv * max(F(0), x[v] - t) for pv, x in zip(par, X)],
                               [pv * max(F(0), t - x[v]) for pv, x in zip(par, X)]),
                 var=v, cut=t, parent=m, boundary=(t == ks[0] or t == ks[-1])) for t in ks]

def pair_groups(P, w, X, S):
    out = []
    for m, T in enumerate(S["terms"]):
        if degree(T) < P["degree"]:
            for v in range(len(T)):
                if T[v][0] == "none":
                    es = P["adjust"] * P["endspan"] if degree(T) >= 1 else P["endspan"]
                    out.append(scan_pair(w, X, S, m, T, v, es, P["minspan"]))
    return out

cands = lambda P, w, X, S: [c for g in pair_groups(P, w, X, S) for c in g]

def pair_winners(P, w, X, S):
    return [band_best(P["knotTol"], g) for g in pair_groups(P, w, X, S) if g]

choose = lambda P, w, X, S: band_best(P["tieTol"], pair_winners(P, w, X, S))

def append(w, X, S, T):
    u = perp(w, S["Q"], col(X, T))
    d = ip(w, u, u)
    if d == 0:
        return S
    a = ip(w, u, S["r"]) / d
    return dict(terms=S["terms"] + [T], Q=S["Q"] + [u], r=[ri - a * ui for ri, ui in zip(S["r"], u)])

LIN_TOL = F(1, 10 ** 9)
KNOT_TOL = F(1, 10 ** 9)    # kKnotTieTol of src/ares.cpp
TIE_TOL = F(1, 10 ** 6)     # kTieTol
EXACT_TOL = F(1, 10 ** 14)  # kExactTol

def use_linear(auto_lin, boundary, gl, red, rss, n, M):
    return (auto_lin and boundary and gl > 0 and
            (red - gl <= LIN_TOL * rss or (red - gl) * (n - M - 2) <= 16 * max(rss - red, F(0))))

def emit(w, X, S, T, v, cut, linear):
    if linear:
        return append(w, X, S, update(T, v, lin(0)))
    return append(w, X, append(w, X, S, update(T, v, pos(cut))), update(T, v, neg(cut)))

def step_raw(P, w, X, rss0, S, info=None):
    cs = cands(P, w, X, S)
    b = choose(P, w, X, S)
    if info is not None:
        info.update(cands=cs, best=b, groups=pair_groups(P, w, X, S),
                    winners=pair_winners(P, w, X, S), exact=first_best(better, cs))
    if b is None or b["red"] <= 0:
        return None
    T = S["terms"][b["parent"]]
    par = col(X, T)
    rss = ip(w, S["r"], S["r"])
    gl = gain1(w, S["Q"], S["r"], [pv * x[b["var"]] for pv, x in zip(par, X)])
    ul = use_linear(P["autoLin"], b["boundary"], gl, b["red"], rss, len(X), len(S["terms"]))
    S2 = emit(w, X, S, T, b["var"], b["cut"], ul)
    if info is not None:
        info.update(gl=gl, linear=ul, rss=rss)
    if len(S2["terms"]) == len(S["terms"]):
        return None
    return S2, P["thresh"] <= (rss - ip(w, S2["r"], S2["r"])) / rss0

def step(P, w, X, rss0, S, info=None):
    raw_info = {}
    raw = step_raw(P, w, X, rss0, S, raw_info)
    if info is not None:
        info.update(raw_info, raw=raw)
    if ip(w, S["r"], S["r"]) <= P["exactTol"] * rss0:
        if info is not None:
            info["stop"] = "exact"
        return None
    b = choose(P, w, X, S)
    if b is None:
        return None
    if b["red"] <= P["exactTol"] * rss0:
        if info is not None:
            info["stop"] = "gain"
        return None
    return raw

def nk_cap(nk, n):
    return min(3, n - 1) if min(nk, n - 1) < 3 else min(nk, n - 1)

def init(w, y, p):
    one = [F(1)] * len(y)
    return dict(terms=[tuple([NONE] * p)], Q=[one], r=perp(w, [one], y))

def rss_start(w, y):
    r = perp(w, [[F(1)] * len(y)], y)
    v = ip(w, r, r)
    return F(1) if v <= 0 else v

def forward(P, w, X, y):
    """Returns the list of states and, for each step taken, what happened."""
    S = init(w, y, len(X[0]))
    rss0 = rss_start(w, y)
    states, steps = [S], []
    for _ in range(P["nk"]):
        if not len(S["terms"]) + 1 < P["nk"]:
            break
        info = {}
        res = step(P, w, X, rss0, S, info)
        info["res"] = None if res is None else res[1]
        steps.append(info)
        if res is None:
            break
        S = res[0]
        states.append(S)
        if not res[1]:
            break
    return states, steps

# ---- RR/Ares/Backward.lean --------------------------------------------------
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

def ols(w, B, y):
    n, m = len(B), len(B[0])
    G = [[sum(w[i] * B[i][j] * B[i][k] for i in range(n)) for k in range(m)] for j in range(m)]
    A = inv(G)
    c = [sum(w[i] * B[i][j] * y[i] for i in range(n)) for j in range(m)]
    beta = [sum(A[j][k] * c[k] for k in range(m)) for j in range(m)]
    fit = [sum(B[i][j] * beta[j] for j in range(m)) for i in range(n)]
    rss = sum(w[i] * (y[i] - fit[i]) ** 2 for i in range(n))
    return A, beta, fit, rss

eff_params = lambda pen, m: m + pen * (F(m) - 1) / 2
gcv_den = lambda n, pen, m: 1 - eff_params(pen, m) / n

def gcv(n, pen, m, rss):
    d = gcv_den(n, pen, m)
    return rss / (n * d ** 2) if d > 0 else None

opt_lt = lambda a, b: a is not None and (b is None or a < b)
gcv_cap = lambda nprune, M: nprune if 0 < nprune < M else M

def pick_size(cap, M, l):
    best = (M, None)
    for c in l:
        if c[0] <= cap and opt_lt(c[1], best[1]):
            best = c
    return best

def is_exact(n, pen, tol, cap, c):
    return c[0] <= cap and gcv_den(n, pen, c[0]) > 0 and c[1] <= tol

def pick_size_tol(n, pen, tol, cap, M, l):
    ex = [c for c in reversed(l) if is_exact(n, pen, tol, cap, c)]
    if ex:
        return (ex[0][0], gcv(n, pen, ex[0][0], ex[0][1])), True
    return pick_size(cap, M, [(c[0], gcv(n, pen, c[0], c[1])) for c in l]), False

def argmin_first(l):
    return first_best(lambda a, b: a[1] < b[1], list(enumerate(l)))

def backward(w, X, y, terms, pen, nprune, tol):
    n, cur, path = len(X), list(range(len(terms))), []
    while True:
        B = [[term_eval(terms[t], x) for t in cur] for x in X]
        A, beta, fit, rss = ols(w, B, y)
        incs = [beta[k] ** 2 / A[k][k] for k in range(1, len(cur))]
        e = dict(cur=list(cur), A=A, beta=beta, rss=rss, incs=incs,
                 gcv=gcv(n, pen, len(cur), rss))
        path.append(e)
        if len(cur) == 1:
            break
        e["drop"] = argmin_first(incs)[0] + 1
        del cur[e["drop"]]
    M = len(terms)
    best, exact = pick_size_tol(n, pen, tol, gcv_cap(nprune, M), M,
                                [(len(e["cur"]), e["rss"]) for e in path])
    raw = pick_size(gcv_cap(nprune, M), M, [(len(e["cur"]), e["gcv"]) for e in path])
    return path, best, exact, raw

# ---- the examples -----------------------------------------------------------
fr = lambda xs: [F(v) for v in xs]
rows = lambda xs: [fr(r) for r in xs]
SHIFT_X = [[0, 1], [3, 0], [2, 0], [0, 0], [0, 2], [2, 3], [3, 1], [0, 2], [0, 1], [1, 1]]
SHIFT = [2, 1]
EX = [
    dict(name="exA",
         note="10 rows, one predictor, additive, `auto.linpreds` off, no weights. The second "
              "and later steps add one hinge only: the mirror hinge lies in the span of the "
              "model and is rejected.",
         X=rows([[0], [1], [2], [3], [4], [5], [6], [7], [8], [9]]),
         y=fr([3, 1, 2, 0, 1, 3, 6, 6, 7, 5]), w=None,
         P=dict(degree=1, nk=7, thresh=F(1, 1000), minspan=1, endspan=1, adjust=2, autoLin=False),
         pen=F(2), nprune=7,
         Xnew=rows([[-2], [F(5, 2)], [12]])),
    dict(name="exB",
         note="12 rows, two predictors with tied values, weights, `degree = 2`, penalty 3, "
              "`auto.linpreds` on: two steps add a linear term, one of them the product of "
              "the two predictors, which survives pruning.",
         X=rows([[0, 1], [5, 1], [3, 0], [3, 0], [2, 3], [0, 2], [2, 2], [1, 4], [0, 4], [0, 0],
                 [0, 1], [2, 2]]),
         y=fr([7, 0, 9, 6, 7, 7, 1, 5, 9, 6, 6, 2]), w=fr([1, 1, 1, 2, 1, 1, 3, 1, 1, 3, 2, 3]),
         P=dict(degree=2, nk=7, thresh=F(1, 1000), minspan=1, endspan=1, adjust=2, autoLin=True),
         pen=F(3), nprune=7,
         Xnew=rows([[1, 1], [6, 5], [F(-1, 2), 3]])),
    dict(name="exC",
         note="11 rows, a numeric and a 0/1 predictor, `minspan = 2`, `endspan = 2`, "
              "`auto.linpreds` on, `nprune = 3`: the 0/1 predictor enters as a linear term; "
              "the forward pass stops at the fourth step because the improvement is below "
              "`thresh`.",
         X=rows([[6, 1], [6, 0], [0, 1], [3, 1], [4, 1], [1, 0], [2, 1], [0, 0], [4, 1], [0, 0],
                 [0, 1]]),
         y=fr([6, 0, 8, 6, 5, 0, 3, 0, 9, 5, 2]), w=None,
         P=dict(degree=1, nk=9, thresh=F(1, 1000), minspan=2, endspan=2, adjust=2, autoLin=True),
         pen=F(2), nprune=3,
         Xnew=rows([[7, 1], [F(1, 2), 0], [-1, 2]])),
    dict(name="exD",
         note="Exact ties. 12 rows, three predictors, the second is the first in other units "
              "(`2 x + 1`), `auto.linpreds` off. Every candidate on the second predictor has "
              "exactly the score of one on the first; the rule gives the step to the first "
              "predictor (steps 1 and 3), and the copy never enters.",
         X=rows([[5, 11, 1], [1, 3, 1], [5, 11, 2], [0, 1, 2], [3, 7, 0], [5, 11, 0], [5, 11, 2],
                 [2, 5, 3], [4, 9, 0], [2, 5, 1], [1, 3, 2], [4, 9, 2]]),
         y=fr([5, 9, 3, 6, 8, 6, 2, 7, 4, 9, 5, 3]), w=None,
         P=dict(degree=1, nk=7, thresh=F(1, 1000), minspan=1, endspan=1, adjust=2, autoLin=False),
         pen=F(2), nprune=7,
         Xnew=rows([[1, 3, 1], [7, 15, 4], [F(-1, 2), 0, 2]])),
    dict(name="exE",
         note="The origin of a predictor matters (first half). 10 rows, two predictors, "
              "`degree = 2`, `adjust.endspan = 1`, `auto.linpreds` on. The second predictor "
              "enters as a linear term and then is the parent of a hinge pair on the first.",
         X=rows(SHIFT_X),
         y=fr([0, 1, 1, 0, 2, 8, 5, 1, 0, 1]), w=None,
         P=dict(degree=2, nk=5, thresh=F(1, 1000), minspan=1, endspan=1, adjust=1, autoLin=True),
         pen=F(3), nprune=5,
         Xnew=rows([[1, 1], [4, 2], [F(1, 2), 3]])),
    dict(name="exF",
         note="The origin of a predictor matters (second half): the data of `exE` with 2 added "
              "to the first predictor and 1 to the second. The linear term is the predictor "
              "measured from 0, so the products with it are other columns, and the fit is "
              "another one: the forward pass ends with another residual sum of squares, and "
              "the size returned is 3 instead of 2 (`shift_changes_fit`).",
         X=rows([[a + SHIFT[0], b + SHIFT[1]] for a, b in SHIFT_X]),
         y=fr([0, 1, 1, 0, 2, 8, 5, 1, 0, 1]), w=None,
         P=dict(degree=2, nk=5, thresh=F(1, 1000), minspan=1, endspan=1, adjust=1, autoLin=True),
         pen=F(3), nprune=5,
         Xnew=rows([[3, 2], [6, 3], [F(5, 2), 4]])),
    dict(name="exG",
         note="A response fitted exactly. 12 rows, two predictors, `auto.linpreds` off. The "
              "response is `2 + 3 max(0, x₀ - 5)` except for one millionth added in the first "
              "row, which stands for the rounding error of floating point (in exact arithmetic "
              "an exactly fitted response has residual sum of squares 0 and nothing to show). "
              "After the first step the residual sum of squares is below `exactTol` times the "
              "starting one and the forward pass stops (`step_2`, `exact_2`), although a "
              "candidate still has a positive score and the step without the tolerance would "
              "add its terms (`raw_2`). In the backward pass the sizes 3 and 2 both fit exactly; "
              "the size returned is 2, the single hinge (`pick`), although size 3 has the "
              "smaller GCV and the GCV rule alone would keep the mirror hinge, whose "
              "coefficient is of the size of the perturbation (`pick_raw`).",
         X=rows([[0, 3], [1, 0], [2, 4], [3, 1], [4, 5], [5, 2], [6, 0], [7, 3], [8, 1], [9, 4],
                 [10, 2], [11, 5]]),
         y=[F(2) + 3 * max(F(0), F(x) - 5) + (F(1, 10 ** 6) if x == 0 else 0) for x in range(12)],
         w=None,
         P=dict(degree=1, nk=7, thresh=F(1, 1000), minspan=1, endspan=1, adjust=2, autoLin=False),
         pen=F(2), nprune=7, exact=True,
         Xnew=rows([[-2, 1], [F(13, 2), 0], [15, 7]])),
]

def margin(a, b):
    """Relative gap between two numbers a decision compares."""
    s = max(abs(a), abs(b), F(1, 10 ** 6))
    return abs(a - b) / s

def solve(e):
    n, p = len(e["X"]), len(e["X"][0])
    raw = e["w"] if e["w"] is not None else [F(1)] * n
    w = [v * n / sum(raw) for v in raw]         # ares() rescales the weights to mean 1
    P = dict(e["P"], knotTol=KNOT_TOL, tieTol=TIE_TOL, exactTol=EXACT_TOL)
    P["nk"] = nk_cap(P["nk"], n)
    states, steps = forward(P, w, e["X"], e["y"])
    rss0 = rss_start(w, e["y"])
    path, best, exact, raw_best = backward(w, e["X"], e["y"], states[-1]["terms"], e["pen"],
                                           e["nprune"], EXACT_TOL * rss0)
    # the tolerance acts in the example made for it and nowhere else
    assert exact == bool(e.get("exact")) and (exact or best == raw_best)
    assert all(("stop" in s) == bool(e.get("exact")) for s in steps[-1:])
    assert not any("stop" in s for s in steps[:-1])
    if exact:
        assert steps[-1]["stop"] == "exact" and steps[-1]["raw"] is not None
        assert best[0] < raw_best[0]
    sel = next(q for q in path if len(q["cur"]) == best[0])
    terms = states[-1]["terms"]
    sel_terms = [terms[t] for t in sel["cur"]]
    pred = [sum(term_eval(T, x) * b for T, b in zip(sel_terms, sel["beta"])) for x in e["Xnew"]]
    # every comparison the floating-point code makes must be far from a tie
    # (scores that decide a step are either exactly equal, where the rule decides,
    # or far apart)
    gaps, ties = [], 0
    for s in steps:
        if s["best"] is None or "stop" in s:
            continue
        assert s["best"] == s["exact"], "the band rule and the exact rule differ"
        grp = next(g for g in s["groups"] if s["best"] in g)
        for l in (grp, s["winners"]):
            M = max_red(l)
            ties += sum(c["red"] == M for c in l) > 1
            gaps += [margin(M, c["red"]) for c in l if c["red"] != M]
    for q in path:
        srt = sorted(q["incs"])
        if len(srt) > 1:
            gaps.append(margin(srt[0], srt[1]))
    g = sorted(q["gcv"] for q in path if q["gcv"] is not None)
    if not exact:
        gaps.append(margin(g[0], g[1]))
    else:
        # sizes are either fitted exactly, far below the tolerance, or far above it
        tol = EXACT_TOL * rss0
        assert all(q["rss"] < tol / 2 or q["rss"] > 1000 * tol for q in path)
        assert ip(w, states[-1]["r"], states[-1]["r"]) < tol / 2
    e.update(raw_best=raw_best, n=n, p=p, wn=w, Pn=P, states=states, steps=steps, path=path, best=best, sel=sel,
             sel_terms=sel_terms, pred=pred, rss0=rss_start(w, e["y"]), gap=min(gaps), ties=ties)
    return e

# ---- output -----------------------------------------------------------------
q = lambda v: f"{v.numerator}/{v.denominator}" if v.denominator != 1 else f"{v.numerator}"
ql = lambda v: f"({q(v)})" if v < 0 else q(v)
vec = lambda xs: "![" + ", ".join(ql(v) for v in xs) + "]"
mat = lambda M: "![" + ", ".join(vec(r) for r in M) + "]"
opt = lambda v: "none" if v is None else f"some ({q(v)})"

def fac(f):
    return "Factor.none" if f[0] == "none" else f"Factor.{f[0]} {ql(f[1])}"

term = lambda T: "![" + ", ".join(fac(f) for f in T) + "]"
cand = lambda c: (f"⟨{q(c['red'])}, {c['var']}, {ql(c['cut'])}, {c['parent']}, "
                  f"{'true' if c['boundary'] else 'false'}⟩")

def state(S):
    return ("⟨[" + ", ".join(term(T) for T in S["terms"]) + "],\n    ["
            + ",\n     ".join(vec(v) for v in S["Q"]) + "],\n    " + vec(S["r"]) + "⟩")

HEADER = r"""import RR.Ares.Backward

/-!
# Worked MARS fits with exact answers

Seven small data sets on the rationals. For each one this file proves, from
the definitions of `Forward.lean` and `Backward.lean`:

* the starting state and residual sum of squares (`init`, `rssStart`);
* for every forward step the full list of scored candidates (`cands_k`), the
  one chosen by the rule with its tie bands (`best_k`, with the code's `1e-9`
  and `1e-6`) and the state after the step with whether the pass
  goes on (`step_k`), hence the result of the whole forward pass (`forward`),
  which is a valid least-squares state (`valid`);
* for every size of the backward pass: `(X'WX)⁻¹` on the surviving terms
  (`inv_m`), the coefficients solve the normal equations (`normal_m`), the
  residual sum of squares (`rss_m`) and GCV (`gcv_m`), the increases from
  deleting each term (`incs_m`), the term removed (`choice_m`), and that the
  next size is the current one without that term (`drop_m`) with the residual
  sum of squares the deletion shortcut predicts (`rss_step_m`);
* the size returned (`pick`, by `pickSizeTol` with the code's `1e-14`), that its coefficients minimise the weighted
  residual sum of squares (`isOLS`), and predictions at three new points, two
  of them outside the range of the data (`pred_eq`).

Rows, predictors and terms are numbered from 0 here. The weights are the ones
the engine sees: rescaled to mean 1. The same numbers are in
`tests/testthat/data/lean-ares-golden.R`, and the package tests require
`ares()` to reproduce them. `exD` has exact ties between candidates (a
predictor and a copy of it in other units). `exE` and `exF` are the same data
up to a shift of the predictors and have different fits
(`shift_changes_fit`): with `auto.linpreds` and `degree ≥ 2` the fit depends
on the origin of a predictor. `exG` is a response fitted exactly up to a
perturbation that stands for rounding error: the forward pass stops and the
smallest exactly fitted size is returned, where the rules without the
tolerance add a term and keep one (`exG.raw_2`, `exG.pick_raw`). The file is generated by
`dev/lean/core/golden/ares.py`; do not edit it by hand.
-/

namespace RR.Ares

"""

rss_list = lambda e: ", ".join(f"({len(qd['cur'])}, {q(qd['rss'])})" for qd in e["path"])

def lean_example(e):
    nm, n, p, P = e["name"], e["n"], e["p"], e["Pn"]
    L = [f"/-! ### Example `{nm}`\n\n{e['note']} -/\n"]
    d = lambda what, ty, val: L.append(f"def {nm}.{what} : {ty} := {val}")
    t = lambda what, stmt, proof="by decide +kernel": L.append(f"\ntheorem {nm}.{what} :\n    {stmt} := {proof}")
    d("X", f"Fin {n} → Fin {p} → ℚ", mat(e["X"]))
    d("y", f"Fin {n} → ℚ", vec(e["y"]))
    d("w", f"Fin {n} → ℚ", vec(e["wn"]))
    d("P", "Params ℚ", f"⟨{P['degree']}, {P['nk']}, {q(P['thresh'])}, {P['minspan']}, "
      f"{P['endspan']}, {P['adjust']}, {'true' if P['autoLin'] else 'false'}, "
      f"{q(P['knotTol'])}, {q(P['tieTol'])}, {q(P['exactTol'])}⟩")
    d("rss0", "ℚ", q(e["rss0"]))
    for k, S in enumerate(e["states"]):
        d(f"S{k}", f"State {n} {p} ℚ", "\n  " + state(S))
    a = f"{nm}.P {nm}.w {nm}.X"
    t("w_pos", f"∀ i, 0 < {nm}.w i")
    t("init", f"State.init {nm}.w {nm}.y = {nm}.S0")
    t("rssStart", f"rssStart {nm}.w {nm}.y = {nm}.rss0")
    chain = []
    last = len(e["states"]) - 1
    for k, s in enumerate(e["steps"], 1):
        t(f"cands_{k}", f"cands {a} {nm}.S{k-1} =\n      ([" + ",\n        ".join(cand(c) for c in s["cands"])
          + f"] : List (Cand {p} ℚ))")
        if s["best"] is not None:
            t(f"best_{k}", f"choose {a} {nm}.S{k-1} = some {cand(s['best'])}")
        hl = "(by decide)"
        if s["res"] is None:
            t(f"step_{k}", f"step {a} {nm}.rss0 {nm}.S{k-1} = none")
            chain.append(f"forward_stop _ {hl} {nm}.step_{k}")
            if s.get("stop") == "exact":
                rs = ip(e["wn"], e["states"][k-1]["r"], e["states"][k-1]["r"])
                L.append(f"\n/-- The residual sum of squares after step {k-1}, positive and below the "
                         f"tolerance:\nthe response counts as fitted exactly. -/")
                L.append(f"theorem {nm}.exact_{k} :\n    ip {nm}.w {nm}.S{k-1}.r {nm}.S{k-1}.r = {q(rs)} ∧ "
                         f"(0 : ℚ) < {q(rs)} ∧\n      ({q(rs)} : ℚ) ≤ {nm}.P.exactTol * {nm}.rss0 := by"
                         f"\n  refine ⟨by decide +kernel, by norm_num, ?_⟩\n"
                         f"  rw [show {nm}.P.exactTol = {q(P['exactTol'])} from rfl, "
                         f"show {nm}.rss0 = {q(e['rss0'])} from rfl]\n  norm_num")
                d(f"S{k}raw", f"State {n} {p} ℚ", "\n  " + state(s["raw"][0]))
                L.append(f"\n/-- Without the tolerance the step would add the terms of the candidate above, "
                         f"which\nlowers the residual sum of squares by {float(s['best']['red']):.3g}: "
                         f"the term the code added before. -/")
                L.append(f"theorem {nm}.raw_{k} :\n    stepRaw {a} {nm}.rss0 {nm}.S{k-1} = "
                         f"some ({nm}.S{k}raw, {'true' if s['raw'][1] else 'false'}) := by decide +kernel")
        else:
            go = "true" if s["res"] else "false"
            t(f"step_{k}", f"step {a} {nm}.rss0 {nm}.S{k-1} = some ({nm}.S{k}, {go})")
            chain.append(f"forward_{'cont' if s['res'] else 'last'} {P['nk'] - k} {hl} {nm}.step_{k}")
    ended = e["steps"][-1]["res"] is not True
    if not ended:
        chain.append(f"forward_full _ (by decide)")
    proof = chain[-1]
    for c in reversed(chain[:-1]):
        proof = f"({c}).trans\n    ({proof})"
    t("forward", f"forwardFit {a} {nm}.y = {nm}.S{last}",
      f"by\n  unfold forwardFit\n  rw [{nm}.rssStart, {nm}.init]\n  exact {proof}")
    t("valid", f"{nm}.S{last}.Valid {nm}.w {nm}.X {nm}.y",
      f"by\n  have : NeZero {n} := ⟨by decide⟩\n  rw [← {nm}.forward]\n"
      f"  exact forwardFit_valid _ {nm}.w_pos _ _")
    L.append("")
    terms = e["states"][-1]["terms"]
    M = len(terms)
    for qd in e["path"]:
        m = len(qd["cur"])
        d(f"ts{m}", f"Fin {m} → Term (Fin {p}) ℚ", "![" + ", ".join(term(terms[c]) for c in qd["cur"]) + "]")
        d(f"A{m}", f"Matrix (Fin {m}) (Fin {m}) ℚ", mat(qd["A"]))
        d(f"β{m}", f"Fin {m} → ℚ", vec(qd["beta"]))
    t("terms", f"{nm}.S{last}.terms = List.ofFn {nm}.ts{M}")
    for qi, qd in enumerate(e["path"]):
        m = len(qd["cur"])
        D = f"{nm}.w (designF {nm}.X {nm}.ts{m})"
        t(f"inv_{m}", f"Ols.gram {D} * {nm}.A{m} = 1")
        t(f"normal_{m}", f"Ols.Normal {D} {nm}.y {nm}.β{m}", "by\n  unfold Ols.Normal; decide +kernel")
        t(f"rss_{m}", f"Ols.wrss {D} {nm}.y {nm}.β{m} = {q(qd['rss'])}")
        t(f"gcv_{m}", f"gcv {n} ({q(e['pen'])} : ℚ) {m} ({q(qd['rss'])}) = {opt(qd['gcv'])}")
        if m > 1:
            t(f"incs_{m}", f"delIncs {nm}.A{m} {nm}.β{m} = [" + ", ".join(q(v) for v in qd["incs"]) + "]")
            t(f"choice_{m}", f"backChoice {nm}.A{m} {nm}.β{m} = some {qd['drop']}")
            t(f"drop_{m}", f"(fun i => {nm}.ts{m} (Fin.succAbove {qd['drop']} i)) = {nm}.ts{m-1}")
            nxt = e["path"][qi + 1]
            t(f"rss_step_{m}", f"({q(nxt['rss'])} : ℚ) = {q(qd['rss'])} + {q(qd['incs'][qd['drop'] - 1])}",
              "by norm_num")
    lst = ", ".join(f"({len(qd['cur'])}, {opt(qd['gcv'])})" for qd in e["path"])
    b = e["best"]
    t("pick", f"pickSizeTol {n} ({q(e['pen'])} : ℚ) ({nm}.P.exactTol * {nm}.rss0) (gcvCap {e['nprune']} {M}) {M}\n"
      f"      [{rss_list(e)}] = ({b[0]}, {opt(b[1])})")
    if e.get("exact"):
        rb = e["raw_best"]
        L.append(f"\n/-- The GCV rule alone would return size {rb[0]}: its GCV is the smaller one, by a "
                 f"difference\nthat is the perturbation's. -/")
        L.append(f"theorem {nm}.pick_raw :\n    pickSize (gcvCap {e['nprune']} {M}) {M} "
                 f"([{lst}] : List (ℕ × Option ℚ)) = ({rb[0]}, {opt(rb[1])}) := by decide +kernel")
    m = b[0]
    D = f"{nm}.w (designF {nm}.X {nm}.ts{m})"
    t("isOLS", f"Ols.IsOLS {D} {nm}.y {nm}.β{m}",
      f"Ols.isOLS_of_normal (fun i => ({nm}.w_pos i).le) {nm}.normal_{m}")
    L.append("")
    d("Xnew", f"Fin {len(e['Xnew'])} → Fin {p} → ℚ", mat(e["Xnew"]))
    d("pred", f"Fin {len(e['Xnew'])} → ℚ", vec(e["pred"]))
    t("pred_eq", f"Ols.fit (designF {nm}.Xnew {nm}.ts{m}) {nm}.β{m} = {nm}.pred")
    return "\n".join(L) + "\n"

def shift_theorem():
    """exE and exF: the same problem up to a shift of the predictors, with other fits."""
    e, f = (next(x for x in EX if x["name"] == nm) for nm in ("exE", "exF"))
    le, lf = len(e["states"]) - 1, len(f["states"]) - 1
    re_, rf = (ip(x["wn"], x["states"][-1]["r"], x["states"][-1]["r"]) for x in (e, f))
    assert re_ != rf and e["best"][0] != f["best"][0]
    sh = vec(fr(SHIFT))
    n, p = e["n"], e["p"]
    return f"""
/-! ### The fit depends on the origin of a predictor

`exF` is `exE` with constants added to the predictors. The linear term of
`auto.linpreds` is the predictor itself, measured from 0; in an interaction
its products are other columns after a shift, and the rows where it is zero
are other rows. Without linear terms in interactions (`degree = 1`, or
`auto.linpreds` off) a shift moves the knots along and changes nothing
(`Term.eval_rescale`, `knots_map`, `Term.eval_lin_shift`). -/

theorem exF.shifted : exF.X = fun i j => exE.X i j + ({sh} : Fin {p} → ℚ) j := by decide +kernel

/-- Shifting the predictors changes the fit: the forward pass on the shifted
data ends with a different residual sum of squares. -/
theorem shift_changes_fit :
    ∃ (X : Fin {n} → Fin {p} → ℚ) (b : Fin {p} → ℚ) (y w : Fin {n} → ℚ) (P : Params ℚ),
      (∀ i, 0 < w i) ∧ P.degree = 2 ∧ P.autoLin = true ∧
      ip w (forwardFit P w X y).r (forwardFit P w X y).r
        ≠ ip w (forwardFit P w (fun i j => X i j + b j) y).r
            (forwardFit P w (fun i j => X i j + b j) y).r := by
  refine ⟨exE.X, {sh}, exE.y, exE.w, exE.P, exE.w_pos, rfl, rfl, ?_⟩
  rw [← exF.shifted, exE.forward,
    show forwardFit exE.P exE.w exF.X exE.y = exF.S{lf} from exF.forward]
  decide +kernel

/-- The sizes returned differ as well: {e['best'][0]} terms and {f['best'][0]} terms. -/
theorem shift_changes_size :
    (pickSizeTol {n} ({q(e['pen'])} : ℚ) (exE.P.exactTol * exE.rss0) (gcvCap {e['nprune']} {len(e['states'][-1]['terms'])}) {len(e['states'][-1]['terms'])}
        [{rss_list(e)}]).1
      ≠ (pickSizeTol {n} ({q(f['pen'])} : ℚ) (exF.P.exactTol * exF.rss0) (gcvCap {f['nprune']} {len(f['states'][-1]['terms'])}) {len(f['states'][-1]['terms'])}
        [{rss_list(f)}]).1 := by
  rw [exE.pick, exF.pick]; decide
"""

rq = lambda v: "Inf" if v is None else q(v)
rvec = lambda xs: "c(" + ", ".join(rq(v) for v in xs) + ")"
rmat = lambda M: f"matrix({rvec([v for r in M for v in r])}, {len(M)}, {len(M[0])}, byrow = TRUE)"
DIR = {"none": 0, "pos": 1, "neg": -1, "lin": 2}

def r_example(e):
    terms = e["states"][-1]["terms"]
    P = e["P"]
    by_size = sorted(e["path"], key=lambda qd: len(qd["cur"]))
    steps = [s for s in e["steps"] if s["res"] is not None]   # the steps taken
    lines = [
        f"x = {rmat(e['X'])}", f"y = {rvec(e['y'])}",
        "w = " + ("NULL" if e["w"] is None else rvec(e["w"])),
        f"degree = {P['degree']}L, nk = {P['nk']}L, thresh = {q(P['thresh'])}, minspan = {P['minspan']}L, "
        f"endspan = {P['endspan']}L, adjust = {P['adjust']}L, auto_lin = {'TRUE' if P['autoLin'] else 'FALSE'}, "
        f"penalty = {q(e['pen'])}, nprune = {e['nprune']}L",
        f"dirs = {rmat([[F(DIR[f[0]]) for f in T] for T in terms])}",
        f"cuts = {rmat([[f[1] if len(f) > 1 else F(0) for f in T] for T in terms])}",
        f"rss0 = {q(e['rss0'])}",
        f"exact = {'TRUE' if e.get('exact') else 'FALSE'}",
        f"raw_size = {e['raw_best'][0]}",
        "raw_terms = " + rvec([F(len(s['raw'][0]['terms']) if s.get('raw') else 0) for s in e['steps']]),
        "forward_rss = " + rvec([ip(e["wn"], S["r"], S["r"]) for S in e["states"]]),
        "forward_terms = " + rvec([F(len(S["terms"])) for S in e["states"]]),
        "step_red = " + rvec([s["best"]["red"] for s in steps]),
        "step_var = " + rvec([F(s["best"]["var"] + 1) for s in steps]),
        "step_cut = " + rvec([s["best"]["cut"] for s in steps]),
        "step_parent = " + rvec([F(s["best"]["parent"] + 1) for s in steps]),
        "step_linear = c(" + ", ".join("TRUE" if s["linear"] else "FALSE" for s in steps) + ")",
        "cand_red = list(" + ", ".join(rvec([c["red"] for c in s["cands"]]) for s in e["steps"]) + ")",
        "rss = " + rvec([qd["rss"] for qd in by_size]),
        "gcv = " + rvec([qd["gcv"] for qd in by_size]),
        "sets = list(" + ", ".join(rvec([F(c + 1) for c in qd["cur"]]) for qd in by_size) + ")",
        "selected = " + rvec([F(c + 1) for c in e["sel"]["cur"]]),
        f"coef = {rvec(e['sel']['beta'])}",
        f"newx = {rmat(e['Xnew'])}", f"pred = {rvec(e['pred'])}",
    ]
    return f"  {e['name']} = list(\n    " + ",\n    ".join(lines) + "\n  )"

if __name__ == "__main__":
    for e in EX:
        solve(e)
        assert e["gap"] > F(1, 1000), (e["name"], float(e["gap"]))
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "..", "RR", "Ares", "Golden.lean"), "w") as f:
        f.write(HEADER + "\n".join(lean_example(e) for e in EX) + shift_theorem() + "\nend RR.Ares\n")
    with open(os.path.join(here, "..", "..", "..", "..", "tests", "testthat", "data",
                           "lean-ares-golden.R"), "w") as f:
        f.write("# Generated by dev/lean/core/golden/ares.py; the same numbers are proved in\n"
                "# dev/lean/core/RR/Ares/Golden.lean. Do not edit by hand.\n"
                "# Terms, predictors and parents are numbered from 1 here; `dirs` and `cuts` are the\n"
                "# terms of the forward pass in the fit's coding; `rss`, `gcv` and `sets` are indexed\n"
                "# by the number of terms; `w` are the weights as given to ares(). `exact`: the response\n"
                "# is fitted exactly (up to a perturbation standing for rounding); `raw_size` is the size\n"
                "# the GCV rule alone returns, `raw_terms` the number of terms after each step listed in\n"
                "# `cand_red` if it were taken without the tolerance (0: no step).\n"
                "list(\n" + ",\n".join(r_example(e) for e in EX) + "\n)\n")
    for e in EX:
        print(e["name"], "forward terms", len(e["states"][-1]["terms"]), "returned size", e["best"][0])
