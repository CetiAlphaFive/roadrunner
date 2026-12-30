"""Worked random-forest examples with exact rational answers.

Writes RR/Frf/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-frf-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/frf.py

frf() is randomised; the specification takes the random draws as inputs: the
in-bag counts of every tree and the candidate predictors of every node. In
these examples the bags are given (the `inbag` argument of frf()) and every
predictor is a candidate at every node (`mtry = p`), so nothing is left to
chance except the choice between tied splits. Examples exR, exF and exC have
no tie anywhere (checked below), so the engine must reproduce them for every
seed; examples exT and exX have an exact tie at the root and two admissible
trees each.

The functions below are a transcription of the Lean definitions in
RR/Frf/Criterion.lean, RR/Frf/Grow.lean and RR/Frf/Forest.lean; Lean checks
every tree and table they produce (`decide +kernel`).
"""
from fractions import Fraction as F
import os

# ---- the specification (same names as in the Lean) --------------------------
def nb(c, s): return sum(c[i] for i in s)
def wmean(c, y, s): return sum(F(c[i]) * y[i] for i in s) / nb(c, s)
def csum(c, y, mu, s): return sum(F(c[i]) * (y[i] - mu) for i in s)

def reg_crit(c, y, L, R):
    mu = wmean(c, y, L + R)
    return csum(c, y, mu, L) ** 2 / nb(c, L) + csum(c, y, mu, R) ** 2 / nb(c, R)

def cnt(c, y, s, k): return sum(c[i] for i in s if y[i] == k)

def gini_crit(K):
    def crit(c, y, L, R):
        sq = lambda s: sum(F(cnt(c, y, s, k)) ** 2 for k in range(K))
        return sq(L) / nb(c, L) + sq(R) / nb(c, R) - sq(L + R) / nb(c, L + R)
    return crit

def pure(y, s): return all(y[i] == y[s[0]] for i in s)
def low_side(X, s, j, v): return [i for i in s if X[i][j] <= v]
def high_side(X, s, j, v): return [i for i in s if not X[i][j] <= v]
def value(sp): return sp[1] + (sp[2] - sp[1]) / 2

def admissible(c, P, L, R):
    return len(L) > 0 and len(R) > 0 and P["mb"] <= nb(c, L) and P["mb"] <= nb(c, R)

def stops(c, y, P, d, s):
    return nb(c, s) <= P["mn"] or (0 < P["md"] and P["md"] <= d) or pure(y, s)

class Tie(Exception): pass

def grow_all(crit, leaf, X, c, y, P, d, s):
    """Every tree with IsGrown (all predictors are candidates)."""
    p = len(X[0])
    if stops(c, y, P, d, s): return [("leaf", leaf(c, y, s))]
    cands = []
    for j in range(p):
        vals = sorted(set(X[i][j] for i in s))
        for lo, hi in zip(vals, vals[1:]):
            L, R = low_side(X, s, j, lo), high_side(X, s, j, lo)
            if admissible(c, P, L, R): cands.append((crit(c, y, L, R), (j, lo, hi)))
    if not cands: return [("leaf", leaf(c, y, s))]
    best = max(v for v, _ in cands)
    out = []
    for v, sp in cands:
        if v != best: continue
        L, R = low_side(X, s, sp[0], value(sp)), high_side(X, s, sp[0], value(sp))
        for l in grow_all(crit, leaf, X, c, y, P, d + 1, L):
            for r in grow_all(crit, leaf, X, c, y, P, d + 1, R):
                out.append(("node", sp, l, r))
    return out

def grow(crit, leaf, X, c, y, P):
    ts = grow_all(crit, leaf, X, c, y, P, 0, [i for i in range(len(c)) if c[i] > 0])
    if len(ts) != 1: raise Tie()
    return ts[0]

def reg_leaf(c, y, s): return wmean(c, y, s)

def cls_leaf(K):
    def leaf(c, y, s):
        v = [cnt(c, y, s, k) for k in range(K)]
        if v.count(max(v)) != 1: raise Tie()
        return v.index(max(v))
    return leaf

def prob_leaf(K):
    return lambda c, y, s: tuple(F(cnt(c, y, s, k), nb(c, s)) for k in range(K))

def dec(sp, x): return x[sp[0]] <= value(sp)

def route(t, x):
    if t[0] == "leaf": return ()
    return (True,) + route(t[2], x) if dec(t[1], x) else (False,) + route(t[3], x)

def predict(t, x):
    while t[0] == "node": t = t[2] if dec(t[1], x) else t[3]
    return t[1]

def leaf_rows(t, X, c, x):
    return [i for i in range(len(c)) if c[i] > 0 and route(t, X[i]) == route(t, x)]

def leaf_w(c, t, X, x, i):
    return F(c[i], nb(c, leaf_rows(t, X, c, x))) if route(t, X[i]) == route(t, x) else F(0)

def crit_list(crit, X, c, y, t, s):
    if t[0] == "leaf": return []
    L, R = low_side(X, s, t[1][0], value(t[1])), high_side(X, s, t[1][0], value(t[1]))
    return [crit(c, y, L, R)] + crit_list(crit, X, c, y, t[2], L) + crit_list(crit, X, c, y, t[3], R)

def imp_var(crit, X, c, y, j, t, s):
    if t[0] == "leaf": return F(0)
    L, R = low_side(X, s, t[1][0], value(t[1])), high_side(X, s, t[1][0], value(t[1]))
    return ((crit(c, y, L, R) if t[1][0] == j else F(0)) + imp_var(crit, X, c, y, j, t[2], L)
            + imp_var(crit, X, c, y, j, t[3], R))

def bag(c): return [i for i in range(len(c)) if c[i] > 0]
def forest_pred(Fo, x): return sum(predict(t, x) for t in Fo) / len(Fo)
def forest_w(C, Fo, X, x, i): return sum(leaf_w(C[t], Fo[t], X, x, i) for t in range(len(Fo))) / len(Fo)
def votes(Fo, x, k): return sum(1 for t in Fo if predict(t, x) == k)
def forest_prob(Fo, x, k): return sum(predict(t, x)[k] for t in Fo) / len(Fo)
def oob_trees(C, i): return [t for t in range(len(C)) if C[t][i] == 0]

def oob_pred(C, Fo, X, i):
    o = oob_trees(C, i)
    return sum(predict(Fo[t], X[i]) for t in o) / len(o) if o else None

def oob_votes(C, Fo, X, i, k): return sum(1 for t in oob_trees(C, i) if predict(Fo[t], X[i]) == k)

def oob_prob(C, Fo, X, i):
    o = oob_trees(C, i)
    if not o: return None
    return tuple(sum(predict(Fo[t], X[i])[k] for t in o) / len(o) for k in range(len(predict(Fo[0], X[i]))))

def oob_rows(C): return [i for i in range(len(C[0])) if oob_trees(C, i)]

def forest_imp(crit, C, Fo, X, y, j):
    return sum(imp_var(crit, X, C[t], y, j, Fo[t], bag(C[t])) for t in range(len(Fo))) / len(Fo)

def top(v):
    if v.count(max(v)) != 1: raise Tie()
    return v.index(max(v))

# ---- examples ---------------------------------------------------------------
def fr(rows): return [[F(a) for a in r] for r in rows]

EXR = dict(
    name="exR",
    doc=("8 rows, 2 predictors with tied values, one regression tree on all rows\n"
         "(`replace = FALSE, sample.fraction = 1`), `min.node.size = 2`."),
    X=fr([[1, 3], [2, 1], [2, 4], [3, 2], [4, 2], [5, 5], [5, 1], [6, 3]]),
    y=[F(a) for a in ["1", "3/2", "0", "4", "5", "9/2", "7", "6"]],
    C=[[1] * 8],
    P=dict(mn=2, mb=1, md=0),
    Xnew=fr([[0, 0], ["5/2", 3], [3, "3/2"], ["9/2", 6], [5, 3], [7, 1], ["3/2", "7/2"]]),
)

EXF = dict(
    name="exF",
    doc=("8 rows, 2 predictors, three regression trees with given bags (rows drawn up to\n"
         "three times, rows out of bag, row 5 in every bag), `min.node.size = 3`,\n"
         "`min.bucket = 2`, `max.depth = 2`."),
    X=EXR["X"], y=EXR["y"],
    C=[[2, 0, 1, 1, 0, 3, 1, 0], [0, 1, 1, 0, 2, 1, 0, 3], [1, 2, 0, 1, 1, 1, 2, 0]],
    P=dict(mn=3, mb=2, md=2),
    Xnew=EXR["Xnew"],
)

EXC = dict(
    name="exC",
    doc=("9 rows, 3 classes, 2 predictors, three trees with given bags (four rows in\n"
         "every bag), `min.node.size = 2`, `max.depth = 3`; grown as a classification forest\n"
         "and as a probability forest."),
    X=fr([[1, 2], [3, 3], [1, 1], [6, 4], [4, 3], [2, 5], [1, 5], [1, 4], [6, 1]]),
    y=[2, 2, 0, 1, 2, 2, 0, 2, 1], K=3,
    C=[[2, 0, 2, 1, 0, 2, 1, 1, 0], [1, 1, 1, 2, 2, 0, 0, 2, 0], [2, 1, 1, 1, 0, 2, 1, 1, 0]],
    P=dict(mn=2, mb=1, md=3),
    Xnew=fr([[0, 0], [2, 3], ["7/2", 4], [5, "3/2"], [7, 6], [3, 1]]),
)

EXT = dict(
    name="exT",
    doc=("4 rows, 2 predictors that order the rows in the same way: the two root splits\n"
         "tie exactly, and both trees are trees the engine may grow."),
    X=fr([[1, 10], [2, 20], [3, 40], [4, 80]]),
    y=[F(0), F(0), F(1), F(1)],
    C=[[1, 1, 1, 1]],
    P=dict(mn=1, mb=1, md=0),
)

EXX = dict(
    name="exX",
    doc=("4 rows in an exclusive-or pattern: every split of the root has criterion 0, and\n"
         "the engine still splits (a split need not improve the criterion), on either\n"
         "predictor; the children then separate the responses exactly."),
    X=fr([[0, 0], [0, 1], [1, 0], [1, 1]]),
    y=[F(0), F(1), F(1), F(0)],
    C=[[1, 1, 1, 1]],
    P=dict(mn=1, mb=1, md=0),
)

# ---- output helpers ---------------------------------------------------------
def q(x):
    x = F(x)
    s = str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"
    return f"({s})" if x < 0 else s

def lvec(v, f=q): return "![" + ", ".join(f(a) for a in v) + "]"
def lmat(m, f=q): return "![" + ", ".join(lvec(r, f) for r in m) + "]"
def lopt(v, f=q): return "none" if v is None else "some " + (f(v) if f(v)[0] in "(!" or "/" not in f(v) else "(" + f(v) + ")")

def ltree(t, leaf, ind="  "):
    if t[0] == "leaf": return f"{ind}(.leaf ({leaf(t[1])}))"
    j, lo, hi = t[1]
    return (f"{ind}(.node ⟨{j}, {q(lo)}, {q(hi)}⟩\n" + ltree(t[2], leaf, ind + "  ") + "\n"
            + ltree(t[3], leaf, ind + "  ") + ")")

def rq(x):
    x = F(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"

def rvec(v, f=rq): return "c(" + ", ".join("NA" if a is None else f(a) for a in v) + ")"
def rmat(m, f=rq):
    return (f"matrix(c({', '.join(f(a) for r in m for a in r)}), nrow = {len(m)}, "
            f"ncol = {len(m[0])}, byrow = TRUE)")

def rtree(t, leaf):
    if t[0] == "leaf": return f"list(leaf = {leaf(t[1])})"
    j, lo, hi = t[1]
    return (f"list(var = {j + 1}L, lo = {rq(lo)}, hi = {rq(hi)}, value = {rq(value(t[1]))}, "
            f"left = {rtree(t[2], leaf)}, right = {rtree(t[3], leaf)})")

def rparams(P):
    return f"list(min.node.size = {P['mn']}L, min.bucket = {P['mb']}L, max.depth = {P['md']}L)"

LEAN, R = [], []

def common(ex, ytype, yfmt):
    nm, n, p, T = ex["name"], len(ex["X"]), len(ex["X"][0]), len(ex["C"])
    P = ex["P"]
    LEAN.append(f"/-! ### Example `{nm}` -/\n")
    LEAN.append(f"def {nm}.X : Fin {n} → Fin {p} → ℚ := {lmat(ex['X'])}")
    LEAN.append(f"def {nm}.y : Fin {n} → {ytype} := {lvec(ex['y'], yfmt)}")
    LEAN.append(f"def {nm}.c : Fin {T} → Fin {n} → ℕ := {lmat(ex['C'], str)}")
    LEAN.append(f"def {nm}.P : Params := ⟨{P['mn']}, {P['mb']}, {P['md']}⟩")
    if "Xnew" in ex:
        LEAN.append(f"def {nm}.Xnew : Fin {len(ex['Xnew'])} → Fin {p} → ℚ := {lmat(ex['Xnew'])}")
    LEAN.append("")
    return nm, n, p, T

def thm(name, stmt):
    LEAN.append(f"theorem {name} :\n    {stmt} := by\n  decide +kernel\n")

def regression(ex):
    nm, n, p, T = common(ex, "ℚ", q)
    X, y, C, P, Xn = ex["X"], ex["y"], ex["C"], ex["P"], ex["Xnew"]
    Fo = [grow(reg_crit, reg_leaf, X, C[t], y, P) for t in range(T)]
    for t in range(T):
        LEAN.append(f"/-- Tree {t} of `{nm}`. -/")
        LEAN.append(f"def {nm}.tree{t} : Cart.Tree (Split (Fin {p}) ℚ) ℚ :=\n{ltree(Fo[t], q)}\n")
    LEAN.append(f"def {nm}.F : Fin {T} → Cart.Tree (Split (Fin {p}) ℚ) ℚ := "
                + lvec([f"{nm}.tree{t}" for t in range(T)], str) + "\n")
    task = f"(regTask ({nm}.c t) {nm}.y)"
    thm(f"{nm}.isTree",
        f"∀ t, IsTree {task} {nm}.X ({nm}.c t) {nm}.P (fun _ => Finset.univ) ({nm}.F t)")
    crits = [crit_list(reg_crit, X, C[t], y, Fo[t], bag(C[t])) for t in range(T)]
    for t in range(T):
        thm(f"{nm}.crits{t}",
            f"critList (regTask ({nm}.c {t}) {nm}.y) {nm}.X {nm}.tree{t} (bag ({nm}.c {t})) =\n"
            f"      [{', '.join(q(v) for v in crits[t])}]")
    tp = [[predict(Fo[t], x) for x in Xn] for t in range(T)]
    thm(f"{nm}.treePred_eq",
        f"(fun t q => ({nm}.F t).predict dec ({nm}.Xnew q)) =\n      {lmat(tp)}")
    fp = [forest_pred(Fo, x) for x in Xn]
    thm(f"{nm}.pred_eq", f"(fun q => forestPred {nm}.F ({nm}.Xnew q)) =\n      {lvec(fp)}")
    W = [[forest_w(C, Fo, X, x, i) for i in range(n)] for x in Xn]
    assert all(sum(r) == 1 for r in W)
    assert all(sum(W[k][i] * y[i] for i in range(n)) == fp[k] for k in range(len(Xn)))
    thm(f"{nm}.weights_eq",
        f"(fun q i => forestW {nm}.c {nm}.F {nm}.X ({nm}.Xnew q) i) =\n      {lmat(W)}")
    oob = [oob_pred(C, Fo, X, i) for i in range(n)]
    rows_ = oob_rows(C)
    mse = sum((oob[i] - y[i]) ** 2 for i in rows_) / len(rows_) if rows_ else None
    if rows_:
        thm(f"{nm}.oob_eq",
            f"(fun i => oobPred {nm}.c {nm}.F {nm}.X i) =\n      {lvec(oob, lopt)}")
        thm(f"{nm}.oobMSE_eq", f"oobMSE {nm}.c {nm}.F {nm}.X {nm}.y = {q(mse)}")
    imp = [forest_imp(reg_crit, C, Fo, X, y, j) for j in range(p)]
    thm(f"{nm}.imp_eq",
        f"(fun j => forestImp (fun t => regTask ({nm}.c t) {nm}.y) {nm}.c {nm}.F {nm}.X j) =\n"
        f"      {lvec(imp)}")
    R.append(f"""  {nm} = list(
    X = {rmat(X)},
    y = {rvec(y)},
    inbag = list({', '.join(rvec(c, str) for c in C)}),
    P = {rparams(P)},
    trees = list({(',' + chr(10) + '      ').join(rtree(t, rq) for t in Fo)}),
    crits = list({', '.join(rvec(v) for v in crits)}),
    Xnew = {rmat(Xn)},
    tree_pred = {rmat(tp)},
    pred = {rvec(fp)},
    weights = {rmat(W)},
    oob = {rvec(oob) if rows_ else 'NULL'},
    oob_error = {rq(mse) if rows_ else 'NA'},
    importance = {rvec(imp)}
  )""")

def classification(ex):
    K = ex["K"]
    nm, n, p, T = common(ex, f"Fin {K}", str)
    X, y, C, P, Xn = ex["X"], ex["y"], ex["C"], ex["P"], ex["Xnew"]
    crit = gini_crit(K)
    Fc = [grow(crit, cls_leaf(K), X, C[t], y, P) for t in range(T)]
    Fp = [grow(crit, prob_leaf(K), X, C[t], y, P) for t in range(T)]
    for t in range(T):
        LEAN.append(f"/-- Classification tree {t} of `{nm}`. -/")
        LEAN.append(f"def {nm}.cls{t} : Cart.Tree (Split (Fin {p}) ℚ) (Fin {K}) :=\n{ltree(Fc[t], str)}\n")
        LEAN.append(f"/-- Probability tree {t} of `{nm}`: the same splits. -/")
        LEAN.append(f"def {nm}.prob{t} : Cart.Tree (Split (Fin {p}) ℚ) (Fin {K} → ℚ) :=\n{ltree(Fp[t], lvec)}\n")
    LEAN.append(f"def {nm}.Fc : Fin {T} → Cart.Tree (Split (Fin {p}) ℚ) (Fin {K}) := "
                + lvec([f"{nm}.cls{t}" for t in range(T)], str))
    LEAN.append(f"def {nm}.Fp : Fin {T} → Cart.Tree (Split (Fin {p}) ℚ) (Fin {K} → ℚ) := "
                + lvec([f"{nm}.prob{t}" for t in range(T)], str) + "\n")
    thm(f"{nm}.isTree_cls",
        f"∀ t, IsTree (clsTask (α := ℚ) ({nm}.c t) {nm}.y) {nm}.X ({nm}.c t) {nm}.P\n"
        f"      (fun _ => Finset.univ) ({nm}.Fc t)")
    thm(f"{nm}.isTree_prob",
        f"∀ t, IsTree (probTask ({nm}.c t) {nm}.y) {nm}.X ({nm}.c t) {nm}.P\n"
        f"      (fun _ => Finset.univ) ({nm}.Fp t)")
    crits = [crit_list(crit, X, C[t], y, Fc[t], bag(C[t])) for t in range(T)]
    for t in range(T):
        thm(f"{nm}.crits{t}",
            f"critList (clsTask (α := ℚ) ({nm}.c {t}) {nm}.y) {nm}.X {nm}.cls{t} (bag ({nm}.c {t})) =\n"
            f"      [{', '.join(q(v) for v in crits[t])}]")
    V = [[votes(Fc, x, k) for k in range(K)] for x in Xn]
    cls = [top(v) for v in V]
    thm(f"{nm}.votes_eq", f"(fun q k => votes {nm}.Fc ({nm}.Xnew q) k) =\n      {lmat(V, str)}")
    Pr = [[forest_prob(Fp, x, k) for k in range(K)] for x in Xn]
    assert all(sum(r) == 1 for r in Pr)
    pcls = [top(list(r)) for r in Pr]
    thm(f"{nm}.prob_eq", f"(fun q k => forestProb {nm}.Fp ({nm}.Xnew q) k) =\n      {lmat(Pr)}")
    OV = [[oob_votes(C, Fc, X, i, k) for k in range(K)] for i in range(n)]
    rows_ = oob_rows(C)
    ocls = [top(OV[i]) if i in rows_ else None for i in range(n)]
    thm(f"{nm}.oobVotes_eq", f"(fun i k => oobVotes {nm}.c {nm}.Fc {nm}.X i k) =\n      {lmat(OV, str)}")
    mis = F(sum(1 for i in rows_ if ocls[i] != y[i]), len(rows_))
    LEAN.append(f"/-- The out-of-bag classes of `{nm}` (the unique top class of the out-of-bag votes;\n"
                f"0 for a row without an out-of-bag tree, which the error does not count). -/")
    LEAN.append(f"def {nm}.oobClass : Fin {n} → Fin {K} := {lvec([0 if v is None else v for v in ocls], str)}\n")
    thm(f"{nm}.oobClass_top",
        f"∀ i ∈ oobRows {nm}.c, ∀ k, IsTop (oobVotes {nm}.c {nm}.Fc {nm}.X i) k ↔ k = {nm}.oobClass i")
    thm(f"{nm}.oobMis_eq", f"(oobMis {nm}.c {nm}.oobClass {nm}.y : ℚ) = {q(mis)}")
    OP = [oob_prob(C, Fp, X, i) for i in range(n)]
    opcls = [top(list(OP[i])) if i in rows_ else None for i in range(n)]
    thm(f"{nm}.oobProb_eq",
        f"(fun i => oobProb {nm}.c {nm}.Fp {nm}.X i) =\n      "
        + lvec(OP, lambda v: "none" if v is None else "some " + lvec(v)))
    perr = sum((1 - OP[i][y[i]]) ** 2 for i in rows_) / len(rows_)
    thm(f"{nm}.oobProbErr_eq", f"oobProbErr {nm}.c {nm}.Fp {nm}.X {nm}.y = {q(perr)}")
    imp = [forest_imp(crit, C, Fc, X, y, j) for j in range(p)]
    thm(f"{nm}.imp_eq",
        f"(fun j => forestImp (fun t => clsTask (α := ℚ) ({nm}.c t) {nm}.y) {nm}.c {nm}.Fc {nm}.X j) =\n"
        f"      {lvec(imp)}")
    r1 = lambda k: str(k + 1) + "L"
    rna = lambda v: "NA" if v is None else str(v + 1) + "L"
    R.append(f"""  {nm} = list(
    X = {rmat(X)},
    y = {rvec(y, r1)},
    K = {K}L,
    inbag = list({', '.join(rvec(c, str) for c in C)}),
    P = {rparams(P)},
    trees_cls = list({(',' + chr(10) + '      ').join(rtree(t, r1) for t in Fc)}),
    trees_prob = list({(',' + chr(10) + '      ').join(rtree(t, rvec) for t in Fp)}),
    crits = list({', '.join(rvec(v) for v in crits)}),
    Xnew = {rmat(Xn)},
    votes = {rmat(V, str)},
    class = {rvec(cls, r1)},
    prob = {rmat(Pr)},
    prob_class = {rvec(pcls, r1)},
    oob_votes = {rmat(OV, str)},
    oob_class = c({', '.join(rna(v) for v in ocls)}),
    oob_error = {rq(mis)},
    oob_prob = {rmat([[None] * K if v is None else list(v) for v in OP], lambda a: 'NA' if a is None else rq(a))},
    oob_prob_class = c({', '.join(rna(v) for v in opcls)}),
    oob_prob_error = {rq(perr)},
    importance = {rvec(imp)}
  )""")

def tie(ex):
    nm, n, p, T = common(ex, "ℚ", q)
    X, y, C, P = ex["X"], ex["y"], ex["C"], ex["P"]
    ts = grow_all(reg_crit, reg_leaf, X, C[0], y, P, 0, bag(C[0]))
    assert len(ts) == 2
    for a, t in enumerate(ts):
        LEAN.append(f"def {nm}.tree{'AB'[a]} : Cart.Tree (Split (Fin {p}) ℚ) ℚ :=\n{ltree(t, q)}\n")
    task = f"(regTask ({nm}.c 0) {nm}.y)"
    thm(f"{nm}.isTree_both",
        f"IsTree {task} {nm}.X ({nm}.c 0) {nm}.P (fun _ => Finset.univ) {nm}.treeA ∧\n"
        f"    IsTree {task} {nm}.X ({nm}.c 0) {nm}.P (fun _ => Finset.univ) {nm}.treeB")
    cr = [crit_list(reg_crit, X, C[0], y, t, bag(C[0])) for t in ts]
    assert cr[0] == cr[1]
    thm(f"{nm}.crit_tie",
        f"critList {task} {nm}.X {nm}.treeA (bag ({nm}.c 0)) = [{', '.join(q(v) for v in cr[0])}] ∧\n"
        f"    critList {task} {nm}.X {nm}.treeB (bag ({nm}.c 0)) = [{', '.join(q(v) for v in cr[1])}]")
    R.append(f"""  {nm} = list(
    X = {rmat(X)},
    y = {rvec(y)},
    inbag = list({', '.join(rvec(c, str) for c in C)}),
    P = {rparams(P)},
    trees = list({(',' + chr(10) + '      ').join(rtree(t, rq) for t in ts)}),
    crit = {rq(cr[0][0])}
  )""")

HEADER = '''import RR.Frf.Forest

/-!
# Worked forests with exact answers

Small data sets on the rationals. In every example the bags are given and
every predictor is a candidate at every node (`mtry = p`), so the trees are
determined up to ties.

%s

For each example this file proves that the stated trees are trees the engine
may grow (`*.isTree*`: every stop rule, every split locally optimal, every
leaf value), and from them the criteria of the splits (`*.crits*`), the
predictions at new points, the forest weights, the out-of-bag predictions and
errors and the impurity importance, all from the definitions.

Rows, predictors, classes and trees are numbered from 0 here. The same
numbers are in `tests/testthat/data/lean-frf-golden.R`, and the package tests
require `frf()` to reproduce them. The file is generated by
`dev/lean/core/golden/frf.py`; do not edit it by hand.
-/

namespace RR.Frf

open RR.Cart

'''

def main():
    regression(EXR)
    regression(EXF)
    classification(EXC)
    tie(EXT)
    tie(EXX)
    docs = "\n".join(f"* `{e['name']}`: " + e["doc"].replace("\n", "\n  ") for e in (EXR, EXF, EXC, EXT, EXX))
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "..", "RR", "Frf", "Golden.lean"), "w") as f:
        f.write(HEADER % docs + "\n".join(LEAN) + "\nend RR.Frf\n")
    root = os.path.join(here, "..", "..", "..", "..")
    with open(os.path.join(root, "tests", "testthat", "data", "lean-frf-golden.R"), "w") as f:
        f.write("# Generated by dev/lean/core/golden/frf.py; do not edit by hand.\n"
                "# Exact answers proved in dev/lean/core/RR/Frf/Golden.lean.\n"
                "# Predictors, classes and trees are numbered from 1 here.\n"
                "lean_frf_golden <- list(\n" + ",\n".join(R) + "\n)\n")

if __name__ == "__main__":
    main()
