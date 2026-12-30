"""Worked classification-tree examples with exact rational answers.

Writes RR/Cart/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-cart-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/cart.py

The functions below are a transcription of the Lean definitions in
RR/Cart/Grow.lean, RR/Cart/Prune.lean and RR/Cart/Fit.lean; Lean checks every
tree and table they produce (`decide +kernel`).
"""
from fractions import Fraction as F
import os

# ---- the specification (same names as in the Lean) --------------------------
def cnt(y, s, K): return [sum(1 for i in s if y[i] == k) for k in range(K)]
def sq_cnt(y, s, K): return sum(c * c for c in cnt(y, s, K))
def risk(y, s, K): return len(s) - max(cnt(y, s, K))
def label(y, s, K):
    c = cnt(y, s, K)
    return c.index(max(c))
def score(y, C, D, K): return F(sq_cnt(y, C, K), len(C)) + F(sq_cnt(y, D, K), len(D))
def improve_at(y, s, C, K): return score(y, C, s - C, K) - F(sq_cnt(y, s, K), len(s))
def idx_sum(y, s): return sum(y[i] + 1 for i in s)
def thresholds(X, s, j): return sorted(set(X[i][j] for i in s))

def num_cands(X, s):
    out = []
    for j in range(len(X[0])):
        th = thresholds(X, s, j)
        for v, w in zip(th, th[1:]):
            out.append(((j, (v + w) / 2), frozenset(i for i in s if X[i][j] <= v)))
    return out

def first_max(f, l):
    best = None
    for b in l:
        if best is None or f(b) > f(best):
            best = b
    return best

def admissible(X, s, P):
    return [c for c in num_cands(X, s)
            if P["minbucket"] <= len(c[1]) and P["minbucket"] <= len(s - c[1])]

# a tree is ("leaf", rows) or ("node", (var, cut), candLeft, rows, left, right)
def grow(X, y, K, P, alpha, d, s):
    if d == 0:
        return ("leaf", s)
    r = risk(y, s, K)
    if len(s) < P["minsplit"] or len(s) < 2 * P["minbucket"] or r == 0 or r <= alpha:
        return ("leaf", s)
    c = first_max(lambda c: score(y, c[1], s - c[1], K), admissible(X, s, P))
    if c is None:
        return ("leaf", s)
    C, D = c[1], s - c[1]
    if improve_at(y, s, C, K) <= 0:
        return ("leaf", s)
    cl = idx_sum(y, C) * len(D) < idx_sum(y, D) * len(C)
    L, R = (C, D) if cl else (D, C)
    return ("node", c[0], cl, s, grow(X, y, K, P, alpha, d - 1, L), grow(X, y, K, P, alpha, d - 1, R))

def root_rows(t): return t[1] if t[0] == "leaf" else t[3]
def num_leaves(t): return 1 if t[0] == "leaf" else num_leaves(t[4]) + num_leaves(t[5])
def tree_risk(y, K, t):
    return risk(y, t[1], K) if t[0] == "leaf" else tree_risk(y, K, t[4]) + tree_risk(y, K, t[5])
def tree_cost(y, K, a, t): return tree_risk(y, K, t) + a * num_leaves(t)

def code_sub(y, K, a, t):
    """Tree.codeSub: the pruned tree and (risk, subRisk, nsplit, cplx)."""
    if t[0] == "leaf":
        r = F(risk(y, t[1], K))
        return t, (r, r, 0, F(0))
    own = F(risk(y, t[3], K))
    kl, sl = code_sub(y, K, a, t[4])
    kr, sr = code_sub(y, K, a, t[5])
    r, ns, done = [sl[1], sr[1]], [sl[2], sr[2]], [sl[2] == 0, sr[2] == 0]
    ownc, cc = [sl[0], sr[0]], [sl[3], sr[3]]
    tc = lambda: (own - r[0] - r[1]) / (ns[0] + ns[1] + 1)
    for i in (0, 1, 0, 1):
        if done[i] or not cc[i] < tc():
            continue
        r[i], ns[i], done[i] = ownc[i], 0, True
    if a < tc():
        return ("node", t[1], t[2], t[3], kl, kr), (own, r[0] + r[1], ns[0] + ns[1] + 1, tc())
    return ("leaf", t[3]), (own, own, 0, F(0))

def prune_opt(y, K, a, t):
    """Tree.prune: the textbook minimiser."""
    if t[0] == "leaf":
        return t
    l, r = prune_opt(y, K, a, t[4]), prune_opt(y, K, a, t[5])
    if risk(y, t[3], K) + a <= tree_cost(y, K, a, l) + tree_cost(y, K, a, r):
        return ("leaf", t[3])
    return ("node", t[1], t[2], t[3], l, r)

def alpha_of(y, K, n, cp): return cp * risk(y, frozenset(range(n)), K)
def grown(X, y, K, P, cp):
    n = len(X)
    return grow(X, y, K, P, alpha_of(y, K, n, cp), P["maxdepth"], frozenset(range(n)))
def fit(X, y, K, P, cp):
    return code_sub(y, K, alpha_of(y, K, len(X), cp), grown(X, y, K, P, cp))[0]

def predict_rows(t, x):
    while t[0] == "node":
        (j, cut), cl = t[1], t[2]
        t = t[4] if (x[j] < cut) == cl else t[5]
    return t[1]

def node_table(y, K, t):
    if t[0] == "leaf":
        return [(len(t[1]), risk(y, t[1], K), label(y, t[1], K), None)]
    return ([(len(t[3]), risk(y, t[3], K), label(y, t[3], K), improve_at(y, t[3], root_rows(t[4]), K))]
            + node_table(y, K, t[4]) + node_table(y, K, t[5]))

def frame(y, K, t, node=1):
    """Rows of fit$frame in depth-first order."""
    s = root_rows(t)
    row = dict(node=node, n=len(s), loss=risk(y, s, K), yval=label(y, s, K), counts=cnt(y, s, K),
               rows=s, var=None, cut=None, lowleft=None, improve=None)
    if t[0] == "leaf":
        return [row]
    row.update(var=t[1][0], cut=t[1][1], lowleft=t[2], improve=improve_at(y, s, root_rows(t[4]), K))
    return [row] + frame(y, K, t[4], 2 * node) + frame(y, K, t[5], 2 * node + 1)

# ---- the examples -----------------------------------------------------------
fr = lambda rows: [[F(v) for v in r] for r in rows]
# exA: two classes, 12 rows (two pairs of identical rows, one pair with
# different classes), second predictor in halves. At the root three splits
# have the same score: x1 at 1/2, x1 at 11/2 and x2 at 1/2; the first wins.
A_rows = [[3, 4], [5, 3], [5, 6], [3, 3], [5, 6], [4, 3], [1, 2], [0, 0], [1, 3], [1, 2], [5, 3], [6, 5]]
A_rows = [[F(a), F(b, 2)] for a, b in A_rows]
# exB: three classes, 16 rows, three predictors with many tied values;
# minsplit 5, minbucket 2, maxdepth 3 (which stops the growth).
B_rows = [[2, 4, 3], [0, 0, 3], [4, 0, 0], [0, 2, 3], [4, 1, 0], [3, 1, 2], [1, 3, 0], [0, 1, 2],
          [4, 0, 2], [3, 3, 4], [1, 2, 0], [4, 2, 0], [3, 0, 2], [2, 2, 2], [3, 0, 0], [1, 4, 1]]
# exC: the code's pruning is not the textbook minimiser at cp = 3/16.
C_rows = [[3, 5], [5, 4], [5, 3], [2, 4], [0, 1], [1, 2], [5, 5], [0, 2]]
EX = [
    dict(name="exA", K=2, X=A_rows, y=[1, 1, 1, 1, 1, 0, 1, 0, 1, 0, 1, 0],
         P=dict(minsplit=2, minbucket=1, maxdepth=30), cps=[F(0), F(1, 8), F(1, 4), F(1)],
         Xnew=fr([[0, 0], [1, 1], [F(1, 2), 2], [F(9, 2), F(3, 2)], [7, 3], [-1, 5]])),
    dict(name="exB", K=3, X=fr(B_rows), y=[1, 2, 1, 0, 1, 0, 0, 1, 1, 1, 2, 2, 1, 2, 2, 0],
         P=dict(minsplit=5, minbucket=2, maxdepth=3), cps=[F(0), F(1, 8), F(1, 4)],
         Xnew=fr([[0, 0, 0], [4, 4, 4], [2, F(5, 2), 1], [F(3, 2), 1, 3], [5, -1, 2], [1, 3, 0]])),
    dict(name="exC", K=2, X=fr(C_rows), y=[0, 1, 0, 1, 1, 1, 1, 0],
         P=dict(minsplit=2, minbucket=1, maxdepth=30), cps=[F(0), F(3, 16)],
         Xnew=fr([[0, 0], [5, 5], [F(5, 2), 3], [1, F(3, 2)]])),
]

def solve(e):
    X, y, K, P = e["X"], e["y"], e["K"], e["P"]
    e["n"], e["p"] = len(X), len(X[0])
    e["fits"] = []
    for cp in e["cps"]:
        t = fit(X, y, K, P, cp)
        fr_ = frame(y, K, t)
        leaf_of = lambda s: next(k for k, r in enumerate(fr_) if r["var"] is None and r["rows"] == s)
        pr = [predict_rows(t, x) for x in e["Xnew"]]
        e["fits"].append(dict(
            cp=cp, tree=t, grown=grown(X, y, K, P, cp), frame=fr_, table=node_table(y, K, t),
            where=[leaf_of(predict_rows(t, x)) for x in X],
            pred_rows=pr, pred_node=[leaf_of(s) for s in pr],
            pred_class=[label(y, s, K) for s in pr],
            pred_prob=[[F(c, len(s)) for c in cnt(y, s, K)] for s in pr]))
        # the properties Lean proves in general
        assert all(i in predict_rows(t, X[i]) for i in range(len(X)))
        assert sum(label(y, predict_rows(t, X[i]), K) != y[i] for i in range(len(X))) == tree_risk(y, K, t)
    # a tie at the root of the unpruned tree: the chosen split and the later
    # candidates with the same score
    s = frozenset(range(len(X)))
    cands = admissible(X, s, P)
    c = first_max(lambda c: score(y, c[1], s - c[1], K), cands)
    e["root_cands"] = cands
    e["root_choice"] = cands.index(c)
    e["root_ties"] = [k for k, d in enumerate(cands)
                      if score(y, d[1], s - d[1], K) == score(y, c[1], s - c[1], K)]
    return e

EX = [solve(e) for e in EX]
assert len(EX[0]["root_ties"]) == 3 and EX[0]["root_choice"] == EX[0]["root_ties"][0]
assert [num_leaves(f["tree"]) for f in EX[0]["fits"]] == [5, 3, 1, 1]
assert [num_leaves(f["tree"]) for f in EX[1]["fits"]] == [5, 2, 1]
# exC: at cp = 3/16 the code returns the root alone, textbook pruning the
# whole grown tree, which costs strictly less
eC = EX[2]
aC = alpha_of(eC["y"], 2, eC["n"], F(3, 16))
gC = eC["fits"][1]["grown"]
eC["opt"] = prune_opt(eC["y"], 2, aC, gC)
assert eC["fits"][1]["tree"][0] == "leaf" and eC["opt"] == gC == eC["fits"][0]["tree"]
assert tree_cost(eC["y"], 2, aC, eC["opt"]) < tree_cost(eC["y"], 2, aC, eC["fits"][1]["tree"])

# ---- Lean -------------------------------------------------------------------
q = lambda v: f"{v.numerator}/{v.denominator}" if v.denominator != 1 else f"{v.numerator}"
ql = lambda v: f"({q(v)})" if v < 0 else q(v)
qp = lambda v: f"({q(v)})" if v < 0 or v.denominator != 1 else q(v)
vec = lambda xs: "![" + ", ".join(ql(v) for v in xs) + "]"
mat = lambda M: "![" + ", ".join(vec(r) for r in M) + "]"
ivec = lambda xs: "![" + ", ".join(str(v) for v in xs) + "]"
fset = lambda s: "{" + ", ".join(str(i) for i in sorted(s)) + "}" if s else "∅"
bl = lambda b: "true" if b else "false"

def lean_tree(t, ind):
    pad = " " * ind
    if t[0] == "leaf":
        return f"{pad}(.leaf {fset(t[1])})"
    (j, cut), cl, s = t[1], t[2], t[3]
    return (f"{pad}(.node ⟨({j}, {ql(cut)}), {bl(cl)}, {fset(s)}⟩\n"
            + lean_tree(t[4], ind + 2) + "\n" + lean_tree(t[5], ind + 2) + ")")

def lean_table(tb):
    row = lambda r: f"({r[0]}, {r[1]}, some {r[2]}, {'none' if r[3] is None else 'some (' + q(r[3]) + ')'})"
    return "[" + ",\n    ".join(row(r) for r in tb) + "]"

HEADER = r"""import RR.Cart.Fit

/-!
# Worked classification trees with exact answers

Three small data sets on the rationals, with numeric predictors:

* `exA`: 12 rows, two classes, two predictors, `minsplit = 2`,
  `minbucket = 1`; two pairs of identical rows, one of them with different
  classes. Three candidate splits of the root have the same score and the
  first in the code's order is chosen (`exA.root_tie`).
* `exB`: 16 rows, three classes, three predictors with many tied values,
  `minsplit = 5`, `minbucket = 2`, `maxdepth = 3`.
* `exC`: 8 rows, two classes. At `cp = 3/16` the tree `cart()` returns is the
  root alone, while the minimiser of the cost complexity is the whole grown
  tree, which costs strictly less (`exC.code_not_optimal`). `rpart` returns
  the root alone as well.

For each data set and several values of `cp` this file proves that the tree
of the definitions (`fit`: grown by `growWith` on `numCands`, pruned by
`Tree.codePrune`) is the stated one: split variables, cut points, which side
is the left child and the rows of every node (`*.fit_cp*`); that its node
table (rows, rows misclassified, predicted class, Gini improvement) is as
stated (`*.table_cp*`); and that the leaves, classes and class probabilities
predicted for a few new points are as stated (`*.pred_cp*`).

Rows, predictors and classes are numbered from 0 here. The same numbers are
in `tests/testthat/data/lean-cart-golden.R`, and the package tests require
`cart()` to reproduce them. The file is generated by
`dev/lean/core/golden/cart.py`; do not edit it by hand.
-/

namespace RR.Cart

"""

def lean_example(e):
    nm, n, p, K, P = e["name"], e["n"], e["p"], e["K"], e["P"]
    T = len(e["Xnew"])
    tt = f"RowTree (Fin {p} × ℚ) (Fin {n})"
    L = [f"/-! ### Example `{nm}` -/\n"]
    L.append(f"def {nm}.X : Fin {n} → Fin {p} → ℚ := {mat(e['X'])}")
    L.append(f"def {nm}.y : Fin {n} → Fin {K} := {ivec(e['y'])}")
    L.append(f"def {nm}.P : Params := ⟨{P['minsplit']}, {P['minbucket']}, {P['maxdepth']}⟩")
    L.append(f"def {nm}.Xnew : Fin {T} → Fin {p} → ℚ := {mat(e['Xnew'])}\n")
    for k, f in enumerate(e["fits"]):
        cp = qp(f["cp"])
        L.append(f"/-- The fitted tree at `cp = {q(f['cp'])}`. -/")
        L.append(f"def {nm}.tree{k} : {tt} :=\n{lean_tree(f['tree'], 2)}\n")
        L.append(f"theorem {nm}.fit_cp{k} : fit {nm}.X {nm}.y {nm}.P {cp} = {nm}.tree{k} := by\n"
                 f"  decide +kernel\n")
        L.append(f"theorem {nm}.table_cp{k} :\n    nodeTable {nm}.y {nm}.tree{k} =\n"
                 f"    {lean_table(f['table'])} := by\n  decide +kernel\n")
        rows = "![" + ", ".join(fset(s) for s in f["pred_rows"]) + "]"
        cls = "![" + ", ".join(f"some {c}" for c in f["pred_class"]) + "]"
        L.append(f"theorem {nm}.pred_cp{k} :\n"
                 f"    (fun t => predictRows {nm}.tree{k} ({nm}.Xnew t)) = {rows} ∧\n"
                 f"    (fun t => predictClass {nm}.y {nm}.tree{k} ({nm}.Xnew t)) = {cls} ∧\n"
                 f"    (fun t => predictProb {nm}.y {nm}.tree{k} ({nm}.Xnew t)) =\n"
                 f"      {mat(f['pred_prob'])} := by\n  decide +kernel\n")
    ties = e["root_ties"]
    if len(ties) > 1:
        c = e["root_cands"]
        lab = lambda k: f"(({c[k][0][0]}, {ql(c[k][0][1])}), {fset(c[k][1])})"
        full = fset(range(n))
        L.append(f"/-- Ties at the root: the candidates number {', '.join(str(k) for k in ties)} of the list (counted\n"
                 f"from 0) have the same score, and the first of them is the split chosen. -/")
        stm = [f"(numCands {nm}.X {full})[{k}]? = some {lab(k)}" for k in ties]
        stm += [f"score {nm}.y {fset(c[k][1])} ({full} \\ {fset(c[k][1])}) =\n"
                f"      score {nm}.y {fset(c[ties[0]][1])} ({full} \\ {fset(c[ties[0]][1])})" for k in ties[1:]]
        stm.append(f"chosen (numCands {nm}.X) {nm}.y {nm}.P {full} = some {lab(ties[0])}")
        L.append(f"theorem {nm}.root_tie :\n    " + " ∧\n    ".join(stm) + " := by\n  decide +kernel\n")
    if "opt" in e:
        k = 1
        cp = qp(e["fits"][k]["cp"])
        a = f"(alphaOf {nm}.y {cp})"
        L.append(f"""/-- **The code's pruning is not the textbook minimiser.** At `cp = {q(e['fits'][k]['cp'])}` the
grown tree is the tree of `cp = 0`; textbook cost-complexity pruning keeps all
of it, the code returns the root alone, and the root alone costs strictly
more. -/
theorem {nm}.code_not_optimal :
    grown {nm}.X {nm}.y {nm}.P {cp} = {nm}.tree0 ∧
    pruneOpt {nm}.y {a} {nm}.tree0 = {nm}.tree0 ∧
    pruneRows {nm}.y {a} {nm}.tree0 = {nm}.tree{k} ∧
    treeCost {nm}.y {a} {nm}.tree0 = {q(tree_cost(e['y'], K, alpha_of(e['y'], K, n, e['fits'][k]['cp']), e['opt']))} ∧
    treeCost {nm}.y {a} {nm}.tree{k} = {q(tree_cost(e['y'], K, alpha_of(e['y'], K, n, e['fits'][k]['cp']), e['fits'][k]['tree']))} := by
  decide +kernel
""")
    return "\n".join(L)

here = os.path.dirname(os.path.abspath(__file__))
core = os.path.dirname(here)
os.makedirs(os.path.join(core, "RR", "Cart"), exist_ok=True)
with open(os.path.join(core, "RR", "Cart", "Golden.lean"), "w") as f:
    f.write(HEADER + "\n".join(lean_example(e) for e in EX) + "\nend RR.Cart\n")

# ---- R ----------------------------------------------------------------------
rv = lambda xs: "c(" + ", ".join(q(v) for v in xs) + ")"
ri = lambda xs: "c(" + ", ".join(str(v) + "L" for v in xs) + ")"
rm = lambda M: f"matrix({rv([v for r in M for v in r])}, {len(M)}, {len(M[0])}, byrow = TRUE)"
rmi = lambda M: f"matrix({ri([v for r in M for v in r])}, {len(M)}, {len(M[0])}, byrow = TRUE)"
na = lambda v, f: "NA" if v is None else f(v)
nar = lambda v, f: "NA_real_" if v is None else f(v)
R = ["# Generated by dev/lean/core/golden/cart.py; the same trees are proved in",
     "# dev/lean/core/RR/Cart/Golden.lean. Do not edit by hand.",
     "# Rows, predictors, classes and frame rows are 1-based here (0-based in the",
     "# Lean). `var` is 0 for a leaf; `lowleft` says whether the rows below the cut",
     "# form the left child.", "list("]
for k, e in enumerate(EX):
    P = e["P"]
    R.append(f"  {e['name']} = list(")
    R.append(f"    x = {rm(e['X'])},")
    R.append(f"    y = {ri([v + 1 for v in e['y']])},")
    R.append(f"    K = {e['K']}L, minsplit = {P['minsplit']}L, minbucket = {P['minbucket']}L, "
             f"maxdepth = {P['maxdepth']}L,")
    R.append(f"    newx = {rm(e['Xnew'])},")
    R.append(f"    root_ties = {ri([t + 1 for t in e['root_ties']])},")
    if "opt" in e:
        R.append(f"    textbook_leaves_at_cp2 = {num_leaves(e['opt'])}L,")
    R.append("    fits = list(")
    for m, f in enumerate(e["fits"]):
        fr_ = f["frame"]
        R.append("      list(")
        R.append(f"        cp = {q(f['cp'])},")
        R.append(f"        node = {ri([r['node'] for r in fr_])},")
        R.append(f"        var = {ri([0 if r['var'] is None else r['var'] + 1 for r in fr_])},")
        R.append(f"        n = {ri([r['n'] for r in fr_])},")
        R.append(f"        loss = {ri([r['loss'] for r in fr_])},")
        R.append(f"        yval = {ri([r['yval'] + 1 for r in fr_])},")
        R.append(f"        cut = c({', '.join(nar(r['cut'], q) for r in fr_)}),")
        R.append(f"        lowleft = c({', '.join(na(r['lowleft'], lambda b: 'TRUE' if b else 'FALSE') for r in fr_)}),")
        R.append(f"        improve = c({', '.join(nar(r['improve'], q) for r in fr_)}),")
        R.append(f"        counts = {rmi([r['counts'] for r in fr_])},")
        R.append(f"        where = {ri([w + 1 for w in f['where']])},")
        R.append(f"        pred_node = {ri([w + 1 for w in f['pred_node']])},")
        R.append(f"        pred_class = {ri([c + 1 for c in f['pred_class']])},")
        R.append(f"        pred_prob = {rm(f['pred_prob'])}")
        R.append("      )" + ("," if m + 1 < len(e["fits"]) else ""))
    R.append("    )")
    R.append("  )" + ("," if k + 1 < len(EX) else ""))
R.append(")")
root = os.path.dirname(os.path.dirname(os.path.dirname(core)))
os.makedirs(os.path.join(root, "tests", "testthat", "data"), exist_ok=True)
with open(os.path.join(root, "tests", "testthat", "data", "lean-cart-golden.R"), "w") as f:
    f.write("\n".join(R) + "\n")
