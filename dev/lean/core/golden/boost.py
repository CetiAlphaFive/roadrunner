"""Worked boosted-trees examples with exact rational answers.

Writes RR/Boost/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-boost-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/boost.py

The examples use the settings under which boosted_trees() draws nothing:
bootstrap_type = "No", random_strength = 0, rsm = 1, boosting_type = "Plain",
and for the categorical example has_time = TRUE, max_ctr_complexity = 1 and
model_size_reg = 0. The functions below are a transcription of the Lean
definitions in RR/Boost/*.lean; Lean checks every table they produce
(`decide +kernel`). Each example is also checked here to have no tie between
candidates that the code could break differently in floating point.
"""
from fractions import Fraction as F
from math import floor
import os

# ---- the specification (same names as in the Lean) --------------------------
def div(a, b): return F(0) if b == 0 else F(a) / b          # Lean: x / 0 = 0
def leaf_sum(lf, f, l): return sum((f[i] for i in range(len(f)) if lf[i] == l), F(0))
def step(lam, lf, w, g, l):
    return div(leaf_sum(lf, [a * b for a, b in zip(w, g)], l), leaf_sum(lf, w, l) + lam)
def num(lam, lf, w, g): return sum(w[i] * g[i] * step(lam, lf, w, g, lf[i]) for i in range(len(w)))
def den(lam, lf, w, g): return sum(w[i] * step(lam, lf, w, g, lf[i]) ** 2 for i in range(len(w)))
def cos_key(lam, lf, w, g): return div(num(lam, lf, w, g) ** 2, den(lam, lf, w, g))
def key(cosine, lam, lf, w, g): return cos_key(lam, lf, w, g) if cosine else num(lam, lf, w, g)
def newton(lam, lf, w, g, h, l):
    return div(leaf_sum(lf, [a * b for a, b in zip(w, g)], l),
               leaf_sum(lf, [a * b for a, b in zip(w, h)], l) + lam)
def divides(lf, w, t):
    n = len(w)
    return any(lf[i] == lf[j] and not t[i] and t[j] and w[i] > 0 and w[j] > 0
               for i in range(n) for j in range(n))
def first_best(keyf, validf, cands):
    best = None
    for c in cands:
        if validf(c) and (best is None or keyf(best) < keyf(c)): best = c
    return best
def leaf_no(bits): return sum(int(b) << k for k, b in enumerate(bits))
def bits_of(test, ss, x): return tuple(test(s, x) for s in ss)

class Tie(Exception): pass

def choose_split(c, test, cands, w, g, pre, log=None, family=None):
    n = len(w)
    skey = lambda s: key(c["cosine"], c["lam"], [bits_of(test, pre + [s], i) for i in range(n)], w, g)
    sdiv = lambda s: divides([bits_of(test, pre, i) for i in range(n)], w, [test(s, i) for i in range(n)])
    b = first_best(skey, sdiv, cands)
    if b is not None:
        # no tie that floating point could break the other way
        kb = skey(b)
        for s in cands:
            if s != b and sdiv(s) and skey(s) == kb:
                if family is None or family(s) != family(b): raise Tie()
        if log is not None: log.append([skey(s) if sdiv(s) else None for s in cands])
    return b
def grow_splits(c, test, cands, w, g, d, pre, log=None, family=None):
    for _ in range(d):
        s = choose_split(c, test, cands, w, g, pre, log, family)
        if s is None: break
        pre = pre + [s]
    return pre
def leaf_vals(c, test, w, g, h, ss):
    lf = [leaf_no(bits_of(test, ss, i)) for i in range(len(w))]
    return [c["eta"] * newton(c["lam"], lf, w, g, h, l) for l in range(2 ** len(ss))]
def grow_tree(c, test, cands, w, g, h, log=None, family=None):
    ss = grow_splits(c, test, cands, w, g, c["depth"], [], log, family)
    return (ss, leaf_vals(c, test, w, g, h, ss))
def tree_eval(test, t, x):
    l = leaf_no(bits_of(test, t[0], x))
    return t[1][l] if l < len(t[1]) else F(0)
def boost(c, test, cands, w, y, grad, hess, m, Fv, log=None, family=None):
    out = []
    for _ in range(m):
        n = len(w)
        t = grow_tree(c, test, cands, w, [grad(Fv[i], y[i]) for i in range(n)],
                      [hess(Fv[i], y[i]) for i in range(n)], log, family)
        if not t[0]: break
        out.append(t)
        Fv = [Fv[i] + tree_eval(test, t, i) for i in range(n)]
    return out
def predict(test, bias, trees, x): return bias + sum((tree_eval(test, t, x) for t in trees), F(0))
def lam_of(l2, w): return l2 * sum(w) / len(w)
def sq_grad(Fv, y): return y - Fv
def sq_hess(Fv, y): return F(1)

# numeric splits ('n', j, k): x[j] above border k; a missing value fails
def mids(v): return [(a + b) / 2 for a, b in zip(v, v[1:])]
def above(bd, s, x): return x[s[1]] is not None and bd[s[1]][s[2]] < x[s[1]]
def num_cands(bd): return [("n", j, k) for j in range(len(bd)) for k in range(len(bd[j]))]

# target statistics
def ts(prior, c1, ct): return (F(c1) + prior) / (ct + 1)
def cnt_before(pos, cat, i): return sum(1 for j in range(len(cat)) if pos[j] < pos[i] and cat[j] == cat[i])
def cls_before(pos, cat, cls, i):
    return sum(1 for j in range(len(cat)) if pos[j] < pos[i] and cat[j] == cat[i] and cls[j])
def ord_ts(prior, pos, cat, cls, i): return ts(prior, cls_before(pos, cat, cls, i), cnt_before(pos, cat, i))
def tot(cat, c): return sum(1 for a in cat if a == c)
def cnt1(cat, cls, c): return sum(1 for a, b in zip(cat, cls) if a == c and b)
def full_ts(prior, cat, cls, c): return ts(prior, cnt1(cat, cls, c), tot(cat, c))
def max_tot(cat): return max(tot(cat, a) for a in cat)
def counter(cat, c): return F(tot(cat, c), max_tot(cat) + 1)
def ctr_bin(nb, s): return floor(s * nb)
PRIOR = [F(0), F(1, 2), F(1), F(0)]
def train_stat(pos, cat, cls, kind, i):
    return counter(cat, cat[i]) if kind == 3 else ord_ts(PRIOR[kind], pos, cat, cls, i)
def new_stat(cat, cls, kind, c):
    return counter(cat, c) if kind == 3 else full_ts(PRIOR[kind], cat, cls, c)
def ctr_cands(nb): return [("c", kind, k) for kind in range(4) for k in range(nb)]

# ---- the examples -----------------------------------------------------------
def Q(s): return [F(a) for a in s.split()]
def col(X, j): return [r[j] for r in X]

def numeric_example(name, X, y, w, l2, eta, depth, cosine, m, Xnew, loss="RMSE", doc=""):
    n, p = len(X), len(X[0])
    vals = [sorted(set(col(X, j))) for j in range(p)]
    bd = [mids(v) for v in vals]
    c = {"eta": eta, "lam": lam_of(l2, w), "depth": depth, "cosine": cosine}
    cands = num_cands(bd)
    test = lambda s, i: above(bd, s, X[i])
    if loss == "RMSE":
        bias = sum(a * b for a, b in zip(w, y)) / sum(w)
        grad, hess = sq_grad, sq_hess
    else:                       # the first tree only: p = 1/2 at F = 0
        bias = F(0)
        grad, hess = (lambda Fv, yy: yy - F(1, 2)), (lambda Fv, yy: F(1, 4))
        assert m == 1
    log = []
    trees = boost(c, test, cands, w, y, grad, hess, m, [bias] * n, log)
    fitted = [[predict(test, bias, trees[:k], i) for i in range(n)] for k in range(len(trees) + 1)]
    tnew = lambda s, x: above(bd, s, x)
    staged = [[predict(tnew, bias, trees[:k], x) for x in Xnew] for k in range(len(trees) + 1)]
    loss_path = [sum(w[i] * (y[i] - f[i]) ** 2 for i in range(n)) for f in fitted]
    return dict(name=name, kind="num", X=X, y=y, w=w, l2=l2, c=c, m=m, Xnew=Xnew, loss=loss, doc=doc,
                vals=vals, bd=bd, bias=bias, trees=trees, fitted=fitted, staged=staged,
                loss_path=loss_path, rootkeys=log[0], cands=cands)

EXA = numeric_example(
    "exA",
    [Q(r) for r in ["1 3", "2 1", "2 4", "3 2", "4 2", "5 5", "5 1", "6 3"]],
    Q("1 3/2 0 4 5 9/2 7 6"), [F(1)] * 8, F(1), F(1, 2), 2, True, 3,
    [[F(0), F(0)], [F(5, 2), F(3)], [F(3), F(3, 2)], [F(9, 2), F(6)], [None, F(3)], [F(7), None],
     [F(3, 2), F(7, 2)]],
    doc="8 rows, 2 numeric predictors with tied values, squared error, `score_function = \"Cosine\"`,\n"
        "  `depth = 2`, `learning_rate = 1/2`, `l2_leaf_reg = 1`, 3 trees; new rows with missing values.")
EXB = numeric_example(
    "exB",
    [Q(r) for r in ["0 2 1", "1 0 3", "1 3 0", "2 1 2", "3 3 1", "3 0 0", "4 2 3", "5 1 2", "5 3 3"]],
    Q("2 -1 1/2 3 0 5/2 4 -2 1"), Q("1 2 1 1/2 3 0 1 2 3/2"), F(2), F(3, 10), 2, False, 2,
    [[F(1, 2), F(1), F(1)], [F(4), F(5, 2), F(0)], [F(9, 2), None, F(5, 2)], [None, None, None]],
    doc="9 rows, 3 numeric predictors, weights (one of them 0), `score_function = \"L2\"`, `depth = 2`,\n"
        "  `learning_rate = 3/10`, `l2_leaf_reg = 2` (so `lam = 2 * mean weight`), 2 trees.")
EXL = numeric_example(
    "exL",
    [Q(r) for r in ["1 3", "2 1", "2 4", "3 2", "4 2", "5 5", "5 1", "6 3"]],
    Q("0 0 0 1 1 0 1 1"), [F(1)] * 8, F(1), F(1, 2), 2, True, 1,
    [[F(0), F(0)], [F(5, 2), F(3)], [F(9, 2), F(6)], [None, F(3)]], loss="Logloss",
    doc="the predictors of `exA` with a 0/1 response: the first tree of a `Logloss` fit, whose\n"
        "  gradients are `y - 1/2` and curvatures `1/4` because the model starts from 0.")
EXS = numeric_example(
    "exS",
    [Q(r) for r in ["0", "0", "1", "1", "1"]],
    Q("1 2 4 6 5"), [F(1)] * 5, F(1), F(1), 3, True, 2,
    [[F(0)], [F(1)], [F(1, 2)], [F(2)]],
    doc="5 rows, one predictor with two values, `depth = 3`: after the first level no candidate\n"
        "  divides a leaf, so every tree has depth 1.")

def cat_example():
    # 8 rows in time order: a numeric predictor and a categorical one with 3 levels
    x = Q("1 2 3 4 5 6 7 8")
    cat = [0, 1, 0, 2, 1, 0, 1, 0]
    y = Q("1 5 2 0 6 1 5 4")
    n = 8
    w = [F(1)] * n
    pos = list(range(n))
    s = sorted(y)
    med = (s[n // 2 - 1] + s[n // 2]) / 2
    cls = [a > med for a in y]
    nb = 15
    vals = sorted(set(x)); bd = [mids(vals)]
    c = {"eta": F(1, 2), "lam": lam_of(F(1), w), "depth": 2, "cosine": True}
    cands = num_cands(bd) + ctr_cands(nb)
    def test(sp, i):
        if sp[0] == "n": return above(bd, sp, [x[i]])
        return sp[2] < ctr_bin(nb, train_stat(pos, cat, cls, sp[1], i))
    def tnew(sp, r):
        if sp[0] == "n": return above(bd, sp, [r[0]])
        return sp[2] < ctr_bin(nb, new_stat(cat, cls, sp[1], r[1]))
    bias = sum(y) / n
    log = []
    trees = boost(c, test, cands, w, y, sq_grad, sq_hess, 1, [bias] * n, log, family=lambda sp: sp[0])
    assert any(sp[0] == "c" and sp[1] < 3 for sp in trees[0][0])
    Xnew = [[F(2), 0], [F(5), 1], [F(7), 2], [F(4), 9], [None, 1]]    # 9: a level not in the training data
    fitted = [predict(test, bias, trees, i) for i in range(n)]
    back = [predict(tnew, bias, trees, [x[i], cat[i]]) for i in range(n)]
    assert fitted != back
    # a second permutation, for the table of ordered statistics only
    pos2 = [3, 0, 6, 1, 7, 2, 5, 4]
    return dict(name="exC", kind="cat", x=x, cat=cat, y=y, w=w, pos=pos, med=med, cls=cls, nb=nb,
                vals=vals, bd=bd, c=c, bias=bias, trees=trees, Xnew=Xnew, fitted=fitted, back=back,
                pred=[predict(tnew, bias, trees, r) for r in Xnew],
                ord=[[train_stat(pos, cat, cls, k, i) for i in range(n)] for k in range(4)],
                ordbin=[[ctr_bin(nb, train_stat(pos, cat, cls, k, i)) for i in range(n)] for k in range(4)],
                full=[[new_stat(cat, cls, k, cc) for cc in [0, 1, 2, 9]] for k in range(4)],
                tot=[tot(cat, cc) for cc in range(3)], cnt1=[cnt1(cat, cls, cc) for cc in range(3)],
                maxtot=max_tot(cat), pos2=pos2,
                ord2=[[train_stat(pos2, cat, cls, k, i) for i in range(n)] for k in range(3)])
EXC = cat_example()

# ---- Lean output ------------------------------------------------------------
def lq(v):
    v = F(v)
    s = str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
    return f"({s})" if v < 0 else s
def lopt(v): return "none" if v is None else f"some ({lq(v)})"
def vec(v, f=lq): return "![" + ", ".join(f(a) for a in v) + "]"
def mat(m, f=lq): return "![" + ", ".join(vec(r, f) for r in m) + "]"
def lst(v, f=lq): return "[" + ", ".join(f(a) for a in v) + "]"
def lbool(b): return "true" if b else "false"
def lsplit(s): return f"⟨{s[1]}, {s[2]}⟩"
def ltree(t, f=lsplit): return f"⟨{lst(t[0], f)}, {lst(t[1])}⟩"
def lcfg(c): return f"⟨{lq(c['eta'])}, {lq(c['lam'])}, {c['depth']}, {lbool(c['cosine'])}⟩"

HEADER = '''import RR.Boost.Fit
import RR.Boost.Ctr
import RR.Boost.Logit

/-!
# Worked boosted-trees examples with exact answers

Small data sets on the rationals, under the settings in which `boosted_trees()`
draws nothing (`bootstrap_type = "No"`, `random_strength = 0`).

%s

For each example this file proves, from the definitions, the borders, the
trees (`*.boost_eq`: every split and every leaf value), the values on the
training rows after each tree, the predictions at new rows and, for squared
error, the training loss after each tree.

Rows, predictors, borders, levels and leaves are numbered from 0 here. The
same numbers are in `tests/testthat/data/lean-boost-golden.R`, and the package
tests require `boosted_trees()` to reproduce them. The file is generated by
`dev/lean/core/golden/boost.py`; do not edit it by hand.
-/

namespace RR.Boost

'''

def lean_num(e):
    nm, n, p, c = e["name"], len(e["X"]), len(e["X"][0]), e["c"]
    q, T = len(e["Xnew"]), len(e["trees"])
    o = []; A = o.append
    A(f"/-! ### Example `{nm}` -/\n")
    A(f"def {nm}.X : Fin {n} → Fin {p} → ℚ := {mat(e['X'])}")
    A(f"def {nm}.y : Fin {n} → ℚ := {vec(e['y'])}")
    A(f"def {nm}.w : Fin {n} → ℚ := {vec(e['w'])}")
    A(f"def {nm}.vals : Fin {p} → List ℚ := {vec(e['vals'], lst)}")
    A(f"def {nm}.bd : Fin {p} → List ℚ := {vec(e['bd'], lst)}")
    A(f"def {nm}.cfg : Cfg ℚ := {lcfg(c)}")
    A(f"def {nm}.bias : ℚ := {lq(e['bias'])}")
    A(f"def {nm}.Xnew : Fin {q} → Fin {p} → Option ℚ := {mat(e['Xnew'], lopt)}")
    A(f"\n/-- The split on a training row. -/")
    A(f"def {nm}.test (s : NumSplit {p}) (i : Fin {n}) : Bool := s.above {nm}.bd fun j => some ({nm}.X i j)")
    A(f"def {nm}.cands : List (NumSplit {p}) := numCands fun j => ({nm}.bd j).length")
    A(f"def {nm}.trees : List (OTree (NumSplit {p}) ℚ) :=\n  [" + ",\n   ".join(ltree(t) for t in e["trees"]) + "]")
    A(f"\n/-- The borders are the midpoints of the distinct values. -/")
    A(f"theorem {nm}.borders : ∀ j, IsMidBorders (fun i => {nm}.X i j) ({nm}.vals j) ({nm}.bd j) := by\n  decide +kernel")
    A(f"\n/-- The penalty is `l2_leaf_reg = {lq(e['l2'])}` times the mean weight. -/")
    A(f"theorem {nm}.lam_eq : {nm}.cfg.lam = lamOf {lq(e['l2'])} {nm}.w := by\n  decide +kernel")
    if e["loss"] == "RMSE":
        A(f"\ntheorem {nm}.bias_eq : {nm}.bias = (∑ i, {nm}.w i * {nm}.y i) / ∑ i, {nm}.w i := by\n  decide +kernel")
        A(f"\n/-- **The fit**: the trees of `iterations = {e['m']}`. -/")
        A(f"theorem {nm}.boost_eq :\n    boost {nm}.cfg {nm}.test {nm}.cands {nm}.w {nm}.y sqGrad sqHess {e['m']} (fun _ => {nm}.bias)\n      = {nm}.trees := by\n  decide +kernel")
    else:
        A(f"\n/-- **The first tree** of the `Logloss` fit: at the starting value 0 the gradient is\n`y - 1/2` and the curvature `1/4` (`logGrad_zero`, `logHess_zero`). -/")
        A(f"theorem {nm}.boost_eq :\n    boost {nm}.cfg {nm}.test {nm}.cands {nm}.w {nm}.y (fun _ y => y - 1 / 2) (fun _ _ => 1 / 4) 1\n      (fun _ => {nm}.bias) = {nm}.trees := by\n  decide +kernel")
    A(f"\n/-- The scores of the candidates at the root of the first tree, in the order of\n`{nm}.cands` (`none`: the candidate divides no leaf). -/")
    g = "(fun i => " + ("sqGrad " + nm + ".bias (" + nm + ".y i)" if e["loss"] == "RMSE" else nm + ".y i - 1 / 2") + ")"
    A(f"theorem {nm}.rootKeys :\n    {nm}.cands.map (fun s => if sdiv {nm}.test {nm}.w [] s then some (skey {nm}.cfg {nm}.test {nm}.w {g} [] s) else none)\n      = {lst(e['rootkeys'], lopt)} := by\n  decide +kernel")
    A(f"\n/-- The model on the training rows after 0, 1, ... trees. -/")
    A(f"theorem {nm}.fitted :\n    (fun (k : Fin {T + 1}) i => predict {nm}.test {nm}.bias ({nm}.trees.take k) i)\n      = {mat(e['fitted'])} := by\n  decide +kernel")
    A(f"\n/-- The model at the new rows after 0, 1, ... trees (`predict(ntree_end = k)`). -/")
    A(f"theorem {nm}.staged :\n    (fun (k : Fin {T + 1}) q => predict (fun s x => s.above {nm}.bd x) {nm}.bias ({nm}.trees.take k) ({nm}.Xnew q))\n      = {mat(e['staged'])} := by\n  decide +kernel")
    if e["loss"] == "RMSE":
        A(f"\n/-- The weighted squared error of the training rows after 0, 1, ... trees. -/")
        A(f"theorem {nm}.loss :\n    (fun (k : Fin {T + 1}) => ∑ i, {nm}.w i * ({nm}.y i - predict {nm}.test {nm}.bias ({nm}.trees.take k) i) ^ 2)\n      = {vec(e['loss_path'])} := by\n  decide +kernel")
    return "\n".join(o) + "\n"

def lcsplit(s):
    return f".inl ⟨{s[1]}, {s[2]}⟩" if s[0] == "n" else f".inr ⟨{s[1]}, {s[2]}⟩"

def lean_cat(e):
    nm, n = e["name"], len(e["y"])
    o = []; A = o.append
    A(f"/-! ### Example `{nm}` -/\n")
    A(f"def {nm}.x : Fin {n} → ℚ := {vec(e['x'])}")
    A(f"def {nm}.cat : Fin {n} → ℕ := {vec(e['cat'], str)}")
    A(f"def {nm}.y : Fin {n} → ℚ := {vec(e['y'])}")
    A(f"def {nm}.w : Fin {n} → ℚ := fun _ => 1")
    A(f"def {nm}.med : ℚ := {lq(e['med'])}")
    A(f"/-- The class of a row: above the median of the response. -/")
    A(f"def {nm}.cls : Fin {n} → Bool := upperCls {nm}.med {nm}.y")
    A(f"/-- `has_time = TRUE`: the rows in their own order. -/")
    A(f"def {nm}.pos : Fin {n} → ℕ := fun i => i")
    A(f"/-- Another permutation (the place of each row), for `{nm}.ord2`. -/")
    A(f"def {nm}.pos2 : Fin {n} → ℕ := {vec(e['pos2'], str)}")
    A(f"def {nm}.bd : Fin 1 → List ℚ := {vec(e['bd'], lst)}")
    A(f"def {nm}.cfg : Cfg ℚ := {lcfg(e['c'])}")
    A(f"def {nm}.bias : ℚ := {lq(e['bias'])}")
    A(f"\n/-- A split: on the numeric predictor, or on a statistic of the categorical one. -/")
    A(f"abbrev {nm}.S := NumSplit 1 ⊕ CtrSplit")
    A(f"/-- The splits on a training row: the statistics are the ordered ones. -/")
    A(f"def {nm}.test : {nm}.S → Fin {n} → Bool\n  | .inl s, i => s.above {nm}.bd fun _ => some ({nm}.x i)\n  | .inr s, i => s.onTrain (K := ℚ) {e['nb']} {nm}.pos {nm}.cat {nm}.cls i")
    A(f"/-- The splits on a new row `(x, level)`: the statistics are over all training rows. -/")
    A(f"def {nm}.testNew : {nm}.S → Option ℚ × ℕ → Bool\n  | .inl s, r => s.above {nm}.bd fun _ => r.1\n  | .inr s, r => s.onNew (K := ℚ) {e['nb']} {nm}.cat {nm}.cls r.2")
    A(f"/-- The candidates: the numeric predictor's borders, then the statistics. -/")
    A(f"def {nm}.cands : List {nm}.S :=\n  (numCands fun j => ({nm}.bd j).length).map .inl ++ (ctrCands {e['nb']}).map .inr")
    A(f"def {nm}.trees : List (OTree {nm}.S ℚ) :=\n  [" + ",\n   ".join(ltree(t, lcsplit) for t in e["trees"]) + "]")
    A(f"def {nm}.Xnew : Fin {len(e['Xnew'])} → Option ℚ × ℕ := " + vec(e["Xnew"], lambda r: f"({lopt(r[0])}, {r[1]})"))
    A(f"\ntheorem {nm}.cls_eq : {nm}.cls = {vec(e['cls'], lbool)} := by\n  decide +kernel")
    A(f"\n/-- **The ordered statistics of the training rows** (rows in their own order): priors\n0, 1/2, 1, then the counter. -/")
    A(f"theorem {nm}.ord :\n    (fun kind i => trainStat (K := ℚ) {nm}.pos {nm}.cat {nm}.cls kind i)\n      = {mat(e['ord'])} := by\n  decide +kernel")
    A(f"\n/-- Their bins (`floor(15 s)`). -/")
    A(f"theorem {nm}.ordBin :\n    (fun kind i => ctrBin {e['nb']} (trainStat (K := ℚ) {nm}.pos {nm}.cat {nm}.cls kind i))\n      = {mat(e['ordbin'], str)} := by\n  decide +kernel")
    A(f"\n/-- The ordered target statistics under the permutation `{nm}.pos2`. -/")
    A(f"theorem {nm}.ord2 :\n    (fun (kind : Fin 3) i => ordTS (ctrPrior (Fin.castSucc kind) : ℚ) {nm}.pos2 {nm}.cat {nm}.cls i)\n      = {mat(e['ord2'])} := by\n  decide +kernel")
    A(f"\n/-- **The statistics at prediction** for levels 0, 1, 2 and a level that was not in the\ntraining data. -/")
    A(f"theorem {nm}.full :\n    (fun kind (c : Fin 4) => newStat (K := ℚ) {nm}.cat {nm}.cls kind (![0, 1, 2, 9] c))\n      = {mat(e['full'])} := by\n  decide +kernel")
    A(f"\n/-- The tables the model keeps: rows and upper-class rows of each level, the largest count. -/")
    A(f"theorem {nm}.tables :\n    (fun c : Fin 3 => tot {nm}.cat (c : ℕ)) = {vec(e['tot'], str)} ∧\n      (fun c : Fin 3 => cnt1 {nm}.cat {nm}.cls (c : ℕ)) = {vec(e['cnt1'], str)} ∧\n      maxTot {nm}.cat = {e['maxtot']} := by\n  decide +kernel")
    A(f"\n/-- **The fit**: one tree, grown on the ordered statistics. -/")
    A(f"theorem {nm}.boost_eq :\n    boost {nm}.cfg {nm}.test {nm}.cands {nm}.w {nm}.y sqGrad sqHess 1 (fun _ => {nm}.bias)\n      = {nm}.trees := by\n  decide +kernel")
    A(f"\n/-- The model on the training rows as the fit sees them (ordered statistics). -/")
    A(f"theorem {nm}.fitted :\n    (fun i => predict {nm}.test {nm}.bias {nm}.trees i) = {vec(e['fitted'])} := by\n  decide +kernel")
    A(f"\n/-- **The predictions for the training rows** (statistics over all rows): not the values\nthe fit saw. -/")
    A(f"theorem {nm}.back :\n    (fun i => predict {nm}.testNew {nm}.bias {nm}.trees (some ({nm}.x i), {nm}.cat i)) = {vec(e['back'])} := by\n  decide +kernel")
    A(f"\n/-- The predictions at new rows (an unseen level, a missing number). -/")
    A(f"theorem {nm}.pred :\n    (fun q => predict {nm}.testNew {nm}.bias {nm}.trees ({nm}.Xnew q)) = {vec(e['pred'])} := by\n  decide +kernel")
    return "\n".join(o) + "\n"

# ---- R output ---------------------------------------------------------------
def rq(v):
    if v is None: return "NA"
    if isinstance(v, bool): return "TRUE" if v else "FALSE"
    v = F(v)
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
def rc(v, f=rq): return "c(" + ", ".join(f(a) for a in v) + ")"
def rmat(m, f=rq): return f"matrix({rc([a for r in m for a in r], f)}, nrow = {len(m)}, byrow = TRUE)"
def rtrees(trees, fs):
    return "list(" + ",\n      ".join(
        f"list(splits = {rmat([fs(s) for s in t[0]], str)}, leaf = {rc(t[1])})" for t in trees) + ")"
def r_num(e):
    c = e["c"]
    o = []
    o.append(f"    X = {rmat(e['X'])}, y = {rc(e['y'])}, w = {rc(e['w'])},")
    o.append(f"    loss = \"{e['loss']}\", iterations = {e['m']}L, depth = {c['depth']}L, learning_rate = {rq(c['eta'])},")
    o.append(f"    l2_leaf_reg = {rq(e['l2'])}, lam = {rq(c['lam'])}, score_function = \"{'Cosine' if c['cosine'] else 'L2'}\",")
    o.append(f"    borders = list({', '.join(rc(b) for b in e['bd'])}), bias = {rq(e['bias'])},")
    o.append("    # splits: type (0 numeric), predictor, kind, border, as fit$model$splits (0-based)")
    o.append(f"    trees = {rtrees(e['trees'], lambda s: [0, s[1], 0, s[2]])},")
    o.append(f"    root_keys = {rc(e['rootkeys'])},")
    o.append(f"    fitted = {rmat(e['fitted'])},")
    o.append(f"    Xnew = {rmat(e['Xnew'])},")
    o.append(f"    staged = {rmat(e['staged'])},")
    o.append(f"    loss_path = {rc(e['loss_path'])}")
    return f"  {e['name']} = list(\n" + "\n".join(o) + "\n  )"
def r_cat(e):
    c = e["c"]
    o = []
    o.append(f"    x = {rc(e['x'])}, cat = {rc(e['cat'], str)}, y = {rc(e['y'])},")
    o.append(f"    depth = {c['depth']}L, learning_rate = {rq(c['eta'])}, l2_leaf_reg = 1, med = {rq(e['med'])}, cls = {rc(e['cls'])},")
    o.append(f"    borders = list({', '.join(rc(b) for b in e['bd'])}), bias = {rq(e['bias'])},")
    o.append("    # splits: type (0 numeric, 2 statistic), predictor or projection, kind, border")
    o.append(f"    trees = {rtrees(e['trees'], lambda s: [0, s[1], 0, s[2]] if s[0] == 'n' else [2, 0, s[1], s[2]])},")
    o.append(f"    ord = {rmat(e['ord'])},")
    o.append(f"    ord_bin = {rmat(e['ordbin'], str)},")
    o.append(f"    pos2 = {rc(e['pos2'], str)}, ord2 = {rmat(e['ord2'])},")
    o.append(f"    full = {rmat(e['full'])},")
    o.append(f"    tot = {rc(e['tot'], str)}, cnt1 = {rc(e['cnt1'], str)}, maxtot = {e['maxtot']},")
    o.append(f"    fitted = {rc(e['fitted'])}, back = {rc(e['back'])},")
    o.append(f"    xnew = {rc([r[0] for r in e['Xnew']])}, catnew = {rc([r[1] for r in e['Xnew']], str)}, pred = {rc(e['pred'])}")
    return f"  {e['name']} = list(\n" + "\n".join(o) + "\n  )"

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    nums = [EXA, EXB, EXL, EXS]
    docs = "\n".join(f"* `{e['name']}`: {e['doc']}" for e in nums)
    docs += ("\n* `exC`: 8 rows in time order (`has_time = TRUE`), a numeric predictor and a categorical one\n"
             "  with 3 levels entering through its target statistics; one tree of depth 2. The values the\n"
             "  fit sees on the training rows (ordered statistics) differ from the predictions for the\n"
             "  same rows (statistics over all rows).")
    lean = HEADER % docs + "\n".join(lean_num(e) for e in nums) + "\n" + lean_cat(EXC) + "\nend RR.Boost\n"
    with open(os.path.join(here, "..", "RR", "Boost", "Golden.lean"), "w") as fh: fh.write(lean)
    R = ("# Generated by dev/lean/core/golden/boost.py; do not edit by hand.\n"
         "# Exact answers proved in dev/lean/core/RR/Boost/Golden.lean.\n"
         "# Predictors, borders, levels and leaves are numbered from 0, as in fit$model.\n"
         "lean_boost_golden <- list(\n" + ",\n".join([r_num(e) for e in nums] + [r_cat(EXC)]) + "\n)\n")
    with open(os.path.join(here, "..", "..", "..", "..", "tests", "testthat", "data",
                           "lean-boost-golden.R"), "w") as fh: fh.write(R)
    for e in nums + [EXC]:
        print(e["name"], [(t[0], [str(v) for v in t[1]]) for t in e["trees"]])

if __name__ == "__main__":
    main()
