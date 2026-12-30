"""Worked random-ferns examples with exact rational answers.

Writes RR/Ferns/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-ferns-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/ferns.py

ferns() is randomised; the specification takes the random draws (the tests of
each fern and its bootstrap bag) as inputs. Example exA uses the draws that
the package made for `seed = 23` (recorded below from
`.ferns_fit(..., keep_inbag = TRUE)`: `splits` and `inbag`), so the R tests
can require the fit itself to reproduce every number. Example exT uses
hand-chosen draws that give exact ties between classes.

The functions below are a transcription of the Lean definitions in
RR/Ferns/Basic.lean and RR/Ferns/Ensemble.lean; Lean checks every table they
produce (`decide +kernel`).
"""
from fractions import Fraction as F
import os

# ---- the specification (same names as in the Lean) --------------------------
# a row is (num, lev): lists over the columns, None = missing
# a test is ("thr", j, t) with t a Fraction or None, or ("sub", j, mask)
def eval_test(t, x):
    num, lev = x
    if t[0] == "thr":
        if t[2] is None or num[t[1]] is None: return False
        return num[t[1]] < t[2]
    c = lev[t[1]]
    return False if c is None else bool((t[2] >> (c - 1)) & 1)

def leaf_idx(tests, x): return sum(1 << d for d, t in enumerate(tests) if eval_test(t, x))
def cnt(lf, y, b, l, k): return sum(b[i] for i in range(len(y)) if lf[i] == l and y[i] == k)
def leaf_tot(lf, b, l): return sum(b[i] for i in range(len(b)) if lf[i] == l)
def cls_tot(y, b, k): return sum(b[i] for i in range(len(y)) if y[i] == k)
def bag_tot(b): return sum(b)
def smooth(C, c, t): return F(1 + c, t + C)
def ratio(C, c, t, m, n): return smooth(C, c, t) / smooth(C, m, n)
def mid_thr(a, b): return None if a is None or b is None else (a + b) / 2

def is_drawn(X, kind, t):
    n = len(X)
    k = kind[t[1]]
    col = [X[i][0][t[1]] for i in range(n)]
    obs = [v for v in col if v is not None]
    if t[0] == "thr":
        if k[0] == "real":
            return (any(t[2] == mid_thr(a, b) for a in obs for b in obs)
                    or (not obs and t[2] is None))
        if k[0] == "int":
            return (t[2] is not None and t[2] in obs) or (not obs and t[2] is None)
        return False
    if k[0] != "subset": return False
    L = k[1]
    return (1 <= t[2] < 2 ** (L - 1)) or (L < 2 and t[2] == 0)

def leaf_ratio(fern, X, y, C, l, k):
    lf = [leaf_idx(fern["tests"], x) for x in X]
    b = fern["bag"]
    return ratio(C, cnt(lf, y, b, l, k), leaf_tot(lf, b, l), cls_tot(y, b, k), bag_tot(b))

def ratio_at(fern, X, y, C, x, k): return leaf_ratio(fern, X, y, C, leaf_idx(fern["tests"], x), k)

def prod(v):
    out = F(1)
    for a in v: out *= a
    return out

def pred_ratio(E, X, y, C, x, k): return prod(ratio_at(f, X, y, C, x, k) for f in E)
def oob_set(E, i): return [f for f in E if f["bag"][i] == 0]
def oob_ratio(E, X, y, C, i, k): return prod(ratio_at(f, X, y, C, X[i], k) for f in oob_set(E, i))

def is_pred(s):                       # RR.Lda.IsPred: first largest
    return s.index(max(s))

# ---- examples ---------------------------------------------------------------
N = None
def fr(v): return [None if a is None else F(a) for a in v]

EXA = dict(
    name="exA", seed=23,
    doc=("10 rows, 3 classes, a real column, an integer column and a factor of 4 levels,\n"
         "each with a missing value; 4 ferns of depth 2 with the draws of `seed = 23`."),
    kind=[("real",), ("int",), ("subset", 4)],
    cols=[fr(["1/2", "5/4", N, 2, 2, -1, "7/2", "3/4", "5/4", 4]),
          fr([1, 3, 3, N, 0, 2, 2, 5, 1, 3]),
          [1, 2, 3, 1, N, 4, 2, 3, 4, 1]],
    y=[0, 1, 2, 0, 1, 2, 0, 1, 2, 0], C=3, D=2,
    ferns=[
        dict(tests=[("thr", 1, F(2)), ("thr", 0, F(7, 8))], bag=[3, 0, 0, 1, 0, 1, 1, 2, 1, 1]),
        dict(tests=[("sub", 2, 7), ("thr", 0, F(1, 2))], bag=[0, 2, 0, 1, 1, 3, 1, 0, 2, 0]),
        dict(tests=[("thr", 0, F(19, 8)), ("thr", 1, F(3))], bag=[0, 3, 1, 1, 1, 1, 2, 0, 0, 1]),
        dict(tests=[("sub", 2, 4), ("thr", 0, F(-1, 8))], bag=[0, 1, 3, 0, 1, 0, 2, 1, 2, 0]),
    ],
    newcols=[fr([0, "3/2", N, 3, "9/4", -2]), fr([2, N, 4, 0, 3, 1]), [4, 1, N, 3, 2, 2]],
)

EXT = dict(
    name="exT", seed=None,
    doc=("6 rows, 3 classes, one real column, 2 ferns of depth 1 with hand-chosen draws.\n"
         "Classes 0 and 1 are exchangeable, so they tie exactly and class 0 is predicted."),
    kind=[("real",)],
    cols=[fr([1, 1, 2, 2, 3, 3])],
    y=[0, 1, 0, 1, 2, 2], C=3, D=1,
    ferns=[
        dict(tests=[("thr", 0, F(5, 2))], bag=[1, 1, 1, 1, 1, 1]),
        dict(tests=[("thr", 0, F(3, 2))], bag=[2, 2, 0, 0, 1, 1]),
    ],
    newcols=[fr([1, 2, 3, "5/2", N, "3/2"])],
)

def rows(ex, cols):
    n = len(cols[0])
    out = []
    for i in range(n):
        num = [cols[j][i] if ex["kind"][j][0] != "subset" else None for j in range(len(cols))]
        lev = [cols[j][i] if ex["kind"][j][0] == "subset" else None for j in range(len(cols))]
        out.append((num, lev))
    return out

def solve(ex):
    X = rows(ex, ex["cols"]); NX = rows(ex, ex["newcols"])
    y, C, D, E = ex["y"], ex["C"], ex["D"], ex["ferns"]
    n, L = len(X), 2 ** D
    for f in E:
        assert bag_tot(f["bag"]) == n
        for t in f["tests"]: assert is_drawn(X, ex["kind"], t), t
    r = {}
    r["leaves"] = [[leaf_idx(f["tests"], x) for x in X] for f in E]
    r["counts"] = [[[cnt(r["leaves"][a], y, f["bag"], l, k) for k in range(C)] for l in range(L)]
                   for a, f in enumerate(E)]
    r["ratios"] = [[[leaf_ratio(f, X, y, C, l, k) for k in range(C)] for l in range(L)] for f in E]
    r["new_leaves"] = [[leaf_idx(f["tests"], x) for x in NX] for f in E]
    r["pred_ratio"] = [[pred_ratio(E, X, y, C, x, k) for k in range(C)] for x in NX]
    r["pred_class"] = [is_pred(s) for s in r["pred_ratio"]]
    r["oob_n"] = [len(oob_set(E, i)) for i in range(n)]
    r["oob_ratio"] = [[oob_ratio(E, X, y, C, i, k) for k in range(C)] for i in range(n)]
    r["oob_class"] = [is_pred(r["oob_ratio"][i]) if r["oob_n"][i] > 0 else None for i in range(n)]
    tested = [i for i in range(n) if r["oob_n"][i] > 0]
    r["oob_error"] = F(sum(1 for i in tested if r["oob_class"][i] != y[i]), len(tested))
    return r

# ---- Lean output ------------------------------------------------------------
def lq(v):
    if v is None: return "none"
    v = F(v)
    s = str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
    return f"({s})" if (v < 0 or v.denominator != 1) else s
def lopt(v, f=lq): return "none" if v is None else f"some {f(v)}"
def vec(v, f=str): return "![" + ", ".join(f(a) for a in v) + "]"
def mat(m, f=str): return "![" + ", ".join(vec(r, f) for r in m) + "]"
def ltest(t):
    if t[0] == "thr": return f".thr {t[1]} ({lopt(t[2])})"
    return f".sub {t[1]} {t[2]}"
def lkind(k): return "." + k[0] if k[0] != "subset" else f".subset {k[1]}"

def lean_example(ex, r):
    nm = ex["name"]; X = rows(ex, ex["cols"]); NX = rows(ex, ex["newcols"])
    n, m, p, C, D, K = len(X), len(NX), len(ex["cols"]), ex["C"], ex["D"], len(ex["ferns"])
    L = 2 ** D
    o = []
    A = o.append
    A(f"/-! ### Example `{nm}`\n\n{ex['doc']} -/\n")
    A(f"def {nm}.num : Fin {n} → Fin {p} → Option ℚ := {mat([x[0] for x in X], lopt)}")
    A(f"def {nm}.lev : Fin {n} → Fin {p} → Option ℕ := {mat([x[1] for x in X], lambda v: lopt(v, str))}")
    A(f"def {nm}.X (i : Fin {n}) : Row (Fin {p}) ℚ := ⟨{nm}.num i, {nm}.lev i⟩")
    A(f"def {nm}.y : Fin {n} → Fin {C} := {vec(ex['y'])}")
    A(f"def {nm}.kind : Fin {p} → Kind := {vec(ex['kind'], lkind)}")
    A(f"def {nm}.newNum : Fin {m} → Fin {p} → Option ℚ := {mat([x[0] for x in NX], lopt)}")
    A(f"def {nm}.newLev : Fin {m} → Fin {p} → Option ℕ := {mat([x[1] for x in NX], lambda v: lopt(v, str))}")
    A(f"def {nm}.newX (i : Fin {m}) : Row (Fin {p}) ℚ := ⟨{nm}.newNum i, {nm}.newLev i⟩")
    A(f"\n/-- The ferns: tests and bags. -/")
    fs = ",\n    ".join("⟨" + vec(f["tests"], ltest) + ", " + vec(f["bag"]) + "⟩" for f in ex["ferns"])
    A(f"def {nm}.E : Fin {K} → Fern {D} (Fin {p}) ℚ (Fin {n}) :=\n  ![{fs}]")
    A(f"\n/-- Every test is one the code can draw, and every bag has `n` draws. -/")
    A(f"theorem {nm}.drawn : ∀ f d, IsDrawn {nm}.X {nm}.kind (({nm}.E f).tests d) := by\n  decide +kernel")
    A(f"theorem {nm}.bag_size : ∀ f, bagTot ({nm}.E f).bag = {n} := by\n  decide +kernel")
    A(f"\n/-- The leaf of every training row in every fern. -/")
    A(f"def {nm}.leaves : Fin {K} → Fin {n} → ℕ := {mat(r['leaves'])}")
    A(f"theorem {nm}.leaves_eq : ∀ f i, ({nm}.E f).leafOf ({nm}.X i) = {nm}.leaves f i := by\n  decide +kernel")
    A(f"\n/-- Bag counts: fern, leaf, class (`fit$leaf_counts`). -/")
    A(f"def {nm}.counts : Fin {K} → Fin {L} → Fin {C} → ℕ :=\n  {mat(r['counts'], vec)}")
    A(f"theorem {nm}.counts_eq : ∀ f (l : Fin {L}) k,\n"
      f"    cnt (fun i => ({nm}.E f).leafOf ({nm}.X i)) {nm}.y ({nm}.E f).bag (l : ℕ) k = {nm}.counts f l k := by\n  decide +kernel")
    A(f"\n/-- Exact ratios: fern, leaf, class (`exp(fit$leaf_scores)`). -/")
    A(f"def {nm}.ratios : Fin {K} → Fin {L} → Fin {C} → ℚ :=\n  {mat(r['ratios'], lambda v: vec(v, lq))}")
    A(f"theorem {nm}.ratios_eq : ∀ f (l : Fin {L}) k,\n"
      f"    (({nm}.E f).leafRatio {nm}.X {nm}.y (l : ℕ) k : ℚ) = {nm}.ratios f l k := by\n  decide +kernel")
    A(f"\n/-- The leaf scores are the logarithms of these ratios. -/")
    A(f"theorem {nm}.scores_eq (f : Fin {K}) (l : Fin {L}) (k : Fin {C}) :\n"
      f"    ({nm}.E f).leafScore {nm}.X {nm}.y (l : ℕ) k = Real.log (({nm}.ratios f l k : ℚ) : ℝ) := by\n"
      f"  rw [Fern.leafScore_eq_log, {nm}.ratios_eq]")
    A(f"\n/-- New rows: product of the ratios over the ferns, and the predicted class. -/")
    A(f"def {nm}.predRatios : Fin {m} → Fin {C} → ℚ :=\n  {mat(r['pred_ratio'], lq)}")
    A(f"def {nm}.predClass : Fin {m} → Fin {C} := {vec(r['pred_class'])}")
    A(f"theorem {nm}.predRatios_eq : ∀ j k,\n"
      f"    (predRatio {nm}.E {nm}.X {nm}.y ({nm}.newX j) k : ℚ) = {nm}.predRatios j k := by\n  decide +kernel")
    A(f"theorem {nm}.predClass_ratio : ∀ j,\n"
      f"    RR.Lda.IsPred (predRatio (F := ℚ) {nm}.E {nm}.X {nm}.y ({nm}.newX j)) ({nm}.predClass j) := by\n  decide +kernel")
    A(f"/-- The class with the first largest mean score (`predict()`). -/")
    A(f"theorem {nm}.predClass_eq (j : Fin {m}) :\n"
      f"    RR.Lda.IsPred (predScore {nm}.E {nm}.X {nm}.y ({nm}.newX j)) ({nm}.predClass j) :=\n"
      f"  (isPred_predScore_iff _ _ _ _ _).mpr ({nm}.predClass_ratio j)")
    A(f"theorem {nm}.exp_predScore (j : Fin {m}) (k : Fin {C}) :\n"
      f"    Real.exp ({K} * predScore {nm}.E {nm}.X {nm}.y ({nm}.newX j) k) = (({nm}.predRatios j k : ℚ) : ℝ) := by\n"
      f"  rw [← {nm}.predRatios_eq, ← _root_.RR.Ferns.exp_predScore]; simp")
    A(f"\n/-- Out of bag: number of ferns, product of their ratios, class (`none`:\nnever out of bag), error. -/")
    A(f"def {nm}.oobCount : Fin {n} → ℕ := {vec(r['oob_n'])}")
    A(f"def {nm}.oobRatios : Fin {n} → Fin {C} → ℚ :=\n  {mat(r['oob_ratio'], lq)}")
    A(f"def {nm}.oobClass : Fin {n} → Option (Fin {C}) := {vec(r['oob_class'], lambda v: lopt(v, str))}")
    A(f"theorem {nm}.oobCount_eq : ∀ i, oobN {nm}.E i = {nm}.oobCount i := by\n  decide +kernel")
    A(f"theorem {nm}.oobRatios_eq : ∀ i k,\n"
      f"    (oobRatio {nm}.E {nm}.X {nm}.y i k : ℚ) = {nm}.oobRatios i k := by\n  decide +kernel")
    A(f"theorem {nm}.oobClass_ratio : ∀ i,\n"
      f"    ({nm}.oobClass i = none ∧ oobN {nm}.E i = 0) ∨\n"
      f"      ∃ g, {nm}.oobClass i = some g ∧ 0 < oobN {nm}.E i ∧\n"
      f"        RR.Lda.IsPred (oobRatio (F := ℚ) {nm}.E {nm}.X {nm}.y i) g := by\n  decide +kernel")
    A(f"/-- The out-of-bag classes (`fit$oob_class`). -/")
    A(f"theorem {nm}.oobClass_eq (i : Fin {n}) (g : Fin {C}) (h : {nm}.oobClass i = some g) :\n"
      f"    IsOobClass {nm}.E {nm}.X {nm}.y i g := by\n"
      f"  rcases {nm}.oobClass_ratio i with ⟨h0, _⟩ | ⟨g', hg', hpos, hp⟩\n"
      f"  · rw [h0] at h; cases h\n"
      f"  · rw [hg'] at h; cases h\n"
      f"    exact ⟨hpos, (isPred_oobScore_iff _ _ _ _ _).mpr hp⟩")
    A(f"theorem {nm}.oobError_eq : (oobError {nm}.oobClass {nm}.y : ℚ) = {lq(r['oob_error'])} := by\n  decide +kernel")
    return "\n".join(o) + "\n"

HEADER = '''import RR.Ferns.Ensemble

/-!
# Worked random-ferns examples with exact answers

* `exA`: 10 rows, 3 classes, a real column, an integer column and a factor of
  4 levels, each with a missing value; 4 ferns of depth 2. The tests and bags
  are the draws the package makes for `seed = 23`, so the package tests
  require the fit itself to reproduce the tables below. Row 6 is in every
  bag and has no out-of-bag prediction.
* `exT`: 6 rows, 3 classes, 2 ferns of depth 1 with hand-chosen draws. Classes
  0 and 1 are exchangeable: they tie exactly and class 0 is predicted.

For each example this file proves, from the definitions: that every test is
one the code can draw (`*.drawn`); the leaf of every training row
(`*.leaves_eq`); the bag counts (`*.counts_eq`) and exact ratios
(`*.ratios_eq`) of every leaf, whose logarithms are the leaf scores
(`*.scores_eq`); for new rows the product of the ratios and the predicted
class (`*.predRatios_eq`, `*.predClass_eq`); for training rows the number of
ferns they are out of bag for, the out-of-bag product, class and error
(`*.oobCount_eq`, `*.oobRatios_eq`, `*.oobClass_eq`, `*.oobError_eq`).

Rows, columns, ferns and classes are numbered from 0 here; level codes are
from 1. The same numbers are in `tests/testthat/data/lean-ferns-golden.R`.
The file is generated by `dev/lean/core/golden/ferns.py`; do not edit it by
hand.
-/

namespace RR.Ferns

'''

# ---- R output ---------------------------------------------------------------
def rq(v):
    if v is None: return "NA"
    v = F(v)
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
def ri(v): return "NA" if v is None else f"{v}L"
def rc(v, f=rq): return "c(" + ", ".join(f(a) for a in v) + ")"
def rcols(ex, cols):
    out = []
    for j, k in enumerate(ex["kind"]):
        if k[0] == "real": out.append(f'list(kind = "real", v = {rc(cols[j])})')
        elif k[0] == "int": out.append(f'list(kind = "int", v = {rc(cols[j], ri)})')
        else: out.append(f'list(kind = "factor", nlev = {k[1]}L, v = {rc(cols[j], ri)})')
    return "list(" + ",\n      ".join(out) + ")"

def r_example(ex, r):
    n, m, C, D, K = len(ex["y"]), len(ex["newcols"][0]), ex["C"], ex["D"], len(ex["ferns"])
    L = 2 ** D
    E = ex["ferns"]
    flat = lambda t: [a for f in t for l in f for a in l]
    o = []
    o.append(f"    seed = {'NULL' if ex['seed'] is None else ex['seed']}, C = {C}L, depth = {D}L, ferns = {K}L,")
    o.append(f"    cols = {rcols(ex, ex['cols'])},")
    o.append(f"    y = {rc([a + 1 for a in ex['y']], ri)},")
    o.append(f"    newcols = {rcols(ex, ex['newcols'])},")
    o.append(f"    var = matrix({rc([t[1] + 1 for f in E for t in f['tests']], ri)}, {D}, {K}),")
    o.append("    threshold = matrix(" + rc([t[2] if t[0] == 'thr' else None for f in E for t in f['tests']]) + f", {D}, {K}),")
    o.append("    subset = matrix(" + rc([t[2] if t[0] == 'sub' else 0 for f in E for t in f['tests']], ri) + f", {D}, {K}),")
    o.append("    inbag = matrix(" + rc([a for f in E for a in f['bag']], ri) + f", {n}, {K}),")
    o.append("    leaves = matrix(" + rc([a for f in r['leaves'] for a in f], ri) + f", {n}, {K}),")
    o.append("    counts = array(" + rc(flat(r['counts']), ri) + f", c({C}, {L}, {K})),")
    o.append("    ratios = array(" + rc(flat(r['ratios'])) + f", c({C}, {L}, {K})),")
    o.append("    new_leaves = matrix(" + rc([a for f in r['new_leaves'] for a in f], ri) + f", {m}, {K}),")
    o.append("    pred_ratio = matrix(" + rc([a for x in r['pred_ratio'] for a in x]) + f", {m}, {C}, byrow = TRUE),")
    o.append("    pred_class = " + rc([a + 1 for a in r['pred_class']], ri) + ",")
    o.append("    oob_n = " + rc(r['oob_n'], ri) + ",")
    o.append("    oob_ratio = matrix(" + rc([a for x in r['oob_ratio'] for a in x]) + f", {n}, {C}, byrow = TRUE),")
    o.append("    oob_class = " + rc([None if a is None else a + 1 for a in r['oob_class']], ri) + ",")
    o.append("    oob_error = " + rq(r['oob_error']))
    return f"  {ex['name']} = list(\n" + "\n".join(o) + "\n  )"

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    exs = [EXA, EXT]
    res = [solve(e) for e in exs]
    lean = HEADER + "\n".join(lean_example(e, r) for e, r in zip(exs, res)) + "\nend RR.Ferns\n"
    with open(os.path.join(here, "..", "RR", "Ferns", "Golden.lean"), "w") as fh: fh.write(lean)
    R = ("# Generated by dev/lean/core/golden/ferns.py; the same tables are proved in\n"
         "# dev/lean/core/RR/Ferns/Golden.lean. Do not edit by hand.\n"
         "# Rows, columns, ferns and classes are 1-based here (0-based in the Lean); leaf\n"
         "# indices are 0-based in both. `ratios` and `counts` are class x leaf x fern, as\n"
         "# fit$leaf_scores; `oob_ratio` is the empty product 1 for a row never out of bag.\n"
         "list(\n" + ",\n".join(r_example(e, r) for e, r in zip(exs, res)) + "\n)\n")
    with open(os.path.join(here, "..", "..", "..", "..", "tests", "testthat", "data",
                           "lean-ferns-golden.R"), "w") as fh: fh.write(R)

if __name__ == "__main__":
    main()
