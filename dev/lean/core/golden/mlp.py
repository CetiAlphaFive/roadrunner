"""Worked neural-network examples with exact answers.

Small ReLU networks with rational weights on rational data: the outputs, the
objective (squared error with a penalty) and the gradient the backward pass
returns are rational numbers. Also one L-BFGS direction (the two-loop
recursion), one backtracking line search and the two running averages of
Adam.

Writes RR/Mlp/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/lean-mlp-golden.R (the same numbers for the R tests).
Run: python3 dev/lean/core/golden/mlp.py
"""
from fractions import Fraction as F
import os

def relu(v): return v if v > 0 else F(0)
def drelu(v): return F(1) if v > 0 else F(0)

def lin(L, a):
    W, b = L
    return [b[j] + sum(W[j][k] * a[k] for k in range(len(a))) for j in range(len(b))]

def forward(net, x):
    """Inputs of every layer and the pre-activations of the hidden ones."""
    ins, zs, a = [], [], x
    for l, L in enumerate(net):
        ins.append(a)
        z = lin(L, a)
        if l + 1 < len(net):
            assert all(v != 0 for v in z), "a hidden unit is at the kink"
            zs.append(z)
            a = [relu(v) for v in z]
        else:
            return ins, zs, z

def back(net, x, delta):
    ins, zs, _ = forward(net, x)
    d, g = delta, [None] * len(net)
    for l in range(len(net) - 1, -1, -1):
        W, b = net[l]
        g[l] = ([[d[j] * ins[l][k] for k in range(len(ins[l]))] for j in range(len(b))], list(d))
        e = [sum(d[j] * W[j][k] for j in range(len(b))) for k in range(len(ins[l]))]
        if l > 0:
            d = [e[k] * drelu(zs[l - 1][k]) for k in range(len(e))]
    return g, e

def solve(ex):
    net, x, y, w, alpha = ex["net"], ex["x"], ex["y"], ex["w"], ex["alpha"]
    sw = sum(w)
    outs = [forward(net, r)[2] for r in x]
    loss = sum(w[i] * sum((o - t) ** 2 / 2 for o, t in zip(outs[i], y[i])) for i in range(len(x)))
    sq = sum(v * v for W, _ in net for r in W for v in r)
    ex["out"] = outs
    ex["obj"] = (loss + alpha / 2 * sq) / sw
    grad = [([[F(0)] * len(W[0]) for _ in W], [F(0)] * len(b)) for W, b in net]
    for i in range(len(x)):
        g, _ = back(net, x[i], [o - t for o, t in zip(outs[i], y[i])])
        for l in range(len(net)):
            for j in range(len(g[l][1])):
                grad[l][1][j] += w[i] * g[l][1][j]
                for k in range(len(g[l][0][j])):
                    grad[l][0][j][k] += w[i] * g[l][0][j][k]
    ex["grad"] = [([[(grad[l][0][j][k] + alpha * net[l][0][j][k]) / sw
                     for k in range(len(net[l][0][j]))] for j in range(len(net[l][1]))],
                   [v / sw for v in grad[l][1]]) for l in range(len(net))]
    g, e = back(net, x[0], ex["delta"])
    ex["back"], ex["back_in"] = g, e
    return ex

def dot(a, b): return sum(u * v for u, v in zip(a, b))

def two_loop(gamma, ps, q):
    if not ps:
        return [gamma * v for v in q]
    (s, y), rest = ps[0], ps[1:]
    rho = 1 / dot(y, s)
    a = rho * dot(s, q)
    r = two_loop(gamma, rest, [qi - a * yi for qi, yi in zip(q, y)])
    c = a - rho * dot(y, r)
    return [ri + c * si for ri, si in zip(r, s)]

EXA = dict(name="exA", sizes=[2, 2, 1],
           net=[([[F(1), F(-1)], [F(1, 2), F(1)]], [F(1, 3), F(-1, 3)]),
                ([[F(2), F(-1)]], [F(1, 2)])],
           x=[[F(1), F(2)], [F(-1), F(1)], [F(2), F(0)], [F(0), F(-1)]],
           y=[[F(1)], [F(0)], [F(3)], [F(-1)]], w=[F(1), F(2), F(1), F(1)], alpha=F(1, 2),
           delta=[F(3)])
EXB = dict(name="exB", sizes=[2, 2, 2, 2],
           net=[([[F(1), F(1, 2)], [F(-1), F(2)]], [F(1, 3), F(1, 5)]),
                ([[F(1), F(-2)], [F(1, 2), F(1)]], [F(-1, 4), F(1, 7)]),
                ([[F(1), F(1)], [F(-1), F(3)]], [F(0), F(1, 2)])],
           x=[[F(1), F(1)], [F(2), F(-1)], [F(-1), F(-2)]],
           y=[[F(1), F(0)], [F(0), F(2)], [F(1), F(1)]], w=[F(2), F(1), F(3)], alpha=F(1, 3),
           delta=[F(1), F(-2)])
LB = dict(gamma=F(2, 3),
          S=[[F(1), F(0), F(-1)], [F(1, 2), F(1), F(0)]],
          Y=[[F(2), F(1), F(-1)], [F(1), F(3), F(1, 2)]],
          q=[F(1), F(-2), F(3)])
ADAM = dict(b1=F(9, 10), b2=F(999, 1000), g=[F(1), F(-2), F(1, 2), F(3)])

def fr(v):
    v = F(v)
    s = str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
    return f"({s})" if v < 0 else s
def vec(v): return "![" + ", ".join(fr(a) for a in v) + "]"
def mat(M): return "![" + ", ".join(vec(r) for r in M) + "]"
def layer(L): return f"⟨{mat(L[0])}, {vec(L[1])}⟩"
def net_lean(net):
    if len(net) == 1:
        return f".out {layer(net[0])}"
    return f".cons {layer(net[0])}\n    ({net_lean(net[1:])})"

HEADER = '''import RR.Mlp.Net
import RR.Mlp.Loss
import RR.Mlp.Lbfgs
import RR.Mlp.Adam

/-!
# Worked neural-network examples with exact answers

`exA` (one hidden layer of two units, one output, four weighted rows) and
`exB` (two hidden layers, two outputs, three weighted rows) are ReLU networks
with rational weights. For each this file proves that no hidden unit is at the
kink for any row, and that the outputs, the objective (squared error plus
penalty) and every entry of the gradient `grad` are the stated fractions; and
for one row and a given output derivative, what the backward pass returns for
the weights and for the input.

`exL`: one L-BFGS direction from two remembered pairs, by the two-loop
recursion. `exT`: a backtracking line search on `x ↦ x²` that is accepted at
the fourth trial. `exM`: the running averages of Adam after four gradients.

The same numbers are in `tests/testthat/data/lean-mlp-golden.R`, and the
package tests require the engine of `mlp()` to reproduce them. The file is
generated by `dev/lean/core/golden/mlp.py`; do not edit it by hand.
-/

namespace RR.Mlp

'''

def lean_example(e):
    nm, sizes, net = e["name"], e["sizes"], e["net"]
    m, n, hs, r = sizes[0], sizes[-1], sizes[1:-1], len(e["x"])
    ty = f"Net ℚ {n} {m} [{', '.join(map(str, hs))}]"
    L = [f"/-! ### Example `{nm}` -/\n"]
    L.append(f"def {nm}.N : {ty} :=\n  {net_lean(net)}")
    L.append(f"def {nm}.x : Fin {r} → Fin {m} → ℚ := {mat(e['x'])}")
    L.append(f"def {nm}.y : Fin {r} → Fin {n} → ℚ := {mat(e['y'])}")
    L.append(f"def {nm}.w : Fin {r} → ℚ := {vec(e['w'])}")
    L.append(f"def {nm}.α : ℚ := {fr(e['alpha'])}")
    L.append(f"def {nm}.δ : Fin {n} → ℚ := {vec(e['delta'])}")
    L.append(f"def {nm}.G : {ty} := grad relu relu' sqDelta {nm}.α {nm}.w {nm}.x {nm}.y {nm}.N")
    L.append(f"def {nm}.B : {ty} := (back relu relu' {nm}.N ({nm}.x 0) {nm}.δ).1")
    L.append("")
    # no kink
    acc, inp, hyps = f"{nm}.N", f"({nm}.x i)", []
    for l in range(len(hs)):
        L.append(f"theorem {nm}.off_kink{l + 1} : ∀ i j, (headLayer ({acc})).lin {inp} j ≠ 0 := by\n"
                 f"  decide +kernel\n")
        hyps.append(f"{nm}.off_kink{l + 1} i")
        inp = f"(fun j => relu ((headLayer ({acc})).lin {inp} j))"
        acc = f"tailNet ({acc})"
    L.append(f"/-- No hidden unit is at the kink, so the ReLU is differentiable there and\n"
             f"`{nm}.G` is the gradient of the objective (`hasDerivAt_obj_relu_sq`). -/\n"
             f"theorem {nm}.noKink : ∀ i, NoKink {nm}.N ({nm}.x i) :=\n"
             f"  fun i => ⟨{', '.join(hyps)}, trivial⟩\n")
    L.append(f"theorem {nm}.out_eq : (fun i => eval relu {nm}.N ({nm}.x i)) = {mat(e['out'])} := by\n"
             f"  decide +kernel\n")
    L.append(f"theorem {nm}.obj_eq : obj relu sqLoss {nm}.α {nm}.w {nm}.x {nm}.y {nm}.N = {fr(e['obj'])} := by\n"
             f"  decide +kernel\n")
    for what, val in (("G", e["grad"]), ("B", e["back"])):
        acc = f"{nm}.{what}"
        for l in range(len(net)):
            lay = f"outLayer ({acc})" if l == len(net) - 1 else f"headLayer ({acc})"
            L.append(f"theorem {nm}.{what}_W{l + 1} : ({lay}).W = {mat(val[l][0])} := by\n  decide +kernel\n")
            L.append(f"theorem {nm}.{what}_b{l + 1} : ({lay}).b = {vec(val[l][1])} := by\n  decide +kernel\n")
            acc = f"tailNet ({acc})"
    L.append(f"theorem {nm}.back_input : (back relu relu' {nm}.N ({nm}.x 0) {nm}.δ).2 = {vec(e['back_in'])} := by\n"
             f"  decide +kernel\n")
    return "\n".join(L)

def lean_rest(lb, r, adam, m, v):
    k = len(lb["q"])
    ps = "[" + ", ".join(f"({vec(s)}, {vec(y)})" for s, y in zip(lb["S"], lb["Y"])) + "]"
    return f'''/-! ### Example `exL`: an L-BFGS direction -/

def exL.ps : List ((Fin {k} → ℚ) × (Fin {k} → ℚ)) := {ps}
def exL.γ : ℚ := {fr(lb["gamma"])}
def exL.q : Fin {k} → ℚ := {vec(lb["q"])}

theorem exL.curvature : ∀ p ∈ exL.ps, 0 < vdot p.2 p.1 := by decide +kernel

theorem exL.twoLoop_eq : twoLoop exL.γ exL.ps exL.q = {vec(r)} := by decide +kernel

theorem exL.direction_eq : direction exL.γ exL.ps exL.q = {vec([-a for a in r])} := by
  decide +kernel

theorem exL.downhill : vdot exL.q (direction exL.γ exL.ps exL.q) = {fr(-dot(lb["q"], r))} := by
  decide +kernel

/-! ### Example `exT`: a line search -/

/-- Minimising `x²` from `x = 1` along `d = -8` (gradient `2`): the steps `1`,
`1/2` and `1/4` fail the sufficient-decrease test with `c = 1/10000`, and
`1/8` passes. -/
theorem exT.backtrack_eq :
    backtrack (fun t : ℚ => decide ((1 + t * (-8)) ^ 2 ≤ 1 + 1 / 10000 * t * (2 * (-8)))) 30 1
      = some (1 / 8) := by
  decide +kernel

/-! ### Example `exM`: Adam's running averages -/

def exM.g : List ℚ := [{", ".join(fr(a) for a in adam["g"])}]

theorem exM.m_eq : adamM ({fr(adam["b1"])} : ℚ) exM.g = {fr(m)} := by decide +kernel

theorem exM.v_eq : adamV ({fr(adam["b2"])} : ℚ) exM.g = {fr(v)} := by decide +kernel

end RR.Mlp
'''

def rn(v):
    v = F(v)
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
def rvec(v): return "c(" + ", ".join(rn(a) for a in v) + ")"
def rmat(M): return f"matrix({rvec([a for r in M for a in r])}, {len(M)}, {len(M[0])}, byrow = TRUE)"
def rnet(net, ind):
    return (f"list(\n{ind}  weights = list(" + ", ".join(rmat(W) for W, _ in net) + f"),\n"
            f"{ind}  biases = list(" + ", ".join(rvec(b) for _, b in net) + "))")

def r_example(e):
    i = "    "
    return (f"  {e['name']} = list(\n"
            f"{i}sizes = c({', '.join(str(s) + 'L' for s in e['sizes'])}),\n"
            f"{i}net = {rnet(e['net'], i)},\n"
            f"{i}x = {rmat(e['x'])},\n{i}y = {rmat(e['y'])},\n{i}w = {rvec(e['w'])},\n"
            f"{i}alpha = {rn(e['alpha'])},\n{i}out = {rmat(e['out'])},\n{i}obj = {rn(e['obj'])},\n"
            f"{i}grad = {rnet(e['grad'], i)},\n"
            f"{i}delta = {rvec(e['delta'])},\n{i}back = {rnet(e['back'], i)},\n"
            f"{i}back_input = {rvec(e['back_in'])})")

def main():
    exs = [solve(EXA), solve(EXB)]
    r = two_loop(LB["gamma"], list(zip(LB["S"], LB["Y"])), LB["q"])
    assert all(dot(y, s) > 0 for s, y in zip(LB["S"], LB["Y"])) and dot(LB["q"], r) > 0
    m = v = F(0)
    for g in ADAM["g"]:
        m = ADAM["b1"] * m + (1 - ADAM["b1"]) * g
        v = ADAM["b2"] * v + (1 - ADAM["b2"]) * g * g
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "..", "RR", "Mlp", "Golden.lean"), "w") as f:
        f.write(HEADER + "\n".join(lean_example(e) for e in exs) + "\n" + lean_rest(LB, r, ADAM, m, v))
    root = os.path.join(here, "..", "..", "..", "..")
    with open(os.path.join(root, "tests", "testthat", "data", "lean-mlp-golden.R"), "w") as f:
        f.write("# Generated by dev/lean/core/golden/mlp.py; the same numbers are proved in\n"
                "# dev/lean/core/RR/Mlp/Golden.lean. Do not edit by hand.\n"
                "# Weight matrices have a row per unit and a column per input. `grad` is the\n"
                "# gradient of the objective (squared error, penalty alpha); `back` is the\n"
                "# backward pass for the first row with output derivative `delta`.\n"
                "list(\n" + ",\n".join(r_example(e) for e in exs) + ",\n"
                f"  exL = list(gamma = {rn(LB['gamma'])}, S = {rmat(LB['S'])}, Y = {rmat(LB['Y'])},\n"
                f"    q = {rvec(LB['q'])}, r = {rvec(r)}),\n"
                f"  exT = list(x = 1, d = -8, g = 2, c = 1/10000, t0 = 1, step = 1/8),\n"
                f"  exM = list(beta1 = {rn(ADAM['b1'])}, beta2 = {rn(ADAM['b2'])}, g = {rvec(ADAM['g'])},\n"
                f"    m = {rn(m)}, v = {rn(v)})\n)\n")

main()
