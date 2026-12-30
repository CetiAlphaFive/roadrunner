"""Worked HAL examples with exact rational answers.

Writes HAL/Golden.lean (definitions and proofs for Lean to check) and
tests/testthat/data/hal-golden.R (the same numbers for the R tests).
Run: python3 golden.py
"""
from fractions import Fraction as F
import itertools, json, sys
def basis(order, s, u, x):
    v = F(1)
    for j in s:
        v *= (F(1) if x[j] >= u[j] else F(0)) if order == 0 else max(x[j]-u[j], F(0))
    return v
def solve(A, b):
    n=len(A); M=[r[:]+[bb] for r,bb in zip(A,b)]
    for c in range(n):
        piv=next(r for r in range(c,n) if M[r][c]!=0); M[c],M[piv]=M[piv],M[c]
        M[c]=[v/M[c][c] for v in M[c]]
        for r in range(n):
            if r!=c and M[r][c]!=0: M[r]=[a-M[r][c]*bq for a,bq in zip(M[r],M[c])]
    return [M[r][n] for r in range(n)]
def lasso_exact(H, y, lam):
    n=len(H); p=len(H[0]); N=F(n)
    # float CD to find the active set and signs
    Hf=[[float(v) for v in r] for r in H]; yf=[float(v) for v in y]; lf=float(lam)
    b=[0.0]*p; a=sum(yf)/n
    for it in range(200000):
        mx=0
        r=[yf[i]-a-sum(Hf[i][j]*b[j] for j in range(p)) for i in range(n)]
        a2=a+sum(r)/n; r=[v-(a2-a) for v in r]; a=a2
        for j in range(p):
            c=sum(Hf[i][j]**2 for i in range(n))/n
            z=sum(Hf[i][j]*r[i] for i in range(n))/n + c*b[j]
            nb=(z-lf if z>lf else z+lf if z<-lf else 0.0)/c
            if nb!=b[j]:
                for i in range(n): r[i]-=Hf[i][j]*(nb-b[j])
                mx=max(mx,abs(nb-b[j])); b[j]=nb
        if mx<1e-14: break
    A=[j for j in range(p) if abs(b[j])>1e-9]; sg=[1 if b[j]>0 else -1 for j in A]
    # unknowns: a, beta_A.  sum r = 0 ; (1/N) H_A' r = lam * sign
    k=len(A); M=[[F(0)]*(k+1) for _ in range(k+1)]; rhs=[F(0)]*(k+1)
    M[0][0]=N; rhs[0]=sum(y)
    for t,j in enumerate(A): M[0][t+1]=sum(H[i][j] for i in range(n))
    for s_,j in enumerate(A):
        M[s_+1][0]=sum(H[i][j] for i in range(n))
        for t,l in enumerate(A): M[s_+1][t+1]=sum(H[i][j]*H[i][l] for i in range(n))
        rhs[s_+1]=sum(H[i][j]*y[i] for i in range(n))-N*lam*sg[s_]
    sol=solve(M,rhs); a=sol[0]; beta=[F(0)]*p
    for t,j in enumerate(A): beta[j]=sol[t+1]
    r=[y[i]-a-sum(H[i][j]*beta[j] for j in range(p)) for i in range(n)]
    assert sum(r)==0
    for j in range(p):
        g=sum(H[i][j]*r[i] for i in range(n))/N
        assert abs(g)<=lam, (j,g)
        assert beta[j]!=0 or abs(g)<lam, ('not strict',j)
        assert g*beta[j]==lam*abs(beta[j])
    for t,j in enumerate(A): assert beta[j]*sg[t]>0
    return a,beta
q=lambda v: f"{v.numerator}/{v.denominator}" if v.denominator!=1 else f"{v.numerator}"
NEW = {"exA": [[F(5,2)], [F(-1)], [F(7)]], "exB": [[F(5,2), F(1,2)], [F(4), F(2)], [F(-1), F(3)]], "exC": [[F(3,2), F(5,2)], [F(3), F(0)], [F(5), F(5)]]}
def emit(name, order, X, y, S, U, lam):
    H=[[basis(order,S[k],U[k],x) for k in range(len(S))] for x in X]
    a,beta=lasso_exact(H,y,lam)
    d=len(X[0]); n=len(X); p=len(S)
    vec=lambda xs: "![" + ", ".join(xs) + "]"
    L=[]
    L.append(f"/-! ### Example `{name}` -/\n")
    L.append(f"def {name}.X : Fin {n} → Fin {d} → ℚ := {vec([vec([q(v) for v in x]) for x in X])}")
    L.append(f"def {name}.y : Fin {n} → ℚ := {vec([q(v) for v in y])}")
    L.append(f"def {name}.S : Fin {p} → Finset (Fin {d}) := {vec(['{'+', '.join(str(j) for j in s)+'}' for s in S])}")
    L.append(f"def {name}.U : Fin {p} → Fin {d} → ℚ := {vec([vec([q(v) for v in u]) for u in U])}")
    L.append(f"def {name}.a : ℚ := {q(a)}")
    L.append(f"def {name}.β : Fin {p} → ℚ := {vec([q(v) for v in beta])}")
    L.append(f"def {name}.H : Fin {n} → Fin {p} → ℚ := {vec([vec([q(v) for v in r]) for r in H])}")
    pts = NEW[name]
    pv = [a + sum(basis(order, S[k], U[k], x) * beta[k] for k in range(p)) for x in pts]
    js=dict(newx=[[float(v) for v in x] for x in pts], pred=[float(v) for v in pv], pred_q=[q(v) for v in pv], _pts=pts, _pv=pv, _X=X, _y=y, _S=S, _U=U, _H=H, name=name,order=order,n=n,lam=float(lam),lam_q=q(lam),X=[[float(v) for v in x] for x in X],y=[float(v) for v in y],
            S=[[j+1 for j in s] for s in S],U=[[float(u[j]) for j in s] for s,u in zip(S,U)],a=float(a),beta=[float(v) for v in beta],
            a_q=q(a),beta_q=[q(v) for v in beta],H=[[float(v) for v in r] for r in H])
    return "\n".join(L), js

def halbasis(order, X, maxdeg):
    n=len(X); d=len(X[0]); S=[]; U=[]; seen=[]
    for deg in range(1,maxdeg+1):
        for s_ in itertools.combinations(range(d),deg):
            ks=sorted(set(tuple(x[j] for j in s_) for x in X))
            for k in ks:
                u=[F(0)]*d
                for j,v in zip(s_,k): u[j]=v
                col=tuple(basis(order,s_,u,x) for x in X)
                if all(v==0 for v in col) or (order==0 and all(v==1 for v in col)) or col in seen: continue
                seen.append(col); S.append(s_); U.append(u)
    return S,U
out=[]; J=[]
X=[[F(i)] for i in range(6)]; y=[F(v) for v in (0,1,1,3,2,5)]
S,U=halbasis(0,X,1); t,j=emit("exA",0,X,y,S,U,F(1,4)); out.append(t); J.append(j)
X=[[F(a),F(b)] for b in (0,1) for a in (0,1,2,3)]; y=[F(v) for v in (1,2,2,4,0,3,7,12)]
S,U=halbasis(1,X,2); t,j=emit("exB",1,X,y,S,U,F(1,8)); out.append(t); J.append(j)
X=[[F(a),F(b)] for a,b in ((0,0),(1,2),(2,1),(3,3),(1,0),(2,2))]; y=[F(v) for v in (3, 9, 8, 2, 5, 9)]
S,U=halbasis(0,X,2); t,j=emit("exC",0,X,y,S,U,F(1,16)); out.append(t); J.append(j)

HEADER = r"""import HAL.Estimator

/-!
# Worked examples with exact answers

Three small data sets on the rationals. For each one this file

* checks that the stated matrix `H` is the HAL design of the data (`*_design`),
  by running the definition of the basis, and
* proves the stated predictions at three new points (`*_predict_*`), and
* proves that the stated intercept `a` and coefficients `β` are a HAL fit
  (`*_isHAL`), by checking the KKT conditions exactly and applying
  `isHAL_of_kkt`.

The same numbers are in `tests/testthat/data/hal-golden.R`, and the package
tests require `hal()` to reproduce them. The file is generated by
`dev/lean/hal/golden.py`.
-/

namespace HAL

"""
def thms(nm, order, N, lam, pts, vals):
    preds = "".join(f"""
theorem {nm}.predict_{k} : predict {order} {nm}.S {nm}.U {nm}.a {nm}.β {"![" + ", ".join(q(v) for v in x) + "]"} = {q(v)} := by
  decide +kernel
""" for k, (x, v) in enumerate(zip(pts, vals)))
    return f"""
theorem {nm}.design_eq : design {order} {nm}.X {nm}.S {nm}.U = {nm}.H := by
  decide +kernel

theorem {nm}.isHAL : IsHAL {order} ({N} : ℚ) ({lam}) {nm}.X {nm}.y {nm}.S {nm}.U {nm}.a {nm}.β := by
  apply isHAL_of_kkt {order} (by norm_num)
  · rw [{nm}.design_eq]; decide +kernel
  · rw [{nm}.design_eq]; decide +kernel
  · rw [{nm}.design_eq]; decide +kernel
""" + preds
import os
here = os.path.dirname(os.path.abspath(__file__))
body = "\n".join(t + "\n" + thms(j["name"], j["order"], j["n"], j["lam_q"], j["_pts"], j["_pv"]) for t, j in zip(out, J))
open(os.path.join(here, "HAL", "Golden.lean"), "w").write(HEADER + body + "\nend HAL\n")
def rvec(xs): return "c(" + ", ".join(xs) + ")"
def rmat(M): return f"matrix({rvec([q(v) for r in M for v in r])}, {len(M)}, {len(M[0])}, byrow = TRUE)"
R = ["# Generated by dev/lean/hal/golden.py; the same numbers are proved in",
     "# dev/lean/hal/HAL/Golden.lean. Do not edit by hand.", "list("]
for n_, j in enumerate(J):
    R.append(f"  {j['name']} = list(")
    R.append(f"    order = {j['order']}L, lambda = {j['lam_q']},")
    R.append(f"    x = {rmat(j['_X'])},")
    R.append(f"    y = {rvec([q(v) for v in j['_y']])},")
    R.append(f"    sets = list({', '.join(rvec([str(c + 1) + 'L' for c in s_]) for s_ in j['_S'])}),")
    R.append(f"    knots = list({', '.join(rvec([q(u[c]) for c in s_]) for s_, u in zip(j['_S'], j['_U']))}),")
    R.append(f"    H = {rmat(j['_H'])},")
    R.append(f"    a = {j['a_q']}, beta = {rvec(j['beta_q'])},")
    R.append(f"    newx = {rmat(j['_pts'])}, pred = {rvec(j['pred_q'])}")
    R.append("  )" + ("," if n_ < len(J) - 1 else ""))
R.append(")")
open(os.path.join(here, "..", "..", "..", "tests", "testthat", "data", "hal-golden.R"), "w").write("\n".join(R) + "\n")
for j in J: print(j["name"], len(j["S"]), j["a_q"], j["beta_q"])
