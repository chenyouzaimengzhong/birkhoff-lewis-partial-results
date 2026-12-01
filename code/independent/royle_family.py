"""Independent exact check of Royle's family X_{H,W4}(k), k = 1..9 (17-49 vertices).

Builds the extension pair (E, F) of Royle's end block from his Table 1
(arXiv:math/0511304), applies the one-layer transfer matrix, caps with the wheel,
and checks Conjecture A (termwise monotonicity) and the sign of W on [0,1].
Requires sympy.
"""
from sympy import symbols, Poly, expand, nroots, diff, Rational, sturm, real_roots
x=symbols('x')
def trans(desc):
    p=[desc[0]]
    for c in desc[1:]:
        nxt=[c]+p
        for i,v in enumerate(p): nxt[i]+=4*v
        p=nxt
    return p  # ascending in x
capTwo=[1,-28,362,-2846,15036,-55448,142716,-246724,258889,-124884]
capFour=[1,-34,538,-5246,35148,-170548,613920,-1645010,3222645,-4397342,3753346,-1511254]
h2=sum(c*x**i for i,c in enumerate(trans(capTwo)))
h4=sum(c*x**i for i,c in enumerate(trans(capFour)))
s=1+x
E=expand((2+x)*s*x*h2); F=expand(s*h4)
m11=2+5*x+4*x**2+x**3; m12=2*x**2+3*x**3+x**4
m21=x+2*x**2+x**3;     m22=2+8*x+8*x**2+3*x**3+x**4
for L in range(0,9):
    if L>0:
        E,F=expand(m11*E+m12*F),expand(m21*E+m22*F)
    f=Poly(expand((1+s)*E+s**2*F),x)
    n=17+4*L; d=n-3
    co=f.all_coeffs()[::-1]
    W=Poly(expand(d*f.as_expr()-(1+x)*diff(f.as_expr(),x)),x)
    wco=W.all_coeffs()[::-1]
    neg_terms=[j for j,c in enumerate(wco) if c<0]
    # min of W on [0,1] sign: count real roots in [0,1]
    rr=[r for r in W.real_roots() if 0<=r<=1]
    fr=sorted([float(r) for r in f.real_roots()])
    R0=f.eval(0); R1=f.eval(1)/2**d
    print(f"L={L} n={n} deg f={f.degree()} (d={d}) f(0)=P(4)/24={R0}  R(5)={float(R1):.3f}  "
          f"largest real root q={4+max(fr):.6f}  W roots in[0,1]={len(rr)} W(0)={W.eval(0)} neg w_j at j={neg_terms[:6]}",flush=True)
