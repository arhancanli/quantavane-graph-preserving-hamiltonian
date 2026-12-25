# Numbers t_N, d_N of Section 4 at x = 1/2, from the ACTION OF THE OPERATORS ON STATES, with the formulas of Lemma 6 of the paper
# (volumes near a point with gamma_z = 0). Every volume is a polynomial in q^2 with explicit coefficients, every derivative of a volume is a commutator.
# The same code runs over two rings:  Ball(N): arb balls at a given N;  Series(): exact power series in y = N^(-1/2) over Q(sqrt2, sqrt3),
# with the factor N^(1/4) of each volume taken out. KKV = printed order, KVK = order of 1996 (used as a control).
# This file is a library for tail_hand.py, tail_balls.py and tail_direct.py.
import sys, time
from fractions import Fraction as Fr
from flint import arb, ctx, fmpq, fmpq_poly
ctx.prec=300
# ---------- ring 1: balls at a fixed N
class Ball:
    name='ball'
    def __init__(s,N): s.N=N
    def ok(s,k): return s.N+k>=0
    def c(s,f): f=Fr(f); return arb(f.numerator)/f.denominator
    def sq(s,k): return arb(s.N+k).sqrt()                       # sqrt(N+k)
    def v(s,k): return arb(max(s.N+k,0)).sqrt().sqrt()                 # (N+k)^(1/4)
    def w3(s,m): x=arb(2*(2*(s.N+m)+1)).sqrt(); return 1/(x*x.sqrt()) if s.N+m>=0 else arb(0)     # w_m^(-3)
    def ab(s,k):                                                # |q|^(1/2) = al q^2 + be on spin 3/2, n = N+k
        n=s.N+k
        if n<=-1: return arb(0),arb(0)
        if n==0: return arb(0),arb(3).sqrt().sqrt()
        r=arb(16*n*n+9).sqrt(); lp=5*n+r; lm=arb(0) if n==1 else arb(9*(n*n-1))/lp; f=lambda x:x.sqrt().sqrt(); al=(f(lp)-f(lm))/(lp-lm); return al,f(lp)-al*lp
    zero=lambda s,x:x.contains(0) and x.rad()<arb(2)**-150
# ---------- ring 2: truncated series.  element = y^p * (A0 + A1 sqrt2 + A2 sqrt3 + A3 sqrt6), A_i in Q[y]
PREC=20
class El:
    __slots__=('p','A')
    def __init__(s,p,A): s.p=p; s.A=A
    def __add__(s,o):
        if s.p==o.p: return El(s.p,[a+b for a,b in zip(s.A,o.A)])
        if s.p>o.p: s,o=o,s
        m=Y**(o.p-s.p); return El(s.p,[a+tr(b*m) for a,b in zip(s.A,o.A)])
    def __neg__(s): return El(s.p,[-a for a in s.A])
    def __sub__(s,o): return s+(-o)
    def __mul__(s,o):
        R=[Z0]*4
        for i,a in enumerate(s.A):
            if a==0: continue
            for j,b in enumerate(o.A):
                if b==0: continue
                k,f=MT[i][j]; R[k]=R[k]+tr(a*b)*f
        return El(s.p+o.p,R)
    def coeffs(s,upto):       # list of (power of y, 4 rationals)
        return [(s.p+i,[a[i] for a in s.A]) for i in range(upto-s.p)]
Y=fmpq_poly([0,1]); Z0=fmpq_poly([0])
def tr(a): return a if a.degree()<PREC else fmpq_poly(a.coeffs()[:PREC])
MT=[[(0,1),(1,1),(2,1),(3,1)],[(1,1),(0,2),(3,1),(2,2)],[(2,1),(3,1),(0,3),(1,3)],[(3,1),(2,2),(1,3),(0,6)]]
def powser(u,al):             # u = list of Fractions in z = y^2, u[0] = 1: u^al
    b=[Fr(1)]; n0=PREC//2+1
    for n in range(1,n0): b.append(sum((k*al-(n-k))*(u[k] if k<len(u) else 0)*b[n-k] for k in range(1,n+1))/n)
    return b
def ypoly(b): L=[]; [L.extend([fmpq(x.numerator,x.denominator),fmpq(0)]) for x in b]; return tr(fmpq_poly(L))
class Series:
    name='series'
    def ok(s,k): return True
    def c(s,f): f=Fr(f); return El(0,[fmpq_poly([fmpq(f.numerator,f.denominator)]),Z0,Z0,Z0])
    def sq(s,k): return El(-1,[ypoly(powser([Fr(1),Fr(k)],Fr(1,2))),Z0,Z0,Z0])
    def v(s,k): return El(0,[ypoly(powser([Fr(1),Fr(k)],Fr(1,4))),Z0,Z0,Z0])
    def w3(s,m): return El(2,[Z0,ypoly([x/4 for x in powser([Fr(1),Fr(m)+Fr(1,2)],Fr(-3,4))]),Z0,Z0])
    def ab(s,k):
        n0=PREC//2+1; pad=lambda L:(L+[Fr(0)]*n0)[:n0]; mul=lambda a,b:[sum(a[i]*b[n-i] for i in range(n+1)) for n in range(n0)]
        n=pad([Fr(1),Fr(k)]); r=powser([(16*(x)+(9 if i==2 else 0))/Fr(16) for i,x in enumerate(mul(n,n))],Fr(1,2)); lp=[5*a+4*b for a,b in zip(n,r)]; lm=[5*a-4*b for a,b in zip(n,r)]
        P=powser([x/9 for x in lp],Fr(1,4)); M=powser(lm,Fr(1,4)); inv=[x/8 for x in powser(r,Fr(-1))]      # lp^(1/4) = sqrt3 P, 1/(lp-lm)
        f=lambda b:ypoly(b); a0=[-x for x in mul(M,inv)]; a2=mul(P,inv); al=El(0,[f(a0),Z0,f(a2),Z0]); be0=[-x for x in mul(a0,lp)]; be2=[x-y for x,y in zip(P,mul(a2,lp))]
        return El(2,al.A),El(0,[f(be0),Z0,f(be2),Z0])
    def zero(s,x): return all(a==0 for a in x.A)
# ---------- operators on states (k, spins); state |N+k; spins>, spin 0 = up, 1 = down
class Op:
    def __init__(s,f): s.f=f; s.m={}
    def col(s,st):
        if st not in s.m: s.m[st]=s.f(st)
        return s.m[st]
    def __mul__(s,o): return Op(lambda st:app(s,o.col(st)))
    def __add__(s,o): return Op(lambda st:vadd(s.col(st),o.col(st)))
    def __sub__(s,o): return s+(-1)*o
    def __rmul__(s,c): return Op(lambda st:{t:RG.c(c)*x for t,x in s.col(st).items()})
def vadd(u,v):
    w=dict(u)
    for t,x in v.items(): w[t]=w[t]+x if t in w else x
    return w
def app(A,v):
    w={}
    for t,x in v.items():
        for r,z in A.col(t).items(): w[r]=w[r]+z*x if r in w else z*x
    return w
def com(A,B): return A*B-B*A
def flip(s,i): return s[:i]+(1-s[i],)+s[i+1:]
def build():
    g={}; c=RG.c
    g['a']=Op(lambda st:{(st[0]-1,st[1]):RG.sq(st[0])} if RG.ok(st[0]-1) else {}); g['ad']=Op(lambda st:{(st[0]+1,st[1]):RG.sq(st[0]+1)})
    up=lambda i:Op(lambda st:{(st[0],flip(st[1],i)):c(1)} if st[1][i]==1 else {}); dn=lambda i:Op(lambda st:{(st[0],flip(st[1],i)):c(1)} if st[1][i]==0 else {}); sz=lambda i:Op(lambda st:{st:c(Fr(1,2)-st[1][i])})
    g['id']=Op(lambda st:{st:c(1)}); a,ad=g['a'],g['ad']; summ=lambda L:L[0] if len(L)==1 else L[0]+summ(L[1:])
    def vol(I):               # |q|^(1/2), F = sum of the spins in I
        Fp,Fm=summ([up(i) for i in I]),summ([dn(i) for i in I]); mz=lambda st:sum(Fr(1,2)-st[1][i] for i in I); n=lambda st:int(st[0]-mz(st)+Fr(1,2)); dg=lambda f:Op(lambda st:{st:f(st)})
        if len(I)==1: return dg(lambda st:RG.v(n(st)))
        q=ad*Fp-a*Fm; q2=(-1)*(q*q)
        if len(I)==2: return q2*dg(lambda st:RG.w3(int(st[0]-mz(st))))
        F2=Fm*Fp+dg(lambda st:c(mz(st)*(mz(st)+1))); al=dg(lambda st:RG.ab(n(st))[0]); be=dg(lambda st:RG.ab(n(st))[1]); v=dg(lambda st:RG.v(n(st)))
        return Fr(1,3)*((F2-Fr(3,4)*g['id'])*(q2*al+be)+(Fr(15,4)*g['id']-F2)*v)
    g.update(up=up,dn=dn,sz=sz,vol=vol,summ=summ); return g
# ---------- elements: dict (labels, power of r) -> Op;  labels: g+- (gamma_+-, order 0), G+- (gamma'_+-, order mu), r = R_z - its N part (order mu here).  X r = r X + D(X), D(g+-) = +-(1/2) G+-
def eadd(X,Y,c=1):
    Z=dict(X)
    for k,o in Y.items(): Z[k]=Z[k]+c*o if k in Z else c*o
    return Z
def D(X):
    Z={}
    for (l,r),o in X.items():
        for i,x in enumerate(l):
            if x[0]=='g': k=(tuple(sorted(l[:i]+('G'+x[1],)+l[i+1:])),r); Z=eadd(Z,{k:(Fr(1,2) if x[1]=='+' else Fr(-1,2))*o})
    return Z
def ordr(l,r): return r+sum(x[0]=='G' for x in l)
def emul(X,Y):
    Z={}
    for (l,r),o in X.items():
        for (m,s),p in Y.items():
            if ordr(l,r)+ordr(m,s)<=1: Z=eadd(Z,{(tuple(sorted(l+m)),r+s):o*p})
            if s==1 and ordr(l,r)==0:
                for (l2,_),o2 in D({(l,0):o}).items(): Z=eadd(Z,{(tuple(sorted(l2+m)),0):o2*p})
    return Z
def ecom(X,Y): return eadd(emul(X,Y),emul(Y,X),-1)
def setup():
    g=build(); up,dn,sz,vol,a,ad=(g[k] for k in ('up','dn','sz','vol','a','ad')); one=('',)
    # spins: 0 = sigma, 1 = tau, 2 = sigma'', 3 = tau''
    def fam(V,Fp,Fm,inner):
        W=a*dn(0)-ad*up(0); w=up(0)*Fm-dn(0)*Fp; Sz=sz(0); jet=lambda X:(X,com(W,X),Fr(1,2)*com(W,com(W,X))+com(w,X)+Fr(3,2)*(Sz*X)); J=jet(V); out=[{((),0):J[0]},{((),0):J[1]},{((),0):J[2],((),1):(-2)*J[1]}]
        if not inner: return out,None
        W2=a*dn(2)-ad*up(2); Z=com(W2,V); th=(-1)*(Sz*W2)-2*(sz(2)*W); K=jet(Z); return out,[K[0],K[1],K[2]+com(th,V)]
    def sand(X):              # <e''| X |e''>, outer states have two spins
        def f(st):
            v={}
            for (p,q),s in (((0,1),1),((1,0),-1)):
                for (k,t),x in X.col((st[0],st[1]+(p,q))).items():
                    if t[2]!=t[3]: y=x*RG.c(Fr(s*(1 if t[2]==0 else -1),2)); key=(k,t[:2]); v[key]=v[key]+y if key in v else y
            return v
        return Op(f)
    tp,tm,tz=2*up(3),2*dn(3),2*sz(3); gam={(('g+',),0):Fr(1,2)*tm,(('g-',),0):Fr(1,2)*tp,(('G+',),0):Fr(1,2)*(ad*tz),(('G-',),0):Fr(1,2)*(a*tz)}; Gam={(('G+',),0):Fr(1,2)*tm,(('G-',),0):Fr(1,2)*tp}
    def ham(V,V1):            # H = -2 <e''|{gamma.tau'', V} + mu {gamma'.tau'', V1}|e''>
        X=eadd(emul(gam,V),emul(V,gam))
        if V1 is not None: X=eadd(X,eadd(emul(Gam,{((),0):V1}),emul({((),0):V1},Gam)))
        return {k:sand((-2)*o) for k,o in X.items()}
    Fp,Fm=g['summ']([up(1),up(3)]),g['summ']([dn(1),dn(3)]); V,_=fam(vol((1,)),up(1),dn(1),False); Vi,Vi1=fam(vol((1,3)),Fp,Fm,True); H=[ham(Vi[m],Vi1[m]) for m in range(3)]
    K=[]
    for m in range(3):
        X={}
        for i in range(m+1): X=eadd(X,ecom(V[i],H[m-i]))
        K.append(X)
    U={((),0):vol((0,1))}; Vh=vol((0,1,3)); W2=a*dn(2)-ad*up(2); Kh=ecom(U,ham({((),0):Vh},com(W2,Vh))); M0=eadd(K[0],Kh,-1); mul3=lambda x,y,z:emul(emul(x,y),z)
    S={}                      # K = i Khat; S = i^2 * (this)
    for c,x,y,z in ((1,K[0],K[1],V[2]),(-1,K[0],K[2],V[1]),(1,K[1],K[2],V[0]),(-1,K[2],K[1],V[0]),(1,K[2],M0,V[1]),(-1,K[1],M0,V[2])): S=eadd(S,mul3(x,y,z),-c)
    Z={}
    for c,x,y,z in ((1,K[2],eadd(U,V[0],-1),K[1]),(-1,K[1],eadd(U,V[0],-1),K[2]),(1,K[2],V[1],K[0]),(-1,K[0],V[1],K[2]),(1,K[0],V[2],K[1]),(-1,K[1],V[2],K[0])): Z=eadd(Z,mul3(x,y,z),-c)      # all six determinants
    return S,Z
def elem(X,lab,r,k2,k1):      # <e,N+k2| X |e,N+k1>
    if (lab,r) not in X: return RG.c(0)
    v=vadd(X[(lab,r)].col((k1,(0,1))),{t:-x for t,x in X[(lab,r)].col((k1,(1,0))).items()}); z=RG.c(0); return (v.get((k2,(0,1)),z)-v.get((k2,(1,0)),z))*RG.c(Fr(1,2))
def numbers(X):               # entries of X - X*: s2 (gamma_+ gamma'_+, N -> N+2), s0 (gamma_- gamma'_+, N -> N) and the parts that must vanish
    s2=elem(X,('G+','g+'),0,2,0)-elem(X,('G-','g-'),0,0,2); s0=elem(X,('G+','g-'),0,0,0)-elem(X,('G-','g+'),0,0,0); bad=[elem(X,('G+','g-'),0,2,0),elem(X,('G+','g+'),0,0,0)]+[elem(X,l,1,2,0) for l in (('g+','g+'),)]+[elem(X,('g+','g-'),1,0,0)]; return s2,s0,bad
