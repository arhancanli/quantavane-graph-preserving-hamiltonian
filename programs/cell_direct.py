# Numbers t_N, d_N, f_N of Section 4 at x = 0.885 for 0 <= N <= 205, without the lemmas of the paper: all index triples (i,j,k), general x, no family in xi,
# no commutator formula. Volumes: V = |q|^(1/2) for q = q_0 + (small terms), by solving V^2 = W, W^2 = q^2 order by order (Sylvester equations with the exact
# spectrum of q_0^2); on the kernel the constant rank gives the block (Schur complement). R_z = r - (1-2x) N, [r,gamma_+-] = -+Y_+- is represented by a
# derivative d/ds that acts to the left. Ball arithmetic. Controls that must fail: the term with both spins left out ("cross"); the commutator [r,gamma] left out ("r").
import sys, time, itertools
from fractions import Fraction as Fr
from flint import arb, arb_mat, ctx, fmpq
ctx.prec=200
t0=time.time(); X=Fr(177,200); WRONG=''
lam=X*(1-X); E=1-2*X; eta=(1-X,-X,Fr(0)); chi=(1,1,0); R=lambda f:arb(Fr(f).numerator)/Fr(f).denominator
def bas(c,n): return [(c+sum(1-2*b for b in bb)//2,bb) for bb in itertools.product((0,1),repeat=n) if c+sum(1-2*b for b in bb)//2>=0]     # states |N;bits> of charge N - (sum of the spins)_z = c
# elementary operators as functions state -> list of (state, coefficient)
def P(i): return lambda s:[((s[0],s[1][:i]+(0,)+s[1][i+1:]),arb(1))] if s[1][i]==1 else []
def M(i): return lambda s:[((s[0],s[1][:i]+(1,)+s[1][i+1:]),arb(1))] if s[1][i]==0 else []
def Sz(i): return lambda s:[(s,arb(1-2*s[1][i])/2)]
def low(s): return [((s[0]-1,s[1]),arb(s[0]).sqrt())] if s[0]>0 else []
def rai(s): return [((s[0]+1,s[1]),arb(s[0]+1).sqrt())]
def num(s): return [(s,arb(s[0]))]
def word(ops,s):          # rightmost operator acts first
    v={s:arb(1)}
    for f in reversed(ops):
        w={}
        for t,z in v.items():
            for u,y in f(t): w[u]=w.get(u,arb(0))+y*z
        v=w
    return v
def mat(terms,B,B2=None): # sum of coefficient * word, columns in B, rows in B2
    B2=B2 or B; ix={s:i for i,s in enumerate(B2)}; A=[[arb(0)]*len(B) for _ in B2]
    for c,ops in terms:
        c=R(c)
        for j,s in enumerate(B):
            for u,y in word(ops,s).items():
                if u in ix: A[ix[u]][j]+=c*y
    return arb_mat(A)
def sumw(L,f): return [(1,[f(i)]) for i in L]
def qparts(S,S2,F,i):     # qhat = -i q; dictionary order (outer mu power, inner) -> terms.  S, S2 = bit of the outer / inner added spin (or None), F = bits of the free spins
    FP=[P(b) for b in F]; FM=[M(b) for b in F]; FZ=[Sz(b) for b in F]; q={(0,0):[(1,[rai,p]) for p in FP]+[(-1,[low,m]) for m in FM]}
    two=lambda pre,A,B,c=1:[(c,pre+[M(A),p]) for p in FP]+[(-c,pre+[P(A),m]) for m in FM]
    if S is not None and eta[i]!=0:
        e=eta[i]; q[(1,0)]=two([],S,None,e); L=2*lam
        q[(2,0)]=[(L,[Sz(S),rai,p]) for p in FP]+[(-L,[Sz(S),low,m]) for m in FM]+[(-L,[rai,P(S),z]) for z in FZ]+[(L,[low,M(S),z]) for z in FZ]
        q[(3,0)]=two([num],S,None,L*E)
        if S2 is not None and WRONG!='cross': q[(2,1)]=[(-L,[P(S),M(S2),z]) for z in FZ]+[(L,[M(S),P(S2),z]) for z in FZ]+[(-L,[P(S2),m,Sz(S)]) for m in FM]+[(L,[M(S2),p,Sz(S)]) for p in FP]+[(-L,[p,M(S),Sz(S2)]) for p in FP]+[(L,[m,P(S),Sz(S2)]) for m in FM]
    if S2 is not None: q[(0,1)]=two([],S2,None)
    return q
def spec(B,F):            # exact distinct eigenvalues of q0^2 on the block, as (value, is_zero)
    out={}
    for N,b in B:
        fz2=sum(1-2*b[k] for k in F); m2=2*N-fz2
        if len(F)==1: n=(m2+1)//2; out[('v',n)]=arb(n)
        if len(F)==2:
            if m2>=0: out[('w',m2)]=arb(2*(m2+1))
            out[0]=arb(0)
        if len(F)==3:
            n=(m2+1)//2
            if n>=1: r=arb(16*n*n+9).sqrt(); out[('p',n)]=5*n+r
            if n>=2: out[('m',n)]=arb(9*(n*n-1))/(5*n+r)
            if n==0: out[('p',0)]=arb(3)
            if n==1: out[0]=arb(0)
            if n>=0: out[('v',n)]=arb(n)
            if n<0: out[0]=arb(0)
    z=[k for k in out if k==0 or k==('v',0)]; vals=[(v,False) for k,v in out.items() if k not in z]; return vals+([(arb(0),True)] if z else [])
def zero(n): return arb_mat(n,n)
def sqrtjets(Mj,keys,vals,Pr):      # X with X^2 = M; vals: eigenvalues of X_0
    n=Mj[(0,0)].nrows(); X0=zero(n); Xp=zero(n)
    for (v,z),Q in zip(vals,Pr):
        if not z: X0=X0+Q*v; Xp=Xp+Q*(1/v)
    X_={(0,0):X0}; G=[]
    for (v,z) in vals:
        g=zero(n)
        for (u,y),Q in zip(vals,Pr):
            if not (z and y): g=g+Q*(1/(u+v))
        G.append(g)
    P0=[Q for (v,z),Q in zip(vals,Pr) if z]
    for k in keys[1:]:
        Rk=Mj.get(k,zero(n)); pairs=[(a,(k[0]-a[0],k[1]-a[1])) for a in X_ if a!=(0,0)]; pairs=[(a,b) for a,b in pairs if b in X_ and b!=(0,0)]
        for a,b in pairs: Rk=Rk-X_[a]*X_[b]
        S=zero(n)
        for Q,g in zip(Pr,G): S=S+Q*Rk*g
        if P0:
            C=zero(n)
            for a,b in pairs: C=C+X_[a]*Xp*X_[b]
            for a in X_:
                for b in X_:
                    c=(k[0]-a[0]-b[0],k[1]-a[1]-b[1])
                    if (0,0) not in (a,b,c) and c in X_: C=C-X_[a]*Xp*X_[b]*Xp*X_[c]
            S=S+P0[0]*C*P0[0]
        X_[k]=S
    return X_
CACHE={}
def volume(c,nb,S,S2,F,i,keys):     # jets of |q|^(1/2) on the block of charge c
    key=(c,nb,S,S2,F,i)
    if key not in CACHE:
        B=bas(c,nb); q={k:mat(t,B) for k,t in qparts(S,S2,F,i).items()}; M_={}
        for k in keys:
            A=zero(len(B))
            for a in q:
                b=(k[0]-a[0],k[1]-a[1])
                if b in q: A=A-q[a]*q[b]
            M_[k]=A
        sp=spec(B,F); I=arb_mat([[arb(int(r==s)) for s in range(len(B))] for r in range(len(B))]); Pr=[]
        for a,(v,_) in enumerate(sp):
            Q=I
            for b,(u,_) in enumerate(sp):
                if b!=a: Q=Q*(M_[(0,0)]-I*u)*(1/(v-u))
            Pr.append(Q)
        W=sqrtjets(M_,keys,[(v.sqrt(),z) for v,z in sp],Pr); CACHE[key]=(B,sqrtjets(W,keys,[(v.sqrt().sqrt(),z) for v,z in sp],Pr))
    return CACHE[key]
KO=[(0,0),(1,0),(2,0),(3,0)]; KI=[(0,0),(0,1),(1,0),(1,1),(2,0),(2,1),(3,0)]; K3=[(0,0)]; K3I=[(0,0),(0,1)]
def sandw(c,A,V,B4,order):   # <e''| tau''_A V |e''> (order 'l') or <e''| V tau''_A |e''> ('r'); from outer charge c to c2; bits 2, 3 = sigma'', tau''
    c2=c+{'m':1,'p':-1,'z':0}[A]; o1,o2=bas(c,2),bas(c2,2); t=[(2,[{'m':M(3),'p':P(3),'z':Sz(3)}[A]])]; r=arb(1)/arb(2).sqrt()
    emb=lambda O,B:arb_mat([[ (r if s==(o[0],o[1]+(0,1)) else -r if s==(o[0],o[1]+(1,0)) else arb(0)) for o in O] for s in B]) if O and B else None
    return c2,o1,o2,t,emb
HC={}
def hmat(i,m,A,inner,c):     # outer matrix (columns: charge c)
    key=(i,m,A,inner,c)
    if key not in HC:
        keys=(KI if eta[i]!=0 else K3I); c2,o1,o2,t,emb=sandw(c,A,None,None,None)
        if not o1 or not o2: HC[key]=None; return None
        F,S=((1,3),0) if i<3 else ((0,1,3),None); i_=i if i<3 else 2; B1,V1=volume(c,4,S,2,F,i_,keys); res=None
        T1=mat(t,B1,bas(c2,4)); e1,e2=emb(o1,B1),emb(o2,bas(c2,4)); k=(m,1 if inner else 0)
        if k in V1: res=e2.transpose()*(T1*V1[k])*e1
        if inner and k in V1: B2,V2=volume(c2,4,S,2,F,i_,keys); res=res+e2.transpose()*(V2[k]*T1)*e1
        HC[key]=res
    return HC[key]
eta=eta+(Fr(0),); chi=chi+(0,)      # index 3 = "no outer index" (K^)
def vmat(i,m,c):
    if i==3: B,V=volume(c,2,None,None,(0,1),2,K3)
    else: B,V=volume(c,2,0,None,(1,),i,KO if eta[i]!=0 else K3)
    return V.get((m,0))
# rows: dict (order, power of s, charge) -> 1 x n matrix
def add(r,k,v):
    if v is not None: r[k]=r[k]+v if k in r else v
def rmulV(r,i,extra=0):
    o={}
    for (d,s,c),v in r.items():
        for m in range(4):
            if d+m<=4:
                A=vmat(i,m,c)
                if A is not None: add(o,(d+m,s,c),v*A)
        if i<2 and s==1 and d+3<=4 and WRONG!='r': add(o,(d+3,0,c),v*vmat(i,1,c)*R(2*lam/eta[i]))         # (row . r) = -d/ds row, coefficient -2 lam chi r dV
    return o
def rmulH(r,i,g):            # g = (gamma_+, gamma_-, gamma'_+, gamma'_-)
    Yp=(X-Fr(1,2))*g[0]+Fr(1,2)*g[2]; Ym=(X-Fr(1,2))*g[1]+Fr(1,2)*g[3]; o={}
    def gmul(s,v,a):         # row times gamma_a(s): list of (power of s, row)
        g0,g1=(g[0],-Yp) if a=='m' else (g[1],Ym); L=[]
        if g0!=0: L.append((s,v*R(g0)))
        if g1!=0 and s==0: L.append((1,v*R(g1)))
        return L
    for (d,s,c),v in r.items():
        for A in 'mp':
            cc=c-(1 if A=='m' else -1); ga=g[2] if A=='m' else g[3]
            for m in range(4):
                if d+m<=4:
                    h=hmat(i,m,A,False,cc)
                    if h is not None:
                        for s2,w in gmul(s,v,A): add(o,(d+m,s2,cc),w*h*(-2))
                if d+m+1<=4 and m<=2 and ga!=0:
                    h=hmat(i,m,A,True,cc)
                    if h is not None: add(o,(d+m+1,s,cc),v*h*R(-ga))
            if i<2 and d+3<=4 and WRONG!='r':      # -2 lam r dh: once with gamma left of r, once right of it
                h=hmat(i,1,A,False,cc)
                if h is not None:
                    f=R(-1*(-2*lam)/eta[i])
                    for s2,w in gmul(s,v,A):
                        if s2==1: add(o,(d+3,0,cc),w*h*f*(-1))
                    if s==1:
                        for s2,w in gmul(0,v*(-1),A): add(o,(d+3,s2,cc),w*h*f)
        # gamma_z = mu (Y_- a + Y_+ a^*)
        for y,opn,sh in ((Ym,low,-1),(Yp,rai,1)):
            if y==0: continue
            cc=c-sh; o1,o2=bas(cc,2),bas(c,2)
            if not o1: continue
            A1=mat([(1,[opn])],o1,o2)
            for m in range(4):
                if d+m+1<=4:
                    h2,h1=hmat(i,m,'z',False,c),hmat(i,m,'z',False,cc)
                    if h1 is not None: add(o,(d+m+1,s,cc),v*A1*h1*R(-2*y))
                    if h2 is not None: add(o,(d+m+1,s,cc),v*h2*A1*R(-2*y))
    return o
def comm(r,i,g):
    a=rmulH(rmulV(r,i),i,g); b=rmulV(rmulH(r,i,g),i)
    for k,v in b.items(): add(a,k,v*(-1))
    return a
def entry(k2,k1,g):          # sum eps_ijk [V,H]_i ([V,H]_j - [U,H^]) V_k between <e,k2| and |e,k1>: list of orders 0..4, divided by lam
    ev=lambda N:(N,arb_mat([[ (1 if s[1]==(0,1) else -1 if s[1]==(1,0) else 0)/arb(2).sqrt() if s[1] in ((0,1),(1,0)) else arb(0) for s in bas(N,2)]])); out=[arb(0)]*5; r0={(0,0,k2):ev(k2)[1]}; e1=ev(k1)[1].transpose()
    for i in range(3):
        r1=comm(r0,i,g); hat=comm(r1,3,g)
        for j in range(3):
            if j==i: continue
            k=3-i-j; sg=1 if (i,j,k) in ((0,1,2),(1,2,0),(2,0,1)) else -1; r2=comm(r1,j,g)
            for q_,v in hat.items(): add(r2,q_,v*(-1))
            for (d,s,c),v in rmulV(r2,k).items():
                if s==0 and c==k1: out[d]=out[d]+sg*(v*e1)[0,0]/R(lam)
    return out
o_,z_=Fr(1),Fr(0)
def numbers(N):              # t_N, f_N, d_N; orders 0..3 contain zero; largest radius
    q=arb(2)**(arb(-3)/4)
    def sym(k2,k1,g,gc): a,b=entry(k2,k1,g),entry(k1,k2,gc); return [-(u-w) for u,w in zip(a,b)]
    a=sym(N+2,N,(o_,z_,o_,z_),(z_,o_,z_,o_)); b=sym(N+2,N,(o_,z_,z_,z_),(z_,o_,z_,z_)); c=sym(N,N,(z_,o_,o_,z_),(o_,z_,z_,o_))
    return -q*(a[4]-b[4]),-q*b[4]/R(E),q*c[4],all(x.contains(0) for L in (a,b,c) for x in L[:4]),max(x.rad().upper() for L in (a,b,c) for x in L)
bad_=0
def check(text,ok):
    global bad_
    print(('ok      ' if ok else 'FAILED  ')+text,flush=True); bad_+=(not ok)
def finish():
    print('time %.1f'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if bad_==0 else 'RESULT %d CHECKS FAILED'%bad_); sys.exit(0 if bad_==0 else 1)
if __name__=='__main__':
    NB=205; Q=[numbers(N) for N in range(NB+1)]; T=[x[0] for x in Q]; D=[x[2] for x in Q]; A=lambda s:arb(s); p=lambda N:arb(N)**(arb(7)/4)
    for N in range(6): print('   N %d  t_N %s  d_N %s  3 f_N/t_N %s'%(N,T[N].str(12,radius=False),D[N].str(12,radius=False),(3*Q[N][1]/T[N]).str(8,radius=False)))
    check('N <= %d: the orders 0 to 3 vanish and f_N = -t_N/3, within balls of radius below 1.2e-41'%NB,all(x[3] and (x[1]+x[0]/3).contains(0) and x[4]<arb('1.2e-41') for x in Q))
    check('the numbers printed in the paper for N <= 5',all(abs(T[N]-A(t))<A('0.6e-7') and abs(D[N]-A(d))<A('0.6e-7') for N,(t,d) in enumerate((('0.8754262','2.5015746'),('-0.0878223','-6.1481990'),('-0.0100527','0.0019085'),('-0.0025668','-0.0208674'),('-0.0007494','-0.0156305'),('-0.0001618','-0.0114380')))))
    check('the list (T) for N <= 4: 2 <= d_0 <= 3, .8 <= t_0 <= .95, d_1 <= -1, |t_1| <= .2, |d_2| <= .02, |t_2| <= .03, d_3 <= -.018, d_4 <= -.012',bool(A(2)<D[0]<A(3) and A('0.8')<T[0]<A('0.95') and D[1]<-1 and abs(T[1])<A('0.2') and abs(D[2])<A('0.02') and abs(T[2])<A('0.03') and D[3]<A('-0.018') and D[4]<A('-0.012')))
    check('d_2 > 0 and d_N < 0 for 3 <= N <= %d'%NB,bool(D[2]>0) and all(D[N]<0 for N in range(3,NB+1)))
    check('0.142702 <= N^(7/4)|d_N| <= 0.233568 for 3 <= N <= 203',all(A('0.142702')<abs(D[N])*p(N)<A('0.233568') for N in range(3,204)))
    check('t_N^2 <= 0.027605 d_N d_(N+2) for 3 <= N <= 203',all(T[N]**2<A('0.027605')*D[N]*D[N+2] for N in range(3,204)))
    for w in ('cross','r'):
        WRONG=w; CACHE.clear(); HC.clear(); Z=[numbers(N) for N in range(3)]
        check('control "%s": f_N = -t_N/3 is rejected for N = 0, 1, 2, and so is d_2 > 0'%w,not any((x[1]+x[0]/3).contains(0) for x in Z) and not Z[2][2]>0)
    finish()
