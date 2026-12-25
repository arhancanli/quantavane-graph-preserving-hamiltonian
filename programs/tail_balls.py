# The same tail once more, for all N >= 16, without the bound proved by hand: exact coefficients b_n, n < 18, and a bound of |B(z)| on |z| = 1/5
# in ball arithmetic on 40 arcs; then the numbers for N <= 18 in balls from the same operators. Control that must be rejected: the order K V K.
import sys, time; import cell_series as cs
from cell_series import *
from flint import acb
cs.PREC=44; RHO=Fr(1,5); KM=[0]
class E2:                      # y^p * A, A a ball that contains the values on one arc of the circle; exact zero: A = None
    __slots__=('p','A')
    def __init__(s,p,A): s.p=p; s.A=A
    def __add__(s,o):
        if s.A is None: return o
        if o.A is None: return s
        if s.p>o.p: s,o=o,s
        d=o.p-s.p; assert d%2==0; return E2(s.p,s.A+(o.A*ZZ**(d//2) if d else o.A))
    def __neg__(s): return s if s.A is None else E2(s.p,-s.A)
    def __sub__(s,o): return s+(-o)
    def __mul__(s,o): return E2(0,None) if s.A is None or o.A is None else E2(s.p+o.p,s.A*o.A)
def pw(w,al):                  # (1+w)^al, principal; real part of 1+w must be positive
    b=1+w; assert (b.real>0) is True or b.real>0; return (b.log()*(acb(al.numerator)/al.denominator)).exp()
class Arc:
    name='arc'
    def one(s,k): KM[0]=max(KM[0],abs(k)); assert abs(k)*RHO<1; return acb(Fr(k).numerator)/Fr(k).denominator*ZZ
    def ok(s,k): return True
    def c(s,f): f=Fr(f); return E2(0,None) if f==0 else E2(0,acb(f.numerator)/f.denominator)
    def sq(s,k): return E2(-1,pw(s.one(k),Fr(1,2)))
    def v(s,k): return E2(0,pw(s.one(k),Fr(1,4)))
    def w3(s,m): return E2(2,acb(2).sqrt()/4*pw(s.one(Fr(m)+Fr(1,2)),Fr(-3,4)))
    def ab(s,k):
        n=1+s.one(k); i=acb(0,1); assert (k*k+Fr(9,16))*RHO**2<1; r=pw((k+i*3/4)*ZZ,Fr(1,2))*pw((k-i*3/4)*ZZ,Fr(1,2)); u=(5*n+4*r)/9; P=pw(u-1,Fr(1,4)); M=pw(s.one(k-1),Fr(1,4))*pw(s.one(k+1),Fr(1,4))/P; R3=acb(3).sqrt(); al=(R3*P-M)/(8*r); return E2(2,al),E2(0,R3*P-al*9*u)
def vals(sel): X=cs.setup()[0 if sel=='KKV' else 1]; s2,s0,bad=numbers(X); return s2,s0,bad
# ---------- main part
t0=time.time()
bad_=0
def check(text,ok):
    global bad_
    print(('ok      ' if ok else 'FAILED  ')+text,flush=True); bad_+=(not ok)
def finish():
    print('time %.1f'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if bad_==0 else 'RESULT %d CHECKS FAILED'%bad_); sys.exit(0 if bad_==0 else 1)
def run(N0,arcs,sel):
    q=arb(2)**(arb(-3)/4)*(1 if sel=='KKV' else arb(-1)/8); n1=18; cs.RG=Series(); ex=vals(sel); sq2,sq3=arb(2).sqrt(),arb(3).sqrt(); fl=lambda c:sum(arb(fmpq(z))*w for z,w in zip(c,(arb(1),sq2,sq3,sq2*sq3))); b=[]
    for e in ex[:2]:
        L=dict(e.coeffs(2*n1-4)); assert min(L)+cs.PREC>2*n1-4; b.append([(fl(L[2*n-4]) if 2*n-4 in L else arb(0)) for n in range(n1)]); assert not [p for p,c in L.items() if any(x!=0 for x in c) and (p<6 or p%2)]
    global ZZ
    cs.RG=Arc(); M=[arb(0),arb(0)]; pi=arb.pi(); w=pi/arcs/2
    for a in range(arcs):       # upper half circle; the lower one by complex conjugation
        th=pi*(2*a+1)/(2*arcs); th=arb(th.mid(),(w+th.rad()).upper()); ZZ=acb(th.cos(),th.sin())*RHO.numerator/RHO.denominator; r=vals(sel)
        for i in (0,1): B=r[i]; assert B.p%2==0; m=(abs(B.A)*(arb(1)/5)**((B.p+4)//2)).upper(); M[i]=arb(max(M[i].upper(),m))
    rng=[]
    for i,nm,sg in ((0,'t',-1),(1,'d',1)):
        lo=hi=None; pcs=64
        for k in range(pcs):    # the balls cover [0,1/N0] and overlap
            z=arb((arb(2*k+1)/(2*pcs*N0)).mid(),(arb(1)/(2*pcs*N0)*arb('1.0000001')).upper()); v=arb(0)
            for n in reversed(range(5,n1)): v=v*z+b[i][n]
            zu=arb((arb(k+1)/(pcs*N0)).upper()); rem=M[i]*arb(5)**n1*zu**(n1-5)/(1-5*zu); v=(v+arb(0,rem.upper()))*q*sg; lo=v.lower() if lo is None else min(lo,v.lower()); hi=v.upper() if hi is None else max(hi,v.upper())
        rng.append((lo,hi)); print('   %s, N >= %d: N^(7/4) %s_N in [%s, %s]; bound of |B| on |z| = 1/5: %s'%(sel,N0,nm,lo.str(8,radius=False),hi.str(8,radius=False),M[i].str(5,radius=False)),flush=True)
    return rng,M
(t,d),M=run(16,40,'KKV'); check('|B| <= 17.9 and 3.4 on |z| = 1/5',M[0]<arb('17.9') and M[1]<arb('3.4'))
check('N >= 16: N^(7/4) t_N in [0.0002,0.0265], N^(7/4) d_N in [-0.23458,-0.21934]',t[0]>arb('0.0002') and t[1]<arb('0.0265') and d[0]>arb('-0.23458') and d[1]<arb('-0.21934'))
check('so t_N^2 <= 0.018 d_N d_(N+2) for N >= 16',(t[1]/d[1])**2*(arb(9)/8)**(arb(7)/4)<arb('0.0181'))
q=arb(2)**(arb(-3)/4); T,D=[],[]
for N in range(19): cs.RG=Ball(N); s2,s0,_=vals('KKV'); T.append(-q*s2); D.append(q*s0)
check('signs of d_N for N = 0..18: + - + and then -',all((D[N]>0) if N in (0,2) else (D[N]<0) for N in range(19)))
check('3 <= N <= 16: t_N^2 <= 0.028 d_N d_(N+2) and 0.1427 <= N^(7/4)|d_N| <= 0.2349',all(T[N]**2<arb('0.028')*D[N]*D[N+2] and arb('0.1427')<abs(D[N])*arb(N)**(arb(7)/4)<arb('0.2349') for N in range(3,17)))
(t,d),M=run(16,40,'KVK'); check('control KVK: d_N <= -.2 N^(-7/4) is rejected',not d[1]<arb('-0.20'))
finish()
