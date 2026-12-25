# Theorem on the two orders: the closed forms (AB) and D~_N = 8 D_N against finite matrices for the operators a, spins and volumes (floating point),
# and the limit of beta~_N/beta_N with 40 digits. Not used in the proof.
# K^c of the part with gamma_z contains mu kappa {V',h^z}, which comes from [R_z,gamma_z] = i kappa. Controls: without this term, and with the wrong sign, D~_1 = 8 D_1 fails.
import time
t0=time.time()
# ---------- finite matrices
import numpy as np, sys
NM=24     # cut in N
n=NM
a=np.diag(np.sqrt(np.arange(1,n)),1).astype(complex); I=np.eye(n)
s0=np.eye(2); sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1]).astype(complex)
def op(f,*sp):
    m=f
    for s in sp: m=np.kron(m,s)
    return m
def comm(A,B): return A@B-B@A
def anti(A,B): return A@B+B@A
def sqrtabs(q):
    w,v=np.linalg.eigh(q); w=np.where(abs(w)<1e-9,0,abs(w))**.5
    return (v*w)@v.conj().T
def qF(ad,al,Fp,Fm): return 1j*(ad@Fp-al@Fm)
# space Fock x sigma x tau ; with third spin tau''
A=op(a,s0,s0); Ad=A.conj().T
S=[op(I,x/2,s0) for x in(sx,sy,sz)]; T=[op(I,s0,x/2) for x in(sx,sy,sz)]
pm=lambda v:(v[0]+1j*v[1],v[0]-1j*v[1])
Sp,Sm=pm(S); Tp,Tm=pm(T)
Sz,Tz=S[2],T[2]
V0=sqrtabs(qF(Ad,A,Tp,Tm)); U=sqrtabs(qF(Ad,A,Sp+Tp,Sm+Tm))
A3=op(a,s0,s0,s0); A3d=A3.conj().T
S3=[op(I,x/2,s0,s0) for x in(sx,sy,sz)]; T3=[op(I,s0,x/2,s0) for x in(sx,sy,sz)]; X3=[op(I,s0,s0,x/2) for x in(sx,sy,sz)]
def tr3(M):
    d=n*4; return np.einsum('iaja->ij',M.reshape(d,2,d,2))
tau=[2*x for x in X3]                      # tau''
tau_p=tau[0]+1j*tau[1]; tau_m=tau[0]-1j*tau[1]
def hset(withsigma):
    Fp=pm(T3)[0]+pm(X3)[0]; Fm=pm(T3)[1]+pm(X3)[1]
    if withsigma: Fp=Fp+pm(S3)[0]; Fm=Fm+pm(S3)[1]
    R=sqrtabs(qF(A3d,A3,Fp,Fm))
    return {k:-2*tr3(t@R) for k,t in(('p',tau_p),('m',tau_m),('z',tau[2]))},R
h,R1=hset(False); hh,R2=hset(True)
W=A@Sm-Ad@Sp; w1=Sp@Tm-Sm@Tp                                      # w with F=tau/2
ww=.5*(pm(S3)[0]@tau_m-pm(S3)[1]@tau_p)                           # w''
X={k:-2*tr3(comm(t,ww)@R1) for k,t in(('p',tau_p),('m',tau_m),('z',tau[2]))}
# families
Vp=comm(W,V0); Vc=.5*comm(W,Vp)+comm(w1,V0)+1.5*Sz@V0
def fam(M,Xm):
    return M, comm(W,M), .5*comm(W,comm(W,M))+comm(w1,M)+1.5*Sz@M+Xm
def K3(H):   # K_xi = i[V_xi,H_xi] up to second order
    H0,H1,H2=H
    return (1j*comm(V0,H0), 1j*(comm(V0,H1)+comm(Vp,H0)), 1j*(comm(V0,H2)+comm(Vp,H1)+comm(Vc,H0)))
hz=fam(h['z'],X['z']); hm=fam(h['m'],X['m']); hp=fam(h['p'],X['p'])
Kz=K3(hz); Khz=1j*comm(U,hh['z'])
def perp(cp,cm):      # H_perp = 1/4({cp,h^-}+{cm,h^+}), cp,cm operators on Fock (functions of a) or numbers
    return tuple(.25*(anti(cp,hm[k])+anti(cm,hp[k])) for k in range(3)), .25*(anti(cp,hh['m'])+anti(cm,hh['p']))
E=np.zeros((n*4,n),complex)
for N in range(n):
    E[4*N+1,N]=2**-.5; E[4*N+2,N]=-2**-.5
def run(cp,cm,raw=False):
    Hp,Hhp=perp(cp,cm); Kp=K3(Hp); Khp=1j*comm(U,Hhp)
    Zpub=0;Snew=0
    for (P,Q,qh) in ((Kz,Kp,(Khz,Khp)),(Kp,Kz,(Khp,Khz))):       # first K from P, second from Q
        K0,K1,Kc=P; L0,L1,Lc=Q; Lh=qh[1]
        Zpub=Zpub+(Kc@(U-V0)@L1+Kc@Vp@L0+K0@Vc@L1)
        Snew=Snew+(K0@L1@Vc-K0@Lc@Vp+K1@Lc@V0-Kc@L1@V0+Kc@(L0-Lh)@Vp-K1@(L0-Lh)@Vc)
    f=lambda M:E.conj().T@(M-M.conj().T)@E
    g=lambda M:E.conj().T@M@E
    return (g(Zpub),g(Snew)) if raw else (f(Zpub),f(Snew))
# ---------- closed forms with mpmath
import mpmath as mp_
from mpmath import mp, mpf, root, sqrt as msqrt
mp.dps=40
v=lambda N:root(mpf(N),4) if N>0 else mpf(0)
D=lambda N:v(N+1)-v(N); w=lambda N:root(mpf(2)*(2*N+1),4); p=lambda N:D(N)*w(N)/2; cp=lambda N:2*p(N)*msqrt(mpf(N)*(N+1))/(2*N+1)
lp=lambda n:5*mpf(n)+msqrt(16*mpf(n)**2+9); lm=lambda n:5*mpf(n)-msqrt(16*mpf(n)**2+9)
al=lambda n:(root(lp(n),4)-root(lm(n),4))/(lp(n)-lm(n)) ; be=lambda n:root(lp(n),4)-al(n)*lp(n)
def eta(N): return -(4*msqrt(mpf(N)*(N+1))/(3*(2*N+1)))*((N+3)*al(N)+be(N)+(N-2)*al(N+1)+be(N+1)-v(N)-v(N+1)) if N>0 else mpf(0)
d=lambda N:root(mpf(2),4)*msqrt(mpf(2*N+1))*D(N)**3
def parts(N):
    N=mpf(N); L=N+1; sN,sL,sP=msqrt(N),msqrt(L),msqrt(L+1); u1=sL*p(N); u2=sL*p(L); e1=sN*cp(N); e2=sP*cp(L)
    A=[-8*cp(N)*D(N)*(sN*p(L)+sL*cp(N)), -8*p(N)*(v(L)*(u1-u2)+v(N)*(e1-e2)), 8*p(L)*(v(L)*(e1-e2)+v(N)*(u1-u2)), 8*p(L)*D(N)*(e1+u2),
       -mpf(16)/3*sL*p(L)*(w(L)-w(N))*D(N)*((13*L-3)*al(L)+be(L)-v(L)), -2*p(N)*eta(N)*(sN*(2*L*(p(L)-p(N))-5*p(L))+sL*((2*L+5)*cp(N)-2*msqrt(N*(L+1))*cp(L)))]
    B=[-8*cp(L)*D(L)*(sL*cp(L)+sP*p(N)), -8*p(L)*(v(L+1)*(e1-e2)+v(L)*(u1-u2)), 8*p(N)*(v(L+1)*(u1-u2)+v(L)*(e1-e2)), 8*p(N)*D(L)*(u1+e2),
       -mpf(16)/3*sL*p(N)*(w(L)-w(N))*D(L)*((13*L+3)*al(L)+be(L)-v(L)), -2*p(L)*eta(L)*(sL*((2*L-5)*cp(L)-2*msqrt(N*(L+1))*cp(N))+sP*(5*p(N)-2*L*(p(L)-p(N))))]
    return A,B
bt=lambda N:(sum(parts(N)[0])-sum(parts(N)[1]))/2
def bpub(N):
    L=mpf(N)+1; u1=msqrt(L)*p(N); u2=msqrt(L)*p(L); e1=u1*(2*L-2)/(2*L-1); e2=u2*(2*L+2)/(2*L+1)
    s1=-D(L)*(u1+e2)+(w(L)-v(L+1))*(u1-u2)+(w(L)-v(L))*(e1-e2); s2=-D(N)*(u2+e1)+(w(N)-v(N))*(u1-u2)+(w(N)-v(L))*(e1-e2)
    return (u2*s1-u1*s2)/msqrt(L)
bad_=0
def check(text,ok):
    global bad_
    print(('ok      ' if ok else 'FAILED  ')+text,flush=True); bad_+=(not ok)
def finish():
    print('time %.1f'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if bad_==0 else 'RESULT %d CHECKS FAILED'%bad_); sys.exit(0 if bad_==0 else 1)

m=n-6; pref=1j*2**-1.75*2**-.5; f=lambda M:E.conj().T@(M-M.conj().T)@E; D0=np.array([float(d(N)) for N in range(m)])
ext=Vp@h['z']+h['z']@Vp; Zd,Sd=run(-2j*A,2j*Ad); dd=-(pref*np.diag(Zd)).real[:m]
check('K V K: finite matrices give D_N for N < %d'%m,abs(dd/D0-1).max()<1e-8)
q8=[(4*pref*np.diag(Sd+f(-sg*ext@Khz@Vp))).real[:m]/D0 for sg in (1,0,-1)]
check('K K V: D~_N = 8 D_N for N < %d, largest relative difference %.0e'%(m,abs(q8[0]/8-1).max()),abs(q8[0]/8-1).max()<1e-8)
check('control: without the term from [R_z,gamma_z] D~_1/D_1 = %.4f, rejected'%q8[1][1],abs(q8[1][1]-8)>.5); check('control: with the wrong sign D~_1/D_1 = %.4f, rejected'%q8[2][1],abs(q8[2][1]-8)>.5)
one=np.eye(4*n); Z1,S1=run(2**.5*one,0*one,True); Z2,S2=run(0*one,2**.5*one,True); Zb=Z1-Z2.conj().T; Sb=S1-S2.conj().T
b=np.array([(pref*Zb[N+1,N]/(1j*2**.25)) for N in range(m)]); bb=np.array([(-4*pref*Sb[N+1,N]/(1j*2**.25)) for N in range(m)])
B0=np.array([float(bpub(N)) for N in range(m)]); B1=np.array([float(bt(N)) for N in range(m)]); sg=np.sign((b/B0)[0].real)
check('K V K: finite matrices give beta_N for N < %d'%m,abs(b*sg/B0-1).max()<1e-7); check('K K V: finite matrices give the closed form (AB) of beta~_N, largest relative difference %.0e'%abs(bb/B1-1).max(),abs(bb/B1-1).max()<1e-7)
print('   beta~_N:',[mp_.nstr(bt(N),8) for N in range(5)]); lim=4*(msqrt(3)-9); r=[bt(N)/bpub(N) for N in (10**4,10**6)]
check('beta~_N/beta_N at N = 10^4, 10^6: %s, %s; limit 4(sqrt3-9) = %s'%(mp_.nstr(r[0],9),mp_.nstr(r[1],9),mp_.nstr(lim,9)),abs(r[0]-lim)<1e-5 and abs(r[1]-lim)<1e-9)
x=mpf(10)**6; check('N^(9/4) beta~_N at N = 10^6 is close to (sqrt3-9)/64',abs(x**mpf('2.25')*bt(10**6)/((msqrt(3)-9)/64)-1)<1e-4)
check('beta~_N is not zero for N <= 1000 (floating point)',all(bt(N)<-abs(bpub(N)) for N in range(1001)))
finish()
