# Test in floating point, not used in the proof: the leading operator T_6 of Lemma 14 near the family F at finite spins, for K K V + h.c., x = 0.885, B = 0, entries N = 0 -> 1.
# The operator is built from Clebsch-Gordan coefficients with explicit right indices and general arcs (functions shared with cell_spins.py of the earlier repository).
# Prediction: T~ = j^(9/4) i 2^(1/4) lam^(3/4) sum_N beta~_N gamma_z (|N+1><N| gamma_+ - h.c.), gamma_z = t^* S_0 t + rho_0 tau/j, gamma_+ = sum q_i t_i,
# t_1 = r_1^*/sqrt(2 j_1), t_2 = r_2^*/sqrt(2 j_2), t_3 = r_3/sqrt(2 j_3), up to phases. Absolute values are compared, at j = 400 and 800, extrapolated in 1/j.
import sys, time
import numpy as np
from functools import lru_cache
from itertools import product
S=np.sqrt
@lru_cache(None)
def lst(a,b,c,n):
    if (a+b-c+n)%2 or min(a,b,c)<0: return (),{}
    L=[]
    for s in product((0,1),repeat=n):
        t=(a+b-c+n)//2-sum(s)
        for n1 in range(max(0,t-b),min(a,t)+1): L.append((n1,t-n1,s))
    return tuple(L),{v:i for i,v in enumerate(L)}
fl=lambda s,p,v:s[:p]+(v,)+s[p+1:]
def lower(v,a,b,n,edges=None):   # total J_- on a basis vector, list of (vector, coefficient)
    n1,n2,s=v; o=[]
    if n1<a: o.append(((n1+1,n2,s),S((n1+1)*(a-n1))))
    if n2<b: o.append(((n1,n2+1,s),S((n2+1)*(b-n2))))
    for p in range(n):
        if s[p]==0: o.append(((n1,n2,fl(s,p,1)),1.))
    return o
@lru_cache(None)
def hw(a,b,c,n):   # orthonormal basis of the highest weight vectors
    L,_=lst(a,b,c,n); H,hi=lst(a,b,c+2,n)
    if not L: return np.zeros((0,0))
    M=np.zeros((max(len(H),1),len(L)))
    ix={v:i for i,v in enumerate(L)}
    for v,k in hi.items():
        for w,x in lower(v,a,b,n):
            if w in ix: M[k,ix[w]]=x          # J_+ = (J_-)^T
    u,sv,vt=np.linalg.svd(M); r=(sv>1e-9*max(1,sv.max())).sum(); B=vt[r:].T
    if n==0 and B.shape[1]==1: B=B*np.sign(B[0,0])
    return B
def ladder(v,a,b,q):   # q = '1','2', or spinor index: (Jz, J+ image, J- image)
    n1,n2,s=v
    if q=='1': return a/2-n1,((n1-1,n2,s),S(n1*(a-n1+1))) if n1>0 else None,((n1+1,n2,s),S((n1+1)*(a-n1))) if n1<a else None
    if q=='2': return b/2-n2,((n1,n2-1,s),S(n2*(b-n2+1))) if n2>0 else None,((n1,n2+1,s),S((n2+1)*(b-n2))) if n2<b else None
    return .5-s[q],((n1,n2,fl(s,q,0)),1.) if s[q]==1 else None,((n1,n2,fl(s,q,1)),1.) if s[q]==0 else None
@lru_cache(None)
def dotp(a,b,c,n,q,r):   # J_q . J_r on the highest weight space
    L,ix=lst(a,b,c,n); M=np.zeros((len(L),)*2)
    for v,k in ix.items():
        M[k,k]+=ladder(v,a,b,q)[0]*ladder(v,a,b,r)[0]
        for x,y in ((1,2),(2,1)):
            e=ladder(v,a,b,r)[y]
            if e:
                f=ladder(e[0],a,b,q)[x]
                if f and f[0] in ix: M[ix[f[0]],k]+=.5*e[1]*f[1]
    B=hw(a,b,c,n); return B.T@M@B
@lru_cache(None)
def vol(a,b,c,n,asg):   # |(J1'xJ2').J'|^(1/2); asg[p] = edge that carries spinor p (0 = none); J' = J1'+J2'+J3' = -(sum of free spinors)
    d=hw(a,b,c,n).shape[1]; e1=['1']+[p for p in range(n) if asg[p]==1]; e2=['2']+[p for p in range(n) if asg[p]==2]; fr=[p for p in range(n) if asg[p]==0]
    AB=sum(dotp(a,b,c,n,x,y) for x in e1 for y in e2); BC=-sum((dotp(a,b,c,n,x,y) for x in e2 for y in fr),np.zeros((d,d)))
    Q=1j*(AB@BC-BC@AB); w,u=np.linalg.eigh((Q+Q.conj().T)/2); w=np.where(abs(w)<1e-9*max(abs(w).max(),1.),0,abs(w)); return (u*S(w))@u.conj().T
@lru_cache(None)
def emb(i,a,b,c,n,dl,p):   # standard isometry V_i -> V_i' x C2 (spin i changes by dl/2, new spinor at place p), in highest weight coordinates
    K=[a,b,c]; K[i-1]+=dl; K=tuple(K)
    L,_=lst(a,b,c,n); M,ix=lst(*K,n+1)
    if not L or not M: return K,None
    E=np.zeros((len(M),len(L))); ins=lambda s,v:s[:p]+(v,)+s[p:]
    def put(v,k,x):
        if v in ix: E[ix[v],k]+=x
        elif abs(x)>1e-12: raise ValueError('lost')
    for k,(n1,n2,s) in enumerate(L):
        if i<3:
            m,q=((n1,a) if i==1 else (n2,b)); up=lambda t:(t,n2) if i==1 else (n1,t)
            if dl==1: put((*up(m+1),ins(s,0)),k,-S((m+1)/(q+2))); put((*up(m),ins(s,1)),k,S((q+1-m)/(q+2)))
            else:
                if q-m>0: put((*up(m),ins(s,0)),k,S((q-m)/q))
                if m>0: put((*up(m-1),ins(s,1)),k,S(m/q))
        elif dl==1: put((n1,n2,ins(s,0)),k,-1.)
        else:
            put((n1,n2,ins(s,1)),k,S(c/(c+1)))
            for (w1,w2,t),x in lower((n1,n2,s),a,b,n): put((w1,w2,ins(t,0)),k,-x/S(c*(c+1)))
    return K,hw(*K,n+1).T@E@hw(a,b,c,n)
def add(d,k,v): d[k]=d[k]+v if k in d else v
@lru_cache(None)
def sing(a,b,c,n):   # add a singlet of two spinors at the places n, n+1
    L,_=lst(a,b,c,n); M,ix=lst(a,b,c,n+2); E=np.zeros((len(M),len(L)))
    for k,(x,y,s) in enumerate(L): E[ix[(x,y,s+(0,1))],k]=S(.5); E[ix[(x,y,s+(1,0))],k]=-S(.5)
    return hw(a,b,c,n+2).T@E@hw(a,b,c,n)
t0=time.time(); ARC={}
@lru_cache(None)
def em(q,dl,m):        # V_q -> V_{q+dl} x C2 on the weight vector m (m = 0..q)
    if dl==1: return ((m+1,0,-S((m+1)/(q+2))),(m,1,S((q+1-m)/(q+2))))
    return tuple(x for x in ((m,0,S((q-m)/q)),(m-1,1,S(m/q))) if x[2]>0)
wt=lambda i,q,r:q-r if i==3 else r
@lru_cache(None)
def left(i,j,a,b,c,n,p):
    o=[]; k=(a,b,c)
    for dj in (1,-1):
        k1=list(k); k1[j-1]+=dj; k1=tuple(k1); _,L1=emb(j,*k1,n-1,-dj,p)
        for di in (1,-1):
            k2=list(k1); k2[i-1]+=di; k2=tuple(k2); _,L2=emb(i,*k1,n-1,di,p)
            if L1 is None or L2 is None or not L1.size or not L2.size or not lst(*k2,n)[0]: continue
            o.append((dj,di,k1,k2,(-1 if di==1 else 1)*(-1 if dj==-1 else 1)*(L2@L1.T)))
    return o
def gst(st,i,j,n,p,c0=1.,o=None):      # g_ij on spinor p; keys (spins, right indices)
    o={} if o is None else o; A=ARC[i,j]
    for (k,r),v in st.items():
        for dj,di,k1,k2,L in left(i,j,*k,n,p):
            w=L@v
            for mj,Bp,x in em(k[j-1],dj,wt(j,k[j-1],r[j-1])):
                qi=k1[i-1]; mi=wt(i,qi,r[i-1])
                for m2 in (mi-1,mi,mi+1):
                    if not 0<=m2<=k2[i-1]: continue
                    for m,B,y in em(k2[i-1],-di,m2):
                        if m!=mi: continue
                        r2=list(r); r2[j-1]=wt(j,k1[j-1],mj); r2[i-1]=wt(i,k2[i-1],m2); add(o,(k2,tuple(r2)),c0*x*y*A[B,Bp]*w)
    return o
def G2(st,i,j,n,p): return gst(st,j,i,n,p,1j,gst(st,i,j,n,p,-1j))
def V2(st,n,asg): return {(k,r):vol(*k,n,asg)@v for (k,r),v in st.items()}
def H2(st,n,asg):
    s2={(k,r):sing(*k,n)@v for (k,r),v in st.items()}; o={}
    for i,j,k in ((1,2,3),(2,3,1),(3,1,2)):
        A=asg+(k,0)
        for w in (G2(V2(s2,n+2,A),i,j,n+2,n),V2(G2(s2,i,j,n+2,n),n+2,A)):
            for q,v in w.items(): add(o,q,2*(sing(*q[0],n).T@v))
    return o
def Kap(st,A):
    x=V2(H2(st,2,A),2,A); y=H2(V2(st,2,A),2,A); o={}
    for q,v in x.items(): add(o,q,1j*v)
    for q,v in y.items(): add(o,q,-1j*v)
    return o
bad_=0
def check(text,ok):
    global bad_
    print(('ok      ' if ok else 'FAILED  ')+text,flush=True); bad_+=(not ok)
def finish():
    print('time %.1f'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if bad_==0 else 'RESULT %d CHECKS FAILED'%bad_); sys.exit(0 if bad_==0 else 1)

def Pr(f,r): e={(f,r):sing(*f,0)@np.ones(1)}; return [Kap(e,(k,0)) for k in (1,2,3)]
def Yr(f,z3):          # sum_jk eps_ijk (K_j-K^) V_k |e f>
    r={1:{},2:{},3:{}}; e=sing(*f,0)@np.ones(1)
    for k in (1,2,3):
        v={(f,z3):vol(*f,2,(k,0))@e}; Kh=Kap(v,(0,0))
        for j in (1,2,3):
            if j==k: continue
            i=6-j-k; sg=1 if (i,j,k) in ((1,2,3),(2,3,1),(3,1,2)) else -1
            for q,w in Kap(v,(j,0)).items(): add(r[i],q,sg*w)
            for q,w in Kh.items(): add(r[i],q,-sg*w)
    return r
def MM(P1,Y0): return -8j*sum(P1[i-1][q].conj()@v for i in (1,2,3) for q,v in Y0[i].items() if q in P1[i-1])
def entry(f0,r0,dN,r1):          # sums over the final spins: plain, times j'-j
    P0=Pr(f0,r0); Y0=Yr(f0,r0); Z=np.zeros(2,complex)
    for b1 in range(-4,5):
        for b2 in range(-4,5):
            b3=b1+b2-2*dN; h=(f0[0]+b1,f0[1]+b2,f0[2]+b3)
            if abs(b3)>4 or (b1+b2+b3)%2 or not hw(*h,0).size: continue
            w=MM(Pr(h,r1),Y0)+np.conj(MM(P0,Yr(h,r1))); Z+=w*np.array([1,(b1+b2)/2])
    return Z
X0=.885; Js=[400,800]; be=1.6753652; res={}
for J in Js:
    a0=int(round(X0*J))*2; c0=2*J; x=a0/c0; y=1-x; lam=x*y; A=np.arccos(x/(2-x)); B=0.; C=A+np.pi; E=lambda t:np.exp(1j*t)
    for (i,j),t in (((1,2),A),((2,3),B),((3,1),C)): ARC[i,j]=np.diag([E(t),E(-t)]); ARC[j,i]=ARC[i,j].conj().T
    f0=(a0,c0-a0,c0); q=[2*(E(A)-E(-C)),2*(E(B)-E(-A)),2*(E(C)-E(-B))]; S_=np.array([[np.sin(B),-1j*E(-A),1j*E(C)],[1j*E(A),np.sin(C),-1j*E(-B)],[-1j*E(-C),1j*E(B),np.sin(A)]]); r0=np.cos(B)-np.cos(C)
    nm=[(2*x*J)**-.5,(2*y*J)**-.5,(2*J)**-.5]; pre=J**2.25*2**.25*lam**.75*be; o=[]
    Z1=entry(f0,(0,0,0),1,(1,0,0)); Z2=entry(f0,(0,0,0),1,(0,1,0)); o+=[abs(Z1[1])/(pre*abs(q[0]*r0)*nm[0]),abs(Z2[1])/(pre*abs(q[1]*r0)*nm[1])]
    o+=[abs(entry(f0,(0,0,0),1,(1,1,1))[0])/(pre*abs(q[0]*S_[2,1]+q[1]*S_[2,0])*nm[0]*nm[1]*nm[2]),abs(entry(f0,(0,1,0),1,(2,0,0))[0])/(pre*abs(q[0]*S_[1,0]*2**.5)*nm[0]**2*nm[1])]
    o+=[abs(Z1[0])/J**1.75,abs(Z2[0])/J**1.75,abs(entry(f0,(0,0,0),1,(1,1,1))[0])/(pre*abs(q[0]*S_[2,1])*nm[0]*nm[1]*nm[2])]; res[J]=o; print('   j = %d:'%J,np.round(o,5),flush=True)
ex=lambda i:2*res[800][i]-res[400][i]
check('coefficient of rho_0 tau, n_1 0 -> 1: %.5f of the prediction'%ex(0),abs(ex(0)-1)<2e-3); check('coefficient of rho_0 tau, n_2 0 -> 1: %.5f of the prediction'%ex(1),abs(ex(1)-1)<2e-3)
check('cubic term (0,0,0) -> (1,1,1), two terms that interfere: %.5f of the prediction'%ex(2),abs(ex(2)-1)<2e-3); check('cubic term (0,1,0) -> (2,0,0): %.5f of the prediction'%ex(3),abs(ex(3)-1)<2e-3)
check('T_4 = 0: the plain sums divided by j^(7/4) fall like 1/j',res[800][4]<.55*res[400][4] and res[800][5]<.55*res[400][5])
check('control: rho_0 replaced by 1 is rejected',abs(ex(0)*r0-1)>.5); check('control: one of the two interfering terms left out is rejected',abs(ex(6)-1)>.05)
finish()
