# Test in floating point, not used in the proof: t_0, d_0, f_0 of the printed order K K V + h.c. from the operator at finite spins, in an explicit magnetic basis.
# No 6j symbols, no recoupling coefficients, no oscillators, no expansion at large spins, no formula of the paper except the definition of the operator.
# An invariant vector of (j1,j2,j3) and p spinors is represented by its component with m3 = -j3: a highest weight vector of weight j3 in V_j1 x V_j2 x (C^2)^p;
# coordinates a = j1-m1, b = j2-m2, bits (1 = down), a+b+sum(bits) = j1+j2+p/2-j3.  h_AB = c^-1 (l_A r_B + l^c_A r^c_B) c^-1, l^c = (l1*,-l0*), c = (2j+1)^(1/2).
# V' = |(J1' x J2').F|^(1/2);  H_i = -2 sum_k <e''|{G_k.tau'', V_ik}|e''>;  K_i = i[V_i,H_i];  T~ = -8i <e|eps^ijk K_i(K_j-K^)V_k|e> + h.c.;  T = 2i <e|eps^ijk K_i(V-V_j)K_k|e>.
# x = 3/4, N = 0, j = 40 and 80, extrapolated in 1/j, two sets of random arcs with gamma_z = 0. About half a minute.
import sys, time, functools
import numpy as np
import scipy.sparse as sps
t0=time.time(); rt=np.sqrt
def Lof(q,p): L2=q[0]+q[1]+p-q[2]; assert L2%2==0; return L2//2
ONES={p:np.array([bin(s).count('1') for s in range(2**p)]) for p in range(0,5)}
def bgrid(M,p,n):       # b = M-|s|-a on the array (s,a), a = 0..n-1
    return M-ONES[p][:,None]-np.arange(n)[None,:]
def fit(X,n):
    if X.shape[1]>=n: return X[:,:n]
    return np.hstack([X,np.zeros((X.shape[0],n-X.shape[1]),complex)])
def pos(z): return np.where(z>0,z,0)
# ladder operators of edges 1,2 on a component array X with a+b+|s| = M; returns (new array, new M)
def l0(X,M,q,i,p):  n=X.shape[1]; return (X*rt(pos((q-np.arange(n))[None,:] if i==1 else q-bgrid(M,p,n))),M)
def l0s(X,M,q,i,p): n=X.shape[1]; return (X*rt(pos((q+1-np.arange(n))[None,:] if i==1 else q+1-bgrid(M,p,n))),M)
def l1(X,M,q,i,p):
    n=X.shape[1]
    if i==1: Y=np.zeros_like(X); Y[:,:-1]=X[:,1:]*rt(np.arange(1,n))[None,:]; return Y,M-1
    return X*rt(pos(bgrid(M,p,n))),M-1
def l1s(X,M,q,i,p):
    n=X.shape[1]
    if i==1: Y=np.zeros((X.shape[0],n+1),complex); Y[:,1:]=X*rt(np.arange(1,n+1))[None,:]; return Y,M+1
    X=fit(X,n+1); return X*rt(pos(bgrid(M,p,n+1)+1))*(bgrid(M,p,n+1)>=0),M+1
def Kminus(X,M,q,p):    # (J1+J2+sum S)_- on component arrays: M -> M+1.  J_- = l1* l0
    n=X.shape[1]; Y=np.zeros((X.shape[0],n+1),complex); a=np.arange(n); Y[:,1:]+=X*rt(pos((q[0]-a)*(a+1)))[None,:]; b=bgrid(M,p,n); Y[:,:n]+=X*rt(pos((q[1]-b)*(b+1)))*(b>=0)
    for k in range(p):
        bit=1<<(p-1-k)
        for s in range(2**p):
            if not s&bit: Y[s|bit,:n]+=X[s]
    return Y
def rop(kind,B,q,n,i):  # right oscillators; n = number of quanta in the 'wrong' mode (r1 for i=1,2; r0 for i=3). kind 'r' or 'rs'. returns (factor,new n)
    wrong=(B==1) if i!=3 else (B==0)
    if kind=='r': return (rt(n),n-1) if wrong else (rt(q-n),n)
    return (rt(n+1),n+1) if wrong else (rt(q-n+1),n)
def add(o,k,X):
    if k in o:
        n=max(o[k].shape[1],X.shape[1]); o[k]=fit(o[k],n)+fit(X,n)
    else: o[k]=X
def hinv(st,i,p,k):     # (h_i^-1)_{BA} on spinor k: output dict (key,B) -> array with p-1 spinors.   h^-1 = [[h11,-h01],[-h10,h00]]
    o={}; bit=p-1-k; idx=[np.array([s for s in range(2**p) if (s>>bit)&1==A]) for A in (0,1)]
    for (q,n),X in st.items():
        L=Lof(q,p); XA=[X[idx[0]],X[idx[1]]]; qi=q[i-1]
        if i==3 and qi>0: KX=Kminus(X,L,q,p); KA=[KX[idx[0]],KX[idx[1]]]
        for A in (0,1):
            M=L-A
            for B in (0,1):
                # h^-1_{BA}: (0,0): h11 = l1 r1 + l0* r0*;  (0,1): -h01 = -l0 r1 + l1* r0*;  (1,0): -h10 = -l1 r0 + l0* r1*;  (1,1): h00 = l0 r0 + l1* r1*
                low=('l1' if A==0 else 'l0',1-B, 1 if A==B else -1); up=('l0s' if A==0 else 'l1s',B,1)
                for (name,rb,sg),dq in ((low,-1),(up,1)):
                    if qi+dq<0: continue
                    f,n2=rop('r' if dq<0 else 'rs',rb,qi,n[i-1],i)
                    if f==0: continue
                    if i<3: Y,M2=LOP[name](XA[A],M,qi,i,p-1)
                    else:
                        if name=='l1': Y,M2=XA[A]*rt(qi),M
                        elif name=='l0': Y,M2=KA[A]*(-1/rt(qi)),M+1
                        elif name=='l1s': Y,M2=XA[A]*rt(qi+1),M
                        else: continue
                    q2=list(q); q2[i-1]+=dq; n3=list(n); n3[i-1]=n2; assert M2==Lof(q2,p-1); add(o,((tuple(q2),tuple(n3)),B),Y*(sg*f/rt((qi+1)*(qi+dq+1))))
    return o
LOP={'l0':l0,'l1':l1,'l0s':l0s,'l1s':l1s}
def hmul(o,i,p,k):      # (h_i)_{AB}, inert index B -> new left spinor at position k (p = number of spinors after)
    out={}; bit=p-1-k; ins=[np.array([((s>>bit)<<(bit+1))|(A<<bit)|(s&((1<<bit)-1)) for s in range(2**(p-1))]) for A in (0,1)]
    for ((q,n),B),X in o.items():
        M=Lof(q,p-1); qi=q[i-1]
        for A in (0,1):     # h_AB = l_A r_B + l^c_A r^c_B, l^c = (l1*,-l0*), r^c = (r1*,-r0*)
            for name,rb,sg,dq in (('l0' if A==0 else 'l1',B,1,-1),('l1s' if A==0 else 'l0s',1-B,(1 if A==0 else -1)*(1 if B==0 else -1),1)):
                if qi+dq<0: continue
                f,n2=rop('r' if dq<0 else 'rs',rb,qi,n[i-1],i)
                if f==0: continue
                if i<3: Y,M2=LOP[name](X,M,qi,i,p-1)
                else:
                    if name=='l1': Y,M2=X*rt(qi),M
                    elif name=='l0': Y,M2=Kminus(X,M,q,p-1)*(-1/rt(qi)),M+1
                    elif name=='l1s': Y,M2=X*rt(qi+1),M
                    else: continue
                q2=list(q); q2[i-1]+=dq; n3=list(n); n3[i-1]=n2; L2=Lof(q2,p); assert M2+A==L2; Z=np.zeros((2**p,L2+1),complex); Y=fit(Y,L2+1); Z[ins[A]]=Y*(sg*f/rt((qi+1)*(qi+dq+1))); add(out,(tuple(q2),tuple(n3)),Z)
    return out
ARC={}
def gop(st,i,j,p,k,c0=1.):  # g_ij = h_i a_ij h_j^-1 on spinor k
    o=hinv(st,j,p,k); m={}; A=ARC[i,j]
    for (key,B),X in o.items():
        for B2 in (0,1):
            if A[B2,B]!=0: add(m,(key,B2),X*(A[B2,B]*c0))
    return hmul(m,i,p,k)
VC={}; GC={}
def lad(n,q):          # J_+, J_-, J_z of one edge on the numbers 0..n-1 of down quanta (q = 2j)
    a=np.arange(n); f=rt(pos((a+1)*(q-a)))[:-1]; return {'+':sps.diags(f,1,(n,n),format='csr'),'-':sps.diags(f,-1,(n,n),format='csr'),'z':sps.diags(q/2-a,0,format='csr')}
SP={'+':sps.csr_matrix([[0,1.],[0,0]]),'-':sps.csr_matrix([[0,0],[1.,0]]),'z':sps.csr_matrix([[.5,0],[0,-.5]])}
def gens(q1,q2,n,p,asg):   # sparse J1', J2', F on (s,a,b), a,b = 0..n-1
    key=(q1,q2,n,p,asg)
    if key not in GC:
        kr=lambda *L:functools.reduce(lambda x,y:sps.kron(x,y,format='csr'),L); I=lambda m:sps.identity(m,format='csr'); A,B=lad(n,q1),lad(n,q2); G={}
        for who in (1,2,0):
            for op in '+-z':
                M=sps.csr_matrix((2**p*n*n,)*2)
                if who==1: M=M+kr(I(2**p),A[op],I(n))
                if who==2: M=M+kr(I(2**p),I(n),B[op])
                for k in range(p):
                    if asg[k]==who: M=M+kr(I(2**k),SP[op],I(2**(p-1-k)),I(n*n))
                G[who,op]=M.tocsr()
        if len(GC)>40: GC.clear()
        GC[key]=G
    return GC[key]
def volmat(q,p,asg):
    key=(q,p,asg)
    if key not in VC:
        L=Lof(q,p); n=L+3; G=gens(q[0],q[1],n,p,asg); st=[(s,a) for s in range(2**p) for a in range(L+1) if 0<=L-ONES[p][s]-a<=q[1] and a<=q[0]]; ix=np.array([(s*n+a)*n+L-int(ONES[p][s])-a for s,a in st]); R=0
        # (A x B).C = (i/2)[(A_z B_+ - A_+ B_z)C_- - (A_z B_- - A_- B_z)C_+ + (A_+ B_- - A_- B_+)C_z];  R = real antisymmetric matrix, Q' = -+ i R
        for x,y,z,sg in (('z','+','-',1),('+','z','-',-1),('z','-','+',-1),('-','z','+',1),('+','-','z',1),('-','+','z',-1)): R=R+.5*sg*(G[1,x]@(G[2,y]@G[0,z][:,ix]))[ix]
        R=R.toarray(); assert abs(R+R.T).max()<1e-9*(1+abs(R).max())
        w,U=np.linalg.eigh(R.T@R); wm=max(w[-1],1e-300); w=np.where(w<1e-11*wm,0,w); f=np.where(w>0,np.where(w>0,w,1)**.25,0.); V=(U*f)@U.T; VC[key]=(np.array([s for s,a in st]),np.array([a for s,a in st]),V)
    return VC[key]
def vop(st,p,asg):
    o={}
    for (q,n),X in st.items(): s,a,V=volmat(q,p,asg); Y=np.zeros_like(X); Y[s,a]=V@X[s,a]; o[q,n]=Y
    return o
def lin(*L):
    o={}
    for c,st in L:
        for k,X in st.items(): add(o,k,c*X)
    return o
def tens(st):     # x e''
    o={}
    for (q,n),X in st.items(): Z=np.zeros((4*X.shape[0],X.shape[1]+1),complex); Z[1::4,:-1]=X/rt(2); Z[2::4,:-1]=-X/rt(2); o[q,n]=Z
    return o
def cont(st): return {k:((X[1::4]-X[2::4])/rt(2))[:,:-1] for k,X in st.items()}
PAIR={1:(2,3),2:(3,1),3:(1,2)}
def Gk(st,k,p): i,j=PAIR[k]; return lin((1,gop(st,i,j,p,p-1,-1j)),(1,gop(st,j,i,p,p-1,1j)))
def Hop(st,i):    # i = 0: no index
    X=tens(st); GX={k:Gk(X,k,4) for k in (1,2,3)}; o=[]
    for k in (1,2,3): A=(i,0,k,0); o+=[(-2,cont(vop(GX[k],4,A))),(-2,cont(Gk(vop(X,4,A),k,4)))]
    return lin(*o)
def Kop(st,i): A=(i,0); return lin((1j,vop(Hop(st,i),2,A)),(-1j,Hop(vop(st,2,A),i)))
def dot(u,v): return sum((k[0][2]+1)*np.vdot(   # |Psi|^2 = (2 j3+1)|component m3 = -j3|^2
    fit(u[k],max(u[k].shape[1],v[k].shape[1])),fit(v[k],max(u[k].shape[1],v[k].shape[1]))) for k in u if k in v)
EPS=[(1,2,3,1),(2,3,1,1),(3,1,2,1),(3,2,1,-1),(2,1,3,-1),(1,3,2,-1)]
def P(E): return {i:Kop(E,i) for i in (1,2,3)}
def Ys(E):
    r={1:[],2:[],3:[]}
    for k in (1,2,3):
        v=vop(E,2,(k,0)); Kh=Kop(v,0)
        for i,j,k2,s in EPS:
            if k2==k: r[i]+=[(s,Kop(v,j)),(-s,Kh)]
    return {i:lin(*r[i]) for i in r}
def inv(q):       # normalised invariant vector of three spins: highest weight vector (sum over a+b = N): J_+ v = 0
    L=Lof(q,0); v=np.zeros((1,L+1),complex); v[0,0]=1
    for a in range(L): b=L-a; v[0,a+1]=-v[0,a]*rt(b*(q[1]-b+1))/rt((a+1)*(q[0]-a))
    v*=rt(1/np.vdot(v,v).real/(q[2]+1)); return v
def su(s): s=np.array(s); return np.array([[rt(1-s@s)+1j*s[2],1j*s[0]+s[1]],[1j*s[0]-s[1],rt(1-s@s)-1j*s[2]]])
def setarcs(S):
    for (i,j),s in zip(((1,2),(2,3),(3,1)),S): ARC[i,j]=su(s); ARC[j,i]=ARC[i,j].conj().T
bad_=0
def check(text,ok):
    global bad_
    print(('ok      ' if ok else 'FAILED  ')+text,flush=True); bad_+=(not ok)
def finish():
    print('time %.1f'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if bad_==0 else 'RESULT %d CHECKS FAILED'%bad_); sys.exit(0 if bad_==0 else 1)
rng=np.random.default_rng(11); LIM={}
a,b=rng.normal(size=3)*.3,rng.normal(size=3)*.3; A,B=su(a),su(b)
for ij,m in (((1,2),A),((2,3),B),((3,1),(A@B).conj().T)): ARC[ij]=m; ARC[ij[::-1]]=m.conj().T
q=(5,4,5); E=tens({(q,(1,2,1)):inv(q)}); dist=lambda u,v:max(abs(X).max() for X in lin((1,u),(-1,v)).values())
check('g12 g21 = 1, g12 g23 g31 = 1 if a12 a23 a31 = 1, and g12, g31 on two spinors commute, at small spins',max(dist(gop(gop(E,2,1,2,1),1,2,2,1),E),dist(gop(gop(gop(E,3,1,2,1),2,3,2,1),1,2,2,1),E),dist(gop(gop(E,1,2,2,0),3,1,2,1),gop(gop(E,3,1,2,1),1,2,2,0)))<1e-12)
x=3/4; lam=x*(1-x); Ns=[0]; Js=[40,80]; arcs=[]
for _ in range(2): s=rng.normal(size=(3,3))*.25; s[2,2]=-s[0,2]-s[1,2]; arcs.append(s)
res={}
for J in Js:
    for N in Ns:
        q1=round(2*J*x); f=(q1,2*J-q1,2*J-2*N); val={}
        for w,s in enumerate(arcs):
            setarcs(s); gam=2*s.sum(0); Gam=2*((1-x)*s[1]-x*s[2]); gp=gam[0]+1j*gam[1]; Gp=Gam[0]+1j*Gam[1]; z=(0,0,0); Ef=tens({(f,z):inv(f)}); Pf,Yf=P(Ef),Ys(Ef)
            for dN in (0,2):
                S={}
                for b1 in range(-2,3):
                    for b2 in range(-2,3):
                        b3=b1+b2-2*dN; h=(f[0]+b1,f[1]+b2,f[2]+b3)
                        if abs(b3)<=2: S[h,z]=inv(h)
                ES=tens(S); PS=P(ES); YS=Ys(ES); U=-8j*sum(dot(PS[i],Yf[i]) for i in (1,2,3)); W=-8j*sum(dot(Pf[i],YS[i]) for i in (1,2,3)); K=2j*sum(s_*(dot(PS[i],vop(Pf[k],2,(0,0)))-dot(PS[i],vop(Pf[k],2,(j,0)))) for i,j,k,s_ in EPS); val[w,dN]=((U+np.conj(W))/(lam*(J/lam)**1.75),K/(lam*(J/lam)**1.75),gp,Gp)
        VC.clear()
        for op in (0,1):
            d=[val[w,0][op]/(2*2**.5*lam*(np.conj(val[w,0][2])*val[w,0][3]).imag) for w in (0,1)]; M=np.array([[val[w,2][3],(1-2*x)*val[w,2][2]] for w in (0,1)]); r=np.array([val[w,2][op]/(2**.5*1j*lam*val[w,2][2]) for w in (0,1)])
            tf=np.linalg.solve(M,r) if x!=.5 else np.array([r[0]/M[0,0],r[1]/M[1,0]]); res[J,N,op]=np.array([d[0],d[1],tf[0],tf[1]]); print('J %d N %d %s: d %s %s  t %s  %s %s  time %.0f'%(J,N,('KKV','KVK')[op],np.round(d[0],7),np.round(d[1],7),np.round(tf[0],7),'f' if x!=.5 else 't2',np.round(tf[1],7),time.time()-t0),flush=True)
if len(Js)>1:
    for N in Ns:
        for op in (0,1):
            T=[res[J,N,op] for J in Js]; js=Js[:]
            while len(T)>1: k=len(js)-len(T)+1; T=[(js[i+k]*T[i+1]-js[i]*T[i])/(js[i+k]-js[i]) for i in range(len(T)-1)]
            LIM[N,op]=T[0]; print('LIMIT N %d %s: d %s %s  t %s  f %s'%(N,('KKV','KVK')[op],*[np.round(v,6) for v in T[0]]))

v=LIM[0,0]; w=LIM[0,1]; t0_,d0_=0.875426241514,2.50157462339
check('K K V: d_0 = %.4f, %.4f from two sets of arcs, 2.5016 within 1 percent'%(v[0].real,v[1].real),max(abs(v[0]-d0_),abs(v[1]-d0_))<.025)
check('K K V: t_0 = %.4f, 0.8754 within 1.5 percent'%v[2].real,abs(v[2]-t0_)<.013)
check('K K V: f_0 = %.4f, -t_0/3 = -0.2918 within 1.5 percent'%v[3].real,abs(v[3]+t0_/3)<.0045)
check('K V K: d_0 = %.4f, %.4f, -0.8534 within 1 percent'%(w[0].real,w[1].real),max(abs(w[0]+.853377),abs(w[1]+.853377))<.0085)
check('control: the number 8*0.8534 = 6.827 for d_0 (a mere rescaling of the other order) is rejected',abs(v[0]-6.827)>1)
check('control: f_0 = 0 is rejected',abs(v[3])>.2)
finish()
