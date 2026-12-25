# Lemma 13, the point p = 0.115 (x = 0.885), B = 0, C = A + pi, tan(A/2) = sqrt p: all inequalities in ball arithmetic (python-flint).
# The zeros are enclosed by a sign change (real zero) and by the quadratic that is left; the eigenvector comes from the 3x3 equations; nothing is iterated.
# Controls that must fail: p = 1/9, where delta is not positive, and p = 0.120, where delta > 5/36.
import sys, time
from flint import arb, acb, ctx
ctx.prec=120; t0=time.time()
bad_=0
def check(text,ok):
    global bad_
    print(('ok      ' if ok else 'FAILED  ')+text,flush=True); bad_+=(not ok)
def finish():
    print('time %.1f'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if bad_==0 else 'RESULT %d CHECKS FAILED'%bad_); sys.exit(0 if bad_==0 else 1)
def E(t): return acb(t.cos(),t.sin())
def poly(p,y): return p*y*(1+y)*(1+p*y)-(1+p)                     # equation (cubic)
def real_zero(p):
    lo,hi=arb(0),arb(20)
    for _ in range(90):
        m=arb(((lo+hi)/2).mid()); lo,hi=(m,hi) if poly(p,m)<0 else (lo,m)
    assert poly(p,lo)<0 and poly(p,hi)>0; return arb(((lo+hi)/2).mid(),(hi-lo).upper())    # the left side increases for y > 0
def data(p):
    r=real_zero(p); D=(1+p)/(p*p*r)-((1+p)/p+r)**2/4; return r,D
p=arb(115)/1000; x=1-p; r,D=data(p); dl=(p*D).sqrt()/2
check('2.312 < r < 2.313 and 0.398 < D < 0.421',arb('2.312')<r<arb('2.313') and arb('0.398')<D<arb('0.421'))
check('0.106 < delta < 0.111 < 5/36, delta = %s'%dl.str(8,radius=False),arb('0.106')<dl<arb('0.111') and dl<arb(5)/36)
A=2*p.sqrt().atan(); B=arb(0); C=A+arb.pi(); sA,sB,sC=A.sin(),B.sin(),C.sin(); cA,cB,cC=A.cos(),B.cos(),C.cos(); rho=cB-cC; l=A+B+C
check('gamma_z = 0, kappa = 0, rho_0 = 2/(1+p), cos A = x/(2-x)',all(z.contains(0) and z.rad()<arb(2)**-90 for z in (sA+sB+sC,cA-x*cB-p*cC,rho-2/(1+p),cA-x/(2-x))))
check('rho_0, cos A, cos B, cos C, sin l and the bracket (1-x^2) sin B+(1-(1-x)^2) sin C are not zero',all(not z.contains(0) for z in (rho,cA,cB,cC,l.sin(),(1-x*x)*sB+(1-p*p)*sC)))
nu=sA*acb(-((1+p)/p+r)/2,-D.sqrt()); nu3=sA*r; I=acb(0,1)      # rho_0 > 0, so the growing mode has Im nu < 0
S=[[acb(sB),-I*E(-A),I*E(C)],[I*E(A),acb(sC),-I*E(-B)],[-I*E(-C),I*E(B),acb(sA)]]; X=[x,p,arb(-1)]
det=lambda n:(sB-x*n)*(sC-p*n)*(sA+n)+2*l.sin()
check('nu_+ and nu_3 are zeros of the determinant',all(det(z).contains(0) for z in (nu,acb(nu3))) and det(nu).abs_upper()<arb(2)**-60)
check('delta = |Im nu_+|/(2 rho_0)',(abs(nu.imag)/(2*rho)-dl).contains(0)); check('nu_3 > 0 > Re nu_+',nu3>0 and nu.real<0)
M=[[S[i][k]-(nu*X[i] if i==k else 0) for k in range(3)] for i in range(3)]      # rows 2 and 3 with v_1 = 1
d=M[1][1]*M[2][2]-M[1][2]*M[2][1]; v=[acb(1),(-M[1][0]*M[2][2]+M[1][2]*M[2][0])/d,(-M[1][1]*M[2][0]+M[1][0]*M[2][1])/d]
check('(S_0 - nu X) v = 0, first row too',all(sum((M[i][k]*v[k] for k in range(3)),acb(0)).contains(0) for i in range(3)))
g=2*((E(A)-E(-C))*v[0]+(E(B)-E(-A))*v[1]+(E(C)-E(-B))*v[2]); g2=2*(p*(E(B)*v[1]-E(-B)*v[2])-x*(E(C)*v[2]-E(-C)*v[0])); G=g2-g*((1-2*x)/3); q=G/g; sp=q.imag/abs(q)
near=lambda z,re,im:abs(z-acb(arb(re),arb(im)))<arb('0.002')
check('v_+ = (1, 2.686-4.250 i, 1.715+0.923 i), g_1 = 4.424-3.882 i, G_1 = 1.370+2.033 i, G_1/g_1 = -0.0529+0.4131 i',near(v[1],'2.686','-4.250') and near(v[2],'1.715','0.923') and near(g,'4.424','-3.882') and near(G,'1.370','2.033') and near(q,'-0.0529','0.4131'))
check('|sin phi| > 0.95, sin phi = %s'%sp.str(6,radius=False),sp>arb('0.95')); print('   spins on the circle divided by j: %s %s %s'%tuple(abs(z/rho).str(5,radius=False) for z in (cA,cB,cC)))
check('control p = 1/9: a positive delta is rejected',not data(arb(1)/9)[1]>0); r2,D2=data(arb(120)/1000); check('control p = 0.120: delta < 5/36 is rejected',not (arb(120)/1000*D2).sqrt()/2<arb(5)/36)
finish()
