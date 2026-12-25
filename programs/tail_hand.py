# Tail N >= 200 of t_N, d_N (Proposition 8): exact coefficients b_n, n < 18, from cell_series.py and the bound |B(z)| <= 3e8 on |z| = 1/10,
# which is proved by hand (Lemma 9), with Cauchy's estimate. B(z) = z^2 N^(-5/4) s_N, z = 1/N; N^(7/4) t_N = -2^(-3/4) B_2/z^5, N^(7/4) d_N = 2^(-3/4) B_0/z^5.
# Control that must be rejected: the order K V K.
import sys, time
import cell_series as cs
from cell_series import *
t0=time.time(); N0,n1=200,18; M=arb(3)*10**8; cs.PREC=2*n1+8; cs.RG=Series(); X=cs.setup()
bad_=0
def check(text,ok):
    global bad_
    print(('ok      ' if ok else 'FAILED  ')+text,flush=True); bad_+=(not ok)
def finish():
    print('time %.1f'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if bad_==0 else 'RESULT %d CHECKS FAILED'%bad_); sys.exit(0 if bad_==0 else 1)
def run(sel):
    s2,s0,bad=numbers(X[0 if sel=='KKV' else 1]); q=arb(2)**(arb(-3)/4)*(1 if sel=='KKV' else arb(-1)/8); W=(arb(1),arb(2).sqrt(),arb(3).sqrt(),arb(6).sqrt()); hi=arb(1)/N0; res={}; first={}; exact=all(all(a==0 for a in x.A) for x in bad)
    for nm,e,sg in (('t',s2,-1),('d',s0,1)):
        L=e.coeffs(2*n1-4); assert e.p+cs.PREC>=2*n1-4; exact=exact and not [p for p,c in L if any(x!=0 for x in c) and (p<6 or p%2)]; L=dict(L); first[nm]=[str(x) for k in (6,8,10) for x in L[k]]
        if sel=='KKV':
            for n in range(5,n1): print('   %s: b_%d = %s'%('s2' if nm=='t' else 's0',n,' + '.join('(%s)%s'%(x,w) for x,w in zip(L[2*n-4],('',' sqrt2',' sqrt3',' sqrt6')) if x!=0)))
        b=[sum((arb(x)*w for x,w in zip(L.get(2*n-4,[fmpq(0)]*4),W)),arb(0))*q*sg for n in range(n1)]
        z=arb(hi.mid()/2,(hi/2).upper()*arb('1.000001')); v=arb(0)                      # one ball that contains [0,1/N0]
        for n in reversed(range(6,n1)): v=v*z+b[n]
        rem=(M*q*sg*arb(10)**n1*hi**(n1-5)/(1-10*hi)); rem=max(abs(rem).upper(),arb(0)); res[nm]=b[5]+v*z+arb(0,rem)
        print('   %s: all N >= %d: N^(7/4) %s_N in [%s, %s], limit %s'%(sel,N0,nm,res[nm].lower().str(8,radius=False),res[nm].upper().str(8,radius=False),b[5].str(15,radius=False)))
    return res,first,exact
r,f,ex=run('KKV'); r3=arb(3).sqrt(); q=arb(2)**(arb(-3)/4)
check('KKV: b_0..b_4 = 0, no odd powers of y, and the entries that must vanish are zero, all exactly',ex)
check('KKV: b_5 = 3/8-15 sqrt3/64, b_6 = -63/64+315 sqrt3/512, b_7 = (59415-22239 sqrt3)/16384 for s2',f['t']==['3/8','0','-15/64','0','-63/64','0','315/512','0','59415/16384','0','-22239/16384','0'])
check('KKV: b_5 = -1/64-7 sqrt3/32, b_6 = 7/512+49 sqrt3/256, b_7 = (-2243+1043 sqrt3)/16384 for s0',f['d']==['-1/64','0','-7/32','0','7/512','0','49/256','0','-2243/16384','0','1043/16384','0'])
check('KKV, N >= 200: N^(7/4) t_N in [0.01791,0.01865]',r['t'].lower()>arb('0.01791') and r['t'].upper()<arb('0.01865'))
check('KKV, N >= 200: N^(7/4) d_N in [-0.23481,-0.23332]',r['d'].lower()>arb('-0.23481') and r['d'].upper()<arb('-0.23332'))
check('KKV, N >= 200: t_N^2 <= 0.0066 d_N d_(N+2)',(r['t'].upper()/r['d'].upper())**2*(arb(101)/100)**(arb(7)/4)<arb('0.0066'))
check('limit of |d_N/t_N| is (1+14 sqrt3)/(15 sqrt3-24) = 12.7470..',abs((1+14*r3)/(15*r3-24)-arb('12.7470'))<arb('0.0001'))
k,_,ex=run('KVK'); check('control KVK: d_N <= -.2 N^(-7/4) is rejected',not k['d'].upper()<arb('-0.20')); check('control KVK: |d_N| > |t_N| is rejected',not abs(k['d']).lower()>abs(k['t']).upper())
finish()
