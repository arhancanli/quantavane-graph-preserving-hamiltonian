# All exact coefficients b_5..b_17 of cell_series.py (power series, x = 1/2, Lemma 6) against cell_direct.py (all index triples, x = 0.885, Sylvester equations)
# at N = 10^20 with 2400 binary digits. If one b_n were wrong by e, the difference would be e*10^(-20(n-5)); it must be about |b_18| 10^-260.
# Controls that must be seen: b_17 changed by a factor 1.001, b_11 changed by a factor 1+1e-15, and the operator without K^ (the volume with three free spins).
import sys, time
import cell_series as cs, cell_direct as cb
from flint import arb, ctx, fmpq
t0=time.time()
bad_=0
def check(text,ok):
    global bad_
    print(('ok      ' if ok else 'FAILED  ')+text,flush=True); bad_+=(not ok)
def finish():
    print('time %.1f'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if bad_==0 else 'RESULT %d CHECKS FAILED'%bad_); sys.exit(0 if bad_==0 else 1)
n1=18; cs.PREC=2*n1+8; cs.RG=cs.Series(); s2,s0,bad=cs.numbers(cs.setup()[0]); ctx.prec=2400; q=arb(2)**(arb(-3)/4); W=(arb(1),arb(2).sqrt(),arb(3).sqrt(),arb(6).sqrt()); co={}
for nm,e,sg in (('t',s2,-1),('d',s0,1)):
    L=dict(e.coeffs(2*n1-4)); co[nm]=[sum((arb(x)*w for x,w in zip(L.get(2*n-4,[fmpq(0)]*4),W)),arb(0))*sg*q for n in range(n1)]
N=10**20; y=arb(1)/N; p=arb(N)**(arb(7)/4)
def direct(): x=cb.numbers(N); return {'t':x[0]*p,'d':x[2]*p}
val=direct(); res=lambda nm,c,v:v[nm]-sum((c[n]*y**(n-5) for n in range(5,n1)),arb(0))
for nm in 'td':
    s=res(nm,co[nm],val)/y**13; print('   %s: difference / N^-13 = %s'%(nm,s.str(8,radius=False))); check('%s: b_5..b_17 agree, difference below 1e8 N^-13'%nm,bool(abs(s)<arb(10)**8))
    for k,f in ((17,arb(1001)/1000),(11,1+arb(10)**-15)):
        c=list(co[nm]); c[k]=c[k]*f; check('control %s: b_%d changed is seen'%(nm,k),bool(abs(res(nm,c,val)/y**13-s)>abs(co[nm][17])/2000))
full=cb.comm; cb.comm=lambda r,i,g:{} if i==3 else full(r,i,g); cb.CACHE.clear(); cb.HC.clear(); v=direct()
check('control: without K^ the limits are wrong',bool(abs(res('t',co['t'],v))>arb('0.01')) and bool(abs(res('d',co['d'],v))>arb('0.01')))
finish()
