"""Independent exact checks and focused analytic-window evaluations."""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from pathlib import Path
from math import sqrt, erf, floor
import csv,json,sys
from frontier14 import E,O,frontier,length_law,certificate
from reference14 import code_product,oracle,full_read,unweighted_product_value
if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(100000)
ROOT=Path(__file__).resolve().parents[1]
DELTAS=sorted(map(F,['0','1/100','1/4','1/2','3/4','1','7/25']))

def parity_columns(M,parity):
    return [u<<1 for u in range(1<<(M-1)) if u.bit_count()%2==parity]

def parity_check():
    counts={'proper_distances':0,'full_read_gap':0,'discounted_optima':0,'proper_splits':0}
    for M in [4,8]:
        e,o=parity_columns(M,0),parity_columns(M,1); n=len(e)
        h=lambda C,S:sum(bool(c&S) and bool(S&~c) for c in C)
        he=[h(e,S) for S in range(1,1<<M)];ho=[h(o,S) for S in range(1,1<<M)]
        assert he[:-1]==ho[:-1];counts['proper_distances']+=len(he)-1
        assert he[-1]==n-1 and ho[-1]==n
        for delta in DELTAS:
            succ=lambda h:sum(F((-1)**(S.bit_count()+1),M)*delta**h[S-1] for S in range(1,1<<M))
            assert succ(ho)-succ(he)==delta**(n-1)*(1-delta)/M
            counts['full_read_gap']+=1
        # All unordered partitions on each nonempty proper subset are induced by actual columns.
        for S in range(1,(1<<M)-1):
            if S.bit_count()<=1:continue
            for C in (e,o):
                seen={min(c&S,S&~c) for c in C}
                assert len(seen)==2**(S.bit_count()-1)
                counts['proper_splits']+=1
    for M in [4,8,16,32,64]:
        m=M.bit_length()-1
        for lam in map(F,['3/5','7/10','4/5','9/10']):
            @lru_cache(None)
            def g(s):
                if s==1:return F(1)
                return max(F(1),max(lam*(g(j)+g(s-j)) for j in range(1,s)))
            opt=max(F(1),max(lam*(g(j)+g(M-j)) for j in range(1,M,2)))
            assert opt==lam**(m-1)+(M-3)*lam**m+2*lam**(m+1)
            counts['discounted_optima']+=1
    return counts

def finite_checks():
    counts={k:0 for k in ['raw_optimum','fixed_policy','full_read','inverse','budget_monotonicity','delta_monotonicity','coupling','robust_interval','geometry_invariance','endpoint']}
    for family,base in [('E',E),('O',O)]:
      for d in [1,2]:
        C=code_product(base,d); n=4*d
        models={};vals={};policyvals={}
        for delta in DELTAS:
            f=frontier(family,d,delta);models[delta]=f; vs=[f.value(B) for B in range(n+1)];vals[delta]=vs
            v=oracle(C,delta);pv=oracle(C,delta,True);policyvals[delta]=pv
            assert v==vs;counts['raw_optimum']+=len(v)
            assert pv==vs;counts['fixed_policy']+=len(pv)
            assert full_read(C,delta)==vs[-1];counts['full_read']+=1
            assert vs==sorted(vs);counts['budget_monotonicity']+=n
            assert f.value(n+7)==vs[-1];counts['endpoint']+=1
            targets=set([F(0),F(1),F(11,20),F(73,100)]+vs)
            us=sorted(set(vs));targets.update((a+b)/2 for a,b in zip(us,us[1:]))
            for t in targets:
                inv=f.inverse(t); expected=next((i for i,vv in enumerate(vs) if vv>=t),None)
                assert inv['budget']==expected
                if expected is None:assert F(inv['full_success'])<t
                else:
                    assert F(inv['success'])>=t
                    if expected:assert F(inv['predecessor'])<t
                counts['inverse']+=1
        for lo,hi in combinations(DELTAS,2):
            for B,(a,b) in enumerate(zip(vals[lo],vals[hi])):
                assert a>=b;counts['delta_monotonicity']+=1
                assert a-b<=1-(1-(hi-lo))**B;counts['coupling']+=1
                assert min(policyvals[lo][B],policyvals[hi][B])==b;counts['robust_interval']+=1
        # Orientation/coordinate-order invariance; no reusing the specialised evaluator.
        for delta in (F(0),F(1,2),F(1)):
            alt=tuple(tuple(row[i]^(i%2) for i in reversed(range(n))) for row in C)
            assert oracle(alt,delta)==vals[delta];counts['geometry_invariance']+=n+1
    return counts

def cdf(t):return (1+erf(t/sqrt(2)))/2

def moments(family,delta):
    p=length_law(family,delta);mu=sum(i*x for i,x in enumerate(p));var=sum((i-mu)**2*x for i,x in enumerate(p));rho=sum(abs(i-mu)**3*x for i,x in enumerate(p))
    return float(mu),float(var),float(rho)

def critical():
    lo=0.;hi=1.
    for _ in range(80):
        mid=(lo+hi)/2
        if mid**3-4*mid**2+5*mid-1<0:lo=mid
        else:hi=mid
    dc=(lo+hi)/2
    mu_prime=2*(3*dc*dc-8*dc+5)/(2-dc)**3
    approx=F(str(dc)).limit_denominator(10**6)
    _,v,_=moments('O',approx); sig=sqrt(v)
    rows=[];exact_rows=[]; alternative_checks=0
    for d in [16,64,256]:
      for x in [-.5,0,.5]:
        delta=F(round((dc+x/sqrt(d))*10**6),10**6)
        fe,fo=frontier('E',d,delta),frontier('O',d,delta)
        m,v,rho=moments('O',delta);me,ve,_=moments('E',delta);sd=sqrt(v*d);z=1/(2-delta)
        eta=.56*rho/(v**1.5*sqrt(d)); eps=eta*(1+2*float(z/(1-z)))
        budgets=[2*d+floor(b*sqrt(d)) for b in [-.5,0,.5]]
        if x==0:
            for code,fr in ((E,fe),(O,fo)):
                alt=unweighted_product_value(code,delta,d,budgets)
                assert alt==[fr.value(B) for B in budgets]
                alternative_checks+=len(alt)
        for b,B in zip([-.5,0,.5],budgets):
            norm=F(4)**(-d)*(2-delta)**B
            E_norm=fe.value(B)/norm;O_norm=fo.value(B)/norm;Q=fo.value(B)/fe.value(B)
            assert 0<E_norm<=1 and 0<O_norm<=1
            normal=cdf((d*m-B)/sd)
            bound=(eps+1-float(E_norm))/float(E_norm)
            err=abs(float(Q)-normal)
            assert abs(float(O_norm)-normal)<=eps+1e-12 and err<=bound+1e-12
            lim=cdf((mu_prime*x-b)/sig)
            exact_rows.append(dict(blocks=d,x=x,b=b,delta=str(delta),budget=B,success_E=str(fe.value(B)),success_O=str(fo.value(B)),ratio=str(Q)))
            rows.append(dict(blocks=d,x=x,b=b,delta=str(delta),budget=B,exact_ratio_rounded=float(Q),counting_normalised_E=float(E_norm),counting_normalised_O=float(O_norm),normal_finite=normal,critical_window_limit=lim,finite_normal_error=err,conservative_error_bound=bound,absolute_error_to_window_limit=abs(float(Q)-lim)))
    with (ROOT/'results'/'Critical_Window_14.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    (ROOT/'results'/'Critical_Window_14_Exact.json').write_text(json.dumps(exact_rows,indent=2)+'\n')
    return {'alternate_unweighted_comparisons':alternative_checks,'delta_c':dc,'mu_prime':mu_prime,'sigma_c':sig,'kappa':mu_prime/sig,'cases':len(rows),'max_finite_normal_error':max(x['finite_normal_error'] for x in rows),'max_window_limit_error':max(x['absolute_error_to_window_limit'] for x in rows),'bound_below_one':sum(r['conservative_error_bound']<1 for r in rows),'central_rows':[r for r in rows if r['b']==0]}

def main():
    result={'scope':'targeted mathematical checks only; no new device or general synthetic sample', 'geometry':parity_check(), 'finite':finite_checks(),'critical':critical()}
    result['examples']=[certificate(f,1,'2/5','1/2',t,2) for t in ('11/20','73/100') for f in ('E','O')]
    result['endpoint_examples']=[certificate(f,1,'0','1','1/4',0) for f in ('E','O')]
    assert [r['robust_inverse']['budget'] for r in result['examples']]==[2,3,None,4]
    for case in [(0,0,'1/2'),('E',0,'1/2'),('O',513,'1/2'),('E',1,'-0.1'),('E',1,0.5),('E',1,'1/1000001')]:
        try:frontier(*case)
        except (ValueError,TypeError):pass
        else:raise AssertionError(case)
    result['negative_input_cases']=6
    (ROOT/'results'/'Focused_Results_14.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('examples','endpoint_examples','critical')},indent=2)); print(json.dumps({k:v for k,v in result['critical'].items() if k!='central_rows'},indent=2))
if __name__=='__main__':main()
