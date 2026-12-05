"""Exact computational checks for balanced-column access-induced recovery reversal.
Python standard library; integer and rational arithmetic; deterministic subset sampling.
"""
import argparse, itertools as it, json, math, sys, random
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from collections import Counter
if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(0)

def check(cond, name):
    if not cond: raise AssertionError(name)
def poly_eval(p,x): return sum(c*x**k for k,c in p.items())
def base(M, odd):
    # Construct via all assignments of the free bits; enforce last bit separately.
    cols=[]
    for middle in it.product((0,1), repeat=M-2):
        cols.append((0,*middle,(odd+sum(middle))%2))
    return tuple(zip(*cols))
def product_rows(rows,d): return tuple(tuple(it.chain.from_iterable(rs)) for rs in it.product(rows,repeat=d))
def lift_rows(rows): return rows+tuple(tuple(1-v for v in r) for r in rows)
def mask_columns(rows): return tuple(sum((1<<i)*v for i,v in enumerate(c)) for c in zip(*rows))
def projected(rows,J): return {tuple(r[j] for j in J) for r in rows}
def full_raw(rows,e):
    n=len(rows[0]); totals=[]
    for k in range(n+1):
        totals.append(sum(len(projected(rows,J)) for J in it.combinations(range(n),k)))
    return sum(t*(1-e)**k*e**(n-k) for k,t in enumerate(totals))/len(rows)
def base_polys(M,odd):
    # Compute projection coefficients by subset size.
    n=2**(M-2); a=Counter(); u=Counter()
    for t in range(1,M):
        h=n-2**(M-1-t); z=(-1)**(t+1)*math.comb(M,t)
        a[h]+=z; u[h]+=z*2**t
    a[n-1+odd]-=1
    u[n-1]-=2**(M-1); u[n]-=2**(M-1)-1
    b=Counter({k:2*a[k]-u[k] for k in set(a)|set(u)})
    return tuple({k:v for k,v in sorted(p.items()) if v} for p in (a,b,u))
def raw_dist_coeff(rows,max_order=None):
    n=len(rows[0]); cols=mask_columns(rows); h=Counter(); count=0
    for k in range(1, (max_order or len(rows))+1):
        for I in it.combinations(range(len(rows)),k):
            S=sum(1<<i for i in I)
            dist=sum(0 < (c&S) < S for c in cols)
            h[dist]+=(-1)**(k+1);count+=1
    return {i:v for i,v in sorted(h.items()) if v},count

def distances_check(A,B,orders,cap=None):
    ac,bc=mask_columns(A),mask_columns(B); rng=random.Random(137); count=0
    for k in orders:
        if cap is None or math.comb(len(A),k)<=cap: seq=it.combinations(range(len(A)),k)
        else: seq=(tuple(sorted(rng.sample(range(len(A)),k))) for _ in range(cap))
        for I in seq:
            S=sum(1<<i for i in I)
            check(sum(0<(c&S)<S for c in ac)==sum(0<(c&S)<S for c in bc),('distance',I));count+=1
    return count

def bec_frontier(rows,e, budgets, fixed=False):
    # Integer mass over a padded depth-b tree. Each terminal's correct mass=1
    # per surviving transcript; denominator scales by the number of flag draws.
    C=mask_columns(rows); N=len(rows); den=e.denominator; E=e.numerator; S=den-E
    powers=[den**b for b in range(max(budgets)+1)]
    @lru_cache(None)
    def go(s,remaining,b):
        if not s:return 0
        if b==0 or s.bit_count()==1:return powers[b]
        v=powers[b]
        for j,c in enumerate(C):
            if not ((remaining>>j)&1):continue
            hit=s&c; miss=s^hit
            if not hit or not miss:continue
            nxt=remaining^(1<<j)
            w=(E*go(s,nxt,b-1) if E else 0)+(S*(go(hit,nxt,b-1)+go(miss,nxt,b-1)) if S else 0)
            if fixed:return w
            v=max(v,w)
        return v
    return [Q(go((1<<N)-1,(1<<len(C))-1,b),N*powers[b]) for b in budgets]

def unrestricted(M,l):
    v=[Q(0),Q(1)]
    for s in range(2,M+1):v.append(max(Q(1),max(l*(v[a]+v[s-a]) for a in range(1,s))))
    return v

def raw_perfect(rows,l):
    C=mask_columns(rows);N=len(rows)
    @lru_cache(None)
    def go(s):
        if not s:return Q(0)
        opts=[Q(1)]
        for c in C:
            h=c&s;m=s^h
            if h and m:opts.append(l*(go(h)+go(m)))
        return max(opts)
    return go((1<<N)-1)

def raw_worst_depth(rows):
    C=mask_columns(rows)
    @lru_cache(None)
    def go(s):
        if s.bit_count()<=1:return 0
        return 1+min(max(go(s&c),go(s&~c)) for c in C if 0<(c&s)<s)
    return go((1<<len(rows))-1)



def check_balance(A):
    check(len(set(A)) == len(A), "injectivity")
    check(all(2*sum(col)==len(A) for col in zip(*A)), "balance")

def verify():
    # All results below are exact rational/integer checks; they do not prove an asymptotic theorem.
    output={"model":"uniform independent block labels, one common fair complement bit, independent homogeneous BEC, unit cost, at most one read per coordinate, hard budget"}
    polynomials=[]; samples=0; raw_polys=0; grid=[]; raw_full=0; hard=[]; spc=0; dimensions=[]
    for M in (4,8):
        A,B=base(M,0),base(M,1); n=len(A[0]); LA,LB=lift_rows(A),lift_rows(B)
        polys=[base_polys(M,odd) for odd in (0,1)]
        for odd,C,L in [(0,A,LA),(1,B,LB)]:
            a,b,u=polys[odd]; ap,c=raw_dist_coeff(C); up,cc=raw_dist_coeff(L)
            check(ap==a and up==u,('projection coefficient',M,odd));raw_polys+=c+cc
            polynomials.append({'M':M,'odd':bool(odd),'a':a,'b':b,'u':u,'base_label_subsets':c,'lifted_label_subsets':cc})
        a,b,u=polys[0];ao,bo,uo=polys[1]
        check(u==uo,'single lift union equality');check({k:ao.get(k,0)-a.get(k,0) for k in set(a)|set(ao) if ao.get(k,0)!=a.get(k,0)}=={n-1:1,n:-1},'a gap polynomial');check({k:bo.get(k,0)-b.get(k,0) for k in set(b)|set(bo) if bo.get(k,0)!=b.get(k,0)}=={n-1:2,n:-2},'b gap polynomial')
        samples+=distances_check(LA,LB,range(1,M))
        for d in (2,3) if M==4 else (2,):
            X,Y=[lift_rows(product_rows(C,d)) for C in (A,B)];check_balance(X);check_balance(Y)
            samples+=distances_check(X,Y,range(1,M),None if M==4 else 500)
            if M==4:
                for e in [Q(0),Q(1,7),Q(1,2),Q(6,7),Q(1)]:
                    for C,p,q in [(X,a,b),(Y,ao,bo)]:
                        want=(2*poly_eval(p,e)**d-poly_eval(q,e)**d)/(2*M**d)
                        check(full_raw(C,e)==want,('raw lift',M,d,e));raw_full+=1
        for d in (1,2,3,8):
            for e in (Q(0),Q(1,10),Q(1,4),Q(1,2),Q(3,4),Q(9,10),Q(1)):
                va,vb=poly_eval(a,e),poly_eval(b,e);x=e**(n-1)*(1-e)
                ee=(2*va**d-vb**d)/(2*M**d);oo=(2*poly_eval(ao,e)**d-poly_eval(bo,e)**d)/(2*M**d)
                check(oo==ee if d==1 or e in (0,1) else oo>ee,'full ranking')
                if 0<e<1:check(va-vb>=x+M*(1-e)**n>x,'strict integral bound')
                # Independent complement bits tie, since both single-block union polynomials agree.
                check(poly_eval(u,e)==poly_eval(uo,e),'independent bits tie')
                grid.append({'M':M,'blocks':d,'delta':str(e),'E':str(ee),'O':str(oo)})
    for d in (1,2,3):
        for e in ([Q(0),Q(1,4),Q(1,2),Q(3,4),Q(1)] if d<3 else [Q(0),Q(1,2)]):
            B=2*d+1
            x,y=[bec_frontier(lift_rows(product_rows(base(4,o),d)),e,[B])[0] for o in (0,1)]
            check(x==(1-e/2)**B,'lift E optimum');check(x==y if d==1 or e==1 else x>y,'lift O strictness')
            check(x-y>=(1-e)**B/Q(2*4**d) if d>=2 else x==y,'gap bound')
            hard.append({'blocks':d,'delta':str(e),'budget':B,'E':str(x),'O':str(y)})
    for l in range(1,6):
        rows=tuple((*x,sum(x)%2) for x in it.product((0,1),repeat=l));check_balance(rows)
        for e in (Q(0),Q(1,7),Q(1,2),Q(6,7),Q(1)):
            pred=sum(math.comb(l+1,j)*e**j*(1-e)**(l+1-j)*Q(1,2**max(0,j-1)) for j in range(l+2))
            check(full_raw(rows,e)==pred,'SPC factor');spc+=1
    for M in (8,16,32):
        m=M.bit_length()-1;n=2**(M-2)
        for d in (2,3,8,32):
            l=d*(n-2*m)-1; K=m*d+1+l;N=n*d+l+1
            check(l>=1 and N==2*K and d*(m+1)+l>K,'SPC dimension/depth');dimensions.append({'M':M,'blocks':d,'rank':l,'K':K,'N':N})
    # Rate-half example: M=4, d=2, with repetition of length four; exact matrix enumeration.
    examples=[];rep=tuple(tuple(r) for r in [(0,)*4,(1,)*4]); d=2;K=6
    lifts=[lift_rows(product_rows(base(4,o),d)) for o in (0,1)]
    padded=[tuple(a+b for a in C for b in rep) for C in lifts]
    for C in padded:
        check_balance(C);check(len(C)==64 and len(C[0])==12,'dimensions');check(min(sum(a!=b for a,b in zip(u,v)) for u,v in it.combinations(C,2))==2,'minimum distance')
    # This additional finite exhaustive distance check uses all label subsets of orders 1..3.
    padded_distances=distances_check(*padded,range(1,4))
    for e in (Q(0),Q(1,4),Q(1,2),Q(3,4),Q(1)):
        xx=[]
        for C,L in zip(padded,lifts):
            hard_v=bec_frontier(C,e,[K])[0];full_v=full_raw(C,e)
            check(full_v==full_raw(L,e)*(1-e**4/2),'repetition factor')
            xx.append([str(hard_v),str(full_v)])
        x,y=[[Q(t) for t in p] for p in xx];check(x[0]==(1-e/2)**K,'padded E optimum');check(x[0]==y[0] if e==1 else x[0]>y[0],'padded hard ranking');check(x[1]==y[1] if e in (0,1) else x[1]<y[1],'padded full ranking')
        examples.append({'delta':str(e),'E':xx[0],'O':xx[1]})
    check(next(r for r in examples if r['delta']=='1/2')=={'delta':'1/2','E':['729/4096','120001/262144'],'O':['721/4096','123287/262144']},'manuscript example')
    # Exact comparator: three balanced partitions, one repeated.
    E,O=[base(4,o) for o in (0,1)];D=tuple((*r[1:],r[-1]) for r in E);check(D==tuple(tuple(map(int,r)) for r in ('0000','0111','1011','1100')),'comparator identity')
    comp=[]
    for e in [Q(i,10) for i in range(11)]:
        s=1-e;values=[bec_frontier(C,e,range(5)) for C in (E,O,D)];p,q,r=values
        check(all(z>=max(x,y) for x,y,z in zip(p,q,r)),'comparator dominance')
        check([z-y for z,y in zip(r,q)]==[0,0,s*s/4,3*e*s*s/4,e*e*s*s],'comparator gaps')
        comp.append({'delta':str(e),**{k:list(map(str,v)) for k,v in zip(('E','O','D'),values)}})
    # Finite discounted-leaf recurrences used by the exponent proof; no claimed finite full lift formula.
    recurrence=0;raw_count=0;worst=[]
    for M in (4,8,16,32,64):
        m=M.bit_length()-1
        for l in (Q(1,2),Q(5,9),Q(2,3),Q(7,8),Q(1)):
            v=unrestricted(M,l)
            for k in range(1,M+1):
                h=k.bit_length()-1;w=(2**(h+1)-k)*l**h+(2*k-2**(h+1))*l**(h+1)
                check(v[k]==w,'unrestricted recurrence');recurrence+=1
            u=max(Q(1),max(l*(v[a]+v[M-a]) for a in range(1,M,2)))
            check(u==l**(m-1)+(M-3)*l**m+2*l**(m+1),'odd root recurrence');recurrence+=1
            if M<=8:
                for odd in (0,1):
                    check(raw_perfect(base(M,odd),l)==(u if odd else v[M]),'raw discounted optimum');raw_count+=1
        if M<=8:
            a,b=(raw_worst_depth(base(M,o)) for o in (0,1));check(a==m and b==m+1,'worst depth');worst.append([M,a,b])
    output.update({'projection_polynomials':polynomials,'projection_subset_terms_checked':raw_polys,'labelled_distance_comparisons':samples,'padded_distance_comparisons':padded_distances,'full_read_grid':grid,'direct_full_read_checks':raw_full,'hard_budget_cases':hard,'spc_factor_checks':spc,'spc_dimensions':dimensions,'repetition_rate_half_examples':examples,'comparator_cases':comp,'discounted_recurrence_checks':recurrence,'raw_discounted_values':raw_count,'raw_worst_depths':worst,'limits':{'large_rate_cases':'arithmetic and analytic construction; no enumeration of full message spaces','distance_checks':'M=4 exhaustive orders 1..3; M=8 product selected subsets, seed 137 and cap 500 per order; base lift exhaustive','exponent':'finite recurrences and analytic proof; not finite noisy O optimum','ties':'one-block common lift, independent complement bits at full access, erasure endpoints at full access','physical_validation':False}})
    return output

if __name__=='__main__':
    parser=argparse.ArgumentParser(description='Verify the balanced recovery examples with exact arithmetic.')
    parser.add_argument('--output',type=Path,required=True,help='New JSON file outside the distributed package')
    args=parser.parse_args()
    if args.output.resolve().is_relative_to(Path(__file__).resolve().parent):sys.exit('Output must be outside the package')
    if args.output.exists():sys.exit('Output exists; use a new file')
    result=verify()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    print('PASS: exact projection, distance, adaptive recovery, rate, comparator and discounted-score checks')
