"""Exact targeted inverse-budget illustration, no new synthetic device sample."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
E=((0,0,0,0),(0,0,1,1),(0,1,0,1),(0,1,1,0))
O=tuple(tuple(int(i==j) for j in range(4)) for i in range(4))

def oracle(code,delta,budget):
    n=len(code[0]); all_rows=(1<<len(code))-1
    masks=[sum((1<<j) for j,row in enumerate(code) if row[i]) for i in range(n)]
    @lru_cache(None)
    def opt(S,A,b):
        if not S:return F(0)
        value=F(1)
        if b:
            for i,mask in enumerate(masks):
                bit=1<<i
                if A&bit:
                    rest=A^bit
                    value=max(value,delta*opt(S,rest,b-1)+(1-delta)*(opt(S&mask,rest,b-1)+opt(S&~mask,rest,b-1)))
        return value
    return opt(all_rows,(1<<n)-1,budget)/len(code)

def exact_even(delta,B):
    k=min(3,B)
    return sum(F(comb(k,j))*delta**(k-j)*(1-delta)**j*F(2**min(2,j),4) for j in range(k+1))

def exact_odd(delta,B):
    s=1-delta;z0=1/(2-delta)
    a=[F(0),s,s,s*(1+s*s),(1-s*s)*(1+s+s*s)]
    return sum(a[j]*z0**(j-min(j,B)) for j in range(1,5))/4

def main():
    delta=F(1,2)
    assert all(sum(a!=b for a,b in zip(E[i],E[j]))==sum(a!=b for a,b in zip(O[i],O[j]))==2 for i in range(4) for j in range(i))
    rows=[]
    for B in range(5):
        e,o=exact_even(delta,B),exact_odd(delta,B)
        assert (e,o)==(oracle(E,delta,B),oracle(O,delta,B))
        rows.append(dict(budget=B,E=str(e),O=str(o)))
    targets=[]
    for target in [F(11,20),F(73,100)]:
        targets.append(dict(target=str(target),**{family:next((r['budget'] for r in rows if F(r[family])>=target),None) for family in ('E','O')}))
    assert targets==[{'target':'11/20','E':2,'O':3},{'target':'73/100','E':None,'O':4}]
    result=dict(scope='One four-message block; uniform prior; independent one-read BEC; unit costs; exact whole-message recovery',delta=str(delta),E_code=E,O_code=O,values=rows,minimum_budgets=targets,exact_formula_oracle_comparisons=10,distinct_new_device_instances=0)
    (ROOT/'results'/'Exact_Inverse_Budget_Example.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
