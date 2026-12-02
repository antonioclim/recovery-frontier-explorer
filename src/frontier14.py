"""Exact frontiers of the two four-label products on a homogeneous independent BEC.
One read per physical coordinate, uniform independent block labels, unit cost.
The auxiliary length distribution is NOT a physical time distribution.
Standard library; no floating-point comparisons for certificates.
"""
from fractions import Fraction as F
from math import lcm
from bisect import bisect_left
from dataclasses import dataclass
import argparse, json, sys
from pathlib import Path

MODEL = 'four_label_product_homogeneous_independent_BEC_once_unit_uniform_v1'
MAX_BLOCKS = 512
MAX_DENOMINATOR = 10**6
E = ((0,0,0,0),(0,0,1,1),(0,1,0,1),(0,1,1,0))
O = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))

def rational(value):
    if isinstance(value, (bool, float)):
        raise ValueError('use an integer, decimal string or rational string; binary floats are not accepted')
    r = F(value)
    if r.denominator > MAX_DENOMINATOR or not 0 <= r <= 1:
        raise ValueError('probability must be in [0,1] with reduced denominator <= 1000000')
    return r

def length_law(family, delta):
    """Return exact p_j = a_j z0**j, including zero coefficients."""
    delta = rational(delta)
    s = 1-delta
    z = 1/(2-delta)
    if family == 'E':
        a = (F(0),F(0),4*s*s,delta*(4-3*delta)*(2-delta))
    elif family == 'O':
        a = (F(0),s,s,s*(1+s*s),(1-s*s)*(1+s+s*s))
    else:
        raise ValueError('family must be E or O')
    p = tuple(v*z**j for j,v in enumerate(a))
    assert sum(p)==1 and min(p)>=0
    return p

@dataclass(frozen=True)
class Frontier:
    family: str
    blocks: int
    delta: F
    numerators: tuple
    denominator: int
    def value(self,budget):
        if type(budget) is not int or budget<0:
            raise ValueError('budget must be a nonnegative integer')
        return F(self.numerators[min(budget,len(self.numerators)-1)],self.denominator)
    def inverse(self,target):
        target = F(target) # caller validates external values; internal exact tests may use huge denominators
        if not 0<=target<=1:
            raise ValueError('target outside [0,1]')
        threshold = (target.numerator*self.denominator+target.denominator-1)//target.denominator
        b=bisect_left(self.numerators,threshold)
        if b==len(self.numerators):
            return {'status':'infeasible','budget':None,'full_success':str(self.value(4*self.blocks))}
        return {'status':'optimal','budget':b,'success':str(self.value(b)),
                'predecessor':str(self.value(b-1)) if b else None}

def frontier(family, blocks, delta):
    if type(blocks) is not int or not 1<=blocks<=MAX_BLOCKS:
        raise ValueError('blocks must be an integer in [1,512]')
    delta=rational(delta)
    p=length_law(family,delta)
    D=lcm(*(x.denominator for x in p))
    a=[int(x*D) for x in p]
    nonzero=[(i,x) for i,x in enumerate(a) if x]
    v=[1]
    for _ in range(blocks):
        w=[0]*(len(v)+len(a)-1)
        for i,x in enumerate(v):
            if x:
                for j,y in nonzero:
                    w[i+j]+=x*y
        v=w
    total=D**blocks
    assert sum(v)==total
    K=len(v)-1
    b=delta.denominator
    r=2*b-delta.numerator
    weight=b**K
    prefix=0; tail=total; out=[]
    for i,x in enumerate(v):
        out.append(prefix+tail*weight)
        prefix+=x*weight
        tail-=x
        if i<K: weight=weight//b*r
    den=total*4**blocks*b**K
    assert out[0]*4**blocks==den and out[-1]<=den
    assert all(x<=y for x,y in zip(out,out[1:]))
    return Frontier(family,blocks,delta,tuple(out),den)

def certificate(family,blocks,delta_lo,delta_hi,target,budget=None):
    lo,hi=rational(delta_lo),rational(delta_hi)
    if lo>hi: raise ValueError('erasure interval reversed')
    target=rational(target)
    a=frontier(family,blocks,lo)
    b=frontier(family,blocks,hi)
    result={'model':MODEL,'family':family,'blocks':blocks,'physical_coordinates':4*blocks,
            'delta_interval':[str(lo),str(hi)],'target':str(target),'worst_endpoint':str(hi),
            'policy':'first informative unread coordinate in first unfinished block; MAP any surviving label',
            'robust_inverse':b.inverse(target),'optimistic_inverse':a.inverse(target),
            'full_success_interval':[str(b.value(4*blocks)),str(a.value(4*blocks))],
            'units':'whole-message probability; budget in unit-cost physical reads'}
    if budget is not None:
        result['budget']=budget
        result['success_interval']=[str(b.value(budget)),str(a.value(budget))]
        result['robust_target_met']=b.value(budget)>=target
    return result

def main():
    if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--family',choices=['E','O'],required=True)
    p.add_argument('--blocks',type=int,required=True)
    p.add_argument('--delta-lo',required=True)
    p.add_argument('--delta-hi',required=True)
    p.add_argument('--target',required=True)
    p.add_argument('--budget',type=int)
    p.add_argument('--output',type=Path,help='write the exact certificate directly as UTF-8')
    a=p.parse_args()
    try:
        content=json.dumps(certificate(a.family,a.blocks,a.delta_lo,a.delta_hi,a.target,a.budget),indent=2,sort_keys=True)+'\n'
        if a.output is None: sys.stdout.write(content)
        else: a.output.write_text(content,encoding='utf-8')
    except (ValueError,ZeroDivisionError,OSError) as e:
        p.error(str(e))
if __name__=='__main__':main()
