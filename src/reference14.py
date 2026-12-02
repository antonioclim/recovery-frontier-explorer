"""Independent reference routines; no calls to the specialised frontier implementation."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import lcm

def code_product(code,d):
    return tuple(tuple(b for i in labels for b in code[i]) for labels in product(range(len(code)),repeat=d))

def oracle(code,delta,policy=False):
    """Independent raw-coordinate recursion; values are unnormalised leaf success masses.
    Max over all physical queries, including constant ones, or choose first informative.
    No convolution or change of measure used."""
    M=len(code); n=len(code[0]); masks=[sum((1<<j) for j,row in enumerate(code) if row[i]) for i in range(n)]
    @lru_cache(None)
    def go(S,A,b):
        if not S:return F(0)
        if not b or not A or S.bit_count()==1:return F(1)
        val=F(1)
        for i,mask in enumerate(masks):
            bit=1<<i
            if not A&bit:continue
            hit=S&mask; miss=S&~mask
            if policy and not(hit and miss):continue
            rest=A^bit
            v=delta*go(S,rest,b-1)+(1-delta)*(go(hit,rest,b-1)+go(miss,rest,b-1))
            if policy:return v
            val=max(val,v)
        return val
    return [go((1<<M)-1,(1<<n)-1,b)/M for b in range(n+1)]

def full_read(code,delta):
    n=len(code[0]); M=len(code)
    total=F(0)
    for mask in range(1<<n):
        selected=[i for i in range(n) if mask>>i&1]
        distinct=len({tuple(row[i] for i in selected) for row in code})
        total+=delta**(n-len(selected))*(1-delta)**len(selected)*F(distinct,M)
    return total

def unweighted_full_polynomial(code,delta):
    """Independent derivation of the generating polynomial of transcript masses.
    Raw physical coordinate masks, first informative query, no tilted probabilities.
    """
    n=len(code[0]); masks=[sum((1<<j) for j,row in enumerate(code) if row[i]) for i in range(n)]
    @lru_cache(None)
    def poly(S,A):
        for i,mask in enumerate(masks):
            if not (A>>i&1 and S&mask and S&~mask):continue
            rest=A^(1<<i)
            result=[F(0)]*(n+1)
            for prob,child in ((delta,S),(1-delta,S&mask),(1-delta,S&~mask)):
                for j,a in enumerate(poly(child,rest)):
                    if j<n:result[j+1]+=prob*a
            return tuple(result)
        return (F(1),)+(F(0),)*n
    return poly((1<<len(code))-1,(1<<n)-1)

def unweighted_product_value(code,delta,d,budgets):
    """Convolve original leaf-mass coefficients, then weight by z0^(T-B)_+."""
    a=unweighted_full_polynomial(code,delta); D=lcm(*(x.denominator for x in a))
    coeffs=[(j,int(x*D)) for j,x in enumerate(a) if x];K=max(j for j,_ in coeffs)*d
    v=[1]
    for _ in range(d):
        w=[0]*(len(v)+max(j for j,_ in coeffs))
        for t,x in enumerate(v):
            if x:
                for j,y in coeffs:w[t+j]+=x*y
        v=w
    r=2*delta.denominator-delta.numerator; b=delta.denominator
    denom=(D**d)*4**d*r**K
    powers_r=[r**j for j in range(K+1)];powers_b=[b**j for j in range(K+1)]
    return [F(sum(x*powers_b[max(t-B,0)]*powers_r[K-max(t-B,0)] for t,x in enumerate(v)),denom) for B in budgets]

