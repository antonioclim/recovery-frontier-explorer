"""Independent bit-mask oracle; independent of the original geometry implementation."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product,combinations
from math import log2,sqrt,comb
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
def columns(M,p):return tuple(x for x in range(0,1<<M,2) if x.bit_count()%2==p)
def leaves(c,M,b):
 @lru_cache(None)
 def f(s,b):
  if not s:return 0
  if b==0 or s.bit_count()==1:return 1
  return max([1]+[f(s&x,b-1)+f(s&~x,b-1) for x in c if s&x and s&~x])
 return f((1<<M)-1,b)
def cart(c,M,d):
 labels=list(product(range(M),repeat=d));return tuple(sum(1<<j for j,a in enumerate(labels) if (x>>a[i])&1) for i in range(d) for x in c),len(labels)
def spc(k):
 # column bit masks for k payload bits and their parity
 return tuple(sum(1<<v for v in range(1<<k) if (v>>i)&1) for i in range(k))+(sum(1<<v for v in range(1<<k) if v.bit_count()%2),)
def join(c,M,u,N):return tuple(sum(1<<(i*N+j) for i in range(M) for j in range(N) if x>>i&1) for x in c)+tuple(sum(1<<(i*N+j) for i in range(M) for j in range(N) if x>>j&1) for x in u)
def h(c,s):return sum(bool(s&x) and bool(s&~x) for x in c)
def lift(c,M):return tuple(x|(((1<<M)-1)^x)<<M for x in c)
def bec(c,M,d):
 # independent enumeration of observed coordinate subsets, counting actual projections
 s=F(0); n=len(c)
 for mask in range(1<<n):
  k=mask.bit_count();u={tuple((x>>m)&1 for i,x in enumerate(c) if mask>>i&1) for m in range(M)}
  s+=F(len(u),M)*(1-d)**k*d**(n-k)
 return s
# cardinality-state independent recurrence, includes separate flags for full odd block
@lru_cache(None)
def counts(st,b,M,odd):
 if b==0 or all(x==1 for x in st):return 1
 best=1
 for s in set(st):
  if s==1:continue
  rem=list(st);rem.remove(s)
  for a in range(1,s//2+1):
   if odd and s==M and a%2==0:continue
   best=max(best,counts(tuple(sorted(rem+[a])),b-1,M,odd)+counts(tuple(sorted(rem+[s-a])),b-1,M,odd))
 return best

def main():
 results={'direct_tree':[],'cartesian':[],'rate':[],'balanced_checks':0,'proper_distance_checks':0,'moment_checks_M16':0,'bec':[],'payload_checks':[]}
 for M in (4,8):
  m=M.bit_length()-1;E,O=columns(M,0),columns(M,1)
  for s in range(1,(1<<M)-1):
   assert h(E,s)==h(O,s);results['proper_distance_checks']+=1
  for b in range(m+2):
   x,y=leaves(E,M,b),leaves(O,M,b);assert x==min(M,2**b) and y==counts((M,),b,M,True);results['direct_tree'].append([M,b,x,y])
  e,o=lift(E,M),lift(O,M)
  for r in range(1,M):
   for subset in combinations(range(2*M),r):
    s=sum(1<<i for i in subset);assert h(e,s)==h(o,s);results['balanced_checks']+=1
  assert all(x.bit_count()==M for x in e+o)
 # M16: independent Walsh transform by butterfly, comparing every coefficient on 15 free bits
 M=16; n=1<<(M-2)
 def walsh(p):
  a=[int(x.bit_count()%2==p) for x in range(1<<(M-1))];s=1
  while s<len(a):
   for i in range(0,len(a),2*s):
    for j in range(i,i+s):a[j],a[j+s]=a[j]+a[j+s],a[j]-a[j+s]
   s*=2
  return a
 e,o=walsh(0),walsh(1); assert e[0]==o[0]==n and e[-1]==n and o[-1]==-n and e[:-1]==o[:-1];results['moment_checks_M16']=len(e)
 for d in range(1,4):
  for p in (0,1):
   c,M=cart(columns(4,p),4,d);v=leaves(c,M,2*d);assert v==counts((4,)*d,2*d,4,bool(p));results['cartesian'].append([d,p,v,M])
 for M in (4,8,16):
  m=M.bit_length()-1;n=1<<(M-2);ell=n+1-2*m;assert ell>0
  results['rate'].append(dict(M=M,core_length=n,payload_bits=ell,length=n+ell+1,information=m+ell,rate='1/2',min_distance=2,exponent=(1-(3-2*sqrt(2))/M),exponent_per_information_bit=(1-(3-2*sqrt(2))/M)**(1/(m+ell))))
 for M in (4,8):
  m=M.bit_length()-1
  for k in (1,2):
   for p in (0,1):
    c=join(columns(M,p),M,spc(k),1<<k); v=leaves(c,M*(1<<k),m+k)
    # extra payload can be used to rebalance finite leaf allocations, so only check lower and upper.
    assert v>=(M-p)*(1<<k) and v<=M*(1<<k);results['payload_checks'].append([M,k,p,v,M*(1<<k)])
 for q in (F(1,100),F(1,10),F(1,2),F(9,10)):
  x,y=bec(columns(4,0),4,q),bec(columns(4,1),4,q);assert y-x==q**3*(1-q)/4;results['bec'].append([str(q),str(x),str(y),str(y-x)])
 (ROOT/'results/Geometry_10.json').write_text(json.dumps(results,indent=2)+'\n');print('PASS geometry', {k:len(v) if isinstance(v,list) else v for k,v in results.items()})
if __name__=='__main__':main()
