"""Exhaustive search over distinct nonconstant normalised column types, M=5."""
from itertools import combinations
from functools import lru_cache
from collections import Counter
from fractions import Fraction
import json,sys
from pathlib import Path

def distances(cols,M,sets):
 return tuple(sum(bool(c&s) and bool(s&~c) for c in cols) for s in sets)
def coefficients(cols,M):
 a=[0]*(len(cols)+1)
 for s,h in zip(range(1,1<<M),distances(cols,M,range(1,1<<M))): a[h]+=(-1)**(s.bit_count()+1)
 return tuple(a)
def leaves(cols,M):
 @lru_cache(None)
 def opt(s,b):
  if b==0 or s.bit_count()==1:return 1
  return max([1]+[opt(s&c,b-1)+opt(s&~c,b-1) for c in cols if s&c and s&~c])
 return tuple(opt((1<<M)-1,b) for b in range(M))
def full_projection_counts(cols,M):
 a=[0]*(len(cols)+1)
 for r in range(len(cols)+1):
  for S in combinations(cols,r):a[r]+=len({tuple(bool(c&(1<<i)) for c in S) for i in range(M)})
 return tuple(a)
def independent_dp(cols,M,delta):
 # MAP success conditional on uniform compatible labels; erased read does not reduce labels.
 @lru_cache(None)
 def v(S,R,b):
  if b==0 or not R or S.bit_count()==1:return Fraction(1,S.bit_count())
  best=Fraction(1,S.bit_count()); s=S.bit_count()
  for j in R:
   rem=tuple(k for k in R if k!=j); A=S&cols[j]; D=S&~cols[j]
   val=delta*v(S,rem,b-1)
   for T in (A,D):
    if T:val+=(1-delta)*Fraction(T.bit_count(),s)*v(T,rem,b-1)
   best=max(best,val)
  return best
 return [str(v((1<<M)-1,tuple(range(len(cols))),b)) for b in range(len(cols)+1)]
def search(M):
 pool=tuple(range(2,1<<M,2)); pairs=[(1<<i)|(1<<j) for i,j in combinations(range(M),2)]; seen={}; examined=0; eligible=0; collisions=0
 for n in range(1,len(pool)+1):
  seen.clear()
  for cols in combinations(pool,n):
   examined+=1; ds=distances(cols,M,pairs)
   if not min(ds):continue
   eligible+=1; key=(ds,coefficients(cols,M)); val=leaves(cols,M)
   if key in seen:
    collisions+=1; prev, pv=seen[key]
    if val!=pv:
     assert full_projection_counts(prev,M)==full_projection_counts(cols,M)
     return {'status':'WITNESS','M':M,'n':n,'examined':examined,'injective':eligible,'matching_keys':collisions,'A':prev,'B':cols,'labelled_pairs':[(i,j) for i,j in combinations(range(M),2)],'labelled_distances':ds,'polynomial_numerator':key[1],'projection_counts_by_read_count':full_projection_counts(cols,M),'leaf_counts_A':pv,'leaf_counts_B':val,'frontiers':{str(x):{'A':independent_dp(prev,M,x),'B':independent_dp(cols,M,x)} for x in [Fraction(0),Fraction(1,4),Fraction(1,2),Fraction(1)]}}
   else:seen[key]=(cols,val)
 return {'status':'NO_WITNESS_IN_SEARCH_DOMAIN','M':M,'examined':examined,'injective':eligible,'matching_keys':collisions}
if __name__=='__main__':
 out=search(int(sys.argv[1]) if len(sys.argv)>1 else 5); print(json.dumps(out,indent=2));
