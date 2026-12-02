"""Independent exact BEC hard-access dynamic program, no simulation."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json
from geometry10 import columns,cart,leaves,bec,join,spc
ROOT=Path(__file__).resolve().parents[1]
def solve(C,M,B,delta):
 @lru_cache(None)
 def f(s,unused,b):
  if not s:return F(0)
  if b==0 or not unused or s.bit_count()==1:return F(1)
  best=F(1);remaining=unused
  while remaining:
   i=remaining&-remaining;remaining^=i;j=i.bit_length()-1;x=C[j];r=unused^i
   if not s&x or not s&~x:continue
   best=max(best,delta*f(s,r,b-1)+(1-delta)*(f(s&x,r,b-1)+f(s&~x,r,b-1)))
  return best
 v=f((1<<M)-1,(1<<len(C))-1,B)/M
 return v,f.cache_info().currsize

def main():
 rows=[]
 for d in (1,2):
  E,M=cart(columns(4,0),4,d);O,_=cart(columns(4,1),4,d);B=2*d
  w=F(leaves(O,M,B),M)
  for delta in (F(1,100),F(1,10),F(1,2),F(9,10)):
   e,a=solve(E,M,B,delta);o,b=solve(O,M,B,delta);fullE=bec(E,M,delta);fullO=bec(O,M,delta)
   assert e==(1-delta/2)**B and e-o>=(1-delta)**B*(1-w)>0 and fullO>fullE
   if d==1:assert e-o==(1-delta)**2/4
   rows.append(dict(d=d,B=B,delta=str(delta),E=str(e),O=str(o),fullE=str(fullE),fullO=str(fullO),gap=str(e-o),gap_lower=str((1-delta)**B*(1-w)),states=[a,b]))
 # one block padded at rate 1/2, min distance 2, all 8 messages
 E=join(columns(4,0),4,spc(1),2);O=join(columns(4,1),4,spc(1),2);M=8;B=3;w=F(leaves(O,M,B),M)
 for delta in (F(1,100),F(1,10),F(1,2),F(9,10)):
  e,a=solve(E,M,B,delta);o,b=solve(O,M,B,delta);fullE=bec(E,M,delta);fullO=bec(O,M,delta)
  assert e==(1-delta/2)**B and e-o>=(1-delta)**B*(1-w)>0 and fullO>fullE
  rows.append(dict(d=1,B=B,padded=True,delta=str(delta),E=str(e),O=str(o),fullE=str(fullE),fullO=str(fullO),gap=str(e-o),gap_lower=str((1-delta)**B*(1-w)),states=[a,b]))
 (ROOT/'results/Erasure_10.json').write_text(json.dumps(rows,indent=2)+'\n');print('PASS',len(rows))
if __name__=='__main__':main()
