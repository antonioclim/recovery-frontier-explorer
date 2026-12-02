"""Exact independent adaptive and full-read checks; Python stdlib only."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from pathlib import Path
import csv,json,math
ROOT=Path(__file__).resolve().parents[1]
# Direct labels; not imported from the previous geometry or BEC oracle.
E=((0,0,0,0),(0,1,1,0),(1,0,1,0),(1,1,0,0))
O=tuple(tuple(int(i==j) for j in range(4)) for i in range(4))

def channels(delta,q):
 return ((1-delta)*(1-q),(1-delta)*q,delta)

def tree(C,delta,q,B):
 # Unnormalised posterior masses; exact decision tree, maximising among all unused columns.
 c,w,e=channels(delta,q)
 # Common denominators permit small integer arithmetic and avoid normalisation.
 den=math.lcm(c.denominator,w.denominator,e.denominator); cs,ws,es=(int(x*den) for x in (c,w,e));
 @lru_cache(None)
 def opt(masses,unused,b):
  if b==0:return max(masses)
  stop=max(masses)*den**b
  return max([stop]+[sum(opt(tuple(a*(es if y==2 else cs if C[m][i]==y else ws) for m,a in enumerate(masses)),unused^(1<<i),b-1) for y in range(3)) for i in range(4) if (unused>>i)&1])
 return F(opt((1,1,1,1),15,B),4*den**B)

def full(C,delta,q):
 c,w,e=channels(delta,q)
 return sum(max(math.prod(e if y==2 else c if x==y else w for x,y in zip(row,obs)) for row in C) for obs in product(range(3),repeat=4))/4

def formulas(delta,q):
 s=1-delta;u=1-q
 eb=(delta+2*s*u)**2/4
 ob=eb-s*s*u*(1-2*q)/4
 ef=delta**3/4+3*s*delta**2*u/2+(3*s*s*delta+s**3)*u*u
 of=ef+s*(1-2*q)*(delta**3-q*u*s*s*(1+3*delta))/4
 return eb,ob,ef,of

def main():
 rows=[];counts={'strict_reversal':0,'same_E_preferred':0,'full_tie_budget_E':0,'both_tie':0}
 for i,j in product(range(21),repeat=2):
  d,q=F(i,20),F(j,40);pred=formulas(d,q);got=tree(E,d,q,2),tree(O,d,q,2),full(E,d,q),full(O,d,q)
  assert pred==got,(d,q,pred,got)
  assert pred[0]>=pred[1]
  if pred[0]==pred[1]:assert pred[2]==pred[3];status='both_tie'
  elif pred[3]>pred[2]:status='strict_reversal'
  elif pred[3]<pred[2]:status='same_E_preferred'
  else:status='full_tie_budget_E'
  if q==0:
   assert pred[0]==(1-d/2)**2 and pred[0]-pred[1]==(1-d)**2/4
   assert pred[3]-pred[2]==d**3*(1-d)/4
  counts[status]+=1;rows.append((str(d),str(q),*(str(x) for x in pred),str(pred[0]-pred[1]),str(pred[3]-pred[2]),status))
 with (ROOT/'results/Ternary_11.tsv').open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['delta','q','E_budget2','O_budget2','E_full4','O_full4','E_minus_O_budget','O_minus_E_full','status']);w.writerows(rows)
 # Threshold monotonicity follows analytically; bisection only illustrates it.
 thresh=[]
 for q in (0,.001,.01,.05,.1,.2,.3,.49):
  l=0.;h=1.
  for _ in range(80):
   d=(l+h)/2
   if d**3>q*(1-q)*(1-d)**2*(1+3*d):h=d
   else:l=d
  thresh.append({'q':q,'delta_threshold':(l+h)/2 if q else 0.})
 result={'grid_points':len(rows),'exact_value_comparisons':4*len(rows),'boundary_BEC_checks':21,'counts':counts,'threshold_examples':thresh,'max_full_BEC_gain_M4':str(F(27,1024)),'max_full_BEC_gain_formula':'(n-1)^(n-1)/(M*n^n), at delta=(n-1)/n'}
 (ROOT/'results/Ternary_11.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
if __name__=='__main__':main()
