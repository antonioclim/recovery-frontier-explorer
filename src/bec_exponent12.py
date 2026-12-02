"""Targeted exact checks of the four-message BEC exponent; no synthetic device benchmark.
Run from anywhere. Numeric roots are Decimal approximations, all finite DP checks rational.
"""
from fractions import Fraction as F
from functools import lru_cache
from decimal import Decimal as D, localcontext
from pathlib import Path
from itertools import product
import json, csv, math
ROOT=Path(__file__).resolve().parents[1]

def coeff(e):
 s=1-e
 return [F(0),s,s,s*(1+s*s),(1-s*s)*(1+s+s*s)]
def poly(a,l):return sum(x*l**j for j,x in enumerate(a))
def deriv_num(a,l):return sum((j-2)*x*l**j for j,x in enumerate(a))

def raw_discount(e,l):
 # O code rows correspond to singleton locations, unnormalised success mass.
 @lru_cache(None)
 def opt(S,A):
  if not S:return F(0)
  v=F(1)
  for i in range(4):
   t=1<<i
   if A&t:
    v=max(v,l*(e*opt(S,A^t)+(1-e)*(opt(S&t,A^t)+opt(S&~t,A^t))))
  return v
 return opt(15,15)

def compressed(e,d,b):
 # A block has s surviving labels and r informative unread singleton tests.
 @lru_cache(None)
 def opt(states,b):
  if b==0:return F(1)
  v=F(1)
  for i,(s,r) in enumerate(states):
   if s<=1 or r==0 or (i>0 and states[i]==states[i-1]):continue
   rest=states[:i]+states[i+1:]
   child=lambda t:opt(tuple(sorted(rest+(t,))),b-1)
   v=max(v,e*child((s,r-1))+(1-e)*(child((1,0))+child((s-1,r-1))))
  return v
 return opt(((4,4),)*d,b)/4**d

def raw_product(e,d,b):
 # Independent implementation: enumerate full codeword masks, not block cardinalities.
 rows=list(product(range(4),repeat=d)); N=len(rows); n=4*d
 masks=[sum(1<<j for j,row in enumerate(rows) if row[i//4]==i%4) for i in range(n)]
 @lru_cache(None)
 def opt(S,A,b):
  if not S:return F(0)
  if b==0:return F(1)
  v=F(1)
  for i,t in enumerate(masks):
   if not A&(1<<i):continue
   A1=A^(1<<i)
   v=max(v,e*opt(S,A1,b-1)+(1-e)*(opt(S&t,A1,b-1)+opt(S&~t,A1,b-1)))
  return v
 return opt((1<<N)-1,(1<<n)-1,b)/N

def full_policy_coeff(e):
 # A separate recursion returns joint-success-by-cost masses for an always-informative policy.
 @lru_cache(None)
 def rec(s,r):
  if s==1 or r==0:return (F(1),)
  a=rec(s,r-1);b=rec(s-1,r-1);v=[F(0)]*(max(len(a),len(b))+1)
  v[1]+=(1-e)
  for j,x in enumerate(a):v[j+1]+=e*x
  for j,x in enumerate(b):v[j+1]+=(1-e)*x
  return tuple(v)
 return list(rec(4,4))

def critical(e):return e**3-4*e**2+5*e-1

def exponent(e):
 with localcontext() as ctx:
  ctx.prec=70
  e=D(e.numerator)/D(e.denominator) if isinstance(e,F) else D(e)
  s=1-e; a=[D(0),s,s,s*(1+s*s),(1-s*s)*(1+s+s*s)]
  l0=1/(2-e)
  if critical(e)>=0:l=l0; alpha=2/sum(D(j)*a[j]*l**j for j in range(1,5))
  else:
   lo,hi=l0,D(1)
   for _ in range(235):
    l=(lo+hi)/2
    if a[3]*l*l+2*a[4]*l*l*l<a[1]:lo=l
    else:hi=l
   l=(lo+hi)/2;alpha=D(1)
  rE=(1-e/2)**2
  rO=(sum(a[j]*l**j for j in range(1,5))/(4*l*l)) if critical(e)<0 else rE
  if e==1:alpha=D('.5')
  return l,rE,rO,rO/rE,alpha

def convolve(a,b):
 out=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):out[i+j]+=x*y
 return out

def witness(e,d):
 # Feasible sequential policy with independent block coins and truncation at 2d.
 # Above threshold use exact rational mixture; below threshold use full policy.
 a=coeff(e); l0=1/(2-e)
 if critical(e)>=0:
  mu=sum(j*a[j]*l0**j for j in range(5));alpha=F(2)/mu
  assert 0<alpha<=1
  a=[alpha*x for x in a];a[0]=1-alpha
  assert poly(a,l0)==1
  assert sum(j*a[j]*l0**j for j in range(5))==2
 p=[F(1)]
 for _ in range(d):p=convolve(p,a)
 return sum(p[:2*d+1])/4**d

def main():
 es=[F(0),F(1,10),F(6,25),F(1,4),F(1,2),F(9,10),F(1)]
 checks=0; polys=0; dpc=0; rawc=0; witnessc=0; table=[]
 for e in es:
  a=coeff(e);l0=1/(2-e); assert a==full_policy_coeff(e);polys+=1
  assert poly(a,l0)==1
  assert deriv_num(a,l0)==2*critical(e)/(2-e)**3
  for l in sorted(set([F(1,3),F(1,2),F(2,3),F(3,4),F(9,10),F(1),l0])):
   assert raw_discount(e,l)==max(F(1),poly(a,l)),(e,l)
   checks+=1
  for d in (1,2,3,4):
   v=compressed(e,d,2*d); ve=(1-e/2)**(2*d)
   l,*_=exponent(e);l=F(str(l)).limit_denominator(10**8)
   ub=(max(F(1),poly(a,l))/(4*l*l))**d
   assert v<=min(ub,ve),(e,d,v,ub)
   assert ve-v>=(1-e)**(2*d)*(1-compressed(F(0),d,2*d))
   if e<1:assert v<ve
   w=witness(e,d);assert w<=v
   dpc+=1;witnessc+=1
   if d<=2:
    assert raw_product(e,d,2*d)==v;rawc+=1
   table.append(dict(delta=str(e),blocks=d,even=str(ve),odd_optimum=str(v),sequential_lower=str(w),discount_upper=str(ub)))
 with localcontext() as ctx:
  ctx.prec=70;lo=D(0);hi=D(1)
  for _ in range(235):
   x=(lo+hi)/2
   if critical(x)<0:lo=x
   else:hi=x
  threshold=(lo+hi)/2
  out=dict(polynomial_checks=polys,discount_checks=checks,finite_product_checks=dpc,raw_product_checks=rawc,sequential_witness_checks=witnessc,critical_delta=str(threshold),selected_exponents=[],finite_cases=table)
  for e in [F(0),F(1,20),F(1,10),F(1,5),F(6,25),F(1,4),F(3,10),F(1,2),F(9,10),F(1)]:
   l,re,ro,rr,alpha=exponent(e)
   out['selected_exponents'].append(dict(delta=str(e),lambda_star=str(l),rE=str(re),rO=str(ro),ratio_root=str(rr),mixture_alpha=str(alpha)))
  out['selected_witness_ratios']=[]
  for e in [F(1,10),F(1,4),F(1,2)]:
   for d in (16,64,256):
    ratio=witness(e,d)/(1-e/2)**(2*d)
    out['selected_witness_ratios'].append(dict(delta=str(e),blocks=d,ratio_lower=float(ratio)))
 (ROOT/'results'/'BEC_Exponent_12.json').write_text(json.dumps(out,indent=2)+'\n')
 # A figure evaluation table, not a device sample or benchmark.
 with (ROOT/'results'/'BEC_Exponent_Figure_Source.tsv').open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['delta','lambda_star','r_E','r_O','relative_root'])
  for i in range(201):
   e=F(i,200);l,re,ro,rr,_=exponent(e);w.writerow([float(e),*[format(x,'.16g') for x in (l,re,ro,rr)]])
 print(json.dumps({k:v for k,v in out.items() if k not in ('finite_cases','selected_exponents')},indent=2))
if __name__=='__main__':main()
