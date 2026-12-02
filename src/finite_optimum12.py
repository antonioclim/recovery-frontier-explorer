"""Exact work-conserving singleton product optimum by tilted query measure."""
from bec_exponent12 import F,coeff,poly,compressed,raw_product,critical,exponent
from pathlib import Path
import math,json,csv
ROOT=Path(__file__).resolve().parents[1]

def tilted(e):
 l=1/(2-e)
 p=[x*l**j for j,x in enumerate(coeff(e))]
 assert sum(p)==1 and min(p)>=0
 return l,p

def distribution(e,d):
 l,p=tilted(e);den=math.lcm(*(x.denominator for x in p));a=[int(x*den) for x in p]
 w=[1]
 for _ in range(d):
  z=[0]*(len(w)+4)
  for i,x in enumerate(w):
   if x:
    for j,y in enumerate(a):
     if y:z[i+j]+=x*y
  w=z
 D=den**d
 assert sum(w)==D
 return l,w,D

def ratio(l,w,D,B):
 # normalised by the universal counting bound 4^{-d} lambda_0^{-B}; B can exceed 2d.
 # Sum exactly using a common integer denominator for lambda_0 powers.
 tail=sum(w[B:]); lower=F(0)
 if B>0:
  # Horner: sum_{t<B} w_t l^(B-t); pad beyond degree if B>4d.
  for t in range(B):lower=(lower+(w[t] if t<len(w) else 0))*l
 return (lower+tail)/D

def optimum(e,d,B):
 l,w,D=distribution(e,d)
 return ratio(l,w,D,B)/(4**d*l**B)

def main():
 es=[F(0),F(1,10),F(6,25),F(1,4),F(1,2),F(9,10),F(1)]
 data=json.loads((ROOT/'results'/'BEC_Exponent_12.json').read_text());prev=0;cnt=0;raw=0;cases=[]
 for r in data['finite_cases']:
  e=F(r['delta']);d=r['blocks'];assert optimum(e,d,2*d)==F(r['odd_optimum']);prev+=1
 for e in es:
  l,p=tilted(e);mu=sum(j*x for j,x in enumerate(p));assert mu-2==2*critical(e)/(2-e)**3
  for d in (1,2,3,4):
   l,w,D=distribution(e,d)
   for B in (0,d,2*d,3*d,4*d):
    v=ratio(l,w,D,B)/(4**d*l**B)
    assert v==compressed(e,d,B),(e,d,B,v,compressed(e,d,B));cnt+=1
    if d<=2:assert v==raw_product(e,d,B);raw+=1
    if B==4*d:assert v==(poly(coeff(e),F(1))/4)**d
    cases.append(dict(delta=str(e),blocks=d,budget=B,optimum=str(v)))
 out=dict(inherited_cases_reconciled=prev,finite_optimum_checks=cnt,raw_mask_checks=raw,distinct_new_cases=cnt-prev,mean_checks=len(es),cases=cases,examples=[])
 for e in (F(0),F(1,10),F(1,5),F(6,25),F(1,4),F(3,10),F(1,2),F(9,10)):
  l,p=tilted(e);mu=sum(j*x for j,x in enumerate(p));lstar,re,ro,rr,alpha=exponent(e)
  for d in (1,4,16,64,256,512):
   l,w,D=distribution(e,d);r=ratio(l,w,D,2*d)
   out['examples'].append(dict(delta=str(e),blocks=d,tilted_mean=str(mu),ratio=float(r),odd_success_log10=(math.log10(r.numerator)-math.log10(r.denominator)+2*d*math.log10(float(1-e/2))),ratio_exact=str(r)))
 (ROOT/'results'/'Finite_Optimum_12.json').write_text(json.dumps(out,indent=2)+'\n')
 with (ROOT/'results'/'Finite_Ratio_Figure_Source.tsv').open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['delta','blocks','optimal_relative_success','tilted_mean'])
  for row in out['examples']:w.writerow([float(F(row['delta'])),row['blocks'],format(row['ratio'],'.16g'),float(F(row['tilted_mean']))])
 print({k:v for k,v in out.items() if k not in ('cases','examples')})
 for a in out['examples']:
  if a['blocks'] in (64,512) and a['delta'] in ('1/10','1/4','3/10','1/2'):print(a['delta'],a['blocks'],a['ratio'],a['odd_success_log10'])
if __name__=='__main__':main()
