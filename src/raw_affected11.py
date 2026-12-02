"""Raw (uncompressed) likelihood check on all three corrected instances.
Each joint probability has denominator 2**k * Q**number_of_selected_sites.
No symmetry grouping is used in the observation or message enumeration.
"""
from pathlib import Path
from itertools import product
from fractions import Fraction as F
import json,math
ROOT=Path(__file__).resolve().parents[1]

def check(r,s):
 Q=1000;k=len(r['plan']);p=F(s['optimal_lambda']);a,b=p.numerator,p.denominator-p.numerator;den=p.denominator
 # Explicit local raw observation likelihood for both candidate bit values.
 P=[];n=0
 for i,j,opt in r['plan']:
  sites=[r['channels'][x] for x,f in ((i,opt in (1,3,4)),(j,opt in (2,3,4))) if f];n+=len(sites)
  local=[]
  for y in product(range(3),repeat=len(sites)):
   local.append(tuple(tuple(math.prod(site[t][2 if v==2 else v^bit] for site,v in zip(sites,y)) for t in (0,1)) for bit in (0,1)))
  P.append(local)
 total=0;lo=[0,0];hi=[0,0];nr=0
 for obs in product(*P):
  pts=[(1,1)]
  for pair in obs:pts=[(u*x,v*y) for u,v in pts for x,y in pair]
  best=-1;mn=mx=None
  for x,y in pts:
   score=a*x+b*y;d=x-y
   if score>best:best=score;mn=mx=(x,y)
   elif score==best:
    if d<mn[0]-mn[1]:mn=(x,y)
    if d>mx[0]-mx[1]:mx=(x,y)
  total+=best
  for t in (0,1):lo[t]+=mn[t];hi[t]+=mx[t]
  nr+=1
 D=(2**k)*Q**n
 v=F(total,den*D);assert v==F(s['global_exact']),(v,s['global_exact'])
 d0=lo[0]-lo[1];d1=hi[0]-hi[1];eta=F(0) if d0>=0 else F(1) if d1<=0 else F(-d0,d1-d0)
 primal=[((1-eta)*lo[t]+eta*hi[t])/D for t in (0,1)];assert min(primal)==v
 return dict(id=r['id'],raw_outputs=nr,raw_likelihood_pairs=nr*(2**k),value=str(v),primal=[str(z) for z in primal],mix=str(eta))

def main():
 rows=json.loads((ROOT/'results/Decoder_10.json').read_text());aud={r['id']:r for r in json.loads((ROOT/'results/Decoder_Audit_11.json').read_text())['rows']};out=[]
 for r in rows:
  if aud[r['id']]['correction_pp']:
   z=check(r,aud[r['id']]);out.append(z);print(z,flush=True)
 (ROOT/'results/Raw_Affected_11.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
