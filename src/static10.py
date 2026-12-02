"""Exact joint static-layout oracle and reconstruction of feasible endpoint decoders."""
from fractions import Fraction as F
from itertools import product
import math,json
from pathlib import Path
from minimax10 import groups,optimise,raw_likelihood
from design9 import build,pairings,DEN
ROOT=Path(__file__).resolve().parents[1]

def raw_primal(G,lam):
 # choose actual message index in each observation with extremal slope among Bayes ties.
 out=[[0,0],[0,0]]
 for pts in G:
  scores=[lam*a+(1-lam)*b for a,b in pts];top=max(scores);inds=[j for j,v in enumerate(scores) if v==top]
  i=min(inds,key=lambda j:pts[j][0]-pts[j][1]);j=max(inds,key=lambda j:pts[j][0]-pts[j][1])
  for l,k in enumerate((i,j)):
   for r in range(2):out[l][r]+=pts[k][r]
 return out

def main():
 rows=[]
 for row in json.loads((ROOT/'results/Decoder_10.json').read_text()):
  if row['n']!=6:continue
  cs=row['channels'];cost=row['costs'];B=row['budget'];plan=row['plan'];D=row['den'];sol=row['global_exact'];lam=F(sol['lambda_']);G,RD=raw_likelihood(cs,plan)
  vec=raw_primal(G,lam)
  assert all(F(a,RD)==F(b,D) for x,y in zip(vec,[sol['lo'],sol['hi']]) for a,b in zip(x,y))
  mix=F(sol['mix']);assert min((1-mix)*F(vec[0][i],RD)+mix*F(vec[1][i],RD) for i in range(2))==F(sol['value'])/D
  E=build(cs,cost);best=F(sol['value']);bestp=plan;ct=pruned=solved=0;bestcert=sol
  for P in pairings(tuple(range(6))):
   for O in product(range(4),repeat=3):
    p=[(i,j,o) for (i,j),o in zip(P,O)]
    if sum(E[i,j][o][0] for i,j,o in p)>B:continue
    ct+=1
    upper=min(math.prod(max(E[i,j][z][r+1] for z in ((3,4) if o==3 else (o,))) for i,j,o in p) for r in (0,1))
    if upper<=best:pruned+=1;continue
    g=groups(cs,p);res=optimise(g);solved+=1;assert res['value']<=upper
    if res['value']>best:best=res['value'];bestp=p;bestcert=res
  assert ct==pruned+solved
  from minimax10 import serialise
  rows.append(serialise(dict(id=row['id'],den=D,original=F(sol['value']),optimal=best,plan=bestp,certificate=bestcert,feasible=ct,pruned=pruned,solved=solved,raw_primal_vectors=vec,raw_den=RD)))
  print(row['id'],ct,pruned,solved,100*float((best-F(sol['value']))/D),flush=True)
 (ROOT/'results/Static_10.json').write_text(json.dumps(rows,indent=2)+'\n');print('PASS',len(rows))
if __name__=='__main__':main()
