"""Exact rational certificate for two-regime global decoding on fixed static plans."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from pathlib import Path
import math,json,random
from design9 import Q,DEN,build,eval_plan,opt_fixed,WEIGHTS,make
from global9 import fresh_plan,decoder,exact_local
ROOT=Path(__file__).resolve().parents[1]

def pair_patterns(cs,p):
 i,j,o=p; out=[]
 for r in range(2):
  c,w,e=cs[i][r] if o in (1,3,4) else (0,0,Q)
  d,v,f=cs[j][r] if o in (2,3,4) else (0,0,Q)
  out.append(((e*f,), (2*c*f,), (2*e*d,), (2*c*d,), (2*c*v,2*w*d)))
 return [tuple(zip(out[0][z],out[1][z])) for z in range(5)]

def groups(cs,plan):
 P=[pair_patterns(cs,p) for p in plan]; k=len(P);result=[]
 for zs in product(range(5),repeat=k):
  choices=[P[i][z] for i,z in enumerate(zs)]
  if any(all(a==b==0 for a,b in c) for c in choices):continue
  pts=sorted({(math.prod(a for a,b in v),math.prod(b for a,b in v)) for v in product(*choices)})
  pts=[v for v in pts if any(v)]
  if pts:result.append(pts)
 return result

def hull(points):
 """Upper envelope lines b + lambda (a-b), each retains its payoff vector."""
 by={}
 for a,b in points:
  s=a-b
  if s not in by or b>by[s][1]:by[s]=(a,b)
 H=[]
 for s,(a,b) in sorted(by.items()):
  while H:
   t,u,v,x=H[-1]; crossing=F(v-b,s-t)
   if x is None or crossing>x:break
   H.pop()
  H.append((s,a,b,crossing if H else None))
 return H

def extremes(G,lam):
 lo=[0,0];hi=[0,0]
 for pts in G:
  val=max(lam*a+(1-lam)*b for a,b in pts)
  active=[(a,b) for a,b in pts if lam*a+(1-lam)*b==val]
  u=min(active,key=lambda x:x[0]-x[1]);v=max(active,key=lambda x:x[0]-x[1])
  for i in range(2):lo[i]+=u[i];hi[i]+=v[i]
 return lo,hi

def tie_opt(lo,hi):
 if lo[0]>=lo[1]:return F(0)
 if hi[0]<=hi[1]:return F(1)
 return F(lo[1]-lo[0],(hi[0]-hi[1])-(lo[0]-lo[1]))

def optimise(G):
 A=B=0;events=defaultdict(lambda:[0,0]);total=0
 for pts in G:
  H=hull(pts);total+=len(H)
  idx=max(i for i,(_,a,b,t) in enumerate(H) if t is None or t<=0)
  A+=H[idx][1]; B+=H[idx][2]
  for i in range(idx+1,len(H)):
   _,a,b,t=H[i]
   if t>1:break
   events[t][0]+=a-H[i-1][1];events[t][1]+=b-H[i-1][2]
 lam=F(0)
 if A<B:
  lam=F(1)
  for t,(a,b) in sorted(events.items()):
   A+=a;B+=b
   if A>=B:lam=t;break
 lo,hi=extremes(G,lam)
 dual=lam*lo[0]+(1-lam)*lo[1]
 if lam==0:mix=F(1)
 elif lam==1:mix=F(0)
 else:mix=tie_opt(lo,hi)
 pr=[(1-mix)*lo[i]+mix*hi[i] for i in range(2)]
 assert 0<=mix<=1 and min(pr)==dual,(lam,lo,hi,mix,pr,dual)
 lo50,hi50=extremes(G,F(1,2));t=tie_opt(lo50,hi50)
 v50=min((1-t)*lo50[i]+t*hi50[i] for i in range(2))
 return dict(value=dual,lambda_=lam,lo=lo,hi=hi,mix=mix,primal=pr,uniform_prior=v50,envelope_lines=total,breakpoints=len(events))

def raw_likelihood(cs,plan):
 k=len(plan);sites=[]
 for l,(i,j,o) in enumerate(plan):
  if o in (1,3,4):sites.append((i,l))
  if o in (2,3,4):sites.append((j,l))
 r=len(sites);G=[]
 for obs in product(range(3),repeat=r):
  pts=[]
  for x in range(1<<k):
   p=[]
   for theta in range(2):
    p.append(math.prod(cs[i][theta][2 if y==2 else y^((x>>l)&1)] for y,(i,l) in zip(obs,sites)))
   pts.append(tuple(p))
  G.append(pts)
 return G,(1<<k)*Q**r

def raw_lp(G,D):
 import numpy as np
 from scipy.optimize import linprog
 from scipy.sparse import lil_matrix
 n=len(G);m=len(G[0]);nv=n*m+1
 eq=lil_matrix((n,nv));ub=lil_matrix((2,nv));obj=np.zeros(nv);obj[-1]=-1
 for j,pts in enumerate(G):
  eq[j,j*m:(j+1)*m]=1
  for l,(a,b) in enumerate(pts):ub[0,j*m+l]=-a/D;ub[1,j*m+l]=-b/D
 ub[:,-1]=1
 res=linprog(obj,A_ub=ub.tocsr(),b_ub=np.zeros(2),A_eq=eq.tocsr(),b_eq=np.ones(n),bounds=(0,1),method='highs')
 assert res.success,res.message
 return float(res.x[-1])

def local_vectors(E,plan):
 P=[]
 for i,j,o in plan:P.append([E[i,j][v][1:3] for v in ((3,4) if o>=3 else (o,))])
 return [(math.prod(a for a,b in z),math.prod(b for a,b in z)) for z in product(*P)]

def serialise(obj):
 if isinstance(obj,F):return str(obj)
 if isinstance(obj,dict):return {k:serialise(v) for k,v in obj.items()}
 if isinstance(obj,(list,tuple)):return [serialise(v) for v in obj]
 return obj

def instance(rng,n,fam):
 cs,cost,B,params=make(rng,n,0 if fam in (0,1) else 1); rr=list(range(n));rng.shuffle(rr)
 if fam==0:cs=[(a,a) for a,b in cs];params=[(a,a) for a,b in params]
 if fam==3:
  cs[0]=((Q,0,0),(Q,0,0));cs[1]=((900,0,100),(100,0,900));params[0]=params[1]=None
  for i in range(2,n,2):
   a=rng.randint(720,960);e=rng.randint(0,30);b=rng.randint(480,600);f=rng.randint(0,30)
   good=(a,Q-a-e,e);bad=(b,Q-b-f,f)
   cs[i]=(good,bad);cs[i+1]=(bad,good);params[i]=params[i+1]=None
  E=build(cs,cost);B=min(sum(cost),max(B,cost[0]+cost[1]+1));P=tuple((i,i+1) for i in range(2,n,2))
  cand=[((0,1,3),)+opt_fixed(E,P,B-cost[0]-cost[1],t) for t in WEIGHTS];plan=max(cand,key=lambda p:eval_plan(E,p,B)[0])
 else:
  b,p=fresh_plan(cs,cost,B,rr);plan=max((b,p),key=lambda p:eval_plan(build(cs,cost),p,B)[0])
 return cs,cost,B,params,plan

def main():
 rng=random.Random(101006);rows=[]
 for n in (6,8,12):
  for fam in range(4):
   for r in range(3):
    cs,cost,B,params,plan=instance(rng,n,fam);E=build(cs,cost);den=DEN**(n//2)
    G=groups(cs,plan);sol=optimise(G);local=local_vectors(E,plan);lv=max(min(x) for x in local);locmix=optimise([local]);assert exact_local(E,plan)[0][:2] in local
    th,vec,thr,sp,tests=decoder(cs,plan)
    genie=min(sum(max(v[i] for v in pts) for pts in G) for i in range(2))
    assert max(lv,th,locmix['value'],sol['uniform_prior'])<=sol['value']<=genie
    check=None
    if n==6:
     RG,RD=raw_likelihood(cs,plan)
     raw=optimise(RG);assert raw['value']/RD==sol['value']/den
     for lam in (F(0),F(1,2),F(1),sol['lambda_']):
      assert sum(max(lam*a+(1-lam)*b for a,b in pts) for pts in RG)/RD==sum(max(lam*a+(1-lam)*b for a,b in pts) for pts in G)/den
     lp=raw_lp(RG,RD);assert abs(lp-float(sol['value']/den))<1e-8
     check=dict(raw_outputs=len(RG),raw_candidates=len(RG)*len(RG[0]),lp_abs_difference=abs(lp-float(sol['value']/den)))
    row=dict(id=f'D{n}F{fam}R{r}',n=n,family=fam,channels=cs,costs=cost,budget=B,plan=plan,params=params,den=den,groups=len(G),options=sum(map(len,G)),local=lv,local_mixed=locmix['value'],threshold=th,threshold_vector=vec,threshold_value=thr,genie=genie,global_exact=sol,raw_check=check)
    rows.append(serialise(row));print(row['id'], 'local',float(F(lv,den)),'global',float(sol['value']/den),'gain pp',100*float((sol['value']-max(lv,th,locmix['value']))/den),flush=True)
 (ROOT/'results/Decoder_10.json').write_text(json.dumps(rows,indent=2)+'\n');print('PASS',len(rows))
if __name__=='__main__':main()
