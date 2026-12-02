"""Independent exact two-regime evaluation by breakpoint search, not upper hull.
Re-evaluates archived plans; this is not a new experimental population.
"""
from fractions import Fraction as F
from itertools import product,combinations
from pathlib import Path
import math,json,csv
ROOT=Path(__file__).resolve().parents[1]
Q=1000

def independent_groups(channels,plan):
 # For a pair, use explicit raw outputs and collapse complement orbits only after
 # computing the two joint likelihood vectors of a correct decision.
 groups=[];conflict=0;selected=[];locals_=[]
 for i,j,opt in plan:
  a=channels[i] if opt in (1,3,4) else [(0,0,Q)]*2
  b=channels[j] if opt in (2,3,4) else [(0,0,Q)]*2
  prefs=[a[t][0]*b[t][1]-a[t][1]*b[t][0] for t in (0,1)]
  conflict+=prefs[0]*prefs[1]<0
  P=[];bad_orbits=0
  for y in ((2,2),(0,2),(2,0),(0,0),(0,1)):
   # raw output orbit size: 1 for both erased, 2 otherwise. Uniform bit prior 1/2.
   mult=1 if y==(2,2) else 2
   vals=[]
   for x in (0,1):
    vals.append(tuple(mult*a[t][2 if y[0]==2 else y[0]^x]*b[t][2 if y[1]==2 else y[1]^x] for t in (0,1)))
   diff=[vals[0][t]-vals[1][t] for t in (0,1)]
   bad_orbits+=diff[0]*diff[1]<0
   # remove duplicates and weakly dominated choices for the Bayes-value calculation
   P.append(tuple(sorted(set(v for v in vals if not any(w!=v and w[0]>=v[0] and w[1]>=v[1] for w in vals)))))
  groups.append(P);selected.append((i,j,opt,prefs,bad_orbits))
  locals_.append(sorted(set(tuple(sum(v[t] for v in vv) for t in (0,1)) for vv in product(*P))))
 G=[]
 for patterns in product(*groups):
  pts=sorted(set((math.prod(v[0] for v in choices),math.prod(v[1] for v in choices)) for choices in product(*patterns)))
  if any(a or b for a,b in pts):G.append(pts)
 L=sorted(set(tuple(math.prod(v[t] for v in vv) for t in (0,1)) for vv in product(*locals_)))
 return G,L,selected

def exact_min(G):
 # Collect every pairwise intersection; inactive intersections do not invalidate
 # the search. Convexity ensures monotonicity of the right derivative.
 xs={F(0),F(1)}
 for pts in G:
  for (a,b),(c,d) in combinations(pts,2):
   s=a-b-c+d
   if s:
    x=F(d-b,s)
    if 0<x<1:xs.add(x)
 xs=sorted(xs)
 def at(x):
  val=F(0);lo=hi=0
  for pts in G:
   scores=[(x*a+(1-x)*b,a-b) for a,b in pts];v=max(s[0] for s in scores);ss=[s[1] for s in scores if s[0]==v];val+=v;lo+=min(ss);hi+=max(ss)
  return val,lo,hi
 l=0;r=len(xs)-1
 while l<r:
  mid=(l+r)//2
  if at(xs[mid])[2]>=0:r=mid
  else:l=mid+1
 x=xs[l];v,lo,hi=at(x)
 assert (x==0 and hi>=0) or (x==1 and lo<=0) or (0<x<1 and lo<=0<=hi)
 return v,x,len(xs)

def witness(G,x):
 lo=[0,0];hi=[0,0]
 for pts in G:
  scores=[x*a+(1-x)*b for a,b in pts];v=max(scores);active=[p for p,s in zip(pts,scores) if s==v]
  u=min(active,key=lambda p:p[0]-p[1]);w=max(active,key=lambda p:p[0]-p[1])
  for t in (0,1):lo[t]+=u[t];hi[t]+=w[t]
 d0=lo[0]-lo[1];d1=hi[0]-hi[1]
 mix=F(0) if d0>=0 else F(1) if d1<=0 else F(-d0,d1-d0)
 primal=[(1-mix)*lo[t]+mix*hi[t] for t in (0,1)]
 return dict(lo=lo,hi=hi,mix=str(mix),primal=[str(v) for v in primal],value=min(primal))

def main():
 rows=[]
 for row in json.loads((ROOT/'results/Decoder_10.json').read_text()):
  G,L,p=independent_groups(row['channels'],row['plan']);value,x,num=exact_min(G);den=row['den'];g=row['global_exact'];old=F(g['value']);wit=witness(G,x)
  assert wit['value']==value>=old
  assert min(F(z) for z in g['primal'])==old
  invalid=[(i,t) for i,a in enumerate(row['channels']) for t,v in enumerate(a) if v[0]<v[1]]
  if not invalid:assert old==value
  genie=min(sum(max(v[t] for v in pts) for pts in G) for t in (0,1));assert genie>=value
  local=max(min(v) for v in L);localmix,lx,_=exact_min([L]);assert witness([L],lx)['value']==localmix
  prior50=witness(G,F(1,2))['value']
  assert F(row['local'])<=local<=localmix<=value
  assert F(row['local_mixed'])<=localmix
  conflicts=sum(v[-1]>0 for v in p)
  if conflicts==0:assert local==value==genie
  best=max(localmix,F(row['threshold']),prior50);assert best<=value
  # Old baselines remain feasible, but "optimum local" is now over the larger class.
  wit['value']=str(wit['value']);
  rows.append(dict(id=row['id'],family=row['family'],invalid_c_ge_w=invalid,conflict_pairs=conflicts,common_MAP_certified=(conflicts==0),global_exact=str(value/den),historical_global=str(old/den),correction_pp=100*float((value-old)/den),local=str(F(local,den)),local_mixed=str(localmix/den),threshold=str(F(row['threshold'],den)),prior50=str(prior50/den),genie=str(F(genie,den)),local_gap_pp=100*float((value-local)/den),best_baseline_gap_pp=100*float((value-best)/den),strict_global_gain=value>local,breakpoints=num,optimal_lambda=str(x),witness=wit,comparators={k:str(v/den) for k,v in [('local',F(local)),('local_mixed',localmix),('threshold',F(row['threshold'])),('prior50',prior50),('best',best)]}))
 def stats(k):
  dif=[F(r['global_exact'])-F(r['comparators'][k]) for r in rows];assert min(dif)>=0
  return dict(wins=sum(x>0 for x in dif),ties=sum(x==0 for x in dif),mean_pp=float(sum(dif)/len(dif)*100),max_pp=float(max(dif)*100))
 res={'instances':len(rows),'exact_recomputations':len(rows),'corrected_instances':sum(r['correction_pp']>0 for r in rows),'channel_precondition_violations':sum(len(r['invalid_c_ge_w']) for r in rows),'no_conflict':sum(r['common_MAP_certified'] for r in rows),'conflict':sum(not r['common_MAP_certified'] for r in rows),'conflict_gain':sum(r['conflict_pairs']>0 and r['strict_global_gain'] for r in rows),'conflict_tie':sum(r['conflict_pairs']>0 and not r['strict_global_gain'] for r in rows),'max_breakpoints':max(r['breakpoints'] for r in rows),'comparisons':{k:stats(k) for k in ('local','local_mixed','threshold','prior50','best')},'rows':rows}
 (ROOT/'results/Decoder_Audit_11.json').write_text(json.dumps(res,indent=2)+'\n');print({k:v for k,v in res.items() if k!='rows'})
 for r in rows:
  if r['correction_pp']:print(r['id'],r['correction_pp'],r['local_gap_pp'],r['best_baseline_gap_pp'])
if __name__=='__main__':main()
