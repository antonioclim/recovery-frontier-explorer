"""Global syndrome threshold decoder with exact success-weighted convolution."""
import itertools as it, math, random, json, sys
from functools import lru_cache
from design9 import *

def pattern(a,b,o):
 c,w,e=a;d,v,f=b
 # (pattern, probability numerator, success if i priority, success if j priority)
 # all denominators DEN; pattern invariant under bit complementation.
 if o==0:return [(0,DEN,DEN//2,DEN//2)]
 if o==1:return [(0,2*Q*e,Q*e,Q*e),(1,2*Q*(c+w),2*Q*c,2*Q*c)]
 if o==2:return [(0,2*Q*f,Q*f,Q*f),(2,2*Q*(d+v),2*Q*d,2*Q*d)]
 return [(0,2*e*f,e*f,e*f),(1,2*(c+w)*f,2*c*f,2*c*f),(2,2*e*(d+v),2*e*d,2*e*d),(3,2*(c*d+w*v),2*c*d,2*c*d),(4,2*(c*v+w*d),2*c*v,2*w*d)]

def score_ratio(p0,p1):
 if not p0:return 128 if p1 else 0
 if not p1:return -128
 a,b=p1**8,p0**8;d=a.bit_length()-b.bit_length()
 if (a<<(-d) if d<0 else a)<(b if d<0 else b<<d):d-=1
 eq=(a<<(-d)==b) if d<0 else (a==b<<d)
 return max(-128,min(128,d+int(not eq)))

def exact_local(E,p):
 # fixed matching AND fixed read set. Enumerate/prune only priority choices.
 frontier=[(1,1,())];peak=1
 for i,j,o in p:
  cand={}
  for x,y,path in frontier:
   for a in ((3,4) if o>=3 else (o,)):
    _,u,v,_,_=E[i,j][a];xx,yy=x*u,y*v
    if xx not in cand or yy>cand[xx][0]:cand[xx]=(yy,path+((i,j,a),))
  best=-1;frontier=[]
  for x,(y,path) in sorted(cand.items(),reverse=True):
   if y>best:frontier.append((x,y,path));best=y
  peak=max(peak,len(frontier))
 return max(frontier,key=lambda z:min(z[:2])),peak

def decoder(cs,p):
 ds=[[{0:1} for _ in range(2)] for _ in range(2)];spec=[]
 for i,j,o in p:
  P=[pattern(cs[i][r],cs[j][r],o) for r in range(2)];s=[score_ratio(a[1],b[1]) for a,b in zip(*P)]
  pri=[int(scores(cs[i][r],cs[j][r])[4]>scores(cs[i][r],cs[j][r])[3]) for r in range(2)]
  spec.append(dict(i=i,j=j,o=o,scores=s,priority=pri,patterns=[a[0] for a in P[0]]))
  for r in range(2):
   for est in range(2):
    z={}
    for (pat,prob,a,b),sc in zip(P[r],s):
     good=(a,b)[pri[est]]
     if good:z[sc]=z.get(sc,0)+good
    nxt={}
    for x,v in ds[r][est].items():
     for y,w in z.items():nxt[x+y]=nxt.get(x+y,0)+v*w
    ds[r][est]=nxt
 # choose theta 1 iff score>=threshold. extremes include unconditional MAP priorities.
 keys=sorted(set().union(*(set(x) for r in ds for x in r)))
 sums=[sum(ds[r][1].values()) for r in range(2)];best=min(sums);vec=list(sums);thr=keys[0];thresholds=len(keys)+1
 for z in keys:
  for r in range(2):sums[r]+=ds[r][0].get(z,0)-ds[r][1].get(z,0)
  if min(sums)>best:best=min(sums);vec=list(sums);thr=z+1
 return best,vec,thr,spec,thresholds

def direct(cs,p,thr,spec,r):
 # independent direct raw observation enumeration conditional on all-zero message;
 # sum over unobserved cells too. Uniform guesses produce integer powers of 2.
 n=len(cs);total=0
 for obs in it.product(range(3),repeat=n):
  likelihood=math.prod(cs[i][r][obs[i]] for i in range(n))
  if not likelihood:continue
  val=0;states=[]
  for (i,j,o),sp in zip(p,spec):
   a=obs[i] if o in (1,3,4) else 2;b=obs[j] if o in (2,3,4) else 2
   typ=0 if a==2 and b==2 else 1 if b==2 else 2 if a==2 else 3 if a==b else 4
   val+=sp['scores'][sp['patterns'].index(typ)];states.append((a,b,sp))
  est=int(val>=thr);good=1
  for a,b,sp in states:
   out=(b if b!=2 else a) if sp['priority'][est] else (a if a!=2 else b)
   good*=2 if out==0 else 1 if out==2 else 0
   if not good:break
  total+=likelihood*good
 return total

def genie(E,n,B):
 EE={}
 for ij,opts in E.items():
  c=opts[3][0];x=max(opts[3][1],opts[4][1]);y=max(opts[3][2],opts[4][2]);o=(c,x,y,upperlog(x),upperlog(y));EE[ij]=opts[:3]+[o,o]
 u=0
 for t,lam in it.product(WEIGHTS,PENALTIES):
  _,v=matching(EE,n,t,lam);u=min(u,v+lam*B)
 return u,exact(EE,n,B)[0] if n<=8 else None

def fresh_plan(cs,cost,B,rr):
 n=len(cs);k=n//2;E=build(cs,cost);orders=[sorted(range(n),key=lambda i:(sum(c[2] for c in cs[i]),i)),sorted(range(n),key=lambda i:(sum(c[1]/max(1,c[0]+c[1]) for c in cs[i]),i))];base=[]
 for order in orders:base.extend([list(zip(order[::2],order[1::2])),list(zip(order[:k],order[k:][::-1]))])
 base.extend([list(zip(rr[::2],rr[1::2])),list(zip(range(0,n,2),range(1,n,2)))])
 base=[tuple(sorted(tuple(sorted(p)) for p in a)) for a in base]
 def best(p):return max([opt_fixed(E,p,B,t) for t in WEIGHTS],key=lambda x:eval_plan(E,x,B)[0])
 b=max([best(p) for p in base],key=lambda x:eval_plan(E,x,B)[0]);v=b
 pp={matching(E,n,t,lam)[0] for t,lam in it.product(WEIGHTS,PENALTIES)}
 for p in sorted(pp):
  x=best(p)
  if eval_plan(E,x,B)[0]>eval_plan(E,v,B)[0]:v=x
 return b,v

def run(part):
 rows=[];inp=[]
 if part=='historical':
  for s in ('small','medium','large'):inp+=json.loads((ROOT/'results'/f'Design_9_{s}.json').read_text())
 else:
  rng=random.Random(91012)
  for n in (8,16,32,64):
   for fam in range(3):
    for r in range(2):
     cs,cost,B,params=make(rng,n,fam);rr=list(range(n));rng.shuffle(rr)
     if (part=='fresh_small' and n>16 or part=='fresh_large' and n<=16 or part=='fresh32' and n!=32 or part=='fresh64a' and (n!=64 or fam==2) or part=='fresh64b' and (n!=64 or fam!=2)):continue
     b,v=fresh_plan(cs,cost,B,rr);inp.append(dict(id=f'G{n}F{fam}R{r}',n=n,channels=cs,costs=cost,budget=B,params=params,baseline_plan=b,proposed_plan=v))
 for j,row in enumerate(inp):
  cs=row['channels'];n=row['n'];B=row['budget'];E=build(cs,row['costs']);den=DEN**(n//2);out=[]
  for p in (row['baseline_plan'],row['proposed_plan']):
   p=tuple(map(tuple,p));(x,y,lp),peak=exact_local(E,p);assert eval_plan(E,lp,B)[0]==min(x,y)
   a,v,t,spec,tests=decoder(cs,p)
   if j<6 and n<=8:
    assert [direct(cs,p,t,spec,r) for r in range(2)]==v
   out.append(dict(read_plan=p,local_plan=lp,local=min(x,y),local_vector=[x,y],frontier_peak=peak,threshold_success=a,threshold_vector=v,threshold=t,threshold_tests=tests,decoder_spec=spec))
  loc=max(o['local'] for o in out);g=max(o['threshold_success'] for o in out);port=max(loc,g);u,oracle=genie(E,n,B);assert exact_leq_log(port,den,u)
  if oracle is not None:assert port<=oracle and exact_leq_log(oracle,den,u)
  rows.append(dict(id=row['id'],n=n,channels=cs,costs=row['costs'],budget=B,den=den,plans=out,local=loc,threshold=g,portfolio=port,genie_log_upper=u,genie_oracle=oracle))
  print(row['id'],'gain',round(math.log2(g/loc)/(n//2),7),'genie gap',round(u/W/(n//2)-(math.log2(port)-math.log2(den))/(n//2),7),'frontier',max(o['frontier_peak'] for o in out),flush=True)
 (ROOT/'results'/f'Decoder_9_{part}.json').write_text(json.dumps(rows,indent=2)+'\n');print('PASS',len(rows))
if __name__=='__main__':run(sys.argv[1])
