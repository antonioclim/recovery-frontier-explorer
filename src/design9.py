"""Robust static repetition-two layout and hard budget; exact rational payoffs."""
import random,math,json,itertools as it,networkx as nx,sys
from functools import lru_cache
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];Q=1000;DEN=2*Q*Q;S=128;W=4*S
WEIGHTS=(0,1,2,3,4);PENALTIES=(0,W//16,W//8,W//4,W//2,W)
def chan(p,mu,t):
 cdf=lambda x:(1+math.erf(x/math.sqrt(2)))/2
 a,b=cdf(mu-t),cdf(-mu-t);w=round(Q*(p*a+(1-p)*b));e=Q-round(Q*(a+b));c=Q-w-e
 assert c>=w>=0 and e>=0;return c,w,e
def scores(a,b):
 c,w,e=a;d,v,f=b
 return (DEN//2,2*Q*c+Q*e,2*Q*d+Q*f,2*Q*c+2*e*d+e*f,2*Q*d+2*f*c+e*f)
@lru_cache(None)
def upperlog(x):
 a,b=x**S,DEN**S;d=a.bit_length()-b.bit_length()
 if (a<<(-d) if d<0 else a)<(b if d<0 else b<<d):d-=1
 eq=(a<<(-d)==b) if d<0 else (a==b<<d)
 return d+int(not eq)
def exact_leq_log(num,den,u):
 a,b=num**W,den**W
 return (a<<(-u)<=b) if u<0 else (a<=b<<u)
def pairings(xs):
 if not xs:yield ();return
 i=xs[0]
 for j in xs[1:]:
  for rest in pairings(tuple(x for x in xs[1:] if x!=j)):yield ((i,j),)+rest

def make(rng,n,fam):
 cs=[];params=[];cost=[rng.randint(1,4) for _ in range(n)]
 for i in range(n):
  a=[rng.randint(0,200)/1000,rng.randint(8,32)/10,rng.randint(0,16)/10]
  if fam==0:b=[min(.45,max(0,a[0]+rng.choice([-.02,.02,.05]))),max(.3,a[1]+rng.choice([-.3,.0,.3])),a[2]]
  elif fam==1:b=[max(0,.22-a[0]),max(.4,4-a[1]),a[2]]
  else:b=[rng.randint(0,300)/1000,rng.randint(5,35)/10,rng.randint(0,20)/10]
  cs.append((chan(*a),chan(*b)));params.append((a,b))
 return cs,cost,max(1,round(sum(cost)*rng.choice([.45,.6,.75]))),params

def build(cs,cost):
 E={}
 for i,j in it.combinations(range(len(cs)),2):
  ss=[scores(cs[i][r],cs[j][r]) for r in range(2)];cc=(0,cost[i],cost[j],cost[i]+cost[j],cost[i]+cost[j]);opts=[]
  for o in range(5):
   x,y=ss[0][o],ss[1][o];opts.append((cc[o],x,y,upperlog(x),upperlog(y)))
  E[i,j]=opts
 return E

def eval_plan(E,p,B):
 used=set();cost=0;x=y=1
 for i,j,o in p:
  assert i<j and i not in used and j not in used;used.update((i,j));c,a,b,_,_=E[i,j][o];cost+=c;x*=a;y*=b
 assert cost<=B and len(used)*(len(used)-1)//2==len(E)
 return min(x,y),x,y,cost

def opt_fixed(E,pairs,B,t):
 dp={0:(0,())}
 for i,j in pairs:
  nxt={}
  for b,(v,p) in dp.items():
   for o,(c,x,y,l,h) in enumerate(E[i,j]):
    z=b+c
    if z>B:continue
    s=v+t*l+(4-t)*h
    if z not in nxt or s>nxt[z][0]:nxt[z]=(s,p+((i,j,o),))
  dp=nxt
 return max(dp.values(),key=lambda z:z[0])[1]

def matching(E,n,t,lam):
 G=nx.Graph();G.add_nodes_from(range(n))
 for (i,j),opts in E.items():
  w=max(t*l+(4-t)*h-lam*c for c,x,y,l,h in opts);G.add_edge(i,j,weight=w)
 pairs=tuple(sorted(tuple(sorted(x)) for x in nx.max_weight_matching(G,maxcardinality=True)));assert len(pairs)==n//2
 val=sum(G[i][j]['weight'] for i,j in pairs)
 if n<=8:assert val==max(sum(G[i][j]['weight'] for i,j in p) for p in pairings(tuple(range(n))))
 return pairs,val

def exact(E,n,B):
 best=0;bestp=None;bestenv=[0,0];count=0
 for p in pairings(tuple(range(n))):
  def dfs(j,b,x,y,plan):
   nonlocal best,bestp,count
   if j==len(p):
    count+=1;v=min(x,y);bestenv[0]=max(bestenv[0],x);bestenv[1]=max(bestenv[1],y)
    if v>best:best=v;bestp=plan
    return
   i,k=p[j]
   for o,(c,a,h,_,_) in enumerate(E[i,k]):
    if c<=b:dfs(j+1,b-c,x*a,y*h,plan+((i,k,o),))
  dfs(0,B,1,1,())
 return best,bestp,bestenv,count

def validate_pair(rng):
 for z in range(100):
  a=chan(rng.random()*.4,rng.random()*3,rng.random()*2);b=chan(rng.random()*.4,rng.random()*3,rng.random()*2)
  for o in range(5):
   total=0
   for i,j in it.product(range(3),repeat=2):
    ii=i if o in (1,3,4) else 2;jj=j if o in (2,3,4) else 2
    out=(jj if jj!=2 else ii) if o==4 else (ii if ii!=2 else jj)
    total+=a[i]*b[j]*(2 if out==0 else 1 if out==2 else 0)
   assert total==scores(a,b)[o]

def run(part):
 rng=random.Random(91011);validate_pair(rng);rows=[]
 for n,rep in [(6,4),(8,4),(16,2),(32,1),(64,1)]:
  for fam in range(3):
   for trial in range(rep):
    cs,cost,B,params=make(rng,n,fam);rr=list(range(n));rng.shuffle(rr)
    if part=='small' and n>8 or part=='medium' and n not in (16,32) or part=='large' and n!=64:continue
    E=build(cs,cost);k=n//2;den=DEN**k
    sorters=[sorted(range(n),key=lambda i:(sum(c[2] for c in cs[i]),i)),sorted(range(n),key=lambda i:(sum(c[1]/max(1,c[0]+c[1]) for c in cs[i]),i))]
    base=[]
    for order in sorters:
     base.extend([list(zip(order[::2],order[1::2])),list(zip(order[:k],order[k:][::-1]))])
    base.extend([list(zip(rr[::2],rr[1::2])),list(zip(range(0,n,2),range(1,n,2)))])
    base=[tuple(sorted(tuple(sorted(p)) for p in a)) for a in base]
    def best_plan(pairs,tvalues):
     plans=[opt_fixed(E,pairs,B,t) for t in tvalues];return max(plans,key=lambda p:eval_plan(E,p,B)[0])
    baselines=[best_plan(p,WEIGHTS) for p in base];bp=max(baselines,key=lambda p:eval_plan(E,p,B)[0]);v0=eval_plan(E,bp,B)[0]
    best=bp;val=v0;upper=0;allmatches=set();bounds=[]
    for t,lam in it.product(WEIGHTS,PENALTIES):
     pairs,score=matching(E,n,t,lam);u=score+lam*B;upper=min(upper,u);bounds.append([t,lam,u]);allmatches.add(pairs)
    for pairs in sorted(allmatches):
     p=best_plan(pairs,WEIGHTS);v=eval_plan(E,p,B)[0]
     if v>val:best=p;val=v
    assert exact_leq_log(val,den,upper)
    row=dict(id=f'N{n}F{fam}R{trial}',n=n,k=k,family=fam,params=params,channels=cs,costs=cost,budget=B,den=den,baseline_scores=[eval_plan(E,p,B)[0] for p in baselines],baseline_plan=bp,baseline=v0,proposed_plan=best,proposed=val,proposed_vector=eval_plan(E,best,B)[1:3],spent=eval_plan(E,best,B)[3],upper_log_units=upper,bounds=bounds,unique_matching_candidates=len(allmatches))
    if n<=8:
     v,p,env,ct=exact(E,n,B);assert v>=val and exact_leq_log(v,den,upper);assert eval_plan(E,p,B)[0]==v;row.update(oracle=v,oracle_plan=p,env_oracle=env,enumerated=ct)
    rows.append(row);print(row['id'],'gain',round(math.log2(val/v0)/k,6),'uppergap',round(upper/W/k-(math.log2(val)-math.log2(den))/k,6),'oracle',row.get('oracle')==val,flush=True)
 (ROOT/'results'/f'Design_9_{part}.json').write_text(json.dumps(rows,indent=2)+'\n');print('PASS',len(rows),'instances; 500 pair checks')
if __name__=='__main__':run(sys.argv[1])
