"""Deterministic results summary and source data for research figures."""
from fractions import Fraction as F
from pathlib import Path
import csv,json,statistics as st,math
ROOT=Path(__file__).resolve().parents[1]
rs=json.loads((ROOT/'results/Decoder_10.json').read_text());sr=json.loads((ROOT/'results/Static_10.json').read_text());er=json.loads((ROOT/'results/Erasure_10.json').read_text());ge=json.loads((ROOT/'results/Geometry_10.json').read_text())
def summary(rows):
 out={'n':len(rows),'groups':sum(r['groups'] for r in rows),'options':sum(r['options'] for r in rows),'interior_prior':sum(F(r['global_exact']['lambda_']) not in (0,1) for r in rows),'mixed_witness':sum(0<F(r['global_exact']['mix'])<1 for r in rows)}
 for name,fn in [('local',lambda r:r['local']),('local_mixed',lambda r:r['local_mixed']),('threshold',lambda r:r['threshold']),('prior50',lambda r:r['global_exact']['uniform_prior']),('portfolio',lambda r:max(F(r['local_mixed']),F(r['threshold']),F(r['global_exact']['uniform_prior']))),('genie',lambda r:r['genie'])]:
  delta=[(F(r['global_exact']['value'])-F(fn(r)))/r['den'] for r in rows];out[name]={'global_wins':sum(d>0 for d in delta),'ties':sum(d==0 for d in delta),'global_losses':sum(d<0 for d in delta),'mean_difference_pp':100*float(st.mean(delta)),'max_difference_pp':100*float(max(delta)),'min_difference_pp':100*float(min(delta))}
 return out
D=summary(rs); D['families']={str(i):summary([r for r in rs if r['family']==i]) for i in range(4)};raw=[r['raw_check'] for r in rs if r['raw_check']]; D.update(raw_instances=len(raw),raw_outputs=sum(r['raw_outputs'] for r in raw),raw_candidates=sum(r['raw_candidates'] for r in raw),max_lp_abs_difference=max(r['lp_abs_difference'] for r in raw))
S={'n':len(sr),'optimum_attained':sum(F(r['original'])==F(r['optimal']) for r in sr),'improved':sum(F(r['original'])<F(r['optimal']) for r in sr),'mean_gain_pp':100*float(st.mean((F(r['optimal'])-F(r['original']))/r['den'] for r in sr)),'max_gain_pp':100*float(max((F(r['optimal'])-F(r['original']))/r['den'] for r in sr)),'feasible':sum(r['feasible'] for r in sr),'pruned':sum(r['pruned'] for r in sr),'solved':sum(r['solved'] for r in sr),'raw_primal_checks':2*len(sr)}
G={k:len(v) if isinstance(v,list) else v for k,v in ge.items()};G['erasure_exact']=len(er)
(ROOT/'results/Aggregate_10.json').write_text(json.dumps({'geometry':G,'decoder':D,'static_design':S},indent=2)+'\n')
with (ROOT/'results/Figure_Source_10.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['figure','series','x','y','interpretation'])
 for j in range(101):
  de=F(j,100);s=1-de
  for name,val in [('E hard',(1-de/2)**2),('O hard',(1+2*s)/4),('E full',(1+3*s+s*s*(1+2*de))/4)]:
   # Use exact inclusion-exclusion rather than independent closed form for full-read curves.
   if 'full' in name:continue
   w.writerow(['1',name,str(de),str(val),'one four-message block; hard B=2'])
  from geometry10 import columns,bec
  for p,name in [(0,'E full'),(1,'O full')]:w.writerow(['1',name,str(de),str(bec(columns(4,p),4,de)),'one four-message block; all 4 coordinates'])
 for row in ge['rate']:
  for d in range(129):w.writerow(['2',f"M={row['M']}",d,math.log2(row['exponent'])*d,'log2 upper bound, not exact finite optimum'])
 for r in rs:
  for name,v in [('local',r['local']),('mixed local',r['local_mixed']),('threshold',r['threshold']),('uniform MAP',r['global_exact']['uniform_prior']),('genie',r['genie'])]:w.writerow(['3',name,r['id'],str(100*(F(r['global_exact']['value'])-F(v))/r['den']),'exact global minus comparator, percentage points'])
 for r in sr:w.writerow(['4','static layout',r['id'],str(100*(F(r['optimal'])-F(r['original']))/r['den']),'optimum joint static minus fixed plan with exact decoder, pp'])
print(json.dumps({'geometry':G,'static_design':S},indent=2))
