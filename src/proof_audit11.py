"""Additional independent finite recurrence and inherited BEC figure checks."""
from fractions import Fraction as F
from pathlib import Path
import csv,json,math
from ternary11 import formulas
ROOT=Path(__file__).resolve().parents[1]
checks=0
for M in (4,8,16,32,64):
 m=M.bit_length()-1
 for lam in (F(51,100),F(3,5),F(7,10),F(71,100),F(4,5),F(99,100)):
  v={1:F(1)}
  for s in range(2,M):
   v[s]=max(F(1),max(lam*(v[a]+v[s-a]) for a in range(1,s)))
   h=s.bit_length()-1
   expect=(2**(h+1)-s)*lam**h+(2*s-2**(h+1))*lam**(h+1)
   assert v[s]==expect,(s,lam);checks+=1
  o=max(F(1),max(lam*(v[a]+v[M-a]) for a in range(1,M,2)))
  assert o==lam**(m-1)+(M-3)*lam**m+2*lam**(m+1);checks+=1
fig=0
for row in csv.DictReader((ROOT/'results/Figs1_2_Source.tsv').open(),delimiter='\t'):
 if row['figure']=='1':
  idx=['E hard','O hard','E full','O full'].index(row['series'])
  assert F(row['y'])==formulas(F(row['x']),F(0))[idx];fig+=1
magnitudes=[]
for M in (4,8,16):
 m=M.bit_length()-1;n=2**(M-2);K=n-m+1;r=1-(3-2*math.sqrt(2))/M
 g=math.exp((n-1)*math.log1p(-1/n)-math.log(n*M))
 magnitudes.append({'M':M,'n':n,'rate_half_K':K,'r':r,'exponent_per_information_bit':-math.log(r)/K,'max_single_block_full_BEC_difference':g})
res={'discounted_recurrence_checks':checks,'inherited_BEC_figure_values_checked':fig,'magnitudes':magnitudes}
(ROOT/'results/Proof_Audit_11.json').write_text(json.dumps(res,indent=2)+'\n');print(res)
