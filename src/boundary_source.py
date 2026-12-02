"""Numerical boundary rendering table; extracted from the archived figure generator."""
from pathlib import Path
import csv
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
q=np.linspace(0,.5,301);b=[]
for x in q:
 if x==0:b.append(0.);continue
 l,h=0.,1.
 for _ in range(64):
  d=(l+h)/2
  if d**3>x*(1-x)*(1-d)**2*(1+3*d):h=d
  else:l=d
 b.append((l+h)/2)
with (ROOT/'results/Fig3_Boundary_Source.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['conditional_flip_q','threshold_erasure_delta']);w.writerows(zip(q,b))
