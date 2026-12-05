"""Reconcile the archived nine noiseless optima from the archived reference values."""
from pathlib import Path
from fractions import Fraction as F
import json
from finite_optimum12 import optimum
r=Path(__file__).resolve().parents[1]
rows=json.loads((r/'results/isometry.json').read_text(encoding='utf-8'))['asymptotic']
for row in rows:
    assert optimum(F(0),row['blocks'],row['budget'])==F(row['A_opt'])
assert len(rows)==9
print('Nine historical optima agree exactly.')
