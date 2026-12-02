"""Verify the complete versioned payload; do not modify any files."""
from pathlib import Path
import hashlib,sys
R=Path(__file__).resolve().parent;manifest=R/'SHA256SUMS'
want={}
for line in manifest.read_text(encoding='utf-8').splitlines():
    h,n=line.split('  ',1)
    if n in want:raise ValueError('duplicate manifest entry')
    want[n]=h
actual={p.relative_to(R).as_posix() for p in R.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.relative_to(R).parts[0] != '.git' and p!=manifest}
if actual!=set(want):sys.exit('Manifest membership differs: '+str(sorted(actual^set(want))))
for n,h in want.items():
    if hashlib.sha256((R/n).read_bytes()).hexdigest()!=h:sys.exit('Hash mismatch: '+n)
print(f'PASS: {len(want)} files')
