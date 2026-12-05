"""Verify the complete package. Only a genuine root .git directory is excluded."""
import hashlib,re,sys,stat,os
from pathlib import Path
ROOT=Path(__file__).resolve().parent
MANIFEST=ROOT/'SHA256SUMS'
def fail(msg):raise SystemExit(msg)
def safe(n):
    return n and not any(ord(c)<32 for c in n) and not any(c in n for c in '\\:*?"<>|') and all(x not in ('','.','..') and not x.endswith((' ','.')) and x.split('.')[0].upper() not in {'CON','PRN','AUX','NUL',*[f'COM{i}' for i in range(1,10)],*[f'LPT{i}' for i in range(1,10)]} for x in n.split('/')) and n.split('/')[0].casefold()!='.git'
def main():
    if MANIFEST.is_symlink() or not MANIFEST.is_file():fail('Missing or unsafe manifest')
    want={};fold=set();dirs=set()
    for line in MANIFEST.read_text(encoding='utf-8').splitlines():
        h,sep,n=line.partition('  ')
        if not sep or not re.fullmatch('[0-9a-f]{64}',h) or not safe(n) or n.casefold()=='sha256sums' or n.casefold() in fold:fail('Invalid or duplicate manifest entry: '+n)
        want[n]=h;fold.add(n.casefold());parts=n.split('/');dirs.update('/'.join(parts[:i]) for i in range(1,len(parts)))
    actual=set();ad=set();seen=set()
    def walk(d):
        for p in d.iterdir():
            n=p.relative_to(ROOT).as_posix();mode=p.lstat().st_mode
            if stat.S_ISLNK(mode):fail('Symbolic link not permitted: '+n)
            if n=='.git' and stat.S_ISDIR(mode):continue
            if n=='SHA256SUMS' and stat.S_ISREG(mode):continue
            if not safe(n) or n.casefold() in seen:fail('Unsafe or duplicate path: '+n)
            seen.add(n.casefold())
            if stat.S_ISDIR(mode):ad.add(n);walk(p)
            elif stat.S_ISREG(mode):actual.add(n)
            else:fail('Nonregular member: '+n)
    walk(ROOT)
    if actual!=set(want) or ad!=dirs:fail('Manifest membership differs: '+str(sorted((actual^set(want))|(ad^dirs))))
    for n,h in want.items():
        if hashlib.sha256((ROOT/n).read_bytes()).hexdigest()!=h:fail('Hash mismatch: '+n)
    print(f'PASS: {len(want)} files')
if __name__=='__main__':main()
