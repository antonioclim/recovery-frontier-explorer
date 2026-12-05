"""Positive and adversarial manifest tests; explicit checks work with python -O."""
from pathlib import Path
import tempfile,subprocess,sys,hashlib,shutil,os
R=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check(c,msg):
    if not c:raise RuntimeError(msg)
def run(root,optim):return subprocess.run([sys.executable,*(['-O'] if optim else []),'-B',str(root/'verify_manifest.py')],capture_output=True).returncode
def test():
    count=0;skips=[]
    for optim in (False,True):
        for case in ('valid','git','missing','modified','extra','empty-dir','symlink-file','symlink-dir','git-symlink','traversal','absolute','duplicate','case-collision','bad-hash','missing-manifest','manifest-symlink','fifo'):
            with tempfile.TemporaryDirectory() as d:
                p=Path(d)/'fixture';p.mkdir();(p/'sub').mkdir();(p/'sub/x.txt').write_text('data');shutil.copyfile(R/'verify_manifest.py',p/'verify_manifest.py');m=p/'SHA256SUMS';m.write_text(''.join(f'{sha(x)}  {x.relative_to(p).as_posix()}\n' for x in (p/'sub/x.txt',p/'verify_manifest.py')))
                x=p/'sub/x.txt';target=Path(d)/'external';target.write_text('data')
                try:
                    if case=='git':(p/'.git').mkdir();(p/'.git/config').write_text('excluded')
                    elif case=='missing':x.unlink()
                    elif case=='modified':x.write_text('different')
                    elif case=='extra':(p/'extra').write_text('x')
                    elif case=='empty-dir':(p/'empty').mkdir()
                    elif case=='symlink-file':x.unlink();x.symlink_to(target)
                    elif case=='symlink-dir':(p/'extra').symlink_to(Path(d),target_is_directory=True)
                    elif case=='git-symlink':(p/'.git').symlink_to(Path(d),target_is_directory=True)
                    elif case in ('traversal','absolute','duplicate','case-collision','bad-hash'):
                        h=sha(x);n={'traversal':'../external','absolute':'/external','duplicate':'sub/x.txt','case-collision':'SUB/X.TXT','bad-hash':'bad.txt'}[case];m.write_text(m.read_text()+f'{h if case!="bad-hash" else "z"}  {n}\n')
                    elif case=='missing-manifest':m.unlink()
                    elif case=='manifest-symlink':m.rename(target);m.symlink_to(target)
                    elif case=='fifo':
                        if not hasattr(os,'mkfifo'):raise NotImplementedError()
                        os.mkfifo(p/'fifo')
                except (OSError,NotImplementedError) as e:
                    skips.append((case,optim,type(e).__name__));continue
                check((run(p,optim)==0)==(case in ('valid','git')),(case,optim));count+=1
    print(f'PASS: {count} checks; skipped {len(skips)}: {skips}')
if __name__=='__main__':test()
