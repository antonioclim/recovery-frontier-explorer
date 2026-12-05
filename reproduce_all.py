"""Reproduce the two core research components outside the immutable package."""
from pathlib import Path
import argparse,subprocess,sys,hashlib,json
R=Path(__file__).resolve().parent
def run(*args):subprocess.run([sys.executable,'-B',*map(str,args)],cwd=R,check=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--balanced-only',action='store_true');a=p.parse_args();o=a.output.resolve()
    if o.exists() or o.is_relative_to(R):p.error('Choose a new output directory outside the package')
    run(R/'verify_manifest.py');o.mkdir(parents=True)
    if not a.balanced_only:run(R/'reproduce.py','--output',o/'original','--mode','full')
    results=[]
    for script,output,ref in [('verify_balanced_recovery.py','balanced.json','verification_results.json'),('check_absolute_success.py','absolute_success.json','absolute_success_results.json')]:
        run(R/'balanced_recovery'/script,'--output',o/output);same=sha(o/output)==sha(R/'balanced_recovery'/ref);results.append({'output':output,'byte_identical':same,'sha256':sha(o/output)})
        if not same:raise SystemExit('Numerical mismatch: '+output)
    (o/'summary.json').write_text(json.dumps({'status':'PASS','balanced_only':a.balanced_only,'new_outputs':results},indent=2)+'\n',encoding='utf-8')
