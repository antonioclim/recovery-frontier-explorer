"""Check the all-erased upper bound and absolute success on a fixed rational grid."""
from pathlib import Path
from fractions import Fraction as Q
import argparse,json
from verify_balanced_recovery import base_polys,poly_eval,check

def calculate():
    rows=[]
    for M in (4,8):
        n=2**(M-2)
        for d in (1,2,3,8):
            for e in map(Q,('1/10','1/4','1/2','3/4','9/10')):
                for odd in (0,1):
                    ap,bp,_=base_polys(M,odd); a,b=poly_eval(ap,e),poly_eval(bp,e)
                    v=(2*a**d-b**d)/(2*M**d); u=(a/M)**d; ae=M-(M-1)*e**n
                    check(0<=v<=u and a<=ae<M,'absolute success bound')
                    rows.append(dict(M=M,d=d,delta=str(e),family='O' if odd else 'E',success=str(v),upper=str(u),a=str(a),all_erased_upper=str(ae)))
    return {'checks':rows,'count':len(rows),'scope':'Fixed rational grid; analytic argument in model_and_proof.md.'}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args();out=a.output.resolve()
    if out.exists() or out.is_relative_to(Path(__file__).resolve().parents[1]):p.error('Choose a new output file outside the package')
    out.write_text(json.dumps(calculate(),indent=2)+'\n',encoding='utf-8');print('PASS: 80 absolute-success bound checks')
