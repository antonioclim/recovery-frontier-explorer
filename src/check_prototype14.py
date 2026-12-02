"""Focused prototype acceptance tests, added after initial mathematical checks."""
from pathlib import Path
from fractions import Fraction as F
import copy,json,subprocess,sys
from frontier14 import frontier,length_law,certificate,MAX_BLOCKS
from verify_certificate14 import check
ROOT=Path(__file__).resolve().parents[1]

def main():
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(100000)
    count=0
    for C in ('E','O'):
        for d in (1,2):
            for delta in map(F,('0','1/100','1/4','7/25','1/2','3/4','1')):
                law=length_law(C,delta);v=[F(1)]
                for _ in range(d):
                    w=[F(0)]*(len(v)+len(law)-1)
                    for i,x in enumerate(v):
                        for j,y in enumerate(law):w[i+j]+=x*y
                    v=w
                f=frontier(C,d,delta);r=2-delta
                for B in range(4*d):
                    assert f.value(B+1)-f.value(B)==F(1,4**d)*(r-1)*r**B*sum(v[B+1:]);count+=1
    examples=json.loads((ROOT/'results'/'Focused_Results_14.json').read_text())
    certs=examples['examples']+examples['endpoint_examples']
    for cert in certs:assert check(cert)
    bad=[]
    for field,value in [('worst_endpoint','2/5'),('policy','unverified policy'),('units','seconds'),('family','other'),('physical_coordinates',99),('robust_target_met',False)]:
        c=copy.deepcopy(certs[0]);c[field]=value;bad.append(c)
    c=copy.deepcopy(certs[0]);c['robust_inverse']['budget']=1;bad.append(c)
    c=copy.deepcopy(certs[0]);c['robust_inverse']['predecessor']='0';bad.append(c)
    c=copy.deepcopy(certs[2]);c['robust_inverse']['full_success']='1/2';bad.append(c)
    for c in bad:
        try:check(c)
        except (ValueError,KeyError,TypeError):pass
        else:raise AssertionError('tampered certificate accepted')
    # CLI smoke test includes the real output and independently recomputes it.
    args=[sys.executable,'-B',str(ROOT/'src/frontier14.py'),'--family','O','--blocks','1','--delta-lo','2/5','--delta-hi','1/2','--target','73/100','--budget','4']
    output=ROOT/'results'/'Example_Certificate_14.json'
    subprocess.run(args+['--output',str(output)],check=True)
    out=output.read_text(encoding='utf-8');c=json.loads(out);assert check(c)
    assert subprocess.check_output(args,text=True)==out
    assert subprocess.run([sys.executable,'-B',str(ROOT/'src/verify_certificate14.py'),str(ROOT/'results'/'Example_Certificate_14.json')],capture_output=True,text=True,check=True).stdout.startswith('VALID')
    # Endpoint of declared resource cap, high precision. Check values/monotonicity, not a speed benchmark.
    for C in ('E','O'):
        f=frontier(C,MAX_BLOCKS,'123457/1000000');assert f.value(0)==F(1,4**MAX_BLOCKS) and f.value(4*MAX_BLOCKS)<=1 and f.value(4*MAX_BLOCKS+1)==f.value(4*MAX_BLOCKS)
    result={'marginal_identity_checks':count,'independent_certificate_checks':len(certs)+1,'tampered_certificates_rejected':len(bad),'cli_smoke':True,'max_blocks_precision_checks':2,'max_blocks':MAX_BLOCKS,'external_dependencies':0}
    (ROOT/'results'/'Prototype_Acceptance_14.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(result)
if __name__=='__main__':main()
