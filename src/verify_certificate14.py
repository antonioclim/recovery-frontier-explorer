"""Recompute an inverse certificate from the unweighted transcript polynomial.
No calls to the specialised frontier solver. The verifier checks the declared model,
not the provenance or validity of a physical erasure interval.
"""
from fractions import Fraction as F
from pathlib import Path
import sys, json, argparse
from reference14 import unweighted_product_value
E=((0,0,0,0),(0,0,1,1),(0,1,0,1),(0,1,1,0))
O=tuple(tuple(int(i==j) for j in range(4)) for i in range(4))
MODEL='four_label_product_homogeneous_independent_BEC_once_unit_uniform_v1'
POLICY='first informative unread coordinate in first unfinished block; MAP any surviving label'
UNITS='whole-message probability; budget in unit-cost physical reads'

def check(cert):
    def require(cond,message):
        if not cond: raise ValueError(message)
    require(cert['model']==MODEL,'unsupported model')
    require(cert['family'] in ('E','O'),'unsupported family')
    require(cert['policy']==POLICY and cert['units']==UNITS,'policy or units mismatch')
    d=cert['blocks']; require(type(d) is int and 1<=d<=512,'blocks out of range')
    require(cert['physical_coordinates']==4*d,'coordinate count mismatch')
    lo,hi=map(F,cert['delta_interval']);target=F(cert['target'])
    require(0<=lo<=hi<=1 and 0<=target<=1,'invalid erasure or target')
    require(max(lo.denominator,hi.denominator,target.denominator)<=10**6,'input precision exceeds cap')
    require(F(cert['worst_endpoint'])==hi,'wrong robust endpoint')
    code=E if cert['family']=='E' else O
    full=[];vals=[]
    for delta,key in ((hi,'robust_inverse'),(lo,'optimistic_inverse')):
        part=cert[key]; B=part['budget'];query=[4*d]
        if B is not None:
            require(type(B) is int and 0<=B<=4*d,'invalid claimed minimum budget')
            query.append(B)
            if B:query.append(B-1)
        if 'budget' in cert:
            requested=cert['budget'];require(type(requested) is int and requested>=0,'invalid requested budget');query.append(min(requested,4*d))
        result=dict(zip(query,unweighted_product_value(code,delta,d,query)))
        full.append(result[4*d])
        if B is None:
            require(part['status']=='infeasible' and F(part['full_success'])==result[4*d] and result[4*d]<target,'invalid infeasibility certificate')
        else:
            require(part['status']=='optimal' and F(part['success'])==result[B] and result[B]>=target,'invalid attainment certificate')
            if B:require(F(part['predecessor'])==result[B-1] and result[B-1]<target,'invalid predecessor certificate')
            else:require(part['predecessor'] is None,'budget zero has no predecessor')
        if 'budget' in cert:vals.append(result[min(cert['budget'],4*d)])
    require(list(map(F,cert['full_success_interval']))==full,'full success interval mismatch')
    if 'budget' in cert:
        require(list(map(F,cert['success_interval']))==vals,'requested success interval mismatch')
        require(type(cert['robust_target_met']) is bool and cert['robust_target_met']==(vals[0]>=target),'target flag mismatch')
    return True

def main():
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('certificate',type=Path);args=p.parse_args()
    try:
        cert=json.loads(args.certificate.read_text(encoding='utf-8-sig'));check(cert)
    except (ValueError,TypeError,KeyError,ZeroDivisionError,AttributeError,OSError) as exc:
        p.exit(1,f'INVALID: {exc}\n')
    print('VALID: exact inverse certificate for the declared model')
if __name__=='__main__':main()
