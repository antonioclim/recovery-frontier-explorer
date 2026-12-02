"""Recovery Frontier Explorer: bounded, exact CLI and strict certificate interface."""
import argparse
import csv
import json
import re
import sys
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from frontier14 import MODEL, E, O, frontier, certificate
from reference14 import oracle
from verify_certificate14 import check as verify_math

MAX_BUDGET = 10**9  # interface resource cap, not a physical limit
MAX_CERT_BYTES = 2_000_000
PROB_RE = re.compile(r'(?:[0-9]+(?:\.[0-9]+)?|[0-9]+/[0-9]+)\Z',re.ASCII)
EXACT_RE = re.compile(r'(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?\Z',re.ASCII)


def prob(s):
    if not isinstance(s,str) or len(s)>64 or not PROB_RE.fullmatch(s):
        raise ValueError('use a nonnegative decimal or fraction string, at most 64 characters')
    v=F(s)
    if not 0<=v<=1 or v.denominator>10**6:
        raise ValueError('probability must be in [0,1], reduced denominator <= 1000000')
    return v


def budget(s):
    if type(s) is not int or not 0<=s<=MAX_BUDGET:
        raise ValueError('budget must be an integer in [0,1000000000]')
    return s


def exact(s):
    if not isinstance(s,str) or len(s)>100000 or not EXACT_RE.fullmatch(s):
        raise ValueError('expected canonical exact rational string')
    v=F(s)
    if str(v)!=s or not 0<=v<=1:
        raise ValueError('noncanonical or out-of-range rational')
    return v


def keys(obj, wanted):
    if type(obj) is not dict or set(obj)!=set(wanted):
        raise ValueError('unexpected or missing certificate fields')


def check_strict(cert):
    base='model family blocks physical_coordinates delta_interval target worst_endpoint policy robust_inverse optimistic_inverse full_success_interval units'.split()
    extra='budget success_interval robust_target_met'.split()
    keys(cert,base+(extra if 'budget' in cert else []))
    if type(cert['blocks']) is not int or not 1<=cert['blocks']<=512:raise ValueError('invalid block count')
    if type(cert['physical_coordinates']) is not int:raise ValueError('invalid coordinate count')
    for key in ('model','family','policy','units'):
        if type(cert[key]) is not str:raise ValueError('invalid '+key)
    for key in ('target','worst_endpoint'):exact(cert[key])
    for key in ['delta_interval','full_success_interval']+(['success_interval'] if 'budget' in cert else []):
        if type(cert[key]) is not list or len(cert[key])!=2:raise ValueError('invalid interval')
        for v in cert[key]:exact(v)
    if 'budget' in cert:
        budget(cert['budget'])
        if type(cert['robust_target_met']) is not bool:raise ValueError('invalid target flag')
    for k in ('robust_inverse','optimistic_inverse'):
        inv=cert[k]
        if type(inv) is not dict:raise ValueError('invalid inverse')
        if inv.get('status')=='infeasible':
            keys(inv,['status','budget','full_success'])
            if inv['budget'] is not None:raise ValueError('infeasible inverse has a budget')
            exact(inv['full_success'])
        elif inv.get('status')=='optimal':
            keys(inv,['status','budget','success','predecessor']);budget(inv['budget']);exact(inv['success'])
            if inv['budget']>0:exact(inv['predecessor'])
            elif inv['predecessor'] is not None:raise ValueError('budget zero has no predecessor')
        else:raise ValueError('invalid inverse status')
    return verify_math(cert)


def unique_pairs(pairs):
    obj={}
    for k,v in pairs:
        if k in obj:raise ValueError('duplicate JSON field: '+k)
        obj[k]=v
    return obj


def load_certificate(path):
    with Path(path).open('rb') as f:raw=f.read(MAX_CERT_BYTES+1)
    if len(raw)>MAX_CERT_BYTES:raise ValueError('certificate exceeds 2 MB input cap')
    def bad(v):raise ValueError('invalid JSON numeric constant')
    return json.loads(raw.decode('utf-8-sig'),object_pairs_hook=unique_pairs,parse_constant=bad)


def codebook(text):
    rows=tuple(tuple(int(v) for v in row) for row in text.splitlines() if row.strip()) if re.fullmatch(r'[01\r\n]+',text) else ()
    if not 2<=len(rows)<=8 or not 1<=len(rows[0])<=6 or any(len(r)!=len(rows[0]) for r in rows) or len(set(rows))!=len(rows):
        raise ValueError('small-code mode: 2–8 distinct binary rows, equal length 1–6, one row per line')
    return rows


def geometry(rows,delta):
    M=len(rows);n=len(rows[0]);dist=[]
    for k in range(2,M+1):
        for S in combinations(range(M),k):
            dist.append({'labels':list(S),'distance':sum(len({rows[m][i] for m in S})>1 for i in range(n))})
    return {'model':'small_explicit_uniform_independent_BEC_once_unit','rows':[''.join(map(str,r)) for r in rows], 'delta':str(delta),'generalised_distances':dist,'frontier':[str(v) for v in oracle(rows,delta)]}


def ternary(delta,q):
    if q>F(1,2):raise ValueError('ternary boundary requires q <= 1/2')
    s=1-delta
    b=s*s*(1-q)*(1-2*q)/4
    f=s*(1-2*q)*(delta**3-q*(1-q)*s*s*(1+3*delta))/4
    return {'model':'four_message_symmetric_independent_ternary_once_unit','delta':str(delta),'q':str(q),'two_read_E_minus_O':str(b),'full_O_minus_E':str(f),'strict_reversal':b>0 and f>0}


def out_json(obj,path):
    text=json.dumps(obj,indent=2,sort_keys=True)+'\n'
    if path:
        with path.open('x',encoding='utf-8',newline='\n') as f:f.write(text)
    else:sys.stdout.write(text)


def main():
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    c=sub.add_parser('certificate');f=sub.add_parser('frontier');v=sub.add_parser('verify');g=sub.add_parser('geometry');t=sub.add_parser('ternary')
    for a in (c,f):
        a.add_argument('--family',choices=['E','O'],required=True);a.add_argument('--blocks',type=int,required=True);a.add_argument('--delta-lo',required=True);a.add_argument('--delta-hi',required=True);a.add_argument('--output',type=Path,required=a==f)
    c.add_argument('--target',required=True);c.add_argument('--budget',type=int)
    v.add_argument('file',type=Path);g.add_argument('--codebook',type=Path,required=True);g.add_argument('--delta',required=True);g.add_argument('--output',type=Path)
    t.add_argument('--delta',required=True);t.add_argument('--q',required=True);t.add_argument('--output',type=Path)
    a=p.parse_args()
    try:
        if a.command=='verify':
            check_strict(load_certificate(a.file));print('VALID: exact certificate under the declared model; physical interval not validated.');return
        if a.command=='geometry':
            with a.codebook.open('rb') as f:raw=f.read(1025)
            if len(raw)>1024:raise ValueError('codebook exceeds 1024 bytes')
            out_json(geometry(codebook(raw.decode('utf-8-sig')),prob(a.delta)),a.output);return
        if a.command=='ternary':out_json(ternary(prob(a.delta),prob(a.q)),a.output);return
        lo,hi=prob(a.delta_lo),prob(a.delta_hi)
        if lo>hi:raise ValueError('erasure interval reversed')
        if a.command=='certificate':
            result=certificate(a.family,a.blocks,lo,hi,prob(a.target),budget(a.budget) if a.budget is not None else None)
            out_json(result,a.output)
        else:
            # Exact common-denominator export. Streaming, never approximate or silently truncate.
            l,h=frontier(a.family,a.blocks,lo),frontier(a.family,a.blocks,hi)
            with a.output.open('x',encoding='utf-8',newline='') as fp:
                w=csv.writer(fp,lineterminator='\n');w.writerow(['model','family','blocks','delta_lo','delta_hi','budget','worst_numerator','worst_denominator','best_numerator','best_denominator'])
                for b in range(4*a.blocks+1):w.writerow([MODEL,a.family,a.blocks,str(lo),str(hi),b,h.numerators[min(b,len(h.numerators)-1)],h.denominator,l.numerators[min(b,len(l.numerators)-1)],l.denominator])
    except (ValueError,TypeError,KeyError,AttributeError,ZeroDivisionError,OSError,RecursionError) as e:
        p.exit(2,'ERROR: '+str(e)+'\n')

if __name__=='__main__':main()
