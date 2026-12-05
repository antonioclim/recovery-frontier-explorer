"""Reconcile the headline numerical statements of the associated research with exact records."""
from pathlib import Path
from fractions import Fraction as F
import json,math,sys
R=Path(__file__).resolve().parent/'results'
def load(name):return json.loads((R/name).read_text(encoding='utf-8'))
checks={}
def eq(name,a,b):
    if a!=b:raise AssertionError((name,a,b))
    checks[name]={'observed':a,'expected':b}

g=load('Geometry_10.json');p=load('Proof_Audit_11.json');t=load('Ternary_11.json');d=load('Decoder_Audit_11.json');a=load('Aggregate_10.json');r=load('Raw_Affected_11.json');f=load('Focused_Results_14.json');b=load('Finite_Optimum_12.json');i=load('Exact_Inverse_Budget_Example.json');pro=load('Prototype_Acceptance_14.json');s=load('Static_10.json')
eq('rate half extensions',[x['rate'] for x in g['rate']],['1/2']*3)
eq('rate half dimensions',[(x['length'],x['information']) for x in g['rate']],[(6,3),(124,62),(32762,16381)])
eq('recurrence and BEC figure checks',[p['discounted_recurrence_checks'],p['inherited_BEC_figure_values_checked']],[714,404])
eq('ternary exact grid',[t['grid_points'],t['exact_value_comparisons']],[441,1764]);eq('ternary regions',[t['counts']['strict_reversal'],t['counts']['same_E_preferred'],t['counts']['full_tie_budget_E']+t['counts']['both_tie']],[213,186,42])
eq('one-block inverse values',[(x['E'],x['O']) for x in i['values']],[('1/4','1/4'),('3/8','3/8'),('9/16','1/2'),('23/32','5/8'),('23/32','47/64')]);eq('one-block inverse targets',i['minimum_budgets'],[{'target':'11/20','E':2,'O':3},{'target':'73/100','E':None,'O':4}])
eq('minimax population and corrections',[d['instances'],d['corrected_instances'],d['channel_precondition_violations'],d['no_conflict'],d['conflict'],d['conflict_gain'],d['conflict_tie']],[36,3,8,24,12,7,5]);eq('minimax comparison wins/ties',[d['comparisons']['local']['wins'],d['comparisons']['local']['ties']],[7,29]);eq('minimax mean improvements rounded (pp)',[round(d['comparisons']['local']['mean_pp'],4),round(d['comparisons']['best']['mean_pp'],4)],[.9021,.0948]);eq('raw likelihood counts',[sum(x['raw_outputs'] for x in r),sum(x['raw_likelihood_pairs'] for x in r)],[79461,5050512]);eq('raw exact corrected values',[x['value'] for x in r],[next(y['global_exact'] for y in d['rows'] if y['id']==x['id']) for x in r]);eq('static design audit',[len(s),sum(F(x['optimal'])>F(x['original']) for x in s),sum(x['feasible'] for x in s),sum(x['pruned'] for x in s),sum(x['solved'] for x in s)],[12,4,7905,7881,24]);eq('static largest gain (pp)',round(max(100*float((F(x['optimal'])-F(x['original']))/x['den']) for x in s),4),31.3443)
eq('original raw/LP checks',[a['decoder']['raw_instances'],a['decoder']['raw_outputs'],a['decoder']['raw_candidates']],[12,1080,8640]);eq('original LP error under 8e-16',a['decoder']['max_lp_abs_difference']<8e-16,True)
eq('finite product checks',[b['finite_optimum_checks'],b['raw_mask_checks'],b['inherited_cases_reconciled']],[140,70,28]);eq('two-family checks',[f['finite']['raw_optimum'],f['finite']['fixed_policy'],f['finite']['inverse'],f['finite']['delta_monotonicity'],f['finite']['coupling'],f['finite']['robust_interval']],[196,196,376,588,588,588]);eq('critical window constants',[round(f['critical']['delta_c'],10),round(f['critical']['mu_prime'],5),round(f['critical']['sigma_c'],5)],[.2451223338,1.19137,1.03499]);eq('critical finite cases',f['critical']['cases'],27);eq('robust inverse targets',[x['robust_inverse']['budget'] for x in f['examples']],[2,3,None,4]);eq('marginal identity checks',pro['marginal_identity_checks'],168)
print(json.dumps({'status':'PASS','checks':checks,'scope':'Numeric reconciliation, not independent mathematical proof or physical validation.'},indent=2))
