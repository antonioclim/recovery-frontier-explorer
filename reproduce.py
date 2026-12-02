"""Regenerate the archived numerical evidence and editable figures in a fresh copy."""
import argparse,hashlib,json,os,shutil,subprocess,sys,time
from pathlib import Path
R=Path(__file__).resolve().parent
STEPS=[
 ('geometry10',['results/Geometry_10.json']),('erasure10',['results/Erasure_10.json']),
 ('minimax10',['results/Decoder_10.json']),('static10',['results/Static_10.json']),
 ('aggregate10',['results/Aggregate_10.json','results/Figure_Source_10.tsv']),
 ('ternary11',['results/Ternary_11.json','results/Ternary_11.tsv']),('boundary_source',['results/Fig3_Boundary_Source.tsv']),
 ('decoder_audit11',['results/Decoder_Audit_11.json']),('raw_affected11',['results/Raw_Affected_11.json']),
 ('proof_audit11',['results/Proof_Audit_11.json']),('bec_exponent12',['results/BEC_Exponent_12.json','results/BEC_Exponent_Figure_Source.tsv']),
 ('finite_optimum12',['results/Finite_Optimum_12.json','results/Finite_Ratio_Figure_Source.tsv']),('check_historical',[]),
 ('design_example13',['results/Exact_Inverse_Budget_Example.json']),
 ('check14',['results/Critical_Window_14.tsv','results/Critical_Window_14_Exact.json','results/Focused_Results_14.json']),
 ('check_prototype14',['results/Prototype_Acceptance_14.json','results/Example_Certificate_14.json']),
]
FIG_INPUTS=['BEC_Exponent_12.json','BEC_Exponent_Figure_Source.tsv','Finite_Ratio_Figure_Source.tsv','Critical_Window_14.tsv','Critical_Window_14_Exact.json','Decoder_Audit_11.json','Static_10.json','Figure_Source_10.tsv','Geometry_10.json','Fig3_Boundary_Source.tsv']
FIG_OUT=['source_data/Fig1_Code_E.tsv','source_data/Fig1_Code_O.tsv','source_data/Fig4_Inverse_Source.tsv','source_data/Fig5_Ternary_Differences.tsv','source_data/Supplementary_Fig1_Comparisons.tsv','audit/Figure_Inventory_15.json']

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True,help='new output directory (must not exist)');p.add_argument('--mode',choices=['full','figures','math'],default='full');a=p.parse_args();out=a.output.resolve()
 if out.exists():p.error('output directory already exists')
 if R in out.parents or out==R:p.error('output must be outside the source tree')
 out.mkdir(parents=True);work=out/'work';work.mkdir();logs=out/'logs';logs.mkdir()
 for d in ['src','results','source_data','figures','audit']:shutil.copytree(R/d,work/d,ignore=shutil.ignore_patterns('__pycache__'))
 steps=STEPS if a.mode=='full' else ([x for x in STEPS if x[0] in ('geometry10','erasure10','ternary11','boundary_source','proof_audit11','bec_exponent12','finite_optimum12','check_historical','design_example13','check14','check_prototype14')] if a.mode=='math' else [])
 if a.mode in ('full','figures'):
  steps=steps+[('figures15',FIG_OUT+[str(x.relative_to(R)).replace(os.sep,'/') for x in sorted((R/'figures').glob('*'))])]
 report={'mode':a.mode,'python':sys.version,'steps':[],'scope':'Archived exact and synthetic evidence only; no device-level validation.'}
 for name,files in steps:
  if name=='figures15':
   for f in FIG_INPUTS:shutil.copyfile(work/'results'/f,work/'source_data'/f)
  for f in files:(work/f).unlink()
  start=time.monotonic()
  with (logs/(name+'.log')).open('wb') as log:
   proc=subprocess.run([sys.executable,'-B',str(work/'src'/(name+'.py'))],cwd=work,stdout=log,stderr=subprocess.STDOUT,env={**os.environ,'PYTHONHASHSEED':'0'},check=False)
  items=[]
  for f in files:
   observed=work/f;baseline=R/f
   same=observed.is_file() and sha(observed)==sha(baseline)
   items.append({'file':f,'byte_identical':same})
  rec={'script':name,'returncode':proc.returncode,'seconds':round(time.monotonic()-start,3),'outputs':items}
  report['steps'].append(rec);(out/'report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
  print(name,proc.returncode,sum(x['byte_identical'] for x in items),'/',len(items),flush=True)
  if proc.returncode or not all(x['byte_identical'] for x in items):
   print('Stopped on discrepancy; inspect report and log.',file=sys.stderr);return 1
 print('Reproduction complete.');return 0
if __name__=='__main__':sys.exit(main())
