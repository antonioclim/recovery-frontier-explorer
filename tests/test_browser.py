"""Exercise the local HTML via a real Chromium browser and verify its exports in Python."""
from pathlib import Path
import argparse,json,sys,subprocess,csv,time,tempfile
from fractions import Fraction as F
from playwright.sync_api import sync_playwright,expect
expect.set_options(timeout=120000)
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from frontier14 import certificate
from explorer import check_strict,geometry,codebook,ternary

def main():
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(100000)
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--chromium',default=None,help='path to an installed Chromium executable');a=p.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
 checks=[];exports=0;requests=[];errors=[];start=time.monotonic()
 with sync_playwright() as pw:
  browser=pw.chromium.launch(executable_path=a.chromium,headless=True,args=['--no-sandbox']);ctx=browser.new_context(offline=True,accept_downloads=True,viewport={'width':1240,'height':1000});page=ctx.new_page();page.on('request',lambda r:requests.append(r.url));page.on('pageerror',lambda e:errors.append(str(e)));page.set_content((ROOT/'Recovery_Frontier_Explorer.html').read_text(encoding='utf-8'),wait_until='load');page.set_default_timeout(120000)
  def status(text):expect(page.locator('#status')).to_contain_text(text)
  def config(d,lo,hi,t,B):
   for k,v in dict(blocks=str(d),lo=lo,hi=hi,target=t,budget=str(B)).items():page.locator('#'+k).fill(v)
   page.locator('#run').click();status('Exact calculation complete.');expect(page.locator('#output')).to_be_visible()
  def download(id,name):
   with page.expect_download() as info:page.locator('#'+id).click()
   path=out/name;info.value.save_as(path);return path
  def check_case(d,lo,hi,t,B):
   nonlocal exports
   config(d,lo,hi,t,B)
   for f in ('E','O'):
    path=download('json'+f,f'case_{len(checks):02d}_{f}.json');obj=json.loads(path.read_text(encoding='utf-8'));ref=certificate(f,d,lo,hi,t,B);assert obj==ref,(d,f,obj,ref);assert check_strict(obj);exports+=1
   checks.append({'type':'exact_certificate_pair','blocks':d,'interval':[lo,hi],'target':t,'budget':B})
  check_case(1,'2/5','1/2','73/100',4);page.screenshot(path=str(out/'desktop.png'),full_page=True)
  assert 'Robust minimum budget: infeasible' in page.locator('#families .family.e').inner_text();assert 'Robust minimum budget: 4 reads' in page.locator('#families .family.o').inner_text()
  for f in ('E','O'):
   bp=download('csv'+f,'browser_'+f+'.csv');pp=out/('python_'+f+'.csv');subprocess.run([sys.executable,'-B',str(ROOT/'src/explorer.py'),'frontier','--family',f,'--blocks','1','--delta-lo','2/5','--delta-hi','1/2','--output',str(pp)],check=True);assert bp.read_bytes()==pp.read_bytes();exports+=1
  checks.append({'type':'exact_csv_byte_comparison','families':2})
  page.locator('#example').click();status('Exact calculation complete.');assert 'Robust minimum budget: 2 reads' in page.locator('#families .family.e').inner_text();assert 'Robust minimum budget: 3 reads' in page.locator('#families .family.o').inner_text();checks.append({'type':'inverse_example_button'})
  for d,l,h,t,B in [(1,'0','0','1',2),(1,'1','1','1/4',0),(2,'0.2','0.5','1/5',5),(3,'1/7','3/7','1/100',10),(8,'1/10','1/4','1/1000',16),(16,'1/2','1/2','0',1000000000),(64,'1/4','1/4','1/10',128)]:check_case(d,l,h,t,B)
  for field,v in [('blocks','0'),('blocks','513'),('lo','0.8'),('hi','1/0'),('target','1.1'),('lo','0.0000001'),('budget','-1')]:
   for k,w in dict(blocks='1',lo='2/5',hi='1/2',target='73/100',budget='4').items():page.locator('#'+k).fill(w)
   page.locator('#'+field).fill(v);page.locator('#run').click();expect(page.locator('#status')).to_have_class('status error');expect(page.locator('#output')).to_be_hidden();checks.append({'type':'invalid_input_rejected','field':field,'value':v})
  # Geometry and ternary modules are separate from the product solver.
  for rows in ['0000\n0011\n0101\n0110','1000\n0100\n0010\n0001','00\n01\n10']:
   page.locator('#rows').fill(rows);page.locator('#geoDelta').fill('1/2');page.locator('#geometry').click();status('Small-code reference complete.');expect(page.locator('#geo-status')).to_have_text('Exact reference evaluation complete.');g=geometry(codebook(rows),F(1,2));got=page.locator('#geo-front td:nth-child(2)').all_text_contents();assert got==g['frontier'],(rows,got,g['frontier']);assert page.locator('#geo-dist').text_content().splitlines()==['{'+','.join(str(x+1) for x in a['labels'])+'}: '+str(a['distance']) for a in g['generalised_distances']];checks.append({'type':'geometry_exact','rows':len(g['rows'])})
  page.locator('#rows').fill('00\n00');page.locator('#geometry').click();expect(page.locator('#status')).to_have_class('status error');expect(page.locator('#geo-front table')).to_have_count(0);checks.append({'type':'geometry_duplicate_rejected'})
  for d,q in [('1/2','1/20'),('0','1/20'),('1/2','0'),('1','1/2')]:
   page.locator('#ternDelta').fill(d);page.locator('#ternQ').fill(q);page.locator('#ternary').click();status('Ternary boundary evaluated.');assert json.loads(page.locator('#tern-out').inner_text())==ternary(F(d),F(q));checks.append({'type':'ternary_exact','delta':d,'q':q})
  page.locator('#ternQ').fill('3/4');page.locator('#ternary').click();expect(page.locator('#status')).to_have_class('status error');checks.append({'type':'ternary_scope_rejected'})
  page.locator('#crit').click();expect(page.locator('#crit-out')).to_contain_text('0.500000');checks.append({'type':'critical_window_labelled_approximation'})
  # Actual cap, at the maximal denominator. One common endpoint avoids duplicate work.
  check_case(512,'123457/1000000','123457/1000000','1/1000000',1024);expect(page.locator('#csvE')).to_be_disabled();expect(page.locator('#csvO')).to_be_disabled();checks.append({'type':'max_precision_and_blocks_csv_cap'})
  page.locator('#blocks').fill('512');page.locator('#hi').fill('123459/1000000');page.locator('#run').click();page.locator('#cancel').click();status('Cancelled');expect(page.locator('#output')).to_be_hidden();checks.append({'type':'cancelled_no_stale_result'})
  config(1,'2/5','1/2','73/100',4);page.locator('#target').fill('1/2');expect(page.locator('#output')).to_be_hidden();checks.append({'type':'changed_input_invalidates_result'})
  config(1,'2/5','1/2','73/100',4);page.set_viewport_size({'width':390,'height':844});page.screenshot(path=str(out/'mobile.png'),full_page=True);assert page.evaluate('document.documentElement.scrollWidth <= window.innerWidth');checks.append({'type':'mobile_no_horizontal_overflow'})
  assert not errors,errors;assert not any(x.startswith(('http:','https:')) for x in requests),requests
  result={'status':'PASS','browser_version':browser.version,'offline':True,'navigation':'HTML bytes loaded into offline Chromium document; file:// navigation blocked by managed browser policy', 'http_requests':0,'page_errors':errors,'checks':checks,'export_files_checked':exports,'seconds':round(time.monotonic()-start,3)};browser.close()
 (out/'browser_acceptance.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
