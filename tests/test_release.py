"""Release conformance tests; no new scientific benchmark population."""
from pathlib import Path
import sys,unittest,copy,json,tempfile,subprocess,csv
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from frontier14 import certificate,frontier,E,O
from reference14 import oracle
from explorer import check_strict,load_certificate,prob,geometry,codebook,ternary,budget

class Release(unittest.TestCase):
 def test_examples(self):
  for f,t,B,want in [('E','11/20',2,2),('O','11/20',2,3),('E','73/100',4,None),('O','73/100',4,4)]:
   with self.subTest(f=f,t=t):
    c=certificate(f,1,'2/5','1/2',t,B);self.assertEqual(c['robust_inverse']['budget'],want);self.assertTrue(check_strict(c))
 def test_endpoints(self):
  for f in ('E','O'):
   for e in ('0','1','1/2'):
    for t in ('0','1','1/4'):
     c=certificate(f,1,e,e,t,10**9);self.assertTrue(check_strict(c))
 def test_negative_inputs(self):
  for v in ('1/0','-0.1','1.1','0.0000001','1e-1',' 0.5','NaN','',1,0.5,True,'0'*65):
   with self.subTest(v=v):
    with self.assertRaises((ValueError,TypeError,ZeroDivisionError)):prob(v)
  for v in (True,-1,1.1,10**9+1):
   with self.assertRaises(ValueError):budget(v)
 def test_tampering(self):
  c=certificate('O',1,'2/5','1/2','73/100',4)
  variants=[('model','other'),('family','other'),('blocks',True),('physical_coordinates',4.0),('target',0.73),('delta_interval',['2/5','1/2','1']),('worst_endpoint','2/5'),('policy','other'),('units','seconds'),('robust_target_met',1),('success_interval',['47/64','1']),('budget',True),('unrecognised',1)]
  for field,v in variants:
   x=copy.deepcopy(c);x[field]=v
   with self.subTest(field=field):
    with self.assertRaises((ValueError,TypeError,KeyError)):check_strict(x)
  for k,v in [('budget',3),('predecessor','0'),('success','1'),('unexpected',True),('status','infeasible')]:
   x=copy.deepcopy(c);x['robust_inverse'][k]=v
   with self.assertRaises((ValueError,TypeError,KeyError)):check_strict(x)
  x=copy.deepcopy(c);del x['budget']
  with self.assertRaises(ValueError):check_strict(x)
 def test_malformed_json(self):
  with tempfile.TemporaryDirectory() as td:
   p=Path(td)/'bad.json'
   for text in ['{"target":"1/2","target":"1"}','{"budget":NaN}','{','a'*2000001]:
    p.write_text(text)
    with self.assertRaises((ValueError,UnicodeError)):load_certificate(p)
 def test_small_code(self):
  for rows in (E,O,((0,0),(0,1),(1,0))):
   d=F(1,2);g=geometry(rows,d);self.assertEqual(g['frontier'],[str(x) for x in oracle(rows,d)])
   self.assertEqual(len(g['generalised_distances']),2**len(rows)-len(rows)-1)
  for s in ('00\n00','000\n11','0a\n01','1','0000000\n1111111',''):
   with self.assertRaises(ValueError):codebook(s)
 def test_ternary(self):
  from ternary11 import formulas
  for d in (F(0),F(1,2),F(1)):
   for q in (F(0),F(1,20),F(1,2)):
    e,o,ef,of=formulas(d,q);r=ternary(d,q);self.assertEqual(F(r['two_read_E_minus_O']),e-o);self.assertEqual(F(r['full_O_minus_E']),of-ef)
  with self.assertRaises(ValueError):ternary(F(1,2),F(3,4))
 def test_cli_export(self):
  with tempfile.TemporaryDirectory(prefix='recovery frontier ') as td:
   p=Path(td)/'frontier.csv';args=[sys.executable,'-B',str(ROOT/'src/explorer.py'),'frontier','--family','O','--blocks','2','--delta-lo','2/5','--delta-hi','1/2','--output',str(p)];subprocess.run(args,check=True,capture_output=True)
   with p.open(encoding='utf-8',newline='') as stream:rows=list(csv.DictReader(stream))
   self.assertEqual(len(rows),9)
   for row in rows:
    b=int(row['budget']);self.assertEqual(F(int(row['worst_numerator']),int(row['worst_denominator'])),frontier('O',2,'1/2').value(b))
   old=p.read_bytes();self.assertNotEqual(subprocess.run(args,capture_output=True).returncode,0);self.assertEqual(old,p.read_bytes())
   cert=Path(td)/'cert.json';args=[sys.executable,'-B',str(ROOT/'src/explorer.py'),'certificate','--family','O','--blocks','1','--delta-lo','2/5','--delta-hi','1/2','--target','73/100','--budget','4','--output',str(cert)];subprocess.run(args,check=True,capture_output=True)
   self.assertTrue(check_strict(load_certificate(cert)));self.assertEqual(subprocess.run([sys.executable,'-B',str(ROOT/'src/explorer.py'),'verify',str(cert)],capture_output=True).returncode,0)

if __name__=='__main__':unittest.main(verbosity=2)
