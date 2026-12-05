"""Regenerate the six figure sets from sealed source tables and the exact finite frontiers."""
from pathlib import Path
from fractions import Fraction as F
import csv,json,math
from vector_canvas import Canvas
from frontier14 import frontier
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'source_data'; OUT=ROOT/'figures'
BLUE='#0072B2'; ORANGE='#C94F00'; GREEN='#00816A'; PURPLE='#92518C'; GREY='#555555'; DARK='#202020'; GRID='#D7DDE2'; PALE='#EDF3F7'
def table(name):return list(csv.DictReader((DATA/name).open(),delimiter='\t'))
def obj(name):return json.loads((DATA/name).read_text())
def num(x):return float(F(str(x)))
meta={};sources=[]
class Axis:
 def __init__(self,c,x,y,w,h,xrange,yrange,xticks,yticks,xlabel,ylabel,xlog=False,ylog=False):
  self.c=c;self.x=x;self.y=y;self.w=w;self.h=h;self.xr=xrange;self.yr=yrange;self.xlog=xlog;self.ylog=ylog
  # axes titles run horizontally for editability and readability
  c.text(x,y-4.1,ylabel,6.6)
  for v,l in yticks:
   yy=self.xy(xrange[0],v)[1];c.line(x,yy,x+w,yy,GRID,.15);c.line(x-1.1,yy,x,yy,DARK,.2);c.text(x-2,yy,l,6.4,'end')
  for v,l in xticks:
   xx=self.xy(v,yrange[0])[0];c.line(xx,y+h,xx,y+h+1.1,DARK,.2);c.text(xx,y+h+3.4,l,6.4,'middle')
  c.line(x,y,x,y+h,DARK,.24);c.line(x,y+h,x+w,y+h,DARK,.24);c.text(x+w/2,y+h+7.6,xlabel,6.7,'middle')
 def xy(self,x,y):
  tx=math.log10 if self.xlog else lambda v:v;ty=math.log10 if self.ylog else lambda v:v
  return (self.x+self.w*(tx(x)-tx(self.xr[0]))/(tx(self.xr[1])-tx(self.xr[0])),self.y+self.h*(ty(self.yr[1])-ty(y))/(ty(self.yr[1])-ty(self.yr[0])))
 def curve(self,pts,col,style='solid',lw=.38,marker=None,filled=True):
  p=[self.xy(x,y) for x,y in pts]
  if len(p)>1:
   if style=='dashed':self.c.dashed(p,col,lw)
   else:self.c.poly(p,col,lw)
  if marker:
   for x,y in p:self.c.marker(x,y,col,marker,.65,filled)
 def dots(self,pts,col,marker='circle',filled=True):
  for x,y in pts:self.c.marker(*self.xy(x,y),col,marker,.75,filled)
 def hline(self,y,col=GREY):self.c.dashed([self.xy(self.xr[0],y),self.xy(self.xr[1],y)],col,.22)
 def vline(self,x,col=GREY):self.c.dashed([self.xy(x,self.yr[0]),self.xy(x,self.yr[1])],col,.22)
 def bar(self,x,y,width,col,base=0):
  l,t=self.xy(x-width/2,y);r,b=self.xy(x+width/2,base);self.c.rect(l,min(t,b),r-l,abs(b-t),col)
 def legend(self,items,x,y,spacing=28):
  for i,item in enumerate(items):
   label,col,style,marker=item;xx=x+i*spacing
   if style=='dashed':self.c.dashed([(xx,y),(xx+6,y)],col,.35)
   elif style in ('solid','open'):self.c.line(xx,y,xx+6,y,col,.35)
   if marker:self.c.marker(xx+3,y,col,marker,.65,style not in ('dashed','none','open'))
   self.c.text(xx+8,y,label,6.2)
def title(c,x,label):c.text(x,4,label,7.6,bold=True)
def save(c,name,inputs):
 meta[name]=c.save(OUT/name);sources.append({'figure':name,'inputs':inputs,'objects':meta[name]})
D=table('Figure_Source_10.tsv')
# 1: the source normalises the first row to zero. The odd family is the singleton
# family up to known complementation and column order.
c=Canvas(178,76,'Equal distances and budget-dependent ranking')
for p,x in [(0,9),(1,49)]:
 title(c,x-4,('a  E: even partitions' if p==0 else 'b  O: odd partitions'))
 cols=[k for k in range(0,16,2) if k.bit_count()%2==p]
 assert len(cols)==4
 mat=[[(k>>m)&1 for k in cols] for m in range(4)]
 assert all(sum(a!=b for a,b in zip(mat[i],mat[j]))==2 for i in range(4) for j in range(i))
 for i in range(4):
  c.text(x-2,15+6.6*(i+.5),str(i+1),6.5,'end')
  for j in range(4):
   v=mat[i][j];c.rect(x+6.6*j,15+6.6*i,6.6,6.6,BLUE if v else PALE,'#FFFFFF',.16)
   c.text(x+6.6*(j+.5),15+6.6*(i+.5),str(v),7.4,'middle',True,'#FFFFFF' if v else DARK)
 for j in range(4):c.text(x+6.6*(j+.5),44,str(j+1),6.5,'middle')
 c.text(x+13.2,48.5,'Coordinate',6.5,'middle');c.text(x+13.2,10,'Message rows 1–4',6.2,'middle');c.text(x+13.2,54,'Pairwise distance = 2',6.3,'middle')
 c.text(x+13.2,60,'Perfect reads (B = 2): '+('100%' if p==0 else '75%'),6.8,'middle',True)
 with (DATA/f'Fig1_Code_{"E" if p==0 else "O"}.tsv').open('w',newline='') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['message','c1','c2','c3','c4']);w.writerows([[i+1]+r for i,r in enumerate(mat)])
title(c,91,'c  Same channel, different budget')
a=Axis(c,102,15,68,43,(0,1),(.25,1),[(x,str(x)) for x in [0,.25,.5,.75,1]],[(x,f'{x:g}') for x in [.25,.5,.75,1]],'Erasure probability δ','Exact recovery probability')
for label,col,st in [('E hard',BLUE,'solid'),('O hard',ORANGE,'solid'),('E full',BLUE,'dashed'),('O full',ORANGE,'dashed')]:
 r=[v for v in D if v['figure']=='1' and v['series']==label];assert len(r)==101
 a.curve([(num(v['x']),num(v['y'])) for v in r],col,st)
a.legend([('E: 2 reads',BLUE,'solid',None),('O: 2 reads',ORANGE,'solid',None)],102,69,34)
a.legend([('E: full',BLUE,'dashed',None),('O: full',ORANGE,'dashed',None)],102,73,34)
save(c,'Fig1_EqualDistances_Reversal',['Figure_Source_10.tsv','Fig1_Code_E.tsv','Fig1_Code_O.tsv'])
# 2
c=Canvas(178,77,'Exponential separation and rate')
title(c,4,'a  Exponential separation');title(c,92,'b  Rate 1/2: exponent dilution')
ranges=[v for v in D if v['figure']=='2'];xmax=max(int(v['x']) for v in ranges);ymin=min(float(v['y']) for v in ranges);ym=math.floor(ymin/5)*5
print('fig2 ranges',xmax,ymin,ym)
a=Axis(c,17,15,63,43,(0,xmax),(ym,0),[(v,str(v)) for v in [0,xmax//4,xmax//2,3*xmax//4,xmax]],[(v,str(v)) for v in range(ym,1,5)],'Number of blocks','log₂(success upper bound)')
for M,col in [(4,BLUE),(8,ORANGE),(16,GREEN)]:
 r=[v for v in ranges if v['series']==f'M={M}'];a.curve([(int(v['x']),float(v['y'])) for v in r],col)
a.hline(0);a.legend([('Order 3',BLUE,'solid',None),('Order 7',ORANGE,'solid',None),('Order 15',GREEN,'solid',None)],8,69,27);a.legend([('E optimum = 1',GREY,'dashed',None)],8,73)
g=obj('Geometry_10.json')['rate']; vals=[-math.log2(v['exponent'])/v['information'] for v in g]
a=Axis(c,105,15,65,43,(-.5,2.5),(1e-7,.1),[(i,str(v['M']-1)) for i,v in enumerate(g)],[(10.**p,f'1e{p}') for p in range(-7,0)],'Maximum common distance order','Separation exponent per information bit',ylog=True)
for i,(v,col) in enumerate(zip(vals,[BLUE,ORANGE,GREEN])):a.bar(i,v,.52,col,1e-7);c.text(a.xy(i,v)[0],a.xy(i,v)[1]-2.3,f'{v:.2g}',6.3,'middle')
save(c,'Fig2_Exponents',['Figure_Source_10.tsv','Geometry_10.json'])
# 3
c=Canvas(178,78,'Exact relative recovery for four-message products');title(c,4,'a  Exact relative root');title(c,92,'b  Finite exact success ratios')
D3=table('BEC_Exponent_Figure_Source.tsv');R=table('Finite_Ratio_Figure_Source.tsv');th=float(obj('BEC_Exponent_12.json')['critical_delta'])
a=Axis(c,17,15,63,43,(0,1),(.95,1.005),[(v,f'{v:g}') for v in [0,.25,.5,.75,1]],[(v,f'{v:.2f}') for v in [.95,.96,.97,.98,.99,1]],'Erasure probability δ','Relative root lim Qd^(1/d)')
a.curve([(float(r['delta']),float(r['relative_root'])) for r in D3],BLUE);a.vline(th);c.text(39,44,'δc ≈ 0.24512',6.6)
a=Axis(c,105,15,65,43,(1,512),(6e-5,1.3),[(v,str(v)) for v in [1,4,16,64,256,512]],[(v,l) for v,l in [(1,'1'),(.1,'1e-1'),(.01,'1e-2'),(.001,'1e-3'),(.0001,'1e-4')]],'Independent blocks d','Exact relative success Qd',True,True)
for e,col,m in [(.1,ORANGE,'circle'),(.25,GREEN,'square'),(.3,BLUE,'triangle'),(.5,PURPLE,'diamond')]:
 r=[v for v in R if float(v['delta'])==e];pts=[(int(v['blocks']),float(v['optimal_relative_success'])) for v in r];assert min(y for x,y in pts)>=6e-5
 a.curve(pts,col,marker=m)
a.legend([('δ = 0.10',ORANGE,'solid','circle'),('δ = 0.25',GREEN,'solid','square')],105,69,32)
a.legend([('δ = 0.30',BLUE,'solid','triangle'),('δ = 0.50',PURPLE,'solid','diamond')],105,73,32)
save(c,'Fig3_Relative_Recovery',['BEC_Exponent_Figure_Source.tsv','Finite_Ratio_Figure_Source.tsv','BEC_Exponent_12.json'])
# 4 new: window and inverse; exact values from prior 27-case register and rational evaluator
c=Canvas(178,82,'Joint critical window and robust inverse design');title(c,4,'a  Joint critical window');title(c,92,'b  Exact inverse recovery frontiers')
a=Axis(c,17,15,63,43,(-1,1),(0,1),[(x,f'{x:g}') for x in [-1,-.5,0,.5,1]],[(v,f'{v:g}') for v in [0,.25,.5,.75,1]],'Scaled erasure offset x','Relative success O/E')
W=table('Critical_Window_14.tsv');cols=[GREEN,BLUE,ORANGE];markers=['triangle','circle','square'];
for b,col,m in zip([-.5,0,.5],cols,markers):
 pts=[(x/100,(1+math.erf((1.191372839*x/100-b)/(1.034989334*math.sqrt(2))))/2) for x in range(-100,101)]
 a.curve(pts,col)
 r=[v for v in W if int(v['blocks'])==256 and float(v['b'])==b];assert len(r)==3
 a.dots([(float(v['x']),float(v['exact_ratio_rounded'])) for v in r],col,m,False)
a.legend([('b = −0.5',GREEN,'open','triangle'),('b = 0',BLUE,'open','circle'),('b = 0.5',ORANGE,'open','square')],8,69,27)
c.text(8,74,'Curves: limit; open markers: exact d = 256',6.2)
a=Axis(c,105,15,65,43,(0,4),(.2,.9),[(i,str(i)) for i in range(5)],[(v,f'{v:g}') for v in [.25,.5,.75]],'Hard read budget B','Exact whole-message success')
rows=[]
for fam,col,m in [('E',BLUE,'circle'),('O',ORANGE,'square')]:
 for de,st in [(F(2,5),'dashed'),(F(1,2),'solid')]:
  r=frontier(fam,1,de);pts=[(b,float(r.value(b))) for b in range(5)]
  for b in range(5):rows.append([fam,str(de),b,str(r.value(b))])
  a.curve(pts,col,st,marker=m,filled=st=='solid')
for alpha in [.55,.73]:
 a.hline(alpha);c.text(108,a.xy(0,alpha)[1]-1.8,f'α={alpha:g}',6.3)
a.legend([('E',BLUE,'solid','circle'),('O',ORANGE,'solid','square')],105,69,21)
c.text(105,74,'Solid: worst δ = 0.5; dashed: δ = 0.4',6.2)
c.text(105,78,'Interval: [0.4, 0.5]; targets 0.55 and 0.73',6.2)
with (DATA/'Fig4_Inverse_Source.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['family','delta','budget','exact_success']);w.writerows(rows)
save(c,'Fig4_Critical_Window_and_Inverse',['Critical_Window_14.tsv','Critical_Window_14_Exact.json','Fig4_Inverse_Source.tsv','frontier14.py'])
# 5 ternary boundary
c=Canvas(178,76,'The observation-mechanism boundary');title(c,4,'a  Full-access preference');title(c,92,'b  Success differences at q = 0.05')
a=Axis(c,17,15,63,43,(0,.5),(0,1),[(v,f'{v:g}') for v in [0,.1,.2,.3,.4,.5]],[(v,f'{v:g}') for v in [0,.25,.5,.75,1]],'Conditional crossover probability q','Erasure probability δ')
r=table('Fig3_Boundary_Source.tsv');points=[(float(v['conditional_flip_q']),float(v['threshold_erasure_delta'])) for v in r]
c.poly([a.xy(0,0),*[a.xy(x,y) for x,y in points],a.xy(.5,0)],'none',.1,'#DDEDF7',True)
c.poly([a.xy(0,1),*[a.xy(x,y) for x,y in points],a.xy(.5,1)],'none',.1,'#F9E6D8',True)
a.curve(points,GREY);c.text(49,45,'E preferred',6.7,'middle',True,BLUE);c.text(49,25,'O preferred',6.7,'middle',True,ORANGE);c.text(49,29,'(reversal)',6.2,'middle',False,ORANGE)
c.text(8,70,'At q = 1/2 or δ = 1: tie.',6.3)
a=Axis(c,105,15,65,43,(0,1),(-2,24),[(v,f'{v:g}') for v in [0,.25,.5,.75,1]],[(v,str(v)) for v in [0,5,10,15,20]],'Erasure probability δ','Success difference (pp)')
q=F(1,20);rr=[]
for i in range(401):
 de=F(i,400);s=1-de;e=s*s*(1-q)*(1-2*q)/4;o=s*(1-2*q)*(de**3-q*(1-q)*s*s*(1+3*de))/4;rr.append((de,e,o))
a.curve([(float(x),100*float(y)) for x,y,z in rr],BLUE);a.curve([(float(x),100*float(z)) for x,y,z in rr],ORANGE);a.hline(0)
a.legend([('E − O, two reads',BLUE,'solid',None)],105,69);a.legend([('O − E, full read',ORANGE,'solid',None)],105,73)
with (DATA/'Fig5_Ternary_Differences.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['delta','q','two_read_E_minus_O','full_O_minus_E']);w.writerows([[str(x),str(q),str(y),str(z)] for x,y,z in rr])
save(c,'Fig5_Ternary_Boundary',['Fig3_Boundary_Source.tsv','Fig5_Ternary_Differences.tsv'])
# supplementary: retain all 144 comparison values and 12 design losses.
c=Canvas(178,79,'Corrected minimax decoder and static design');title(c,4,'a  Corrected fixed-plan oracle');title(c,92,'b  Static design loss (six cells)')
R=obj('Decoder_Audit_11.json')['rows'];S=obj('Static_10.json');names=['Same','Near','Cross','Diagnostic'];a=Axis(c,17,15,63,43,(-.5,3.5),(0,12),[(i,v) for i,v in enumerate(names)],[(i,str(i)) for i in [0,3,6,9,12]],'Synthetic channel family','Global − comparator (pp)')
methods=[('local','Local',GREY,'circle'),('local_mixed','Mixed local',BLUE,'square'),('threshold','Threshold',ORANGE,'triangle'),('prior50','Uniform MAP',GREEN,'diamond')];summary=[]
for j,(key,label,col,marker) in enumerate(methods):
 for fam in range(4):
  vals=[(r['id'],100*(F(r['global_exact'])-F(r['comparators'][key]))) for r in R if r['family']==fam]
  # Small fixed horizontal jitter only separates coincident observations; not a new x variable.
  for t,(iid,v) in enumerate(vals):
   a.dots([(fam+(j-1.5)*.19+(t-4)*.009,float(v))],col,marker,False);summary.append([iid,fam,key,str(v)])
a.legend([(label,col,'none',mark) for key,label,col,mark in methods[:2]],8,69,35)
a.legend([(label,col,'none',mark) for key,label,col,mark in methods[2:]],8,73,35)
a=Axis(c,105,15,65,43,(-.5,11.5),(0,35),[(1,names[0]),(4,names[1]),(7,names[2]),(10,names[3])],[(v,str(v)) for v in [0,10,20,30]],'Synthetic channel family','Joint design − selected plan (pp)')
for i,v in enumerate(S):
 loss=100*(F(v['optimal'])-F(v['original']))/v['den'];a.bar(i,float(loss),.67,ORANGE if 'F3' in v['id'] else BLUE)
c.text(105,69,'12 fixed six-site configurations',6.3)
with (DATA/'Supplementary_Fig1_Comparisons.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['instance','family','comparator','exact_gap_pp']);w.writerows(summary)
save(c,'Supplementary_Fig1_Decoder_and_Design',['Decoder_Audit_11.json','Static_10.json','Supplementary_Fig1_Comparisons.tsv'])
(ROOT/'audit'/'Figure_Inventory_15.json').write_text(json.dumps(sources,indent=2)+'\n')
print(json.dumps(meta,indent=2))
