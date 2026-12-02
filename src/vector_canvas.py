"""One scene graph, two editable outputs: SVG and native ODF drawing shapes.
All coordinates are in millimetres. No embedded images, outlined fonts or SVG imports.
"""
from lxml import etree as ET
from pathlib import Path
import zipfile, math, json, collections
import cairosvg
from PIL import ImageFont
NS={'office':'urn:oasis:names:tc:opendocument:xmlns:office:1.0','style':'urn:oasis:names:tc:opendocument:xmlns:style:1.0','draw':'urn:oasis:names:tc:opendocument:xmlns:drawing:1.0','svg':'urn:oasis:names:tc:opendocument:xmlns:svg-compatible:1.0','text':'urn:oasis:names:tc:opendocument:xmlns:text:1.0','fo':'urn:oasis:names:tc:opendocument:xmlns:xsl-fo-compatible:1.0','presentation':'urn:oasis:names:tc:opendocument:xmlns:presentation:1.0','manifest':'urn:oasis:names:tc:opendocument:xmlns:manifest:1.0','meta':'urn:oasis:names:tc:opendocument:xmlns:meta:1.0','dc':'http://purl.org/dc/elements/1.1/'}
S='http://www.w3.org/2000/svg'
FONT='Liberation Sans'
FONTFILES={'normal':'/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf','bold':'/usr/share/fonts/truetype/liberation2/LiberationSans-Bold.ttf'}
if not Path(FONTFILES['normal']).exists():FONTFILES={k:v.replace('liberation2/','liberation/') for k,v in FONTFILES.items()}
def el(tag,parent=None,**attrs):
 p,n=tag.split(':');node=ET.Element('{'+NS[p]+'}'+n) if parent is None else ET.SubElement(parent,'{'+NS[p]+'}'+n)
 for k,v in attrs.items():
  p,n=k.split('__');node.set('{'+NS[p]+'}'+n.replace('_','-'),str(v))
 return node

def mm(x): return f'{x:.5f}mm'
def f(x): return f'{x:.6f}'.rstrip('0').rstrip('.') or '0'
def write_xml(z,name,obj): z.writestr(zipfile.ZipInfo(name,(1980,1,1,0,0,0)),ET.tostring(obj,encoding='UTF-8',xml_declaration=True),compress_type=zipfile.ZIP_DEFLATED)
class Canvas:
 def __init__(self,width=178,height=75,title=''):
  self.w=width;self.h=height;self.title=title;self.items=[]
 def add(self,kind,**kw):self.items.append(dict(kind=kind,**kw))
 def line(self,x,y,x2,y2,c='#333333',lw=.24):self.add('line',x=x,y=y,x2=x2,y2=y2,stroke=c,lw=lw,fill='none')
 def rect(self,x,y,w,h,fill='none',stroke='none',lw=.18):self.add('rect',x=x,y=y,w=w,h=h,fill=fill,stroke=stroke,lw=lw)
 def circle(self,x,y,r,fill,stroke='none',lw=.18):self.add('ellipse',x=x-r,y=y-r,w=2*r,h=2*r,fill=fill,stroke=stroke,lw=lw)
 def poly(self,points,stroke='#333333',lw=.35,fill='none',closed=False):self.add('polygon' if closed else 'polyline',pts=points,stroke=stroke,lw=lw,fill=fill)
 def dashed(self,points,c='#333333',lw=.28,dash=1.6,gap=1.):
  # Segments explicitly editable; maintain phase along curve.
  period=dash+gap;phase=0.;chunk=[]
  for (x,y),(X,Y) in zip(points,points[1:]):
   length=math.hypot(X-x,Y-y)
   if length<=1e-10:continue
   at=0.
   while at<length-1e-9:
    on=phase<dash-1e-9; rem=(dash-phase) if on else period-phase
    step=min(rem,length-at)
    a=(x+(X-x)*at/length,y+(Y-y)*at/length);b=(x+(X-x)*(at+step)/length,y+(Y-y)*(at+step)/length)
    if on:
     if not chunk:chunk=[a]
     chunk.append(b)
    elif chunk:self.poly(chunk,c,lw);chunk=[]
    at+=step;phase=(phase+step)%period
    if phase>=period-1e-8:phase=0.
   if phase>=dash-1e-8 and chunk:self.poly(chunk,c,lw);chunk=[]
  if chunk:self.poly(chunk,c,lw)
 def text(self,x,y,text,size=6.8,anchor='start',bold=False,color='#202020'):
  # y is vertical centre; explicit anchor. Width measured using the actual font.
  font=ImageFont.truetype(FONTFILES['bold' if bold else 'normal'],size=round(size*8))
  w=font.getlength(text)/8*25.4/72*1.30+3.0;h=size*25.4/72*1.65
  left=x if anchor=='start' else x-w/2 if anchor=='middle' else x-w
  self.add('text',x=x,y=y,value=text,size=size,anchor=anchor,bold=bold,color=color,left=left,w=w,h=h)
 def marker(self,x,y,c,shape='circle',r=.85,filled=True):
  fill=c if filled else '#FFFFFF'
  if shape=='circle':self.circle(x,y,r,fill,c)
  elif shape=='square':self.rect(x-r,y-r,2*r,2*r,fill,c)
  elif shape=='triangle':self.poly([(x,y-r*1.2),(x+r,y+r),(x-r,y+r)],c,.18,fill,True)
  elif shape=='diamond':self.poly([(x,y-r*1.3),(x+r,y),(x,y+r*1.3),(x-r,y)],c,.18,fill,True)
  else:raise ValueError(shape)
 def svg(self,path):
  root=ET.Element('{'+S+'}svg',nsmap={None:S},width=mm(self.w),height=mm(self.h),viewBox=f'0 0 {self.w} {self.h}',role='img')
  ET.SubElement(root,'{'+S+'}title').text=self.title
  ET.SubElement(root,'{'+S+'}rect',x='0',y='0',width=str(self.w),height=str(self.h),fill='#FFFFFF')
  for i,a in enumerate(self.items):
   k=a['kind'];common={'id':f'object-{i:04d}'}
   if k=='text':
    # SVG baseline corresponding to centre in the Draw text frame.
    size=a['size']*25.4/72
    node=ET.SubElement(root,'{'+S+'}text',**common,x=f(a['x']),y=f(a['y']+.32*size),fill=a['color'],**{'font-family':FONT,'font-size':f(size),'font-weight':'bold' if a['bold'] else 'normal','text-anchor':a['anchor']});node.text=a['value'];continue
   common.update({'fill':a['fill'],'stroke':a['stroke'],'stroke-width':f(a['lw']),'stroke-linejoin':'round','stroke-linecap':'round'})
   if k=='line':params={'x1':f(a['x']),'y1':f(a['y']),'x2':f(a['x2']),'y2':f(a['y2'])}
   elif k=='rect':params={p:f(a[q]) for p,q in [('x','x'),('y','y'),('width','w'),('height','h')]}
   elif k=='ellipse':params=dict(cx=f(a['x']+a['w']/2),cy=f(a['y']+a['h']/2),rx=f(a['w']/2),ry=f(a['h']/2))
   else:params={'points':' '.join(f(x)+','+f(y) for x,y in a['pts'])}
   ET.SubElement(root,'{'+S+'}'+k,**common,**params)
  Path(path).write_bytes(ET.tostring(root,xml_declaration=True,encoding='utf-8'))
 def odg(self,path):
  content=ET.Element('{'+NS['office']+'}document-content',nsmap=NS);content.set('{'+NS['office']+'}version','1.3')
  fonts=el('office:font-face-decls',content);el('style:font-face',fonts,style__name=FONT,svg__font_family=FONT)
  auto=el('office:automatic-styles',content)
  body=el('office:body',content);drawing=el('office:drawing',body);page=el('draw:page',drawing,draw__name='Figure',draw__style_name='dp',draw__master_page_name='Default')
  gstyles={};pstyles={}
  def gs(a):
   if a['kind']=='text':key=('text',)
   else:key=(a['fill'],a['stroke'],a['lw'])
   if key not in gstyles:
    name='g'+str(len(gstyles));gstyles[key]=name;st=el('style:style',auto,style__name=name,style__family='graphic')
    if a['kind']=='text': el('style:graphic-properties',st,draw__fill='none',draw__stroke='none',draw__textarea_vertical_align='middle',fo__padding='0mm',fo__padding_left='0mm',fo__padding_right='0mm',fo__padding_top='0mm',fo__padding_bottom='0mm',draw__auto_grow_height='false',draw__auto_grow_width='false')
    else:
     props={'draw__fill':'none' if a['fill']=='none' else 'solid','draw__stroke':'none' if a['stroke']=='none' else 'solid','svg__stroke_width':mm(a['lw'])}
     if a['fill']!='none':props['draw__fill_color']=a['fill']
     if a['stroke']!='none':props['svg__stroke_color']=a['stroke']
     el('style:graphic-properties',st,**props)
   return gstyles[key]
  for i,a in enumerate(self.items):
   k=a['kind'];common={'draw__style_name':gs(a),'draw__name':f'{k} {i+1:04d}','draw__layer':'layout','draw__z_index':str(i)}
   if k=='text':
    key=(a['size'],a['bold'],a['color'],a['anchor'])
    if key not in pstyles:
     n='p'+str(len(pstyles));pstyles[key]=n;st=el('style:style',auto,style__name=n,style__family='paragraph')
     el('style:paragraph-properties',st,fo__text_align={'start':'left','middle':'center','end':'right'}[a['anchor']],fo__margin='0mm',fo__line_height='100%')
     el('style:text-properties',st,style__font_name=FONT,fo__font_size=f"{a['size']}pt",fo__font_weight='bold' if a['bold'] else 'normal',fo__color=a['color'])
    node=el('draw:frame',page,**common,svg__x=mm(a['left']),svg__y=mm(a['y']-a['h']/2),svg__width=mm(a['w']),svg__height=mm(a['h']));box=el('draw:text-box',node);el('text:p',box,text__style_name=pstyles[key]).text=a['value'];continue
   if k=='line':el('draw:line',page,**common,svg__x1=mm(a['x']),svg__y1=mm(a['y']),svg__x2=mm(a['x2']),svg__y2=mm(a['y2']));continue
   if k in ('rect','ellipse'):el('draw:'+k,page,**common,svg__x=mm(a['x']),svg__y=mm(a['y']),svg__width=mm(a['w']),svg__height=mm(a['h']));continue
   pts=a['pts'];xs=[x for x,y in pts];ys=[y for x,y in pts];x=min(xs);y=min(ys);w=max(max(xs)-x,.01);h=max(max(ys)-y,.01)
   points=' '.join(f'{round((X-x)*1000)},{round((Y-y)*1000)}' for X,Y in pts)
   el('draw:'+k,page,**common,svg__x=mm(x),svg__y=mm(y),svg__width=mm(w),svg__height=mm(h),svg__viewBox=f'0 0 {round(w*1000)} {round(h*1000)}',draw__points=points)
  styles=ET.Element('{'+NS['office']+'}document-styles',nsmap=NS);styles.set('{'+NS['office']+'}version','1.3');el('office:styles',styles);ast=el('office:automatic-styles',styles)
  pl=el('style:page-layout',ast,style__name='pm');el('style:page-layout-properties',pl,fo__page_width=mm(self.w),fo__page_height=mm(self.h),fo__margin='0mm',style__print_orientation='landscape')
  ds=el('style:style',ast,style__name='dp',style__family='drawing-page');el('style:drawing-page-properties',ds,draw__fill='solid',draw__fill_color='#FFFFFF')
  ms=el('office:master-styles',styles);el('style:master-page',ms,style__name='Default',style__page_layout_name='pm',draw__style_name='dp')
  meta=ET.Element('{'+NS['office']+'}document-meta',nsmap=NS);meta.set('{'+NS['office']+'}version','1.3');m=el('office:meta',meta);el('dc:title',m).text=self.title;el('meta:generator',m).text='DSF-SLR vector scene generator'
  manifest=ET.Element('{'+NS['manifest']+'}manifest',nsmap={'manifest':NS['manifest']});manifest.set('{'+NS['manifest']+'}version','1.3')
  mime='application/vnd.oasis.opendocument.graphics';el('manifest:file-entry',manifest,manifest__full_path='/',manifest__media_type=mime,manifest__version='1.3')
  for s in ['content.xml','styles.xml','meta.xml']:el('manifest:file-entry',manifest,manifest__full_path=s,manifest__media_type='text/xml')
  with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED) as z:
   z.writestr(zipfile.ZipInfo('mimetype',(1980,1,1,0,0,0)),mime,compress_type=zipfile.ZIP_STORED)
   for name,o in [('content.xml',content),('styles.xml',styles),('meta.xml',meta),('META-INF/manifest.xml',manifest)]:write_xml(z,name,o)
 def save(self,out):
  out=Path(out);self.svg(out.with_suffix('.svg'));self.odg(out.with_suffix('.odg'));cairosvg.svg2png(url=str(out.with_suffix('.svg')),write_to=str(out.with_suffix('.png')),dpi=1000)
  # CairoSVG's PNG metadata does not necessarily include density. Preserve pixels and attach exact dpi.
  from PIL import Image
  p=out.with_suffix('.png');im=Image.open(p).convert('RGB');im.save(p,dpi=(1000,1000),compress_level=6)
  return dict(objects=len(self.items),types=dict(collections.Counter(a['kind'] for a in self.items)),width_mm=self.w,height_mm=self.h)
