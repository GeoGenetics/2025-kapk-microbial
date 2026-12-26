"""Revise Tables 1, 2 and 6 (S7 lipids, S9b decOM, S18b viral groups) from archived measurements."""
from pathlib import Path
import hashlib, csv, re, json, zipfile, shutil
from lxml import etree as ET
from copy import copy
from collections import Counter
import openpyxl as xl
from openpyxl.styles import Alignment,PatternFill,Font
from openpyxl.utils import get_column_letter as col
from statistics import median,mean
import os
# Inputs: WORKBOOKS holds Tables 1, 2 and 6 as built by the supplement step,
# REVISIONS the unpacked table-revisions archive and ANALYSIS the community
# analysis directory. Output goes to tables/ in the current directory.
REV=Path(os.environ['REVISIONS']).resolve()
W=Path(os.environ['WORKBOOKS']).resolve()
S=REV/'section5'
R=Path(os.environ['ANALYSIS']).resolve()
D=Path('tables');D.mkdir(exist_ok=True)
E=REV/'evidence'
def sha(f):
 with open(f,'rb') as s:return hashlib.file_digest(s,'sha256').hexdigest()
def tsv(p,sep='\t'):
 with open(p,encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter=sep))
def path(key):return (W if key in (1,2,6) else REV/'tables-20261222')/('sup_tables_27-30.xlsx' if key==27 else f'sup_table_{key}.xlsx')
def load(key):return xl.load_workbook(path(key))
def save(b,key):b.save(D/path(key).name)
def note(s,t,h):
 s['A2']=t;s.row_dimensions[2].height=h;s['A2'].alignment=Alignment(vertical='center',wrap_text=True)
def tab(b,name,title,desc,header,widths,rows,pct=(),digits='0.00%',height=32):
 s=b.create_sheet(name);s.sheet_view.showGridLines=False
 for i,width in enumerate(widths,1):s.column_dimensions[col(i)].width=width
 for i,text in enumerate((title,desc),1):
  s.merge_cells(start_row=i,end_row=i,start_column=1,end_column=len(widths))
  c=s.cell(i,1,text);c.font=Font(name='Calibri',size=13 if i==1 else 11,bold=i==1,color='193848')
  c.alignment=Alignment(wrap_text=True,vertical='center');s.row_dimensions[i].height=30 if i==1 else 76
 s.append(header);s.row_dimensions[3].height=46
 for c in s[3]:
  c.font=Font(name='Calibri',bold=True,color='FFFFFF');c.fill=PatternFill('solid',fgColor='28536A');c.alignment=Alignment(wrap_text=True,vertical='center')
 for i,row in enumerate(rows,4):
  assert len(row)==len(header)==len(widths)
  s.append(row);s.row_dimensions[i].height=height
  for c in s[i]:
   c.alignment=Alignment(vertical='center',wrap_text=True)
   if i%2==0:c.fill=PatternFill('solid',fgColor='F0F5F7')
   if c.column in pct and c.value is not None:c.number_format=digits
   assert c.data_type!='f'
 s.freeze_panes='B4';s.auto_filter.ref='A3:'+col(len(header))+str(s.max_row)
 s.sheet_properties.pageSetUpPr.fitToPage=True;s.page_setup.orientation='landscape';s.page_setup.fitToWidth=1;s.page_setup.fitToHeight=0;s.print_title_rows='1:3'
 return s
checks={f:x for x,f in (s.split(None,1) for s in (R/'.scripts/community.sha256').read_text().splitlines())}
def archived(rel):
 assert sha(R/rel)==checks[rel],rel
 return R/rel
# Patch the small S7 XML member only. Keep the 6 large worksheets, styles, and shared strings byte-identical.
ns='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
with zipfile.ZipFile(path(1)) as src,zipfile.ZipFile(D/path(1).name,'w',compression=zipfile.ZIP_DEFLATED) as dst:
 names=[''.join(t.itertext()) for t in ET.fromstring(src.read('xl/sharedStrings.xml'))]
 for part in src.namelist():
  if part!='xl/worksheets/sheet7.xml':
   with src.open(part) as a,dst.open(part,'w') as b:shutil.copyfileobj(a,b)
   continue
  sheet=ET.fromstring(src.read(part))
  def inline(c,text):
   c.set('t','inlineStr')
   for k in list(c):c.remove(k)
   ET.SubElement(ET.SubElement(c,ns+'is'),ns+'t').text=text
  cells={c.get('r'):c for c in sheet.iter(ns+'c')}
  inline(cells['A1'],'Table S7. Bacteriohopanepolyols in ten sediment samples (Fig. 4B)')
  inline(cells['C3'],'Fraction of total')
  inline(cells['D3'],'Source category')
  for c in sheet.iter(ns+'col'):
   if int(c.get('min'))<=4:c.set('width',str(max(float(c.get('width')),22)))
  count=0
  for i in range(4,214):
   c=cells['B'+str(i)];text=names[int(c.find(ns+'v').text)]
   if '<sub>' in text:inline(c,text.replace('<sub>',' ').strip().replace('  ',' '));count+=1
  assert count==50
  dst.writestr(part,ET.tostring(sheet,encoding='UTF-8',xml_declaration=True,standalone=True))
print('S7',count)
# DecOM p_ columns are percentages. Retain the raw counts and check the published 4-decimal percentages.
b=load(2);s8,s9=b.worksheets
s8['A1']='Table S8. Source metagenomes grouped into 33 biome subclasses'
s9['A1']='Table S9a. Source proportions estimated by meta-SourceTracker (Fig. 3A)'
labels={k:v for k,v,_,_ in list(s9.values)[3:]}
bio={r[2] for r in list(s9.values)[3:]};assert len(bio)==34
fids={r['short_label']:r['file_label'] for r in tsv(archived('data/cdata/paper_sample_mapping.tsv'))}
meta={r['label'][:10]:r['figure_names'] for r in tsv(archived('data/cdata/KapK-cdata-manuscript-20221211.tsv'))}
raw=tsv(archived('results/sourcetracker/decOM_output-dmg-k29.csv'),',')
d={r['Sink']:r for r in raw};assert len(d)==len(raw)==42
assert set(labels)==set(fids) and len(labels)==22
assert {x[2:] for x in raw[0] if x.startswith('p_')}==bio
rows=[];summary=[];fresh='root:Environmental:Aquatic:Freshwater:Sediment';est='root:Environmental:Aquatic:Estuary'
for label,fig in labels.items():
 fid=fids[label];assert meta[fid]==fig
 r=d[fid];n=sum(int(r[k]) for k in bio)
 v={k:int(r[k])/n for k in bio};ms={k:p for a,_,k,p in list(s9.values)[3:] if a==label}
 assert set(ms)==bio and abs(sum(ms.values())-1)<1e-6
 for k in sorted(bio):
  assert abs(v[k]*100-float(r['p_'+k]))<=.000051
  rows.append([label,fig,fid,k,int(r[k]),n,v[k]])
 summary.append((ms[fresh],v[fresh],ms[fresh]==max(ms.values()),v[fresh]==max(v.values()),v[est]))
print('S9',[(mean(v),max(v),sum(v)) for v in zip(*summary)])
tab(b,'S9b - decOM','Table S9b. Source contributions estimated by decOM','The 22 libraries correspond to Table 9a. For each library, the decOM proportion is the count for a source divided by the sum of counts across the 33 biome subclasses and Unknown. These are source assignments from 29-mers in the damage-supported fraction. The sink identifier links each library to the archived decOM output.', ['Label','Figure label','Sink identifier','Biome subclass','Source count','Total count','Proportion'],[14,36,17,58,14,14,15],rows,[7],'0.0000%')
save(b,2)
# Figure 5A and 5C. Match the ordered ecosystem rules of analysis/scripts/08--virome-figures.R.
b=load(6);s17,s18=b.worksheets
s17['B3']='Library identifier';s17.column_dimensions['B'].width=39
s18['A1']='Table S18. Reference annotations and groups shown in Fig. 5'
for j,k in enumerate(['Fig. 5 group','Ecosystem group (Fig. 5C)'],5):
 c=s18.cell(3,j,k);c._style=copy(s18['D3']._style);s18.column_dimensions[col(j)].width=35
groups=['Uroviricota','Nucleocytoviricota','Hofneiviricota','Phixviricota','Custom archaeal panel']
rules=[('Freshwater|Floodplain|Groundwater','Freshwater'),('Aquatic;Thermal|Thermal springs|Hot spring|Hydrothermal|Tepid','Thermal'),('Marine|Oceanic|Intertidal','Marine'),('Terrestrial|Soil','Terrestrial'),('Host-associated','Host-associated'),('Non-marine Saline|Hypersaline|Saline|Alkaline','Saline/Alkaline'),('Sediment|Deep subsurface','Sediment'),('Engineered|Bioreactor|Wastewater|Landfill','Engineered')]
lookup={};refs=Counter()
for i,(ref,_,tax,eco,*_) in enumerate(list(s18.values)[3:],4):
 assert ref not in lookup
 ph=next((x[3:] for x in (tax or '').split(';') if x.startswith('p__')),'')
 group=groups[-1] if ref.startswith('vir') else ph if ph in groups else 'Excluded'
 env=next((y for pat,y in rules if re.search(pat,eco or '',re.I)),'Unclassified')
 if group=='Excluded':env='Excluded'
 lookup[ref]=group,env;refs[group]+=1
 for j,text in enumerate([group,env],5):s18.cell(i,j,text)._style=copy(s18.cell(i,4)._style)
assert [refs[k] for k in groups+['Excluded']]==[1975,201,5,4,18,49]
s18.auto_filter.ref='A3:F2255';s17.auto_filter.ref='A3:O3755'
tot={l:Counter() for l in labels};ecos=Counter();seen=set()
for v in list(s17.values)[3:]:
 label,rid,ref=v[:3];seen.add(ref);group,env=lookup[ref]
 assert rid[:10]==fids[label] and abs(v[5]*1e6/v[13]-v[14])<1e-5
 if group!='Excluded':tot[label][group]+=v[14];ecos[env]+=v[14]
assert seen==set(lookup)
per=[]
for l,c in tot.items():
 n=sum(c.values())
 per.append([l,n]+([c[k]/n for k in groups] if n else [None]*5))
assert [r[0] for r in per if not r[1]]==['119_41']
assert min(float(r['qvalue']) for r in tsv(archived('results/virome_agp/viral_auth.per_sample.tsv')) if r['sample']==fids['119_41'])>.02
print('S18',refs,[(k,round(v/sum(ecos.values())*100,2)) for k,v in ecos.items()])
tab(b,'S18b - Viral composition','Table S18b. Relative abundance within the five groups in Fig. 5A','We summed normalised reads (Table 17, column O) within each group and divided by the total for all five groups in that library. The custom panel contains viruses and mobile elements associated with methanogenic archaea. Of 2,252 references, 49 fall outside these groups. Library 119_41 had no retained reference and its proportions are undefined.', ['Label','Total normalised reads']+groups,[15,24,18,24,18,18,26],per,range(3,8),'0.00%',22)
save(b,6)
