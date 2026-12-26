"""Reopen the revised workbooks. Check the changed data and that everything else is unchanged."""
from pathlib import Path
import hashlib,zipfile,math,openpyxl as xl,os
from collections import Counter,defaultdict
from itertools import zip_longest
W=Path(os.environ['WORKBOOKS']);src=Path(os.environ['REVISIONS'])
def path_of(f):return (W if f in ('sup_table_1.xlsx','sup_table_2.xlsx','sup_table_6.xlsx') else src/'tables-20261222')/f
def filehash(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
f='sup_table_1.xlsx'
with zipfile.ZipFile(Path(path_of(f))) as a,zipfile.ZipFile('tables/'+f) as b:
 assert a.namelist()==b.namelist()
 assert [x for x in a.namelist() if a.getinfo(x).CRC!=b.getinfo(x).CRC]==['xl/worksheets/sheet7.xml']
 assert b.testzip() is None
q=xl.load_workbook('tables/'+f,read_only=True).worksheets[6];count=Counter();sums=Counter();meth=Counter()
for label,compound,fraction,cat in list(q.values)[3:]:
 assert '<sub>' not in compound
 count[label]+=1;sums[label]+=fraction
 if cat=='Methanotrophs':meth[label]+=fraction
assert len(count)==10 and set(count.values())=={21} and max(abs(x-1) for x in sums.values())<1e-10
print('S7 fraction range',min(meth.values()),max(meth.values()))
allowed={2:{0:['A1'],1:['A1']},6:{0:['B3'],1:['A1']},26:{1:['A2'],3:['A2']},27:{0:['A2','E3']},32:{0:['A1','A2','F3']}}
for k,edits in allowed.items():
 f='sup_table_'+str(k)+'.xlsx' if k!=27 else 'sup_tables_27-30.xlsx'
 a=xl.load_workbook(Path(path_of(f)));b=xl.load_workbook('tables/'+f)
 assert a.sheetnames==b.sheetnames[:len(a.sheetnames)]
 for i,ws in enumerate(a):
  other=b.worksheets[i]
  for row in ws:
   for c in row:
    o=other[c.coordinate]
    if c.coordinate in edits.get(i,[]):continue
    if k==32 and c.column==4 and c.value=='Sample of a modern MAG':
     assert o.value=='Modern panel exclusion';continue
    assert o.value==c.value or (isinstance(c.value,float) and math.isclose(o.value,c.value,rel_tol=1e-14,abs_tol=0)),(k,i,c.coordinate,c.value,o.value)
    if c.comment:assert o.comment.text==c.comment.text
 print('Original values checked',k,b.sheetnames)
 if k==2:
  rows=list(b.worksheets[2].values)[3:]
  assert len(rows)==748 and len({(r[0],r[3]) for r in rows})==748
  assert [r[0] for r in rows if r[0].startswith('75_') and r[3].endswith('Estuary') and r[4]]==['75_205A']
  assert next(r[4] for r in rows if r[0]=='75_205A' and r[3].endswith('Estuary'))==323
 if k==6:
  z=list(b.worksheets[2].values)[3:];assert len(z)==22
  assert [(r[0],r[1]) for r in z if r[2] is None]==[('119_41',0)]
  z=[r for r in z if r[1]];assert all(abs(sum(r[2:])-1)<1e-10 for r in z)
  assert [round(100*x,1) for x in (min(r[2] for r in z),max(r[2] for r in z),max(r[3] for r in z),max(r[-1] for r in z))]==[67,100,16.1,21.2]
 if k==26:
  y=list(b.worksheets[3].values)[3:]
  assert tuple(sum(r[j] for r in y if r[1]=='pool' and r[3]==1) for j in [4,5])==(877,2725)
 if k==27:
  assert b.active['E22'].value=='3,875/11,886 (32.6%)' and b.active['E24'].value=='4,349/12,705 (34.2%)'
 if k==32:
  p,q,r,t=[list(s.values)[3:] for s in b]
  assert {x[0] for x in p if x[3]!='Other sample'}=={x[0] for x in q}
  assert len(p)==178 and len(q)==55 and len(r)==258 and len(t)==28
  assert {x[0] for x in r if x[6]=='Yes'}=={x[0] for x in t if x[6]=='Yes'}
  assert max(x[4] for x in t if x[6]=='Yes')==1221096
print('Workbook checks passed')
