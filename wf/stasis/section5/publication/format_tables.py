"""Give all supplementary tables one style. Usage: format_tables.py IN_DIR OUT_DIR
Run last, after the workbooks are built. It rewrites styles, titles, notes, the column headers of
Table 26 and sheet names; rows from the first data row down are copied byte for byte.
Table 25 is laid out again with openpyxl because its source file has no formatting."""
import glob,os,re,sys,zipfile
from html import escape,unescape
import openpyxl
from openpyxl.styles import Font,PatternFill,Alignment

DARK,BAND,INK='FF27465B','FFEDF3F5','FF19344A'
HEAD={'4472C4','285769','28536A','27465B'}; BANDS={'D9E2F3','D9E1F2','F0F5F7','EFF5F6','EDF3F5'}
SHEET={'S9 - Source contributions':'S9a - Source contributions','S18 - IMGVR annotation':'S18a - IMGVR annotation','S32 - Logan runs':'S32a - Logan runs','Table S25':'S25 - Reference database'}
TITLE={'26b':'Terminal substitutions observed with AMBER','26c':'Library-specific damage models from AMBER','26d':'Substitution profiles observed with AMBER',
 '26e':'AMBER counts at the first position by contig and library','26f':'metaDMG sensitivity analysis by genome','26g':'metaDMG sensitivity analysis by contig'}
TEXT={'Genomes and DNA damage in Figure 7':'Genomes and DNA damage in Fig. 7',
 'damage estimates for the re-extract':'damage estimates for the re-extracted samples','from the Woodcroft et al. 2018':'from Woodcroft et al. (2018)'}
NOTE={'First is position 1. Inner pools positions 11–15. ':'','fractions in 26b':'fractions in Supplementary Table 26b','profiles in 26c':'profiles in Supplementary Table 26c','reference from 26b':'reference from Supplementary Table 26b',
 'CT and GA denote 5′ C→T and 3′ G→A. ':'','Significance is Dmax / damage_std. A_std is posterior amplitude SD.':'Significance is Dmax divided by its standard deviation (SD). Amplitude SD is the posterior SD of the amplitude.'}
H={'tip':'Tip','genome':'Genome','length':'Length (bp)','unmasked':'Unmasked bases','sha256':'SHA-256','region':'Region','contigs':'Contigs','completeness':'Completeness (%)',
 'contamination':'Contamination (%)','source':'Source','library':'Library','end':'End','rank':'Rank','events':'Events','eligible':'Eligible bases','contig':'Contig','bp':'Length (bp)',
 'ct_events':'5′ C→T events','ct_eligible':'5′ C→T eligible bases','ga_events':'3′ G→A events','ga_eligible':'3′ G→A eligible bases','scope':'Scope','ends':'Ends','records':'Records',
 'damage_std':'Dmax SD','significance':'Significance','A_std':'Amplitude SD','above_threshold':'Above threshold','genes':'Genes','interpretation':'Interpretation','classification':'Classification',
 'first_fraction':'First position, fraction','inner_fraction':'Positions 11–15, fraction'}
for a,b in(('first','First position'),('inner','Positions 11–15')):
  for c,d in(('5p','5′'),('3p','3′'),('both','both ends')):
    for e,f in(('events','events'),('eligible','eligible bases')): H[f'{a}_{c}_{e}']=f'{b}, {d} {f}'
for c,d in(('5p','5′'),('3p','3′')):
  H.update({f'amplitude_{c}':f'{d} amplitude',f'amplitude_{c}_ci_lower':f'{d} amplitude, lower limit',f'amplitude_{c}_ci_upper':f'{d} amplitude, upper limit',f'lambda_{c}':f'{d} lambda',f'baseline_{c}':f'{d} baseline'})

def full(t):  # "Table 9a" -> "Supplementary Table 9a"
  t=re.sub(r'(?<!Supplementary )\bTable(s?) S?(?=\d)',r'Supplementary Table\1 ',t)
  return t
def number(sheet):
  m=re.match(r'(?:Table )?S?(\d+[a-z]?)\b',sheet); return m[1]
def newsheet(n):
  if n in SHEET: return SHEET[n]
  m=re.match(r'(26[a-g]) (.*)',n); return f'S{m[1]} - {m[2]}' if m else n
def title(sheet,t):
  if TITLE.get(number(sheet)): t=TITLE[number(sheet)]
  else: t=re.sub(r'^(Supplementary )?Table S?\d+[a-z]?\s*[.|]\s*','',t).rstrip('.')
  for a,b in TEXT.items(): t=t.replace(a,b)
  return f'Supplementary Table {number(newsheet(sheet))} | {t}'
rgb=lambda x:(re.search(r'<fgColor rgb="..([0-9A-F]{6})"',x) or [0,''])[1]

def styles(s):
  fonts=re.findall(r'<font>.*?</font>|<font/>',re.search(r'<fonts.*?</fonts>',s,re.S)[0],re.S); white=set(); out=[]
  for i,f in enumerate(fonts):
    old=re.search(r'<name val="([^"]*)"',f); sz=re.search(r'<sz val="([\d.]+)"',f); z=float(sz[1]) if sz else 11
    if not old or old[1]!='Arial': z=12 if z==13 else 10
    b=re.search(r'<b(?: val="1")?/>',f); it='<i/>' if re.search(r'<i(?: val="1")?/>',f) else ''; c=re.search(r'<color [^>]*/>',f); c=c[0] if c else ''
    if b and re.search(r'"..FFFFFF"',c): white.add(i)
    if re.search(r'"..(193848|19394B|19344A)"',c): c=f'<color rgb="{INK}"/>'
    if 'theme' in c: c='<color rgb="FF000000"/>'
    out.append(f'<font>{"<b/>" if b else ""}{it}<sz val="{z:g}"/>{c}<name val="Arial"/><family val="2"/></font>')
  k=len(out); out+=['<font><b/><sz val="10"/><color rgb="FFFFFFFF"/><name val="Arial"/><family val="2"/></font>',f'<font><b/><sz val="12"/><color rgb="{INK}"/><name val="Arial"/><family val="2"/></font>',f'<font><sz val="10"/><color rgb="{INK}"/><name val="Arial"/><family val="2"/></font>']
  s=re.sub(r'<fonts.*?</fonts>',lambda m:f'<fonts count="{len(out)}">'+''.join(out)+'</fonts>',s,count=1,flags=re.S)
  def fill(m):
    c=rgb(m[0]); n=DARK if c in HEAD else BAND if c in BANDS else None
    return f'<fill><patternFill patternType="solid"><fgColor rgb="{n}"/><bgColor indexed="64"/></patternFill></fill>' if n else m[0]
  s=re.sub(r'<fill>.*?</fill>',fill,s,flags=re.S)
  nf=len(re.findall(r'<fill>',s)); s=re.sub(r'<fills[^>]*>',f'<fills count="{nf+1}">',s,count=1).replace('</fills>',f'<fill><patternFill patternType="solid"><fgColor rgb="{DARK}"/><bgColor indexed="64"/></patternFill></fill></fills>',1)
  s=re.sub(r'<borders.*?</borders>',lambda m:re.sub(r'<border>.*?</border>','<border><left/><right/><top/><bottom/><diagonal/></border>',m[0],flags=re.S),s,count=1,flags=re.S)
  body=re.search(r'<cellXfs[^>]*>(.*?)</cellXfs>',s,re.S)[1]; xf=re.findall(r'<xf [^>]*/>|<xf [^>]*[^/]>.*?</xf>',body,re.S); res=[]
  for x in xf:
    if int(re.search(r'fontId="(\d+)"',x)[1]) in white:
      a=re.match(r'<xf [^>]*?/?>',x)[0].rstrip('/>'); a=re.sub(r' applyAlignment="\d"','',a)
      x=a+' applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>'
    res.append(x)
  n=len(res)
  for f,al in((k+1,'vertical="center"'),(k+1,'vertical="center" wrapText="1"'),(k+2,'vertical="center" wrapText="1"')):
    res.append(f'<xf numFmtId="0" fontId="{f}" fillId="0" borderId="0" xfId="0" applyFont="1" applyAlignment="1"><alignment {al}/></xf>')
  res.append(f'<xf numFmtId="0" fontId="{k}" fillId="{nf}" borderId="0" xfId="0" applyFont="1" applyFill="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>')
  return re.sub(r'<cellXfs.*?</cellXfs>',lambda m:f'<cellXfs count="{len(res)}">'+''.join(res)+'</cellXfs>',s,count=1,flags=re.S),n

def col(n):
  r=''
  while n: n,x=divmod(n-1,26); r=chr(65+x)+r
  return r
def sheet(x,name,ss,base,old):
  """x: sheet XML text; ss: shared strings; base: index of the added styles; old: sheet from the original layout"""
  i=x.index('<sheetData>'); m=re.search(r'<row r="4"',x); cut=m.start(); pre,rows,data=x[:i],x[i:cut],x[cut:]
  cell=re.compile(r'<c r="([A-Z]+)(\d+)"([^>]*?)(?:/>|>(.*?)</c>)',re.S)
  def text(a,b):
    if b is None: return None
    if 't="s"' in a: return ss[int(re.search(r'<v>(\d+)</v>',b)[1])]
    return unescape(''.join(re.findall(r'<t[^>]*>(.*?)</t>',b,re.S))) if '<t' in b else None
  merged='ref="A1:' in data[data.rindex('</sheetData>'):]; head={}; info={}
  def rep(m):
    c,r,a,b=m[1],int(m[2]),m[3],m[4]; t=text(a,b); st=re.search(r' s="(\d+)"',a); st=int(st[1]) if st else 0
    if t is None: return m[0]
    if r==1 and c=='A': t=title(name,t); st=base+(1 if merged else 0); info['title']=t
    elif r==2 and c=='A':
      for p,q in NOTE.items(): t=t.replace(p,q)
      t=full(t); st=base+2; info['note']=t
    elif r==3: t=H.get(t,t) if name.startswith('26') else t; head[c]=t; st=base+3
    else: return m[0]
    return f'<c r="{c}{r}" s="{st}" t="inlineStr"><is><t xml:space="preserve">{escape(t,quote=False)}</t></is></c>'
  rows=cell.sub(rep,rows)
  pre=re.sub(r' showGridLines="[^"]*"','',pre).replace('<sheetView ','<sheetView showGridLines="0" ')
  if old and '<pane' not in pre:
    pane='<pane ySplit="3" topLeftCell="A4" activePane="bottomLeft" state="frozen"/><selection pane="bottomLeft" activeCell="A4" sqref="A4"/>'
    pre=re.sub(r'(<sheetView [^>]*?)/>',lambda m:m[1]+'>'+pane+'</sheetView>',pre) if re.search(r'<sheetView [^>]*/>',pre) else re.sub(r'(<sheetView [^>]*>).*?</sheetView>',lambda m:m[1]+pane+'</sheetView>',pre,flags=re.S)
  W={}
  for c in re.findall(r'<col [^>]*>',pre):
    g=lambda k:re.search(rf' {k}="([^"]*)"',c)
    for j in range(int(g('min')[1]),min(int(g('max')[1]),60)+1): W[col(j)]=float(g('width')[1])
  if old:  # widths from the header and the first 300 data rows
    L={c:[] for c in head}
    for c,r,a,b in cell.findall(data[:400000]):
      if int(r)<304 and c in L:
        t=text(a,b or None); v=re.search(r'<v>(.*?)</v>',b); t=t if t is not None else v[1][:12] if v else ''; L[c].append(len(t))
    for c,t in head.items():
      l=sorted(L[c]); need=max(max(len(w) for w in t.split())+4,(l[int(.95*(len(l)-1))]+2 if l else 0),10,min(len(t)/2+4,18))
      W[c]=max(W.get(c,0),min(need,60)) if W.get(c,0)<100 else W[c]
    j=lambda c:sum((ord(q)-64)*26**k for k,q in enumerate(reversed(c)))
    cols='<cols>'+''.join(f'<col min="{j(c)}" max="{j(c)}" width="{W[c]:g}" customWidth="1"/>' for c in sorted(W,key=j))+'</cols>'
    pre=re.sub(r'<cols>.*?</cols>','',pre,flags=re.S)+cols
  def height(r,h):
    nonlocal rows
    def f(m): return re.sub(r' (ht|customHeight)="[^"]*"','',m[0][:-1])+f' ht="{h}" customHeight="1">'
    rows=re.sub(rf'<row r="{r}"[^>]*>',f,rows,count=1)
  if name.startswith('S31'): height(2,34)
  height(1,37 if name.startswith('S33') else 28)
  if name[:3] not in('S30','S33'):
    n=max((-(-len(t)*1.2//W.get(c,9)) for c,t in head.items()),default=1); height(3,max(24,14*int(min(n,4))+6))
  if name.startswith('26b'): height(3,48)
  return pre+rows+data,info

def table25(p,q):
  w=openpyxl.load_workbook(p); s=w.active; A=lambda **k:Alignment(vertical='center',**k); F=lambda **k:Font(name='Arial',size=10,**k)
  note=s['A18'].value; assert note.startswith('Before dereplication'); s['A18']=None; s['A2']=note
  for r in ('A1:H1','A2:H2'): s.merge_cells(r)
  for r in range(3,17):
    for c in s[r][:4]:
      c.font=F(); c.alignment=A(horizontal='left' if c.column==1 else 'right')
      if isinstance(c.value,int): c.number_format='#,##0'
  for r,n in((3,4),(10,2)):
    for c in s[r][:n]: c.font=F(bold=True,color='FFFFFFFF'); c.fill=PatternFill('solid',fgColor=DARK); c.alignment=A(horizontal='center',wrap_text=True)
    s.row_dimensions[r].height=24
  for r,n in((4,4),(6,4),(8,4),(11,2),(13,2),(15,2)):
    for c in s[r][:n]: c.fill=PatternFill('solid',fgColor=BAND)
  for c in s[8][:4]: c.font=F(bold=True)
  s.row_dimensions[2].height=40; w.save(q)

def run(p,q):
  if os.path.basename(p)=='sup_table_25.xlsx': table25(p,q+'.tmp'); src=q+'.tmp'
  else: src=p
  z=zipfile.ZipFile(src); wb=z.read('xl/workbook.xml').decode(); rel=z.read('xl/_rels/workbook.xml.rels').decode()
  names={}
  for t in re.findall(r'<sheet [^>]*>',wb):
    r=re.search(r'r:id="([^"]*)"',t)[1]; e=next(x for x in re.findall(r'<Relationship [^>]*>',rel) if f'Id="{r}"' in x)
    names['xl/'+re.search(r'Target="/?(?:xl/)?([^"]*)"',e)[1]]=unescape(re.search(r' name="([^"]*)"',t)[1])
  ss=[]
  if 'xl/sharedStrings.xml' in z.namelist():
    ss=[unescape(''.join(re.findall(r'<t[^>]*>(.*?)</t>',x,re.S))) for x in re.findall(r'<si>(.*?)</si>',z.read('xl/sharedStrings.xml').decode(),re.S)]
  raw=z.read('xl/styles.xml').decode(); st,base=styles(raw); old='4472C4' in raw
  with zipfile.ZipFile(q,'w',zipfile.ZIP_DEFLATED) as o:
    for n in z.namelist():
      b=z.read(n)
      if n=='xl/styles.xml': b=st.encode()
      elif n in names:
        x,i=sheet(b.decode(),names[n],ss,base,old and not re.match(r'S(9b|18b|19)\b',names[n])); b=x.encode(); print(newsheet(names[n]),'|',i.get('title')); 
      elif n=='xl/workbook.xml':
        for a in names.values(): wb=wb.replace(f'name="{escape(a)}"',f'name="{escape(newsheet(a))}"').replace(f"'{a}'!",f"'{newsheet(a)}'!")
        b=wb.encode()
      elif n=='xl/sharedStrings.xml': b=b.replace(b'rFont val="Calibri"',b'rFont val="Arial"')
      o.writestr(n,b)
  if src!=p: os.remove(src)

if __name__=='__main__':
  os.makedirs(sys.argv[2],exist_ok=True)
  for p in sorted(glob.glob(sys.argv[1]+'/*.xlsx')):
    if not os.path.basename(p).startswith('~'): run(p,os.path.join(sys.argv[2],os.path.basename(p)))
