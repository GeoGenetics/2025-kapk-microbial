"""Give all supplementary tables the format of the April 2026 submission. Usage: format_tables.py IN_DIR OUT_DIR
Run last, after the workbooks are built. Submission format: title "Table S1. ..." in regular Calibri 11, headers in
row 3 in bold white on 4472C4, alternate rows in D9E2F3 from row 4, gridlines on, header row frozen, column filters.
Sheets already in that format keep their styles and data rows byte for byte. Newer sheets are restyled: only styles, row
heights and column widths change, not values, except that counts stored as text in Table 26 ("4139.0") become numbers. Their notes stay in row 2. Table 25 is laid out again with openpyxl."""
import glob,os,re,sys,zipfile
from html import escape,unescape
import openpyxl
from openpyxl.styles import Font,PatternFill

DARK,BAND='FF4472C4','FFD9E2F3'
HEAD={'4472C4','285769','28536A','27465B'}; BANDS={'D9E2F3','D9E1F2','F0F5F7','EFF5F6','EDF3F5'}
BLOCK=('S30','S33','Table S25')  # sheets with several panels
SHEET={'S9 - Source contributions':'S9a - Source contributions','S18 - IMGVR annotation':'S18a - IMGVR annotation','S32 - Logan runs':'S32a - Logan runs','Table S25':'S25 - Reference database'}
TITLE={'26b':'Terminal substitutions observed with AMBER','26c':'Library-specific damage models from AMBER','26d':'Substitution profiles observed with AMBER',
 '26e':'AMBER counts at the first position by contig and library','26f':'metaDMG sensitivity analysis by genome','26g':'metaDMG sensitivity analysis by contig'}
TEXT={'Genomes and DNA damage in Figure 7':'Genomes and DNA damage in Fig. 7',
 'damage estimates for the re-extract':'damage estimates for the re-extracted samples','from the Woodcroft et al. 2018':'from Woodcroft et al. (2018)'}
NOTE={'First is position 1. Inner pools positions 11–15. ':'','fractions in 26b':'fractions in Supplementary Table 26b','profiles in 26c':'profiles in Supplementary Table 26c','reference from 26b':'reference from Supplementary Table 26b',
 'CT and GA denote 5′ C→T and 3′ G→A. ':'','Significance is Dmax / damage_std. A_std is posterior amplitude SD.':'Significance is Dmax divided by its standard deviation (std. dev.). Amplitude std. dev. is the posterior standard deviation of the amplitude.'}
H={'tip':'Tip','genome':'Genome','length':'Length (bp)','unmasked':'Unmasked bases','sha256':'SHA-256','region':'Region','contigs':'Contigs','completeness':'Completeness (%)',
 'contamination':'Contamination (%)','source':'Source','library':'Library','end':'End','rank':'Rank','events':'Events','eligible':'Eligible bases','contig':'Contig','bp':'Length (bp)',
 'ct_events':'5′ C→T events','ct_eligible':'5′ C→T eligible bases','ga_events':'3′ G→A events','ga_eligible':'3′ G→A eligible bases','scope':'Scope','ends':'Ends','records':'Records',
 'damage_std':'Dmax std. dev.','significance':'Significance','A_std':'Amplitude std. dev.','above_threshold':'Above threshold','genes':'Genes','interpretation':'Interpretation','classification':'Classification',
 'first_fraction':'First position, fraction','inner_fraction':'Positions 11–15, fraction'}
for a,b in(('first','First position'),('inner','Positions 11–15')):
  for c,d in(('5p','5′'),('3p','3′'),('both','both ends')):
    for e,f in(('events','events'),('eligible','eligible bases')): H[f'{a}_{c}_{e}']=f'{b}, {d} {f}'
for c,d in(('5p','5′'),('3p','3′')):
  H.update({f'amplitude_{c}':f'{d} amplitude',f'amplitude_{c}_ci_lower':f'{d} amplitude, lower limit',f'amplitude_{c}_ci_upper':f'{d} amplitude, upper limit',f'lambda_{c}':f'{d} lambda',f'baseline_{c}':f'{d} baseline'})

def full(t):  # "Supplementary Table 9a" and "Table 9a" -> "Table S9a"
  t=re.sub(r'(?:Supplementary )?\b(Tables?) S?(\d+[a-z]?)( and | to |–)S?(\d+[a-z]?)',r'\1 S\2\3S\4',t)
  return re.sub(r'(?:Supplementary )?\b(Tables?) (?=\d)',r'\1 S',t)
def number(sheet):
  m=re.match(r'(?:Table )?S?(\d+[a-z]?)\b',sheet); return m[1]
def newsheet(n):
  if n in SHEET: return SHEET[n]
  m=re.match(r'(26[a-g]) (.*)',n); return f'S{m[1]} - {m[2]}' if m else n
# Titles of the April 2026 submission, kept word for word where the table still shows the same thing
SUBMITTED={'6':'Taxonomic profiling and damage estimates for the re-extracted samples','8':'Metadata for the sources used for the metaSourceTracker analysis',
 '9':'Source proportion in the sinks of our study','11':'Composition and damage estimates for the MAGs recruited in this study from the Woodcroft et al. 2018',
 '18':'IMGVR annotation of the viral references','20':'Benchmark of several Bowtie2 search parameters.'}
def title(sheet,t):
  if SUBMITTED.get(number(sheet)): return f'Table S{number(newsheet(sheet))}. {SUBMITTED[number(sheet)]}'
  if TITLE.get(number(sheet)): t=TITLE[number(sheet)]
  else: t=re.sub(r'^(Supplementary )?Table S?\d+[a-z]?\s*[.|]\s*','',t).rstrip('.')
  for a,b in TEXT.items(): t=t.replace(a,b)
  return f'Table S{number(newsheet(sheet))}. {t}'
rgb=lambda x:(re.search(r'<fgColor rgb="..([0-9A-F]{6})"',x) or [0,''])[1]

def styles(s):
  """Append new styles; the existing ones stay for the sheets already in the submission format.
  Returns the XML and the indexes: header, title, note, plain[i], band[i], panel[i]"""
  get=lambda t:re.search(rf'<{t}[ >].*?</{t}>',s,re.S)[0]
  fonts=re.findall(r'<font>.*?</font>',get('fonts'),re.S); fills=re.findall(r'<fill>.*?</fill>',get('fills'),re.S)
  xf=re.findall(r'<xf [^>]*/>|<xf [^>]*[^/]>.*?</xf>',re.search(r'<cellXfs[^>]*>(.*?)</cellXfs>',s,re.S)[1],re.S)
  borders=re.findall(r'<border>.*?</border>',get('borders'),re.S)
  F=lambda b,c:f'<font>{"<b/>" if b else ""}<sz val="11"/><color rgb="{c}"/><name val="Calibri"/><family val="2"/></font>'
  G=lambda c:f'<fill><patternFill patternType="solid"><fgColor rgb="{c}"/><bgColor rgb="{c}"/></patternFill></fill>'
  nf,ng,nb=len(fonts),len(fills),len(borders)
  isw=lambda i:'<b' in fonts[i] and 'FFFFFF"' in fonts[i]
  sec=lambda i:bool(re.search(r'<b(?: val="1")?/>',fonts[i])) and 'sz val="11"' in fonts[i] and not isw(i)
  F2=fonts+[F(0,'FF000000'),F(1,'FFFFFFFF'),F(1,'FF000000')]; G2=fills+[G(DARK),G(BAND)]; B2=borders+['<border><left/><right/><top/><bottom/><diagonal/></border>']
  X=list(xf)
  def add(num,f,g,al=''):
    X.append(f'<xf numFmtId="{num}" fontId="{f}" fillId="{g}" borderId="{nb}" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyAlignment="1">'+(f'<alignment {al}/>' if al else '')+'</xf>'); return len(X)-1
  ix={'head':add(0,nf+1,ng),'title':add(0,nf,0),'note':add(0,nf,0,'vertical="top" wrapText="1"'),'plain':[],'band':[],'panel':[]}
  for x in xf:
    num,f,g=(int(re.search(rf'{k}="(\d+)"',x)[1]) for k in('numFmtId','fontId','fillId')); c=rgb(fills[g])
    ix['plain'].append(add(num,nf,0)); ix['band'].append(add(num,nf,ng+1))
    ix['panel'].append(add(num,nf+1,ng,'horizontal="center" vertical="center" wrapText="1"') if isw(f) else add(num,nf+2 if sec(f) else nf,ng+1 if c in BANDS else 0))
  for t,v in(('fonts',F2),('fills',G2),('borders',B2),('cellXfs',X)):
    s=re.sub(rf'<{t}[ >].*?</{t}>',lambda m:f'<{t} count="{len(v)}">'+''.join(v)+f'</{t}>',s,count=1,flags=re.S)
  return s,ix

def col(n):
  r=''
  while n: n,x=divmod(n-1,26); r=chr(65+x)+r
  return r
CELL=re.compile(r'<c r="([A-Z]+)(\d+)"([^>]*?)(?:/>|>(.*?)</c>)',re.S)
num=lambda c:sum((ord(q)-64)*26**k for k,q in enumerate(reversed(c)))
def sheet(x,name,ss,ix,old):
  """x: sheet XML; ss: shared strings; ix: style indexes; old: sheet already in the submission format"""
  def text(a,b):
    if not b: return None
    if 't="s"' in a: return ss[int(re.search(r'<v>(\d+)</v>',b)[1])]
    return unescape(''.join(re.findall(r'<t[^>]*>(.*?)</t>',b,re.S))) if '<t' in b else None
  inline=lambda c,r,s,t:f'<c r="{c}{r}"'+(f' s="{s}"' if s!='' else '')+f' t="inlineStr"><is><t xml:space="preserve">{escape(t,quote=False)}</t></is></c>'
  info={}
  if old:
    m=re.search(r'<c r="A1".*?</c>',x,re.S); q=CELL.match(m[0]); st=re.search(r' s="(\d+)"',q[3]); info['title']=title(name,text(q[3],q[4]))
    if re.match(r'S1[78] ',name): x=re.sub(r'<autoFilter.*?(?:/>|</autoFilter>)','',x,flags=re.S)  # no filter in the submission
    return x[:m.start()]+inline('A',1,st[1] if st else '',info['title'])+x[m.end():],info
  i=x.index('<sheetData>'); j=x.index('</sheetData>'); pre,body,post=x[:i],x[i+11:j],x[j:]
  panel=name.startswith(BLOCK); W={}
  for c in re.findall(r'<col [^>]*>',pre):
    g=lambda k:re.search(rf' {k}="([^"]*)"',c)
    for k in range(int(g('min')[1]),int(g('max')[1])+1): W[k]=float(g('width')[1])
  rows=[]; cols=0; L={}
  for m in re.finditer(r'<row r="(\d+)"([^>]*?)(?:/>|>(.*?)</row>)',body,re.S):
    cells=[(c,a,b) for c,_,a,b in CELL.findall(m[3] or '')]; rows.append((int(m[1]),m[2],cells))
    if int(m[1])==3 and not panel: cols=max(num(c) for c,a,b in cells if b)
  out=[]
  for r,at,cells in rows:
    h=re.search(r' ht="([\d.]+)"',at); h=float(h[1]) if h else 0; d={num(c):(a,b) for c,a,b in cells}; o=[]
    if r==1: info['title']=title(name,text(*d[1])); o=[inline('A',1,ix['title'],info['title'])]; h=0
    elif r==2:
      t=text(*d[1]) if 1 in d else None
      if t:
        for p,q in NOTE.items(): t=t.replace(p,q)
        info['note']=t=full(t); o=[inline('A',2,ix['note'],t)]
      h=-1
    else:
      for k in (range(1,cols+1) if cols else sorted(d)):
        a,b=d.get(k,('','')); st=re.search(r' s="(\d+)"',a); st=int(st[1]) if st else 0; c=col(k); t=text(a,b)
        if r==3 and cols: t=H.get(t,t) if name.startswith('26') else t; o.append(inline(c,3,ix['head'],t)); L[k]=max(L.get(k,0),len(t)*1.1+3); continue
        if name.startswith('26') and t and re.fullmatch(r'\d+\.0',t): a,b,t=' t="n"',f'<v>{t[:-2]}</v>',None  # counts stored as text
        s=ix['panel'][st] if panel else ix['band' if r%2==0 else 'plain'][st]
        a=re.sub(r' s="\d+"','',a); o.append(f'<c r="{c}{r}" s="{s}"{a}>{b}</c>' if b else f'<c r="{c}{r}" s="{s}"/>')
        if b and not panel: v=re.search(r'<v>(.*?)</v>',b); L[k]=max(L.get(k,0),len(t) if t is not None else min(len(v[1]),12))
      if not(panel and h>=30): h=0
    out.append([r,h,''.join(o)])
  if not panel: W={k:min(max(l+1.5,9),170) for k,l in L.items()}
  m=re.search(r'<mergeCell ref="A2:([A-Z]+)2"',post); n=num(m[1]) if m else 0
  if n and not panel and sum(W[k] for k in range(1,n+1))>150:  # keep the note readable on one screen
    k=1
    while k<n and sum(W[q] for q in range(1,k+1))<100: k+=1
    post=post.replace(m[0],f'<mergeCell ref="A2:{col(k)}2"'); n=k
  for q in out:
    if q[1]==-1: q[1]=15*(-(-len(info['note'])//int(sum(W.get(k,9) for k in range(1,n+1))*1.0))+1) if info.get('note') else 0
  body=''.join(f'<row r="{r}"'+(f' ht="{h:g}" customHeight="1"' if h else '')+f'>{o}</row>' for r,h,o in out)
  if cols:
    last=max(r for r,_,_ in rows)
    if '<autoFilter' not in post: post=post.replace('</sheetData>',f'</sheetData><autoFilter ref="A3:{col(cols)}{last}"/>',1)
    view='<pane ySplit="3" topLeftCell="A4" activePane="bottomLeft" state="frozen"/><selection pane="bottomLeft" activeCell="A4" sqref="A4"/>'
  else: view=''
  tab=' tabSelected="1"' if 'tabSelected="1"' in pre else ''
  pre=re.sub(r'<sheetViews>.*?</sheetViews>',f'<sheetViews><sheetView{tab} workbookViewId="0">{view}</sheetView></sheetViews>',pre,flags=re.S)
  pre=re.sub(r'<cols>.*?</cols>','',pre,flags=re.S)+'<cols>'+''.join(f'<col min="{k}" max="{k}" width="{W[k]:g}" customWidth="1"/>' for k in sorted(W))+'</cols>'
  return pre+'<sheetData>'+body+post,info

def table25(p,q):  # note to row 2; the main loop does the title
  w=openpyxl.load_workbook(p); s=w.active; F=lambda **k:Font(name='Calibri',size=11,**k)
  note=s['A18'].value; assert note.startswith('Before dereplication'); s['A18']=None; s['A2']=note; s.merge_cells('A2:D2')
  for r in range(3,17):
    n=4 if r<9 else 2
    if r==9: continue
    for c in s[r][:n]:
      hd=r in(3,10); c.font=F(bold=hd,color='FFFFFFFF' if hd else 'FF000000'); c.number_format='General'
      c.fill=PatternFill('solid',fgColor=DARK if hd else BAND) if hd or (r-(3 if r<9 else 10))%2 else PatternFill()
  w.save(q)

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
  raw=z.read('xl/styles.xml').decode(); st,base=styles(raw); old='4472C4' in raw and not src.endswith('.tmp')
  with zipfile.ZipFile(q,'w',zipfile.ZIP_DEFLATED) as o:
    for n in z.namelist():
      b=z.read(n)
      if n=='xl/styles.xml': b=st.encode()
      elif n in names:
        x,i=sheet(b.decode(),names[n],ss,base,old and not re.match(r'S(9b|18b|19)\b',names[n])); b=x.encode(); print(newsheet(names[n]),'|',i.get('title')); 
      elif n=='xl/workbook.xml':
        for a in names.values(): wb=wb.replace(f'name="{escape(a)}"',f'name="{escape(newsheet(a))}"').replace(f"'{a}'!",f"'{newsheet(a)}'!")
        wb=re.sub(r'<definedName name="_xlnm\._FilterDatabase"[^>]*>\'S1(?:7|8a) - [^<]*</definedName>','',wb)
        b=wb.encode()
      b=b.replace(b'collected on 0.2&#65533;m filters',b'collected on 0.2&#181;m filters')  # broken character in Table S8
      b=b.replace(b'Borrell2022',b'Borrel2022')  # Tables S13 and S14 misspelled the class named in Table S12
      o.writestr(n,b)
  if src!=p: os.remove(src)

if __name__=='__main__':
  os.makedirs(sys.argv[2],exist_ok=True)
  for p in sorted(glob.glob(sys.argv[1]+'/*.xlsx')):
    if not os.path.basename(p).startswith('~'): run(p,os.path.join(sys.argv[2],os.path.basename(p)))
