"""Make Supplementary Table 33 from the archived match-length results.

Usage: python3 table33.py match_length.tsv targets.tsv gtdb.tsv sup_table_33.xlsx
match_length.tsv: distinct read pairs per run, complex and minimum length (run/summarize2.py).
targets.tsv: the bin_32 Mtr and Mcr gene sequences (run/targets.py).
gtdb.tsv: longest exact match per gene in each GTDB r226 archaeal species
representative with any match of at least 31 nt (run/gtdb.py).
"""
import re, sys
import openpyxl
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.utils import get_column_letter as L
ml, targets, gtdb, out = sys.argv[1:5]
D={}
for l in list(open(ml))[1:]:
  p=l.split('\t'); D[p[0],p[3],int(p[4])]=(int(p[5]),int(p[2]),int(p[7]))
T=[31,41,51,75,100,125]
# Sequences searched: positions in the genes that start an uninterrupted A/C/G/T run of length t.
S=dict(l.split() for l in open(targets))
N={f:[sum(max(0,len(x)-t+1) for g,s in S.items() if g.startswith(f) for x in re.findall('[ACGT]+',s)) for t in T] for f in ('Mtr','Mcr')}
assert N=={'Mtr':[2637,2173,1814,1219,816,536],'Mcr':[2699,2274,1937,1389,993,671]}
# Other genera: GTDB genera other than Bog-38 (Methanoflorens) with a match of at least t nt.
best={}
for l in open(gtdb):
  a,tax,hits=l.rstrip('\n').split('\t'); genus=tax.split(';')[5]
  for h in hits.split(','):
    g,k=h.split(':'); best.setdefault(genus,{}); best[genus][g]=max(best[genus].get(g,0),int(k))
assert 'g__Bog-38' in best
other={(f,t):sum(1 for ge,d in best.items() if ge!='g__Bog-38' and any(g.startswith(f) and k>=t for g,k in d.items())) for f in ('Mtr','Mcr') for t in T}
R=[('SRR12756242','Wet sedge, 4 h'),('SRR12756239','Wet sedge, 24 h'),('SRR12756236','Tussock, 4 h'),('SRR12756237','Tussock, 4 h'),('SRR12756234','Tussock, 24 h')]
w=openpyxl.Workbook(); s=w.active; s.title='S33 - Match length'; s.sheet_view.showGridLines=False
F=lambda b=False,z=10,c=None: Font(name='Arial',size=z,bold=b,color=c)
A=lambda h='right': Alignment(horizontal=h,vertical='center',wrap_text=True)
s.merge_cells('A1:H1'); s['A1']='Supplementary Table 33 | Exact RNA matches to the bin_32 Mtr and Mcr genes at different minimum lengths'; s['A1'].font=F(True,12); s.row_dimensions[1].height=37
s.merge_cells('A2:H2'); s['A2']='Distinct read pairs from the five Toolik metatranscriptomes with an exact match of at least the given length to bin_32. A pair is counted once if either mate matches, and identical pairs within a library are collapsed. Reads are 151 nucleotides long. Sequences searched is the number of positions in the bin_32 genes with an uninterrupted sequence of that length. We used 51 nucleotides in the main text. Other genera are archaeal genera other than Bog-38, the GTDB genus of Methanoflorens, with an exact match in at least one species representative. Mtr has eight genes and Mcr has five (mcrB, mcrD, mcrC, mcrG and mcrA).'
s['A2'].font=F(); s['A2'].alignment=Alignment(wrap_text=True,vertical='top'); s.row_dimensions[2].height=100
r=4
for name,k in(('Distinct matching read pairs',0),('Distinct matching read pairs per million read pairs',1),('Genes with at least one match',2)):
  s.merge_cells(start_row=r,end_row=r,start_column=1,end_column=8); s.cell(r,1,name).font=F(True,11); s.row_dimensions[r].height=25; r+=1
  for c,h in enumerate(['Genes','Minimum length (nt)','Sequences searched']+[f'{b}\n{a}' for a,b in R],1):
    x=s.cell(r,c,h); x.font=F(True,10,'FFFFFF'); x.fill=PatternFill('solid',fgColor='27465B'); x.alignment=A('center')
  s.row_dimensions[r].height=34; r+=1
  for g in('Mtr','Mcr'):
    for i,t in enumerate(T):
      v=[g,t,N[g][i]]+[(n,n*1e6/tot,ge)[k] for n,tot,ge in (D[a,g,t] for a,_ in R)]
      for c,q in enumerate(v,1):
        x=s.cell(r,c,q); x.font=F(c==1); x.alignment=A('left' if c==1 else 'right')
        x.number_format='0.00' if k==1 and c>3 else '#,##0'
        if i%2==0: x.fill=PatternFill('solid',fgColor='EDF3F5')
      s.row_dimensions[r].height=18; r+=1
  r+=1
s.merge_cells(start_row=r,end_row=r,start_column=1,end_column=8); s.cell(r,1,'Exact matches in other archaeal genera (GTDB r226 species representatives)').font=F(True,11); s.row_dimensions[r].height=25; r+=1
for c,h in enumerate(['Genes','Minimum length (nt)','Sequences searched','Other genera with a match'],1):
  x=s.cell(r,c,h); x.font=F(True,10,'FFFFFF'); x.fill=PatternFill('solid',fgColor='27465B'); x.alignment=A('center')
s.row_dimensions[r].height=34; r+=1
for g in('Mtr','Mcr'):
  for i,t in enumerate(T):
    for c,q in enumerate([g,t,N[g][i],other[g,t]],1):
      x=s.cell(r,c,q); x.font=F(c==1); x.alignment=A('left' if c==1 else 'right'); x.number_format='#,##0'
      if i%2==0: x.fill=PatternFill('solid',fgColor='EDF3F5')
    s.row_dimensions[r].height=18; r+=1
for c,z in enumerate([10,14,14,17,17,17,17,17],1): s.column_dimensions[L(c)].width=z
s.page_setup.orientation='landscape'; s.page_setup.fitToWidth=1; s.page_setup.fitToHeight=0; s.sheet_properties.pageSetUpPr=openpyxl.worksheet.properties.PageSetupProperties(fitToPage=True)
w.save(out)
for g in N:
  for t in T:
    q=[D[a,g,t][0]*1e6/D[a,g,t][1] for a,_ in R]; print(g,t,[D[a,g,t][0] for a,_ in R],[D[a,g,t][2] for a,_ in R],'min ratio %.1f'%(min(q[:2])/max(q[2:])))
