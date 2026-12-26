"""Reconcile Tables 26, 27 and 32 with archived counts and sample metadata."""
from workbooks import *
b=load(26)
for s in (b.worksheets[1],b.worksheets[3]):
 note(s,('First is position 1. Inner pools positions 11–15. ' if '26b' in s.title else 'Ranks count inwards from the two physical ends. ')+
      'AMBER used independent interior calibration to identify eligible reference C and G bases. The pool combines S13, S16 and S17 once. For native bin_93, 877 of 2,725 eligible outer bases differed. Table 27 and Supplementary Fig. 1B use a separate reference inferred from deduplicated pairs. The two counts overlap and must not be added.',100)
cal=list(b.worksheets[1].values)[-1]
assert (cal[1],cal[6],cal[7],cal[12],cal[13])==('pool',877,2725,397,10135)
save(b,26)
b=load(27);s=b.worksheets[0]
note(s,'C→T and G→A mismatches at the two outer ends and positions 11–15. For 119_50, AMBER used independent interior calibration. For pooled S13, S16 and S17, the comparison used deduplicated pairs and bases supported by at least three fragments with ≥80% agreement at Q30 or higher (Supplementary Fig. 1B). Table 26b uses different eligibility criteria. Asterisks mark partial predictions. MtrB in bin_93 was identified only by alignment. The last row is a subset of the Mtr contig, with overlapping coding intervals counted once.',117)
s['E3']='Outer ends'
assert s['C5'].value=='k141_25987' and s['C22'].value=='Genome'
obs=tsv(S/'gene-contig-damage/summary.tsv')
pairs=[q for q in obs if q['bin']=='bin_93' and q['scope']=='all' and q['library']=='pool']
assert {(q['method'],q['events'],q['eligible']) for q in pairs if q['method'] in ('amber_interior','internal')}=={('amber_interior','877','2725'),('internal','3875','11886')}
u,=[r for r in tsv(S/'gene-contig-damage/gene_intervals.tsv') if (r['bin'],r['library'],r['gene'])==('bin_32','119_50','Mtr_CDS_union')]
def rate(n,k):return f'{int(n):,}/{int(k):,} ({int(n)/int(k):.1%})'
s.append(['bin_32','119_50','k141_25987','Eight Mtr coding intervals only',rate(u['mismatches'],u['eligible']),rate(u['inner_events'],u['inner_n'])])
for c in s[24]:c._style=copy(s.cell(5,c.column)._style)
s.row_dimensions[24].height=48
assert s['E24'].value=='4,349/12,705 (34.2%)' and s['F24'].value=='1,106/45,044 (2.5%)'
s28=b.worksheets[1];mags={r[4]:r[0] for r in list(s28.values)[3:] if r[4]}
assert len(mags)==19
save(b,27)
# Reconcile deposited run IDs and forestall equivalence claims for contextual exclusions.
b=load(32);s=b.active
s['A1']='Supplementary Table 32a | Logan runs matching at least half of the queried bin_32 31-mers'
note(s,'MetaGraph identified 178 runs with at least half of the 1,775,822 queried 31-mers. This fraction measures k-mer detection, not genome coverage. The map shows 115 georeferenced runs from other samples. Table 32b lists exclusions. Tables 32c and 32d describe the separate regional query and contig alignments. Blank fields denote unavailable metadata.',58)
s['F3']='Fraction of queried 31-mers';s.row_dimensions[3].height=48;s.column_dimensions['F'].width=24;s.column_dimensions['D'].width=29
sources={}
for accession,tip in [('GCA_054338395.1','TP1'),('GCA_054338475.1','TP2')]:
 j=json.loads((E/(accession+'.json')).read_text())['reports'][0]
 a=j['assembly_info']['biosample'];assert mags[a['accession']]==tip
 run,=[x['value'] for x in a['attributes'] if x['name']=='derived_from']
 sources[run]=(tip,a['accession'])
ena={r['run_accession']:r for r in tsv(E/'SAMN50644820.tsv')}
bog={k:tsv(E/(k+'.tsv'))[0] for k in ['SRR201766','SRR201768']}
assert 'Bog Site B3' in (E/'SAMN05518410.xml').read_text()
def classify(run,bs,prj):
 if prj=='PRJEB55522':return ('Kap København',None,None,'Study material')
 if bs in mags:return ('Matching BioSample',mags[bs],bs,'Same BioSample as the MAG in Table 28')
 if bs=='SAMN50644820':
  assert ena[run]['study_accession']==prj=='PRJNA1306690'
  if run in sources:return ('Documented source run',*sources[run],'NCBI assembly BioSample lists this run as derived_from')
  return ('Shared project and BioSample','TP1, TP2','SAMN51880239, SAMN51880236','Same project and run BioSample as the two source runs. No direct assignment to a MAG.')
 if run in bog:
  assert bog[run]['sample_accession']==bs and bog[run]['secondary_study_accession']=='SRP006718' and 'Bog site B3' in bog[run]['experiment_title']
  return ('Shared site designation','A06','SAMN05518410','Both records name Bog site B3. A shared physical sample has not been established.')
 return ('Other sample',None,None,None)
a=[];other=set();mapped=[]
for i,row in enumerate(list(s.values)[3:],4):
 run,bs,prj,grp,n,p,loc,lat,lon,study,flag=row
 kind,mag,mb,reason=classify(run,bs,prj)
 assert abs(n/1775822-p)<.000051
 if kind=='Other sample':
  assert grp==kind;other.add(bs)
  if flag=='Yes':mapped.append((bs,lat,lon))
 else:
  assert flag=='No' and grp==('Kap København' if kind=='Kap København' else 'Sample of a modern MAG')
  if mag:s.cell(i,4,'Modern panel exclusion')
  a.append([run,bs,prj or bog[run]['secondary_study_accession'],kind,mag,mb,reason])
assert len(other)==109 and len(mapped)==115 and len(set(k[0] for k in mapped))==101
assert len({(round(r[1],1),round(r[2],1)) for r in mapped})==36
assert Counter(r[3] for r in a)==Counter({'Kap København':18,'Matching BioSample':23,'Documented source run':2,'Shared project and BioSample':10,'Shared site designation':2})
header=['Run','Run BioSample','Project or study','Exclusion basis','Related MAG','MAG BioSample','Evidence']
tab(b,'S32b - Exclusions','Table S32b. Runs omitted from the Logan comparison in Fig. 7B','The 37 exclusions associated with the modern panel comprise 23 BioSample matches, two source runs, ten additional runs from the same project and run BioSample, and two runs labelled Bog site B3. The last two groups are precautionary exclusions. A shared site designation does not establish a common sample. The study identifier SRP006718 is given where ENA lists no BioProject.',header,[18,20,20,30,15,25,48],a,height=52)
regional=tsv(S/'hyphy/editorial/source/provenance/catalogue/Logan.tsv')
hits=[];aln=[]
from collections import defaultdict
pafs=REV/'logan-paf'
length,=[r[2] for r in list(load(26).worksheets[0].values)[3:] if r[0]=='bin_32']
assert length==1807306
def span(run):
 intervals=defaultdict(list);contigs=set()
 for line in (pafs/(run+'.32.paf')).read_text().splitlines():
  q=line.split('\t')
  if int(q[10])>=500 and 100*int(q[9])>=95*int(q[10]):
   intervals[q[5]].append((int(q[7]),int(q[8])));contigs.add(q[0])
 total=0
 for a in intervals.values():
  right=0
  for lo,hi in sorted(a):
   total+=max(0,hi-max(lo,right));right=max(right,hi)
 return len(contigs),total
for r in regional:
 run=r['run'];bs=r['BioSample'];prj=r['project'];kind,mag,mb,why=classify(run,bs,prj)
 used=bool(r['span32']); include=used and kind=='Other sample'
 hits.append([run,bs,prj if prj!='NA' else None,kind,mag,'Yes' if used else 'No','Yes' if include else 'No'])
 if used:
  assert kind=='Other sample' or mag=='CH1'
  nc,bp=span(run)
  assert (nc,bp)==(int(r['contigs32']),int(r['span32'])),(run,nc,bp,r['contigs32'],r['span32'])
  assert round(100*bp/length,3)==float(r['span_pct32'])
  aln.append([run,bs,prj,int(r['contigs32']),int(r['span32']),bp/length,'Yes' if include else 'No',r['input_sha256']])
assert len({r[0] for r in hits})==len(hits)==258
assert sum(r[3]=='Other sample' for r in hits)==195 and sum(r[3]=='Kap København' for r in hits)==22
assert len(aln)==28 and sum(r[6]=='Yes' for r in aln)==25 and max(r[4] for r in aln if r[6]=='Yes')==1221096
tab(b,'S32c - Regional search','Table S32c. Separate search with a 2,421-bp segment of bin_32','The query comprised bases 8,679–11,099 of k141_64947, inclusive. The 258 runs matched at least half of the queried 31-mers. Exclusion criteria follow Table 32b. An alignment was available for 28 runs, three of which share the BioSample of CH1. An unaligned run is untested, not a negative result.', ['Run','Run BioSample','BioProject','Classification','Related MAG','Alignment available','Included in the 25 runs'],[18,20,19,32,17,18,18],hits)
tab(b,'S32d - Alignment spans','Table S32d. Contig alignments to bin_32 for the regional search','For each run, the span is the union of bin_32 intervals aligned by minimap2 (asm5) over at least 500 bp with at least 95% matches. Overlaps count once. Percentages use all 1,807,306 bp of bin_32. These 28 runs are a subset of Table 32c. The three excluded records share the BioSample of CH1.', ['Run','Run BioSample','BioProject','Aligned query contigs','Union span (bp)','Span of bin_32','Included in the 25 runs','Input SHA-256'],[18,20,18,12,16,17,17,46],aln,[6],'0.000%',48)
save(b,32)
print('S26, S27 and S32',len(a),len(other),len(mapped),len(hits),len(aln))
