import csv,json
T=[31,41,51,75,100,125]; old=json.load(open('../mcr-20261222/RNA/summary.json'))
rn={r['run']:r for r in csv.DictReader(open('../functional-bridge/RNA_summary.tsv'),delimiter='\t') if r['family']=='Mtr'}
S=dict(l.split() for l in open('targets.tsv')); BD={'McrB':S['McrBD'][:1320],'McrD':S['McrBD'][1356:]}
rc=lambda x:x[::-1].translate(str.maketrans('ACGTN','TGCAN'))
def sub(t,seq): return {seq[i:i+t] for i in range(len(seq)-t+1) if 'N' not in seq[i:i+t]}
W={(g,t):sub(t,s) for g,s in BD.items() for t in T}; out=[]; bad=0
for r in csv.DictReader(open('../functional-bridge/RNA/cases.tsv'),delimiter='\t'):
  D={}
  for l in open(r['run']+'.tsv'):
    i,s,h=l.rstrip('\n').split('\t'); d=D.setdefault(s,{})
    for x in h.split(','): g,k=x.split(':'); d[g]=max(d.get(g,0),int(k))
  for s,d in D.items():
    if 'McrBD' in d:
      m=len(s)//2; q=[s[:m],s[m:]]; q+=list(map(rc,q))
      for g in BD: d[g]=max([t for t in T if t<=d['McrBD'] and any(x[i:i+t] in W[g,t] for x in q for i in range(len(x)-t+1))],default=0)
  for fam in('Mtr','Mcr'):
    for t in T:
      G=[{g for g,k in d.items() if g[:3]==fam and k>=t} for d in D.values()]
      m=sum(map(bool,G)); genes={'McrA' if g.startswith('McrA') else g for x in G for g in x}-{'McrBD'}
      out.append([r['run'],r['library'],r['spots'],fam,t,m,round(m*1e6/int(r['spots']),3),len(genes),' '.join(sorted(genes))])
      o=old[r['run']]; e={51:o['p51'].get(fam),100:o['p100'].get(fam)}.get(t)
      if t==75 and fam=='Mtr': e=int(rn[r['run']]['min75_pairs'])
      if e is not None: bad+=m!=e; print('CHECK',r['run'],fam,t,m,e,'OK' if m==e else 'DIFF')
      if t==51:
        for g in BD if fam=='Mcr' else (): 
          n=sum(g in x for x in G); bad+=n!=o['p51'].get(g,0); print('CHECK',g,n,o['p51'].get(g,0))
print('differences',bad)
with open('match_length.tsv','w') as f:
  print('run library read_pairs complex min_length distinct_pairs per_million genes gene_list'.replace(' ','\t'),file=f)
  for x in out: print(*x,sep='\t',file=f); print(*x)
