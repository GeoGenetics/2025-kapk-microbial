import csv,json
T=[31,41,51,75,100,125]; old=json.load(open('../mcr-20261222/RNA/summary.json')); out=[]
for r in csv.DictReader(open('../functional-bridge/RNA/cases.tsv'),delimiter='\t'):
  D={}
  for l in open(r['run']+'.tsv'):
    i,s,h=l.rstrip('\n').split('\t'); d=D.setdefault(s,{})
    for x in h.split(','): g,k=x.split(':'); d[g]=max(d.get(g,0),int(k))
  for fam in('Mtr','Mcr'):
    for t in T:
      G=[{g for g,k in d.items() if g[:3]==fam and k>=t} for d in D.values()]
      m=sum(map(bool,G)); genes={'McrA' if g.startswith('McrA') else g for x in G for g in x}
      out.append([r['run'],r['library'],r['spots'],fam,t,m,round(m*1e6/int(r['spots']),3),len(genes),' '.join(sorted(genes))])
      o=old[r['run']]; e={51:o['p51'].get(fam),100:o['p100'].get(fam)}.get(t)
      if e is not None: print('CHECK',r['run'],fam,t,m,e,'OK' if m==e else 'DIFF')
with open('match_length.tsv','w') as f:
  print('run library read_pairs complex min_length distinct_pairs per_million genes gene_list'.replace(' ','\t'),file=f)
  for x in out: print(*x,sep='\t',file=f); print(*x[1:8])
