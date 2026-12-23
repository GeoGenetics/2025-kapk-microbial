import csv,numpy as np
csv.field_size_limit(10**9); w='../hyphy/editorial/source/'; rd=lambda f:list(csv.DictReader(open(f),delimiter='\t'))
g=[x for x in rd(w+'graph21/members.tsv') if x['tip']=='bin_32']; p=rd(w+'analysis/proteins.tsv'); q=np.load(w+'analysis/arrays.npz')
want={'k141_46555_5':'McrA_N','k141_44914_1':'McrA_C','k141_46555_4':'McrG','k141_46555_3':'McrC','k141_46555_2':'McrBD'}
want.update({x['name']:x['symbol'] for x in p if x['process']=='Mtr'}); assert len(want)==13
name=[x['name'] for x in g]; comp=str.maketrans('ACGTN','TGCAN')
with open('targets.tsv','w') as f:
  for gene,key in want.items():
    b=name.index(gene); ix=q['ix'][np.where(q['protein']==b)[0]].ravel(); st=int(g[b]['strand']); assert np.all(np.diff(ix)==st)
    s=q['base'][ix].tobytes().decode(); s=s if st==1 else s.translate(comp); print(key,s,sep='\t',file=f); print(key,len(s),sum(c not in 'ACGT' for c in s),s[:12])
