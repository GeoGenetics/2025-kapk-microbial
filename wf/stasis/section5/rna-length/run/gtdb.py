# Longest exact match (>=31 nt) of each bin_32 Mtr/Mcr gene in every GTDB r226 archaeal species representative
import gzip,subprocess,os
from concurrent.futures import ThreadPoolExecutor
import os
D=os.environ['GTDBTK_DATA_PATH'].rstrip('/')+'/'  # GTDB-Tk 2.6.1 reference data, release 226
tax=dict(l.rstrip('\n').split('\t') for l in open(D+'taxonomy/ar53_taxonomy_r226_reps.tsv'))
def path(a):
  a=a[3:] if a[:3] in('GB_','RS_') else a;p,n=a.split('_');n0=n.split('.')[0]
  return f'{D}skani/database/{p}/{n0[:3]}/{n0[3:6]}/{n0[6:9]}/{a}_genomic.fna.gz'
def run(a):
  f=path(a)
  if not os.path.exists(f): return a,None
  s=[b''.join(z.split(b'\n')[1:]).upper() for z in gzip.open(f).read().split(b'>') if z]
  r=subprocess.run(['./scan','targets.tsv',str(len(s))],input=b''.join(b'%d, 0\t%s\n'%(len(x),x) for x in s),stdout=subprocess.PIPE,stderr=subprocess.PIPE)
  assert r.returncode==0,(a,r.returncode,r.stderr); b={}
  for l in r.stdout.splitlines():
    for h in l.rsplit(b'\t',1)[1].decode().split(','): g,k=h.split(':'); b[g]=max(b.get(g,0),int(k))
  return a,b
miss=0
with ThreadPoolExecutor(12) as ex,open('gtdb.tsv','w') as o:
  for a,b in ex.map(run,tax):
    if b is None: miss+=1
    elif b: print(a,tax[a],','.join(f'{g}:{k}' for g,k in sorted(b.items())),sep='\t',file=o)
print('genomes',len(tax),'missing',miss)
