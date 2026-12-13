"""Assemble the paired transcript panel, keeping only genes matched across both transcript axes."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib,json
p=Path(__file__).resolve().parent
a=p.parent/'sensitivity/inputs'
cache=p/'rebuild'
f=cache/'harmonized'
def read(q):return pd.read_table(q)
e=read(p/'forebrain_sources.tsv')
t=read(p/'telencephalon_fastq_sources.tsv')
r=read(a/'rna_samples.tsv')
axis=read(a/'transcript_axis.tsv.gz').sort_values(['gene_id','transcript_id'])
first=read(next((cache/'GSE252922/uniform').glob('*/abundance.tsv')))
mapping=first.target_id.str.split('|',regex=False).str[:2]
ids=pd.DataFrame(mapping.tolist(),columns=['transcript_id','gene_id'])
z=axis.merge(ids,on='transcript_id',how='outer',suffixes=('_rsem','_k'),indicator=True,validate='1:1')
off=z[z._merge!='both']
assert (z.loc[z._merge=='both','gene_id_rsem']==z.loc[z._merge=='both','gene_id_k']).all()
exclude=set(off.gene_id_k.dropna())|set(off.gene_id_rsem.dropna())
axis=axis[~axis.gene_id.isin(exclude)]
print(len(axis),len(exclude),axis.gene_id.nunique())
old=np.load(a/'rna_matrix.npz')
assert list(old['accessions'])==list(r.file_accession)
ot=old["tpm"];oc=old["counts"]
meta=[];x=[];y=[]
def digest(f):
 with f.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def kallisto(path):
 g=read(path/'abundance.tsv')
 assert g.target_id.equals(first.target_id)
 g.index=ids.transcript_id
 g=g.loc[axis.transcript_id]
 return g.tpm.to_numpy(),g.est_counts.to_numpy()
def uni(name,cohort,age,sex):
 folder=f/'uniform_SE'/name
 d=json.loads((folder/'check.json').read_bytes())
 assert d['sha']==digest(folder/'abundance.tsv')
 v,w=kallisto(folder)
 x.append(v);y.append(w)
 meta.append([cohort,'SE',name,age,sex,d['n_processed'],d['n_pseudoaligned'],d['sha'],d['index']])
for name in sorted(e.rsem.unique()):
 row=r[r.file_accession==name].iloc[0]
 pos=row.name;age=float(row.stage.split()[1])
 meta.append(['E','original',name,age,'mixed',None,None,row.md5,''])
 x.append(ot[pos][axis.index]);y.append(oc[pos][axis.index])
 uni(name,'E',age,'mixed')
for row in t.query('mate==1').sort_values('run').itertuples():
 folder=cache/'GSE252922/uniform'/row.run
 d=json.loads((folder/'verified.json').read_bytes())['info']
 assert d['n_processed']==row.spots
 v,w=kallisto(folder);x.append(v);y.append(w)
 meta.append(['T','original',row.run,row.age,row.sex,d['n_processed'],d['n_pseudoaligned'],digest(folder/'abundance.tsv'),''])
 uni(row.run,'T',row.age,row.sex)
meta=pd.DataFrame(meta,columns='cohort mode name age sex fragments assigned abundance_digest index_sha256'.split())
assert len(meta)==40 and meta.query("mode=='SE'").index_sha256.nunique()==1
meta.to_csv(p/'matrix_samples.tsv',sep='\t',index=False)
axis[['gene_id','transcript_id']].to_csv(p/'matched_axis.tsv.gz',sep='\t',index=False)
np.savez_compressed(p/'quantification.npz',tpm=np.array(x),counts=np.array(y))
print(meta.groupby(['cohort','mode'])[['fragments','assigned']].sum())

