from pathlib import Path
import numpy as np,pandas as pd,hashlib,json
p=Path(__file__).resolve().parent
cache=p/'rebuild/harmonized'
meta=pd.read_table(p/'matrix_samples.tsv')
axis=pd.read_table(p/'matched_axis.tsv.gz')
sm=meta[(meta['mode']=='SE')&(meta.cohort=='T')]
u=[];files=[]
for r in sm.itertuples():
 folder=cache/'strand_SE'/r.name
 info=json.loads((folder/'check.json').read_bytes())
 assert info['index']==r.index_sha256 and info['n_processed']==r.fragments and '--rf-stranded' in info['call'] and '--single' in info['call']
 assert info['kallisto_version']=='0.48.0' and info['n_targets']==141767
 file=folder/'abundance.tsv'
 with file.open('rb') as f:assert info['sha']==hashlib.file_digest(f,'sha256').hexdigest()
 g=pd.read_table(file)
 g.index=g.target_id.str.split('|',regex=False).str[0]
 y=g.loc[axis.transcript_id]
 assert (y.target_id.str.split('|',regex=False).str[1].values==axis.gene_id.values).all()
 u.append(y.tpm.values)
 files.append([r.name,r.age,r.sex,int(r.fragments),info['n_pseudoaligned'],info['sha'],info['index']])
np.savez_compressed(p/'strand.npz',names=sm.name.values.astype('U'),tpm=np.array(u))
z=pd.DataFrame(files,columns='run age sex fragments assigned sha256 index_hash'.split())
z.to_csv(p/'strand_samples.tsv',sep='\t',index=False)
print(z[['fragments','assigned']].sum())
