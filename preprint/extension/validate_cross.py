"""Independent check from the common abundance matrix using replicate difference products."""
from itertools import permutations
from pathlib import Path
import numpy as np,pandas as pd
p=Path(__file__).resolve().parent
axis=pd.read_table(p/'matched_axis.tsv.gz')
meta=pd.read_table(p/'matrix_samples.tsv')
counts=np.load(p/'quantification.npz')
gg=pd.read_table(p/'gene_components.tsv.gz')
def pick(cohort,mode,sex=None,ages=[11.5,14.5]):
 sub=meta[(meta.cohort==cohort)&(meta['mode']==mode)&(meta.age.isin(ages))]
 if sex:sub=sub[sub.sex==sex]
 return sub.sort_values(['age','name']).index
def contribution(data,mask):
 m=data[:,mask]
 m=m/m.sum(axis=1,keepdims=True)
 u=np.sqrt(np.column_stack([m,1-m[:,0]]))
 n=len(u)//2
 # Products of two differences with no shared replicate.
 left,right=np.asarray([(i,j)for i,j in permutations(range(n),2)]).T
 v=(u[left,None,:]-u[None,left+n,:])*(u[right,None,:]-u[None,right+n,:])
 w=v.mean(axis=(0,1))/2
 return w[1:-1].sum()-w[-1],w[:-1].sum()
rows=[]
genes=axis.groupby('gene_id').indices
tpm=counts['tpm'];cts=counts['counts']
for (test,sex),z in gg.groupby(['test','sex']):
 if test not in ['reported','matched_single','fixed_matched_single','common_software']:continue
 E='original' if test=='reported' else 'SE'
 T='SE' if test in ['matched_single','fixed_matched_single'] else 'original'
 D='original' if test.startswith('fixed') else E
 F='original' if test.startswith('fixed') else T
 a=pick('E',D,ages=[10.5,15.5]);b=pick('T',F,'male' if sex=='female' else 'female')
 e=pick('E',E);t=pick('T',T,sex)
 diffs=[]
 for record in z.itertuples():
    g=genes[record.gene]
    j=np.where(axis.transcript_id.values[g]==record.leader)[0]
    assert len(j)==1
    g=np.r_[g[j],np.delete(g,j)]
    x=tpm[:,g]
    for lab,sel in [('E',a),('T',b)]:
        mat=x[sel]
        assert (mat.argmax(1)==0).all()
        allowed=(mat/mat.sum(axis=1,keepdims=True)).mean(0)>=.10
        allowed[0]=True
        assert allowed.sum()==getattr(record,'n'+lab)
        for tag,i in [('E',e),('T',t)]:
            v,w=contribution(x[i],allowed)
            diffs.extend([abs(v-getattr(record,lab+tag+'_minor')),abs(w-getattr(record,lab+tag+'_total'))])
 assert np.isfinite(diffs).all() and max(diffs)<1.e-7,max(diffs)
 rows.append([test,sex,len(z),len(diffs),max(diffs)])
df=pd.DataFrame(rows,columns='comparison held_out genes components max_difference'.split())
df.to_csv(p/'independent_check.tsv',sep='\t',index=False)
print(df.to_string(index=False))

