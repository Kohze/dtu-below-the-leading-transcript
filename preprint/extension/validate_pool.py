from pathlib import Path
import numpy as np,pandas as pd
p=Path(__file__).resolve().parent
axis=pd.read_table(p/'matched_axis.tsv.gz')
meta=pd.read_table(p/'matrix_samples.tsv')
gg=pd.read_table(p/'gene_components.tsv.gz').query('test=="matched_single"')
ref=pd.read_table(p/'selection_contrasts.tsv').query('analysis=="matched_single" and rule=="pool" and subset=="all"')
tpm=np.load(p/'quantification.npz')['tpm']
ids=axis.groupby('gene_id').indices
def pick(cohort,ages,sex=None):
 v=meta.query("mode=='SE' and cohort==@cohort and age in @ages")
 if sex:v=v[v.sex==sex]
 return v.sort_values('age').index
def score(m):
 m=m/m.sum(1,keepdims=True)
 u=np.sqrt(np.column_stack([m,np.maximum(0,1-m[:,0])]))
 n=len(m)//2
 a,b=u[:n],u[n:]
 def cross(x):
    return (x.sum(0)**2-(x*x).sum(0))/(n*(n-1))
 v=.5*(cross(a)+cross(b))-a.mean(0)*b.mean(0)
 return np.array([sum(v[1:-1])-v[-1],sum(v[:-1])])
for sex,g in gg.groupby('sex'):
 a=pick('E',[10.5,15.5]);b=pick('T',[11.5,14.5],'female' if sex=='male' else 'male')
 v=pick('E',[11.5,14.5]);w=pick('T',[11.5,14.5],sex)
 ns=np.zeros((4,2))
 for row in g.itertuples():
    k=ids[row.gene]
    j=axis.transcript_id.values[k]==row.leader
    k=np.r_[k[j],k[~j]]
    m=tpm[:,k]
    for i,sel in enumerate([a,b]):
        use=(m[sel]/m[sel].sum(1,keepdims=True)).mean(0)>=.1
        use[0]=True
        pools=np.column_stack([m[:,use],m[:,~use].sum(1)])
        for h,q in enumerate([v,w]):ns[i*2+h]+=score(pools[q])
 s=100*ns[:,0]/ns[:,1]
 t=ref[ref.sex==sex].iloc[0]
 assert t.genes==len(g)
 err=abs(s-t[['EE','ET','TE','TT']].values).max()
 assert err<1e-6
 print(sex,len(g),s[0]-s[1]-s[2]+s[3],err)
