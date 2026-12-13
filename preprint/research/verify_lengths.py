"""Independent recovery by cross-products of replicate differences."""
import numpy as np,pandas as pd
from pathlib import Path
p=Path(__file__).parent
def read(n):return pd.read_table(p/n)
axis=read('length_axis.tsv.gz')
z=np.load(p/'length_data.npz')
def cross(matrix):
 q=matrix.reshape(2,2,3,-1)
 mu=q.mean(axis=2)
 bias=q.var(axis=2,ddof=1).sum(axis=1)/3
 return ((mu[:,0]-mu[:,1])**2-bias)/2
def calc(mat):
 sel=axis[axis.main].gene.to_numpy()
 total=pd.DataFrame(mat.T,index=axis.gene).groupby(level=0).sum().loc[sel].T.to_numpy()
 widths=axis.groupby('gene').size().loc[sel].to_numpy()
 assert np.array_equal(np.repeat(sel,widths),axis.gene.values)
 frac=mat/np.repeat(np.where(total>0,total,1),widths,axis=1)
 signal=cross(np.sqrt(frac))
 leader=frac[:,axis.main.values]
 mass=cross(np.sqrt(leader))+cross(np.sqrt(np.clip(1-leader,0,1)))
 full=pd.DataFrame(signal.T,index=axis.gene).groupby(level=0).sum().loc[sel].T.to_numpy()
 return (total>0).all(0),np.stack([full-mass,full],axis=1)
q={k:calc(z[k][:,:,2]) for k in z.files}
v0=np.logical_and.reduce([q[k][0]for k in ('first','pair','fit')]);v=v0&q['second'][0]
print('sets',v0.sum(),v.sum())
out=[]
for k in ['pair','fit','first']:
 a=q[k][1][:,:,v0].mean(0)
 ref=read('length_genes.tsv.gz')
 assert np.array_equal(ref.gene.values,axis[axis.main].gene.values[v0])
 err=np.abs(a-ref[[k+'_minor',k+'_total']].values.T).max()
 assert err<1.e-9,err
 out.append([k,len(ref)*2,err])
for mode in ['pair','first','second','mean','counts']:
 if mode=='mean':x=calc((z['first'][:,:,2]+z['second'][:,:,2])/2)[1]
 elif mode=='counts':x=calc((z['first'][:,:,0]+z['second'][:,:,0])/z['first'][:,:,1])[1]
 else:x=q[mode][1]
 t=x[:,:,v].sum(-1)
 est=np.r_[t[:,0]/t[:,1],t[:,0].sum()/t[:,1].sum()]*100
 e=read('mate_controls.tsv').set_index('mode').loc[mode]
 assert abs(est-e[['female','male','share']].values).max()<1.e-8
d=pd.DataFrame(out,columns='mode components max_error'.split())
d.to_csv(p/'length_check.tsv',sep='\t',index=False)
print(d.to_string(index=False))
