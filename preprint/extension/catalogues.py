"""Cross the choice of transcript panel with the cohort scored.
E denotes ENCODE forebrain. T denotes GSE252922 telencephalon.
Each saved score uses the same genes and the same leading transcript in all four cells.
"""
from pathlib import Path
import numpy as np,pandas as pd
from itertools import product,combinations
p=Path(__file__).resolve().parent
def read(n):return pd.read_table(p/n)
meta=read('matrix_samples.tsv')
axis=read('matched_axis.tsv.gz')
q=np.load(p/'quantification.npz')
tpm=q['tpm'];cts=q['counts']
assert len(meta)==40 and tpm.shape==cts.shape==(40,len(axis))
genes=axis.gene_id.to_numpy()
start=np.r_[0,np.flatnonzero(genes[1:]!=genes[:-1])+1]
size=np.diff(np.r_[start,len(genes)])
idx=np.repeat(np.arange(len(size)),size)
def agg(x):return np.add.reduceat(x,start,axis=-1)
expr=agg(tpm);depth=agg(cts)
x=tpm/np.where(expr[:,idx]>0,expr[:,idx],1)
top=x==np.maximum.reduceat(x,start,axis=1)[:,idx]
unique=agg(top.astype(int))==1
leader=np.minimum.reduceat(np.where(top,np.arange(len(idx)),len(idx)),start,axis=1)
def samples(cohort,mode,ages,sex=None):
 ok=(meta.cohort==cohort)&(meta['mode']==mode)
 if sex:ok&=meta.sex==sex
 return np.concatenate([meta.index[ok&(meta.age==a)].to_numpy() for a in ages])
def setup(E,T,sex):
 a=samples('E',E,[10.5,15.5]);b=samples('T',T,[11.5,14.5],'female' if sex=='male' else 'male')
 v=samples('E',E,[11.5,14.5]);w=samples('T',T,[11.5,14.5],sex)
 assert list(map(len,(a,b,v,w)))==[4,6,4,6] and len(set(np.r_[a,b,v,w]))==20
 ref=leader[a[0]]
 j=np.r_[a,b]
 valid=(leader[j]==ref).all(0)&unique[j].all(0)&(size>=3)
 allrows=np.r_[j,v,w]
 valid&=(expr[allrows].min(0)>=1)&(depth[allrows].min(0)>=40)
 return ref,valid,x[a].mean(0),x[b].mean(0),v,w
def delta(arr,keep,ref,operation):
 # Mean between-age squared Hellinger distance minus half the sum of within-age means.
 v=arr*keep
 den=agg(v)
 if operation=='pool':other=np.sqrt(np.clip(1-den,0,1))
 else:
    other=np.zeros_like(den)
    v/=np.where(den[:,idx]>0,den[:,idx],1)
 u=np.sqrt(v);l=u[:,ref];r=np.sqrt(np.clip(1-l*l,0,1))
 n=len(u)//2
 full=np.zeros(len(ref));mass=full.copy()
 for i,j in combinations(range(len(u)),2):
    weight=(1./(n*n) if i<n<=j else -1./(n*(n-1)))/2
    full+=weight*(agg((u[i]-u[j])**2)+(other[i]-other[j])**2)
    mass+=weight*((l[i]-l[j])**2+(r[i]-r[j])**2)
 return np.stack([full-mass,full])
rng=np.random.default_rng(216488);res=[];records=[];detail=[]
def stats(data):
 v=data[:,0,:].sum(-1)/data[:,1,:].sum(-1)
 return 100*np.r_[v,v[0]-v[1]-v[2]+v[3]]
def fit(test,sex,threshold,mask,ref,k1,k2,v,w,operation='omit'):
 mask=mask.copy()
 for k,a in product([k1,k2],[v,w]):
    mask &= agg(x[a]*k).min(0)>1e-10
 ne,nt,ns=[agg(k.astype(int)) for k in (k1,k2,k1&k2)]
 mask&=(ne>=3)&(nt>=3)
 data=np.stack([delta(x[sub],k,ref,operation) for k,sub in product([k1,k2],[v,w])])
 for subset,sel in [('all',mask),('same_count',mask&(ne==nt)),('identical',mask&(ne==nt)&(nt==ns))]:
    if sel.sum()<5:continue
    values=data[:,:,sel]
    z=stats(values)
    if subset=='identical':assert abs(z[-1])<1e-7
    samples=[]
    for _ in range(10):
        ind=rng.integers(sel.sum(),size=(200,sel.sum()))
        r=values[:,0,ind].sum(-1)/values[:,1,ind].sum(-1)
        samples.extend((r[0]-r[1]-r[2]+r[3])*100)
    low,high=np.quantile(samples,[.025,.975])
    loo=(values.sum(axis=2)[:,:,None]-values)
    ll=loo[:,0]/loo[:,1]
    d=(ll[0]-ll[1]-ll[2]+ll[3])*100
    res.append([test,sex,operation,threshold,subset,sel.sum(),*z,low,high,d.min(),d.max()])
 if threshold==.10 and operation=='omit':
    frame=pd.DataFrame({'test':test,'sex':sex,'gene':genes[start][mask],'leader':axis.transcript_id.to_numpy()[ref[mask]],'nE':ne[mask],'nT':nt[mask],'both':ns[mask]})
    for i,tag in enumerate(['EE','ET','TE','TT']):
        frame[tag+'_minor']=data[i,0,mask];frame[tag+'_total']=data[i,1,mask]
    records.append(frame)
 return mask
if __name__=='__main__':
 for sex in ['female','male']:
  sets={}
  for E,T,label in [('original','original','reported'),('SE','original','common_software'),('original','SE','T_single_only'),('SE','SE','matched_single')]:
     ref,ok,me,mt,v,w=setup(E,T,sex)
     for th in ([.05,.075,.1,.125] if label in ['reported','matched_single'] else [.1]):
         k1=me>=th;k2=mt>=th
         k1[ref]=True;k2[ref]=True
         active=fit(label,sex,th,ok,ref,k1,k2,v,w)
         if th==.1:
             sets[label]=(ref,active,k1,k2,v,w)
             fit(label,sex,th,ok,ref,k1,k2,v,w,'pool')
  # Same original selection, same genes. Only change which measurements are scored.
  ref,ok,k1,k2,v,w=sets['reported']
  mask=ok.copy()
  for _,_,_,_,i,j in sets.values():
     for k,b in product([k1,k2],[i,j]):
         mask &= agg(x[b]*k).min(0)>1e-10
  for name,(_,_,_,_,i,j) in sets.items():
     fit('fixed_'+name,sex,.1,mask,ref,k1,k2,i,j)
  # Restrict to panel intersection across methods, still allowing the model lists to change.
  ref2,ok2,_,_,_,_=sets['matched_single']
  for name in ['reported','matched_single']:
     r,_,l,m,i,j=sets[name]
     fit('intersection_'+name,sex,.1,ok&ok2&(ref==ref2),r,l,m,i,j)
 df=pd.DataFrame(res,columns='analysis sex rule threshold subset genes EE ET TE TT contrast_pp low high min_loo max_loo'.split())
 df.to_csv(p/'selection_contrasts.tsv',sep='\t',index=False)
 pd.concat(records).to_csv(p/'gene_components.tsv.gz',sep='\t',index=False)
 print(df.query('threshold==0.1 and subset=="all" and rule=="omit"').round(2).to_string(index=False))
 
