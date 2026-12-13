from pathlib import Path
from itertools import combinations,product
import numpy as np,pandas as pd
p=Path(__file__).parent
a=pd.read_table(p/'length_axis.tsv.gz')
t=pd.read_table(p/'length_sources.tsv')
g=np.load(p/'length_data.npz')
leaders=np.flatnonzero(a.main)
assert len(leaders)==8600 and (leaders==np.flatnonzero(~a.gene.duplicated())).all()
valid=np.logical_and.reduce([np.add.reduceat(g[k][:,:,2],leaders,axis=1).min(0)>0 for k in ['pair','fit','first']])
a.iloc[leaders[~valid]].to_csv(p/'excluded.tsv',sep='	',index=False)
assert valid.sum()==8597
keep=valid[np.cumsum(a.main.values)-1]
a=a[keep].reset_index(drop=True)
g={k:g[k][:,keep,:] for k in g.files}
leaders=np.flatnonzero(a.main)
idx=np.cumsum(a.main.values)-1
def agg(v):return np.add.reduceat(v,leaders,axis=-1)
for k in g:
 assert (t[t['mode']==k].sex.values==np.repeat(['female','male'],6)).all()
 assert (t[t['mode']==k].age.values==np.tile(np.repeat([11.5,14.5],3),2)).all()
 assert t[t['mode']==k].run.tolist()==t[t['mode']=='pair'].run.tolist()
 assert (g[k][:,:,1]>0).all()
def comp(z):
 den=agg(z);assert den.min()>0
 w=np.sqrt(z/den[:,idx])
 x=w[:,leaders];v=np.sqrt(np.clip(1-x*x,0,1))
 def part(i,j):
    total=agg((w[i]-w[j])**2)/2
    mass=((x[i]-x[j])**2+(v[i]-v[j])**2)/2
    return np.stack([total-mass,total])
 out=[]
 for m in [0,6]:
    tab={(i,j):part(i+m,j+m)for i,j in combinations(range(6),2)}
    def calc(early,late):
        def avg(keys):return np.mean([tab[v] for v in keys],axis=0)
        return avg(product(early,late))-.5*(avg(combinations(early,2))+avg(combinations(late,2)))
    out.append(np.array([calc(range(3),range(3,6))]+[calc(k,j) for k,j in product(combinations(range(3),2),combinations(range(3,6),2))]))
 return np.array(out)
def percent(z):return 100*z[...,0]/z[...,1]
def ratios(d):return percent(d.sum(-1))
def fits(m,n):return comp(g[m][:,:,0]/g[n][:,:,1])
def extra():
 mask=agg(g['second'][:,:,2]).min(0)>0
 weights=np.repeat(mask,np.diff(np.r_[leaders,len(a)]))
 assert (agg(g['first'][:,:,2]).min(0)>0).all()
 def version(arr):
    v=arr.copy()
    v[:,leaders[~mask]]=1.
    z=comp(v)
    return z[:,:,:,mask]
 e={k:g[k][:,:,2] for k in ['pair','first','second']}
 e['mean']=(e['first']+e['second'])/2
 e['counts']=(g['first'][:,:,0]+g['second'][:,:,0])/g['first'][:,:,1]
 assert np.allclose(g['first'][:,:,1],g['second'][:,:,1])
 vals={k:version(v) for k,v in e.items()}
 balanced={k:np.array([ratios(l+r) for l,r in product(v[0,1:],v[1,1:])]) for k,v in vals.items()}
 rng=np.random.default_rng(5351)
 z=np.array([v[:,0].mean(0) for v in vals.values()])
 boot=[]
 for j in range(50):
    m=rng.integers(z.shape[-1],size=(40,z.shape[-1]))
    boot.append(percent(z[:,:,m].sum(-1).transpose(0,2,1)))
 q=np.hstack(boot)
 r=[]
 for i,(k,data) in enumerate(vals.items()):
    x,y=ratios(data[:,0])
    shift=balanced[k]-balanced['pair']
    r.append([k,mask.sum(),x,y,ratios(z[i]),ratios(z[i])-ratios(z[0]),*np.quantile(q[i]-q[0],[.025,.975]),shift.min(),shift.max()])
 df=pd.DataFrame(r,columns='mode genes female male share shift low high omit_min omit_max'.split())
 df.to_csv(p/'mate_controls.tsv',sep='\t',index=False)
 print(df.round(3).to_string(index=False))
extra()
summaries=[];cross=[];obs={};balanced={}
for key in ['pair','fit','first']:
 v=comp(g[key][:,:,2]);d=v[:,0]
 obs[key]=np.stack([*d,d.mean(0)])
 balanced[key]=np.array([ratios(l+r)for l,r in product(v[0,1:],v[1,1:])])
 for k,u in zip(['female','male','combined'],obs[key]):
    summaries.append([key,k,ratios(u),u[0].sum(),u[1].sum()-u[0].sum()])
for m,n in product(['first','fit','pair'],repeat=2):
 data=fits(m,n)[:,0].mean(0)
 cross.append([m,n,ratios(data)])
 if m==n:assert abs(ratios(data)-ratios(obs[m][2]))<.001
c=pd.DataFrame(cross,columns='counts lengths share'.split())
c.to_csv(p/'counterfactual.tsv',sep='\t',index=False)
print(c.pivot(index='counts',columns='lengths',values='share').round(3))
df=pd.DataFrame(summaries,columns='mode group share remainder mass'.split())
df.to_csv(p/'mode_components.tsv',sep='\t',index=False)
print(df.round(3).to_string(index=False))
z=np.stack([obs[k][2] for k in ('pair','fit','first')])
def effects(v):return np.stack([v[1]-v[0],v[2]-v[1],v[2]-v[0]])
rng=np.random.default_rng(413059)
b=[]
for _ in range(50):
 j=rng.integers(z.shape[-1],size=(40,z.shape[-1]))
 b.append(effects(percent(z[:,:,j].sum(-1).transpose(0,2,1))))
boot=np.hstack(b)
influence=effects(np.stack([balanced[k]for k in ('pair','fit','first')]))
point=effects(ratios(z))
out=pd.DataFrame({'contrast':['fit-pair','first-fit','first-pair'],'estimate':point,'low':np.quantile(boot,.025,axis=1),'high':np.quantile(boot,.975,axis=1),'min_drop':influence.min(1),'max_drop':influence.max(1),'positive':(influence>0).sum(1)})
print(out.round(3).to_string(index=False))
out.to_csv(p/'length_contrasts.tsv',sep='\t',index=False)
pd.DataFrame(influence.T,columns=out.contrast).to_csv(p/'balanced_omissions.tsv',sep='\t',index=False)
table=a[a.main][['gene','transcript_id']].copy()
for k in obs:
 for component,h in enumerate(['minor','total']):table[k+'_'+h]=obs[k][2,component]
table.to_csv(p/'length_genes.tsv.gz',sep='\t',index=False)
