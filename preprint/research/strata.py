from pathlib import Path
import numpy as np,pandas as pd
p=Path(__file__).parent
a=pd.read_table(p/'length_axis.tsv.gz')
t=pd.read_table(p/'length_sources.tsv')
g=np.load(p/'length_data.npz')
ix=np.flatnonzero(a.main)
def add(x):return np.add.reduceat(x,ix,axis=-1)
def estimate(z):
 den=add(z);w=z/np.repeat(den.clip(min=1e-16),np.diff(np.r_[ix,len(a)]),axis=1)
 def part(z):
    m=np.sqrt(z.clip(min=0)).reshape(2,2,3,-1)
    return (((m.mean(2)[:,0]-m.mean(2)[:,1])**2-m.var(2,ddof=1).sum(1)/3)/2).mean(0)
 f=add(part(w));b=part(w[:,ix])+part(1-w[:,ix])
 return np.stack([f-b,f])
q={k:estimate(g[k][:,:,2]) for k in g.files}
q['both']=estimate((g['first'][:,:,0]+g['second'][:,:,0])/g['first'][:,:,1])
keep=np.logical_and.reduce([add(g[k][:,:,2]).min(0)>0 for k in g.files])
assert keep.sum()==8597
minimum=np.minimum.reduceat(a.length.values,ix)
n=np.diff(np.r_[ix,len(a)])
def pct(v):return 100*v[0]/v[1]
def compare(mask):
 x=np.stack([q[k][:,mask] for k in ('pair','first','fit','both')])
 obs=pct(x.sum(2).T)
 boot=[]
 for j in range(50):
    ids=rng.integers(x.shape[-1],size=(40,x.shape[-1]))
    boot.append(pct(x[:,:,ids].sum(-1).transpose(1,0,2)))
 s=np.hstack(boot)
 return [mask.sum(),*obs,obs[3]-obs[0],*np.quantile(s[3]-s[0],[.025,.975]),obs[2]-obs[1],*np.quantile(s[2]-s[1],[.025,.975]),*x[:,1,:].sum(1)]
rng=np.random.default_rng(5351)
rows=[]
for k,mask in [('all',keep),('any_short',minimum<350),('all_long',minimum>=350),('all_500',minimum>=500),('all_1000',minimum>=1000),('up_to_4',n<=4),('5_or_more',n>=5)]:
 rows.append([k,*compare(mask&keep)])
s=pd.DataFrame(rows,columns='stratum n pair first fit both diff low high fit_change fit_low fit_high total_pair total_first total_fit total_both'.split())
print(s.round(3).to_string(index=False))
s.to_csv(p/'strata.tsv',sep='\t',index=False)
assert np.allclose(s.loc[0,['pair','first','fit','both']].astype(float),[57.18679067,64.34570689,64.49639548,67.72373930])
for kind in ['first','fit','pair']:
 z=g[kind][:,:,1]
 print(kind,'min',z.min(),'select',np.percentile(z[:,a.length<350],[1,25,50,75,99]))

