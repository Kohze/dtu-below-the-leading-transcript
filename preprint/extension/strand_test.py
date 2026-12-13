from catalogues import *
import itertools
rf=np.load(p/'strand.npz')
names=rf['names'].tolist()
sel=samples('E','original',[11.5,15.5])
tel=samples('T','original',[11.5,14.5])
all_samples=np.r_[sel,tel]
ref=leader[sel[0]]
ok=(size>1)&unique[sel].all(0)&(leader[sel]==ref).all(0)&(expr[all_samples].min(0)>=1)&(depth[all_samples].min(0)>=40)
assert ok.sum()==8600
def components(v):
 # Cross-products of age differences from distinct replicate pairs.
 d=agg(v)
 assert np.all(d[:,ok]>0)
 u=np.sqrt(v/np.where(d[:,idx]>0,d[:,idx],1))
 b=np.sqrt(np.clip(1-u[:,ref]**2,0,1))
 def cross(z):
    assert z.shape[0]==6
    m=z[:3].sum(0);n=z[3:].sum(0)
    return ((m*m+n*n-(z*z).sum(0))/6-2*m*n/9)/2
 c=cross(u);y=agg(c)
 return np.stack([y-c[ref]-cross(b),y])[:,ok]
z={}
for sex in ['female','male']:
 pe=samples('T','original',[11.5,14.5],sex)
 se=samples('T','SE',[11.5,14.5],sex)
 assert list(meta.loc[pe,'name'])==list(meta.loc[se,'name'])
 j=[names.index(f) for f in meta.loc[pe,'name']]
 z[sex]=np.stack([components(v) for v in [tpm[pe],rf['tpm'][j],tpm[se]]])
z['combined']=(z['female']+z['male'])/2
base=read('mode_change.tsv').set_index('sex')
rows=[];rng=np.random.default_rng(5762)
for sex,values in z.items():
 y=values.sum(-1)
 share=y[:,0]*100/y[:,1]
 assert max(abs(share[[0,2]]-base.loc[sex,['PE','SE']].values))<1e-8
 boot=[]
 for j in range(20):
    k=rng.integers(ok.sum(),size=(100,ok.sum()))
    sm=values[:,:,k].sum(axis=-1)
    boot.extend(np.diff(100*sm[:,0]/sm[:,1],axis=0).T)
 (a,b),(c,d)=np.quantile(boot,[.025,.975],axis=0)
 rows.append([sex,*share,share[1]-share[0],a,c,share[2]-share[1],b,d,y[1,0],y[1,1]-y[1,0]])
df=pd.DataFrame(rows,columns='sex PE RF SE mate_fragment low1 high1 strand low2 high2 rf_minor rf_mass'.split())
df.to_csv(p/'strand_effect.tsv',sep='\t',index=False)
print(df.round(3).to_string(index=False))

