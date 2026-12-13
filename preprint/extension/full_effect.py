"""Paired sensitivity to scoring mode with the original 8,600 genes fixed."""
from catalogues import *
sel=samples('E','original',[11.5,15.5])
tel=samples('T','original',[11.5,14.5])
all_samples=np.r_[sel,tel]
ref=leader[sel[0]]
ok=(size>1)&unique[sel].all(0)&(leader[sel]==ref).all(0)&(expr[all_samples].min(0)>=1)&(depth[all_samples].min(0)>=40)
assert ok.sum()==8600
rows=[]
rng=np.random.default_rng(3587)
table=pd.DataFrame({'gene':genes[start][ok],'leader':axis.transcript_id.values[ref[ok]]})
for sex in ['combined','female','male']:
 data=[]
 for mode in ['original','SE']:
    eff=[]
    for group in (['female','male'] if sex=='combined' else [sex]):
        v=samples('T',mode,[11.5,14.5],group)
        assert np.all(expr[v][:,ok]>0)
        eff.append(delta(x[v],np.ones(len(idx),bool),ref,'omit')[:,ok])
    minor,total=np.mean(eff,axis=0)
    data.append(np.stack([minor,total]))
    table[f'{sex}_{mode}_minor']=minor
    table[f'{sex}_{mode}_mass']=total-minor
 v=np.array(data)
 z=v.sum(axis=2)
 share=100*z[:,0]/z[:,1]
 boots=[]
 for j in range(20):
    k=rng.integers(ok.sum(),size=(100,ok.sum()))
    sm=v[:,:,k].sum(axis=-1)
    boots.extend(100*(sm[1,0]/sm[1,1]-sm[0,0]/sm[0,1]))
 lo,hi=np.quantile(boots,[.025,.975])
 r=z[:,:,None]-v
 loo=100*(r[1,0]/r[1,1]-r[0,0]/r[0,1])
 rows.append([sex,*share,share[1]-share[0],lo,hi,loo.min(),loo.max(),*z[:,0],*(z[:,1]-z[:,0])])
df=pd.DataFrame(rows,columns='sex PE SE shift low high omit_min omit_max minor_PE minor_SE mass_PE mass_SE'.split())
df.to_csv(p/'mode_change.tsv',sep='\t',index=False)
table.to_csv(p/'mode_by_gene.tsv.gz',sep='\t',index=False)
print(df.round(3).to_string(index=False))
