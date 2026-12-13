"""Full-catalogue comparison and sensitivity to the size of the selection sets."""
from catalogues import *
rows=[]
rng=np.random.default_rng(90719)
modes=['original','SE']
screen={}
for mode in modes:
 a=samples('E',mode,[11.5,15.5])
 v=samples('T',mode,[11.5,14.5])
 u=np.r_[a,v]
 ok=(size>1)&unique[a].all(0)&(leader[a]==leader[a[0]]).all(0)&(expr[u].min(0)>=1)&(depth[u].min(0)>=40)
 screen[mode]=(ok,leader[a[0]])
assert screen['original'][0].sum()==8600
for label,(ok,ref) in screen.items():
 for mode in modes:
    t=samples('T',mode,[11.5,14.5])
    valid=ok&(expr[t].min(0)>0)
    y=[]
    for sex in ['female','male']:
        w=samples('T',mode,[11.5,14.5],sex)
        y.append(delta(x[w],np.ones(len(idx),bool),ref,'omit')[:,valid])
    for g,e in zip(['female','male','combined'],y+[np.mean(y,axis=0)]):
        b=[]
        for i in range(20):
            j=rng.integers(valid.sum(),size=(100,valid.sum()))
            b.extend(e[0,j].sum(axis=1)/e[1,j].sum(axis=1)*100)
        lo,hi=np.quantile(b,[.025,.975])
        rows.append([label,mode,g,int(valid.sum()),100*e[0].sum()/e[1].sum(),lo,hi])
z=pd.DataFrame(rows,columns='selection scoring sex genes share low high'.split())
z.to_csv(p/'full_catalogue.tsv',sep='\t',index=False)
print(z[z.sex=='combined'].round(3))
rows=[]
for mode,sex in product(modes,['female','male']):
 ref,ok,me,mt,v,w=setup(mode,mode,sex)
 sel=samples('T',mode,[11.5,14.5],'female' if sex=='male' else 'male')
 k1=me>=.10;k1[ref]=True
 for a,b in product(sel[:3],sel[3:]):
    k2=x[np.setdiff1d(sel,[a,b])].mean(0)>=.10
    k2[ref]=True
    mask=ok&(agg(k1.astype(int))>=3)&(agg(k2.astype(int))>=3)
    for k,i in product([k1,k2],[v,w]):
        mask&=(agg(x[i]*k).min(0)>1.e-10)
    data=np.stack([delta(x[sub],k,ref,'omit')[:,mask] for k,sub in product([k1,k2],[v,w])])
    rows.append([mode,sex,meta.loc[a,'name'],meta.loc[b,'name'],mask.sum(),*stats(data)])
j=pd.DataFrame(rows,columns='workflow sex early_out late_out genes EE ET TE TT contrast_pp'.split())
j.to_csv(p/'equal_selection.tsv',sep='\t',index=False)
print(j.groupby(['workflow','sex']).contrast_pp.agg(['min','max']))
