from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from itertools import combinations,product
a=Path(__file__).resolve().parent/'inputs'
out=a.parent/'results'
out.mkdir(exist_ok=True)
def read(p):return pd.read_table(a/p)
def save(x,f):x.to_csv(out/(f+'.tsv'),sep='\t',index=False)

# Hold exactly the same genes at every threshold. Scores use independent ages.
axis=read("transcript_axis.tsv.gz").sort_values(['gene_id','transcript_id'])
gene=axis.gene_id.to_numpy()
start=np.r_[0,np.flatnonzero(gene[1:]!=gene[:-1])+1]
size=np.diff(np.r_[start,len(gene)]);gid=np.repeat(np.arange(len(size)),size)
def agg(x):return np.add.reduceat(x,start,axis=-1)
z=np.load(a/'rna_matrix.npz');sm=read("rna_samples.tsv")
assert list(z['accessions'])==list(sm.file_accession)
tpm,counts=z['tpm'],z['counts']
result=[];ref=read('nested_tail_sensitivity.tsv')
rng=np.random.default_rng(20261212)
for tissue in ['forebrain','midbrain','hindbrain']:
 idx=np.concatenate([sm.index[(sm.tissue==tissue)&(sm.stage==f'embryonic {t} days')] for t in (11.5,15.5,10.5,16.5)])
 assert len(idx)==8
 x=tpm[idx][:,axis.index].astype(float);ct=counts[idx][:,axis.index].astype(float)
 tot=agg(x); p=x/np.where(tot[:,gid]>0,tot[:,gid],1)
 top=p[:4]==np.maximum.reduceat(p[:4],start,axis=1)[:,gid]
 leader=np.minimum.reduceat(np.where(top,np.arange(len(gid)),len(gid)),start,axis=1)
 first=leader[0];ok=(leader==first).all(0)&(agg(top.astype(int))==1).all(0)&(size>1)&(tot.min(0)>=1)&(agg(ct).min(0)>=40)
 share=p[:4].mean(0);share[first]=1
 rich=ok&(agg((share>=.1).astype(int))>=3)&(agg(p[4:]*(share>=.1)).min(0)>1.e-10)
 def cross(y):
    a1,a2,b1,b2=np.sqrt(y)
    return ((b1-a1)*(b2-a2)+(b1-a2)*(b2-a1))/4
 for t in [0,.005,.01,.025,.05,.1]:
    small=share<t;other=agg(p[4:]*small)
    for mode in ['pooled','renormalized']:
        active=p[4:]*(~small)
        valid=ok.copy()
        if mode=='renormalized':
            den=agg(active);valid&=den.min(0)>1.e-10
            active=active/np.where(den[:,gid]>0,den[:,gid],1)
            other=np.zeros_like(other)
        total=agg(cross(active))+cross(other)
        ll=active[:,first];minor=total-cross(ll)-cross(np.clip(1-ll,0,1))
        for panel,use in [('all',valid),('fixed',rich)]:
            v=minor[use];u=total[use]
            estimate=v.sum()/u.sum()
            if panel=='all':
                row=ref.query("tissue==@tissue and panel=='all' and mode==@mode and reference_min_share==@t").iloc[0]
                assert abs(row.minor_share-estimate)<.0006,(row.minor_share,estimate)
            bt=[]
            for _ in range(10):
                h=rng.integers(len(u),size=(100,len(u)))
                bt.extend(v[h].sum(1)/u[h].sum(1))
            result.append([tissue,t,mode,panel,len(u),estimate,*np.quantile(bt,[.025,.975])])
 f=pd.DataFrame({'gene':gene[start][rich]});f.to_csv(out/('05_fixed_'+tissue+'.tsv'),sep='\t',index=False)
df=pd.DataFrame(result,columns='region cutoff mode panel genes share low high'.split())
df.to_csv(out/'05_leader.tsv',sep='\t',index=False)
print(df.query("cutoff in [0,.1] and panel=='fixed'").round(4).to_string(index=False))

from itertools import product
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
teal='#00756F';coral='#B34B21';navy='#16324A';gray='#627484';light='#DDE6EB';plum='#75478A'
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.family':'Arial','font.size':8.6,'text.color':navy,'xtick.color':navy,'ytick.color':navy,'axes.labelcolor':navy,'axes.edgecolor':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.size':2,'ytick.major.size':2,'lines.linewidth':1.45,'legend.frameon':False,'legend.fontsize':8,'legend.handlelength':1.35,'legend.handletextpad':.45,'legend.columnspacing':1.2})
figs=out
def file(s):return read(out/(s+'.tsv'))
def start(titles,rects=None):
 global fig,axes
 fig=plt.figure(figsize=(7.1,3.16))
 rects=rects or [[.085,.2,.37,.57],[.59,.2,.37,.57]]
 axes=[fig.add_axes(r) for r in rects]
 for j,(ax,t) in enumerate(zip(axes,titles)):
    x=.012 if not j else rects[j-1][0]+rects[j-1][2]+.042
    fig.text(x,.923,chr(j+97),weight='bold',size=12,color=teal)
    fig.text(x+.031,.923,t,weight='bold',size=9.6)
    ax.set_axisbelow(True);ax.grid(axis='y',color=light,lw=.5)
 return axes
def sub(ax,label,**kw):
 ax.text(0,1.103,label,size=8.1,transform=ax.transAxes,color=gray,**kw)
def end(i):
 for ext in ['pdf','svg']:fig.savefig(figs/(str(i).zfill(2)+'.'+ext))
 fig.savefig(out/(str(i)+'.png'),dpi=122);plt.close(fig)
def horiz(ax):
 ax.grid(False);ax.grid(axis='x',color=light,lw=.5);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
def dots(ax,x,y,c=teal,**kw):ax.scatter(x,y,c=c,edgecolors='white',linewidths=.55,zorder=4,**kw)
def band(ax,vals,y,col):
 ax.plot([min(vals),max(vals)],[y,y],color=col,lw=1)
 dots(ax,vals,np.repeat(y,len(vals)),col,s=15)
a1,a2=start(['All eligible genes','Fixed set with three or more models at 10%'],[[.08,.21,.365,.56],[.565,.21,.397,.56]])
d=file('05_leader')
for ax,panel in zip([a1,a2],['all','fixed']):
 v=d[d.panel==panel];ax.axhline(50,color=gray,ls='--',lw=.8)
 for i,(reg,c,mk) in enumerate(zip(['forebrain','midbrain','hindbrain'],[teal,coral,plum],['o','s','^'])):
    for mode in ['pooled','renormalized']:
        g=v[(v.region==reg)&(v['mode']==mode)]
        ax.plot(g.cutoff*100,g.share*100,marker=mk,ms=3.6,mew=.5,mec='white',color=c,ls='-' if mode=='pooled' else ':',label=reg.capitalize() if mode=='pooled' else None)
 ax.set(ylim=(25,80),yticks=[30,40,50,60,70,80],xticks=[0,1,2.5,5,10],xticklabels=['0','1','2.5','5','10'],xlabel='Classification threshold (%)')
sub(a1,'Share of adjusted squared Hellinger change (%)')
sub(a2,'Solid lines pool small models, dotted lines omit them')
a1.legend(ncol=1,loc='lower left',borderaxespad=.12)
a2.text(4.4,32,'2,002–2,152 genes',color=gray)
end(5)
