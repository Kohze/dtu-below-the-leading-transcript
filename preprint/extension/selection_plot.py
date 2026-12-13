from style_shared import *
s=read('selection_contrasts.tsv')
r=read('mode_change.tsv').set_index('sex')
def get(test,sex,sub='all',th=.10,rule='omit'):
 x=s[(s.analysis==test)&(s.sex==sex)&(s.threshold==th)&(s['subset']==sub)&(s.rule==rule)]
 assert len(x)==1
 return x.iloc[0]
f=read('strand_effect.tsv').set_index('sex')
fig=make(6.95)
title(.005,.959,'a','Changing read information for the same 8,600 genes in GSE252922','')
a=axis([.145,.798,.355,.104])
b=axis([.604,.798,.345,.104])
for j,sex in enumerate(['combined','female','male']):
 t=r.loc[sex];h=2-j
 a.plot([t.PE,t.SE],[h,h],color=muted)
 dot(a,t.PE,h,blue,ms=6.5);dot(a,t.SE,h,rust,'s',ms=6.5)
 a.text(t.PE-0.65,h,f'{t.PE:.1f}',color=blue,ha='right',va='center',weight='bold',size=8.1)
 a.text(t.SE+.65,h,f'{t.SE:.1f}',color=rust,ha='left',va='center',weight='bold',size=8.1)
 q=f.loc[sex]
 for k,(v,lo,hi,col,sym) in enumerate([(q.mate_fragment,q.low1,q.high1,teal,'o'),(q.strand,q.low2,q.high2,plum,'D')]):
    y=h+.219-k*.438
    b.plot([lo,hi],[y,y],color=col,lw=1.5)
    dot(b,v,y,col,sym,5.5)
    b.text(hi+.25,y,f'{v:+.2f}',color=col,va='center',size=7.6,weight='bold')
a.set(xlim=(52,70),xticks=[52,56,60,64,68],ylim=(-.46,2.46),yticks=[0,1,2],yticklabels=['Male','Female','Combined'],xlabel='Remainder share (%)')
b.axvline(0,color=ink,ls='--',lw=.8)
b.set(xlim=(-1.5,13.2),xticks=[0,3,6,9,12],ylim=(-.46,2.46),yticks=[],xlabel='Change in share (points)')
a.legend([Line2D([],[],ls='none',marker=m,color=c,ms=4.5) for m,c in [('o',blue),('s',rust)]],['Stranded pairs','Unstranded first mates'],ncol=2,loc='lower center',bbox_to_anchor=(.5,1.005),borderaxespad=0)
b.legend([Line2D([],[],marker=m,color=c,ms=4) for m,c in [('o',teal),('D',plum)]],['Use first mates','Then ignore strand'],ncol=2,loc='lower center',bbox_to_anchor=(.5,1.005),borderaxespad=0)
title(.005,.694,'b','Changing the transcript list at a 10% cutoff','Original estimates, fixed genes and leaders within each split')
fig.legend([Line2D([],[],color=c,marker=m,ms=4) for m,c in [('o',blue),('s',rust)]],['Score ENCODE','Score GSE252922'],ncol=2,loc='upper right',bbox_to_anchor=(.997,.706))
for j,sex in enumerate(['female','male']):
 ax=axis([.114+j*.484,.443,.361,.153],'y')
 t=get('reported',sex)
 ax.set_title(f'{sex.capitalize()} held out   ·   {t.genes} genes',size=8.85,weight='bold',pad=5)
 for y,c,m in [([t.EE,t.TE],blue,'o'),([t.ET,t.TT],rust,'s')]:
    ax.plot([0,1],y,color=c,marker=m,ms=6,mec='white',mew=.55)
    for k,v in enumerate(y):ax.text(k+(-.055 if k==0 else .055),v,f'{v:.1f}',ha='right' if k==0 else 'left',va='center',color=c,weight='bold',size=8.1)
 ax.set(xlim=(-.28,1.28),ylim=(33,61),yticks=[35,40,45,50,55,60],xticks=[0,1],xticklabels=['ENCODE list','GSE252922 list'])
 if j==0:ax.set_ylabel('Remainder share (%)')
title(.005,.338,'c','How sensitive is the selection contrast to the workflow?','Shift in the between-study difference when the transcript list changes')
fig.legend([Line2D([],[],color=c,marker=m,ms=4) for m,c in [('o',teal),('D',plum)]],['Female held out','Male held out'],ncol=2,loc='upper right',bbox_to_anchor=(.995,.346))
a=axis([.333,.079,.541,.193])
labels=[];allpoints=[]
for j,(lab,test) in enumerate([('Original workflows','reported'),('ENCODE kallisto','common_software'),('GSE252922 first mates','T_single_only'),('Common single-end settings','matched_single'),('Same settings, lists fixed','fixed_matched_single'),('Pool excluded models','pool')]):
 labels.append(lab)
 for k,(sex,c,m) in enumerate([('female',teal,'o'),('male',plum,'D')]):
    t=get('matched_single',sex,rule='pool') if test=='pool' else get(test,sex)
    h=5-j+.238-k*.476
    allpoints.extend([t.low,t.high])
    a.plot([t.low,t.high],[h,h],color=c,lw=1.45)
    dot(a,t.contrast_pp,h,c,m,5.7)
    a.text(1.03,h,f'{t.contrast_pp:+.1f}',transform=a.get_yaxis_transform(),color=c,va='center',size=7.3,weight='bold')
a.axvline(0,color=ink,ls='--',lw=.8)
a.set(xlim=(min(-5,min(allpoints)-2),max(allpoints)+2),ylim=(-.48,5.48),yticks=range(6),yticklabels=labels[::-1],xlabel='Selection contrast (percentage points)')
save('selection')


