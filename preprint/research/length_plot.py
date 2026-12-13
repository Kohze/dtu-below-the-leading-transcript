from style_shared import *
d=read('mate_controls.tsv').set_index('mode')
c=read('length_contrasts.tsv').set_index('contrast')
t=read('mode_components.tsv')
t=t[t.group=='combined'].set_index('mode')
h=read('counterfactual.tsv').pivot(index='counts',columns='lengths',values='share')
fig=make(5.28)
title(.007,.951,'a','What changes when the mates are quantified separately?','Same 8,597 genes and 12 animals. The reference uses both mates as a pair.')
a=axis([.354,.573,.437,.279])
a.axvline(0,ls='--',color=ink,lw=.85)
labels=[]
for j,(mode,lab) in enumerate([('first','First mate, 200 nt'),('fit','First mate, inferred mean'),('second','Second mate, 200 nt'),('mean','Mean of separate TPMs'),('counts','Sum of separate counts')]):
 y=4-j
 if mode=='fit':v=c.loc['fit-pair'];l,r,x,q=v.low,v.high,v.estimate,t.loc['fit','share']
 else:v=d.loc[mode];l,r,x,q=v.low,v.high,v['shift'],v.share
 color=[blue,blue,rust,teal,teal][j]
 a.plot([l,r],[y]*2,lw=2,color=color)
 dot(a,x,y,color,['o','s','^','o','s'][j],6.6)
 a.text(1.055,y,f'{q:.1f}%',ha='left',va='center',color=color,transform=a.get_yaxis_transform(),weight='bold')
 labels.append(lab)
a.set(xlim=(-.5,13),ylim=(-.5,4.5),yticks=range(5),yticklabels=labels[::-1],xticks=[0,3,6,9,12],xlabel='Change from paired estimate (points)')
fig.text(.813,.867,'Share',color=muted,size=8.4)
title(.007,.427,'b','Swap the effective lengths','Remainder share (%)')
title(.513,.427,'c','Inspect both components','Summed adjusted displacement')
ax=axis([.165,.118,.296,.218],None)
names=['pair','first','fit']
arr=h.loc[names,names].to_numpy()
ax.imshow(arr,aspect='auto',cmap=mpl.colors.LinearSegmentedColormap.from_list('blues',['#e8f4f3','#9ec8cf','#195977']),vmin=56,vmax=66)
for i,j in np.ndindex(3,3):
 ax.text(j,i,f'{arr[i,j]:.1f}',ha='center',va='center',color='white' if arr[i,j]>62.5 else ink,size=9.0,weight='bold')
 if i==j:ax.add_patch(Rectangle((j-.48,i-.48),.96,.96,ec=ink,lw=1.1,fc='none'))
labels=['Paired','First 200','First fit']
ax.set_xticks(range(3),labels,fontsize=7.65)
ax.set_yticks(range(3),labels,fontsize=7.9)
ax.set_xlabel('Effective lengths from',fontsize=8.1)
ax.set_ylabel('Counts from',fontsize=8.1)
ax.tick_params(length=0)
ax.spines['bottom'].set_visible(False)
b=axis([.639,.118,.325,.215])
both=read('strata.tsv').iloc[0]
t.loc['both','remainder']=both.total_both*both.both/100
t.loc['both','mass']=both.total_both-t.loc['both','remainder']
for j,k in enumerate(names+['both']):
 x=t.loc[k,'mass'];y=t.loc[k,'remainder'];ht=3-j
 for v,w,col in [(x,0,blue),(y,x,teal)]:
    b.barh(ht,v,left=w,height=.6,color=col,ec='white',lw=.55)
    b.text(w+v/2,ht,f'{v:.1f}',ha='center',va='center',color='white',weight='bold',size=7.55)
b.set(ylim=(-.55,3.52),xlim=(0,125),yticks=range(4),yticklabels=(labels+["Sum"])[::-1],xticks=[0,40,80,120])
b.tick_params(axis='y',labelsize=8.15)
b.legend(handles=[Rectangle((0,0),1,1,color=c,label=k) for c,k in [(blue,'Leader mass'),(teal,'Remainder')]],ncol=2,loc='upper center',bbox_to_anchor=(.43,-.17),handlelength=.9,fontsize=7.9)
save('fragment')
