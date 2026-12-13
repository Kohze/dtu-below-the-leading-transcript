from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
p=Path(__file__).resolve().parent
def read(n):return pd.read_table(p/n)
ink='#142F48';blue='#28588C';teal='#00786F';rust='#B04A1F';plum='#784786';muted='#53697B';grid='#DDE6EB';warm='#FBF1EC';sea='#E7F5F2'
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.family':'Arial','font.size':8.65,'text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink,'axes.edgecolor':muted,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.size':2,'ytick.major.size':2,'lines.linewidth':1.4,'legend.frameon':False,'legend.fontsize':8.1,'legend.columnspacing':1.1,'legend.handlelength':1.5,'legend.handletextpad':.4})
def make(h):
 global fig
 fig=plt.figure(figsize=(7.1,h))
 return fig
def title(x,y,letter,text,sub):
 fig.text(x,y,letter,color=teal,weight='bold',size=12)
 fig.text(x+.033,y,text,weight='bold',size=9.6)
 fig.text(x+.033,y-.185/fig.get_figheight(),sub,color=muted,size=8.15)
def axis(rect,orientation='x'):
 ax=fig.add_axes(rect);ax.set_axisbelow(True)
 if orientation:ax.grid(axis=orientation,color=grid,lw=.55)
 if orientation=='x':ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
 return ax
def dot(ax,x,y,color,marker='o',ms=5):
 ax.plot(x,y,marker,ls='none',mfc=color,mec='white',mew=.55,ms=ms,zorder=4)
def save(n):
 for ext in ['pdf','svg','png']:fig.savefig(p/(n+'.'+ext),dpi=162)
 plt.close(fig)

