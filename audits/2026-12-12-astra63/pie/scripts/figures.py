"""Regenerate publication figures strictly from saved numerical tables."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
root=Path(__file__).resolve().parents[1]
out=root/'figures'
out.mkdir(exist_ok=True)
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,
                     'svg.fonttype':'none','svg.hashsalt':'PIE','axes.unicode_minus':True})
ink='#172d42';sub='#486174';teal='#006b71';gold='#ba541e';grid='#dbe4e9'
def read(panel):
    return pd.read_csv(root/'results'/f'curves_{panel}.csv')
def subset(p,metric='pie',n=10,axis='agreement'):
    v=read(p)
    return v[(v.measure==metric)&(v.axis==axis)&(v.resolution==n)].sort_values('level',ascending=False)
def save(fig,name):
    for ext in ['png','svg']:
        fig.savefig(out/f'{name}.{ext}',dpi=120,facecolor='white',metadata={'Date':None} if ext=='svg' else {})
    plt.close(fig)
def axes_style(a,fmt='%.1f'):
    a.tick_params(length=0,labelcolor=sub,pad=6,labelsize=10.5)
    a.set_axisbelow(True)
    a.grid(axis='y',color=grid,linewidth=.9)
    a.yaxis.set_major_formatter(FormatStrFormatter(fmt))
    a.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
def draw(a,v,style=0):
    c,m,ls=[(teal,'o','-'),(gold,'s','--'),(ink,'D','-')][style]
    x=v.similarity.to_numpy()
    y=v.estimate.to_numpy()
    a.errorbar(x,y,yerr=np.vstack([y-v.lower,v.upper-y]),fmt=m,ls=ls,ms=6 if style!=1 else 7,
        mew=1.45,mec=c,mfc=c if style!=1 else 'white',color=c,linewidth=2 if style!=1 else 1.5,
        ecolor=c,elinewidth=1.2,capsize=3,capthick=1.2,zorder=4 if style==0 else 2)
def label(fig,x,y,s,size=12,color=ink,bold=False,**kw):
    fig.text(x,y,s,fontsize=size,color=color,weight='bold' if bold else 'normal',**kw)
def legend(fig,x,y,labels=('PIE','Training mean')):
    handles=[Line2D([],[],color=teal,marker='o',lw=2.1,ms=6),
             Line2D([],[],color=gold,marker='s',lw=1.6,ls='--',ms=7,mec=gold,mew=1.4,mfc='white')]
    fig.legend(handles,labels,loc='upper left',bbox_to_anchor=(x,y),frameon=False,ncol=2,
               fontsize=11.5,labelcolor=ink,columnspacing=1.5,borderaxespad=0)
def heading(fig,title,subtitle):
    label(fig,.048,.916,title,19,ink,True)
    label(fig,.049,.858,subtitle,11.5,sub)
def panel_label(fig,p,x,y):
    d={'A':'Day 6  ·  Essential screen','C':'Day 8  ·  Genome-wide screen'}
    n=subset(p).unit_count.sum()
    label(fig,x,y,d[p],12,ink,True)
    label(fig,x,y-.041,f'{"Development" if p=="A" else "Replication"}   /   {n:,} perturbations',10.5,sub)
def accuracy(panels):
    fig=plt.figure(figsize=(11,6.6))
    heading(fig,'PIE accuracy by agreement across training responses',
        'K562  /  Cosine between predicted and measured expression shifts, excluding the perturbed gene')
    legend(fig,.049,.823)
    left=[.095,.57] if len(panels)==2 else [.12]
    for panel,x in zip(panels,left):
        width=.39 if len(panels)==2 else .79
        panel_label(fig,panel,x,.704)
        a=fig.add_axes([x,.232,width,.394])
        axes_style(a)
        for style,method in [(1,'mean'),(0,'pie')]:draw(a,subset(panel,method),style)
        a.set(xlim=(.715,-.035),xticks=[.6,.4,.2,0],ylim=(-.05,.70),yticks=np.arange(0,.7,.1))
        if panel=='A':a.set_ylabel('Mean cosine',color=ink,labelpad=9)
    label(fig,.52,.129,'Projected agreement     (higher to lower)',11.5,ink,True,ha='center')
    label(fig,.049,.055,'Points show tenths of the panel at their mean similarity. Bars show pointwise 95% intervals across perturbations.',10,sub)
    save(fig,'accuracy')
def diagnostics(panels):
    fig=plt.figure(figsize=(11,7.6))
    heading(fig,'Where the two predictors differ',
            'Top panels show paired differences in cosine. Lower panels show error in the size of the expression shifts.')
    legend(fig,.05,.826)
    for p,x in zip(panels,[.10,.57]):
        panel_label(fig,p,x,.728)
        for i,(y,fmt) in enumerate([(.478,'%.2f'),(.19,'%.2f')]):
            a=fig.add_axes([x,y,.386,.176])
            axes_style(a,fmt)
            if i==0:
                a.axhline(0,color=sub,lw=1.4)
                draw(a,subset(p,'advantage',5),2)
                a.tick_params(labelbottom=False)
                a.set_ylim(-.12,.12)
                a.set_yticks([-.10,-.05,0,.05,.10])
                title='PIE − mean'
            else:
                draw(a,subset(p,'mean_rmse',5),1)
                draw(a,subset(p,'rmse',5),0)
                a.set_ylim(0,.18)
                a.set_yticks([0,.05,.1,.15])
                title='Mean RMSE'
            a.set(xlim=(.67,-.04),xticks=[.6,.4,.2,0])
            if p=='A':a.set_ylabel(title,color=ink,labelpad=9)
    label(fig,.52,.095,'Projected agreement     (higher to lower)',11.5,ink,True,ha='center')
    label(fig,.049,.033,'Fifths with 95% pointwise intervals. Positive differences favor PIE. Lower root mean square error is better.',10,sub)
    save(fig,'paired_and_error')
def basal():
    fig=plt.figure(figsize=(9.2,5.5))
    heading(fig,'Basal expression match in the day-6 screen','K562  /  Secondary hypothesis, development only   •   698 perturbations')
    legend(fig,.048,.811)
    a=fig.add_axes([.118,.25,.82,.43])
    axes_style(a)
    draw(a,subset('A','mean',10,'basal'),1);draw(a,subset('A','pie',10,'basal'),0)
    a.set(ylim=(0,.60),yticks=np.arange(0,.6,.1),xticks=[.9,.8,.7,.6,.5],xlim=(.98,.44))
    a.set_ylabel('Mean cosine',color=ink,labelpad=9)
    label(fig,.52,.132,'Basal expression match     (higher to lower)',11.5,ink,True,ha='center')
    label(fig,.048,.047,'Each point shows one tenth of the panel. Intervals are pointwise 95% across perturbations.',10,sub)
    save(fig,'basal_match')
if __name__=='__main__':
    import sys
    chosen=['A'] if '--development' in sys.argv else ['A','C']
    accuracy(chosen);basal()
    if len(chosen)>1:diagnostics(chosen)
