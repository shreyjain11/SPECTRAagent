"""Rebuild the website figures from compact condition summaries and curve CSVs."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter, MaxNLocator
ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'results'
F=ROOT/'figures'
F.mkdir(exist_ok=True)
NAVY='#12283e'
TEAL='#00766e'
ORANGE='#b84b18'
MUTED='#4b6073'
GRID='#d9e2e8'
VIOLET='#665398'
DATA={'A':'Arc VCC · H1','B':'Replogle · K562'}
def summaries():
    return {k:json.loads((R/f'{k}_stats.json').read_text()) for k in DATA if (R/f'{k}_stats.json').exists()}
def setup():
    plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
       'axes.spines.left':False,'axes.edgecolor':GRID,'axes.labelcolor':NAVY,'text.color':NAVY,
       'xtick.color':MUTED,'ytick.color':MUTED,'axes.titlesize':13,'font.size':10.5,'xtick.major.size':0,
       'ytick.major.size':0,'xtick.major.pad':8,'ytick.major.pad':6,'svg.fonttype':'none',
       'svg.hashsalt':'cellgemma-study-1','savefig.facecolor':'white'})
def top(fig,title,desc):
    fig.text(.047,.934,title,fontsize=18,weight='bold',va='top')
    fig.text(.047,.864,desc,fontsize=11.5,color=MUTED,va='top')
def save(fig,name):
    for ext in ['png','svg']:
        fig.savefig(F/(name+'.'+ext),dpi=120,metadata={'Date':None} if ext=='svg' else {})
    plt.close(fig)
def curve(summary,grid):
    fig,axes=plt.subplots(1,len(summary),figsize=(10,5.8),squeeze=False,sharey=True)
    fig.subplots_adjust(left=.095,right=.966,top=.675,bottom=.25,wspace=.17)
    top(fig,'Direction accuracy by historical consistency',
        f'{grid} readout groups in each screen, ordered by decreasing similarity to a consistent shift')
    leg=[]
    for j,(k,st) in enumerate(summary.items()):
        ax=axes[0,j]
        data=pd.read_csv(R/f'{k}_curve.csv')
        for name,color,mark,style in [('Archive mean',ORANGE,'s',(0,(3,2))),('CellGemma',TEAL,'o','-')]:
            g=data[(data.method==name)&(data.grid==grid)&(data.metric=='BA')].sort_values('level')
            x=g.proximity.to_numpy()
            y=g['mean'].to_numpy()
            ax.fill_between(x,g.lo,g.hi,color=color,alpha=.10,lw=0)
            ax.plot(x,y,marker=mark,ls=style,color=color,lw=2.2,ms=6.2 if grid==5 else 4.8,
                    mec=color,mfc=color if name=='CellGemma' else 'white',mew=1.4)
            if not j:leg.insert(0,Line2D([0],[0],ls=style,lw=2.2,color=color,label=name,marker=mark,
                                      mfc=color if name=='CellGemma' else 'white',mec=color))
        ax.axhline(.5,color=MUTED,lw=1,ls=(0,(2,4)))
        ax.invert_xaxis()
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        ax.set_axisbelow(True)
        ax.grid(axis='y',color=GRID,lw=.85)
        ax.set_title(DATA[k],loc='left',fontweight='bold',pad=30)
        ax.text(0,1.05,f"{st['units']} conditions  ·  {st['coverage']['eligible']:,} readouts",transform=ax.transAxes,color=MUTED)
        ax.set_xlabel('Mean historical cosine similarity',labelpad=10)
        if not j: ax.set_ylabel('Balanced direction accuracy',labelpad=9)
    fig.legend(handles=leg,loc='center left',bbox_to_anchor=(.038,.12),frameon=False,ncol=2,handlelength=3)
    fig.text(.95,.12,'Dotted line  50% chance',ha='right',va='center',color=MUTED,fontsize=10)
    fig.text(.047,.046,'Shading shows 95% intervals over conditions. Each screen uses its own historical reference.',color=MUTED,fontsize=10)
    save(fig,'accuracy' if grid==5 else 'resolution')
def checks(summary):
    lines=[('main','Main estimate'),('archive','Archive mean'),('prior','Packaged prior'),('abundance','Abundance adjusted'),
           ('half1','First cell half'),('half2','Second cell half'),('median_offset','Median centered'),
           ('paired_short','256 tokens · first 12'),('long','1,024 tokens · first 12'),('placebo','Control placebo')]
    fig,axes=plt.subplots(1,len(summary),figsize=(10,6.4),squeeze=False,sharex=True)
    fig.subplots_adjust(left=.245,right=.965,top=.716,bottom=.19,wspace=.12)
    top(fig,'How large is the accuracy gap?','Most consistent minus least consistent fifth, in percentage points')
    allrows=[]
    for j,(k,st) in enumerate(summary.items()):
        ax=axes[0,j]
        ax.set_title(DATA[k]+'  ·  n = '+str(st['units']),loc='left',fontweight='bold',pad=12)
        for i,(s,label) in enumerate(lines):
            if s in ('main','placebo'):v=st[s]
            elif s in ('archive','prior'):v=st['contrasts']['Archive mean' if s=='archive' else 'Packaged prior']
            elif s in st['controls']:v=st['controls'][s]
            else:continue
            allrows.append(dict(panel=k,display=label,**{a:v[a] for a in ['n','mean','lo','hi']}))
            color=TEAL if s=='main' else ORANGE if s in ('archive','prior') else VIOLET if s=='placebo' else NAVY
            ax.hlines(i,100*v['lo'],100*v['hi'],color=color,lw=2)
            ax.plot(100*v['mean'],i,'o',ms=7 if s=='main' else 5.4,color=color)
        ax.set_yticks(range(len(lines)),[t[1] for t in lines] if not j else ['']*len(lines))
        ax.set_ylim(len(lines)-.5,-.5)
        ax.axvline(0,color=MUTED,lw=1)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.grid(axis='x',color=GRID)
        ax.set_axisbelow(True)
        for edge in [.5,2.5,6.5,8.5]:ax.axhline(edge,color=GRID,lw=.8)
    fig.text(.047,.081,'Dots show mean differences with 95% intervals over conditions. The placebo uses 32 control pairs.',color=MUTED,fontsize=10)
    fig.text(.047,.041,'CellGemma uses a 256-token cap except in the longer run. The two baselines use no generation.',color=MUTED,fontsize=10)
    pd.DataFrame(allrows).to_csv(R/'gap_figure.csv',index=False)
    save(fig,'checks')
def global_plot(summary):
    fig,axes=plt.subplots(1,2,figsize=(10,5.0),squeeze=False)
    fig.subplots_adjust(left=.215,right=.965,top=.65,bottom=.22,wspace=.26)
    top(fig,'Accuracy across all matched readouts','One pooled forecast per condition, scored against a separate control group')
    rows=[]
    labels=[]
    for k,st in summary.items():
        for method in ['CellGemma','Archive mean','Packaged prior','Rotated']:
            for metric in ['BA','pearson']:
                d=st['methods'][method][metric]
                rows.append(dict(study=DATA[k],method=method,metric=metric,**d))
            labels.append(method)
    df=pd.DataFrame(rows)
    df.to_csv(R/'global_figure.csv',index=False)
    for i,(metric,title) in enumerate([('BA','Balanced direction accuracy'),('pearson','Pearson Δ')]):
        ax=axes[0,i]
        ax.set_title(title,loc='left',fontweight='bold',pad=20)
        q=df[df.metric==metric]
        yy=np.arange(len(q))+(np.arange(len(q))//4)*1.25
        for s,(_,row) in zip(yy,q.iterrows()):
            c=TEAL if row.method=='CellGemma' else ORANGE if row.method=='Archive mean' else MUTED
            ax.hlines(s,row.lo,row.hi,color=c,lw=2)
            ax.plot(row['mean'],s,'o',ms=6,color=c)
        ax.set_yticks(yy,labels if not i else ['']*len(labels))
        ax.set_ylim(yy[-1]+.6,-.45)
        if not i:
            for j,(k,st) in enumerate(summary.items()):
                ax.text(-.48,1.045 if j==0 else .51,DATA[k]+' · '+str(st['units']),transform=ax.transAxes,weight='bold',fontsize=10)
            ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=1))
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.grid(axis='x',color=GRID)
        ax.set_axisbelow(True)
        ax.axvline(.5 if i==0 else 0,color=MUTED,ls=':',lw=1)
    fig.text(.047,.075,'Bars show 95% intervals over conditions. Rotated predictions pair each forecast with another condition.',color=MUTED,fontsize=10)
    save(fig,'overall')
def classes(summary):
    fig,axes=plt.subplots(1,len(summary),figsize=(10,5.55),squeeze=False,sharey=True)
    fig.subplots_adjust(left=.092,right=.96,top=.67,bottom=.27,wspace=.16)
    top(fig,'Which directions are easier to recover?', 'Fraction predicted correctly among measured increases and decreases, with equal weight per condition')
    handles=[]
    rows=[]
    for j,(k,st) in enumerate(summary.items()):
        d=pd.read_csv(R/f'{k}_curve.csv')
        ax=axes[0,j]
        for t,label,color,m in [('up','Increases',TEAL,'o'),('down','Decreases',VIOLET,'D')]:
            z=d[(d.grid==5)&(d.method=='CellGemma')&(d.metric==t)].sort_values('level')
            rows.append(z)
            ax.fill_between(z.proximity,z.lo,z.hi,color=color,alpha=.1,lw=0)
            line,=ax.plot(z.proximity,z['mean'],color=color,marker=m,lw=2.3,ms=6,label=label)
            if not j:handles.append(line)
        ax.set_title(DATA[k]+'  ·  n = '+str(st['units']),loc='left',weight='bold',pad=13)
        ax.invert_xaxis()
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
        ax.set_xlabel('Mean historical cosine similarity',labelpad=10)
        ax.grid(axis='y',color=GRID)
        ax.axhline(.5,color=MUTED,ls=':',lw=1.3)
        ax.set_axisbelow(True)
        if not j:ax.set_ylabel('Direction recall',labelpad=9)
    fig.legend(handles=handles,loc='center left',bbox_to_anchor=(.035,.135),ncol=2,frameon=False)
    fig.text(.047,.05,'Shading shows 95% intervals. The primary balanced accuracy gives each direction half the weight.',color=MUTED,fontsize=10)
    pd.concat(rows).to_csv(R/'recall_figure.csv',index=False)
    save(fig,'recall')
def main():
    setup()
    s=summaries()
    for grid in [5,10]:curve(s,grid)
    checks(s)
    global_plot(s)
    classes(s)
if __name__=='__main__':main()
