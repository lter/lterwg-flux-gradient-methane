"""
figures/fig2.py -- Fig. 2 (diel and seasonal patterns of total CH4 flux by site class). Ported from
workflows/depreciaded/2026-12-17/workflows/review_stage1/figures_final/scripts/fig2_style.py; reads OUT/figdata/ from fig_data.py. Writes OUT/figures/fig2_diel_seasonal_total.png.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
OUT = os.environ.get('OUT', 'revision_v3'); D = os.path.join(OUT, 'figdata'); FIG = os.path.join(OUT, 'figures'); os.makedirs(FIG, exist_ok=True)
import figstyle as S; S.apply()
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
CL=S.CL; COL=S.CLASS
LS={'strong sink':(0,(4,2)),'weak sink':'-','weak source':'-','strong source':(0,(4,2))}
LW={'strong sink':1.2,'weak sink':1.9,'weak source':1.9,'strong source':1.2}
H=pd.read_csv(f'{D}/site_hour.csv'); M=pd.read_csv(f'{D}/site_month.csv')
def agg(T,k,v,m):
    x=T[T.method==m]; return x.groupby(['cls',k])[v].agg(['mean','sem']).reset_index(), x.groupby('cls').SITE_ID.nunique()
fig,axs=plt.subplots(2,3,figsize=(S.W,5.4),gridspec_kw=dict(hspace=0.55,wspace=0.42,left=0.08,right=0.99,top=0.94,bottom=0.2))
L=iter('abcdef'); nsites={}
for r,m in enumerate(['EC','GF']):
    ax=axs[r,0]; a,ns=agg(H,'hour','med',m); nsites[m]=ns
    for c in ['weak sink','weak source']:
        q=a[a.cls==c]; ax.plot(q.hour,q['mean'],color=COL[c],lw=LW[c],ls=LS[c]); ax.fill_between(q.hour,q['mean']-q['sem'],q['mean']+q['sem'],color=COL[c],alpha=0.18,lw=0)
    ax.axhline(0,color='#8a8a86',lw=0.7); ax.set_ylabel('CH₄ flux (nmol m⁻² s⁻¹)')
    S.title(ax,next(L),f'{m} flux, weak sites')
    ax2=axs[r,1]; a,_=agg(H,'hour','p',m)
    for c in CL:
        q=a[a.cls==c]
        if len(q): ax2.plot(q.hour,q['mean'],color=COL[c],lw=LW[c],ls=LS[c]); ax2.fill_between(q.hour,q['mean']-q['sem'],q['mean']+q['sem'],color=COL[c],alpha=0.12,lw=0)
    S.title(ax2,next(L),f'{m} by hour')
    ax3=axs[r,2]; a,_=agg(M,'month','p',m)
    for c in CL:
        q=a[a.cls==c]
        if len(q): ax3.plot(q.month,q['mean'],color=COL[c],lw=LW[c],ls=LS[c],marker='o',ms=2.5); ax3.fill_between(q.month,q['mean']-q['sem'],q['mean']+q['sem'],color=COL[c],alpha=0.12,lw=0)
    S.title(ax3,next(L),f'{m} by month')
    for ax in (ax2,ax3): ax.axhline(0.5,color='#8a8a86',lw=0.7,ls=':'); ax.set_ylim(0.05,0.95); ax.set_ylabel('Source share')
    for ax in (axs[r,0],ax2):
        ax.set_xlim(0,23); ax.set_xticks([0,6,12,18,23]); ax.set_xlabel('Hour'); ax.axvspan(6,9,color='#eeece6',zorder=0)
    ax3.set_xticks(range(1,13)); ax3.set_xticklabels(list('JFMAMJJASOND')); ax3.set_xlabel('Month')
    for ax in axs[r]: ax.grid(axis='y',color=S.GRID,lw=0.6)
S.callout(axs[1,1],0.5,0.04,'Morning dip: storage venting',ha='center',va='bottom')
S.callout(axs[0,2],0.5,0.03,'Weak sources > 0.5, weak\nsinks < 0.5 in every month',ha='center',va='bottom',fs=S.FS-1.5)
lab=lambda c:f"{c} (EC {nsites['EC'].get(c,0)}, GF {nsites['GF'].get(c,0)})"
h=[Line2D([],[],color=COL[c],lw=LW[c],ls=LS[c],label=lab(c)) for c in CL]
fig.legend(handles=h,loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(0.53,0.0),handlelength=2.2,columnspacing=1.2,fontsize=S.FS-1)
fig.savefig(os.path.join(FIG,'fig2_diel_seasonal_total.png')); print('ok')
