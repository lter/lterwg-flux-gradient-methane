import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9})
INK='#1f1f1e'; MUTED='#6b6b68'; GRID='#e6e5e1'
CL=['strong sink','weak sink','weak source','strong source']
COL=dict(zip(CL,['#184f95','#4f8fd4','#e0705f','#9c2320']))
LS={'strong sink':(0,(4,2)),'weak sink':'-','weak source':'-','strong source':(0,(4,2))}
LW={'strong sink':1.4,'weak sink':2.2,'weak source':2.2,'strong source':1.4}
H=pd.concat([pd.read_csv('site_hour.csv').query("method=='EC'"),pd.read_csv('site_hour_gradient.csv').query("method=='GF'")]); M=pd.concat([pd.read_csv('site_month.csv').query("method=='EC'"),pd.read_csv('site_month_gradient.csv').query("method=='GF'")])
def agg(T,k,v,m): 
    x=T[T.method==m]; return x.groupby(['cls',k])[v].agg(['mean','sem','count']).reset_index(), x.groupby('cls').SITE_ID.nunique()
fig,axs=plt.subplots(2,3,figsize=(15,8.4),gridspec_kw=dict(hspace=0.5,wspace=0.32))
for r,m in enumerate(['EC','GF']):
    lab='EC' if m=='EC' else 'GF, gradient term'
    # flux, weak classes
    ax=axs[r,0]; a,ns=agg(H,'hour','med',m)
    for c in ['weak sink','weak source']:
        q=a[a.cls==c]; ax.plot(q.hour,q['mean'],color=COL[c],lw=LW[c],ls=LS[c],label=f'{c[0].upper()+c[1:]} sites ({ns.get(c,0)})')
        ax.fill_between(q.hour,q['mean']-q['sem'],q['mean']+q['sem'],color=COL[c],alpha=0.15,lw=0)
    ax.axhline(0,color=MUTED,lw=0.8); ax.set_ylabel('Median CH₄ flux (nmol m⁻² s⁻¹)',color=INK)
    ax.set_title(f"{'AD'[r]}  {lab}: diel flux, weak sites",loc='left',fontweight='bold',fontsize=10.5,color=INK)
    # source share diel
    ax2=axs[r,1]; a,ns=agg(H,'hour','p',m)
    for c in CL:
        q=a[a.cls==c]
        if len(q)==0: continue
        ax2.plot(q.hour,q['mean'],color=COL[c],lw=LW[c],ls=LS[c],label=f'{c[0].upper()+c[1:]} ({ns.get(c,0)})')
        ax2.fill_between(q.hour,q['mean']-q['sem'],q['mean']+q['sem'],color=COL[c],alpha=0.12,lw=0)
    ax2.set_title(f"{'BE'[r]}  {lab}: diel source share",loc='left',fontweight='bold',fontsize=10.5,color=INK)
    # seasonal
    ax3=axs[r,2]; a,ns=agg(M,'month','p',m)
    for c in CL:
        q=a[a.cls==c]
        if len(q)==0: continue
        ax3.plot(q.month,q['mean'],color=COL[c],lw=LW[c],ls=LS[c],marker='o',ms=3.5,label=f'{c[0].upper()+c[1:]} ({ns.get(c,0)})')
        ax3.fill_between(q.month,q['mean']-q['sem'],q['mean']+q['sem'],color=COL[c],alpha=0.12,lw=0)
    ax3.set_title(f"{'CF'[r]}  {lab}: seasonal source share",loc='left',fontweight='bold',fontsize=10.5,color=INK)
    for ax in (ax2,ax3):
        ax.axhline(0.5,color=MUTED,lw=0.8,ls=':'); ax.set_ylim(0.05,0.95); ax.set_ylabel('Share of half-hours with source flux',color=INK)
    for ax in (axs[r,0],ax2):
        ax.set_xlim(0,23); ax.set_xticks([0,6,12,18,23]); ax.set_xlabel('Hour (local solar time)',color=INK)
        if m=='GF': ax.axvspan(6,9,color='#f1efe9',zorder=0)
    ax3.set_xticks(range(1,13)); ax3.set_xticklabels(list('JFMAMJJASOND')); ax3.set_xlabel('Month',color=INK)
    for ax in axs[r]:
        ax.grid(axis='y',color=GRID,lw=0.7); ax.tick_params(colors=MUTED,length=0); [ax.spines[s].set_visible(False) for s in ['top','right']]
        [ax.spines[s].set_color(GRID) for s in ['left','bottom']]
        ax.legend(frameon=False,fontsize=8,loc='upper left' if ax is not axs[r,0] else 'upper right',ncol=2 if ax is not axs[r,0] else 1)
axs[1,0].text(7.5,axs[1,0].get_ylim()[1]*0.92,'06–09 h',ha='center',fontsize=8,color=MUTED)
fig.text(0.01,-0.01,"Lines are means across sites of each site's hourly or monthly value (≥ 20 observed half-hours); ribbons ±1 SE across sites; legends give site counts. Strong classes dashed.\n"
         "GF panels exclude the within-canopy storage term, matching EC turbulent fluxes. Shading marks 06–09 h. Flux panels show weak sites only.",fontsize=8,color=MUTED)
fig.savefig('fig2_diel_seasonal_v2.png',dpi=200,bbox_inches='tight',facecolor='white')
