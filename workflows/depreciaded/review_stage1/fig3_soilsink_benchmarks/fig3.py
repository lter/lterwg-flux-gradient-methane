import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':0.6})
COL={'strong sink':'#2166ac','weak sink':'#92c5de','weak source':'#f4a582','strong source':'#b2182b'}
ZONE=[(-1e4,-1,'#2166ac'),(-1,0,'#92c5de'),(0,5,'#f4a582'),(5,1e4,'#b2182b')]
CH='#4d4d4d'; MEMO='#1b7837'
c=pd.read_csv('smud_upland_chambers.csv')
m=pd.read_csv('/home/claude/memo/sites_memo.csv'); m=m[~m.SITE_ID.isin(['KONA','US-JRn'])]
E=['Forest','Grassland','Shrubland','All']; LAB={'Forest':'Forest','Grassland':'Grassland\n& savanna','Shrubland':'Shrubland & dryland','All':'All uplands'}
fig,(a,b)=plt.subplots(1,2,figsize=(7.2,4.9),gridspec_kw=dict(width_ratios=[1.45,1],wspace=0.32),constrained_layout=False)
fig.subplots_adjust(left=0.15,right=0.98,top=0.9,bottom=0.2)
rng=np.random.default_rng(2)
for ax in (a,b):
    for lo,hi,col in ZONE: (ax.axvspan if ax is a else ax.axvspan)(lo,hi,color=col,alpha=0.10,lw=0)
    ax.axvline(0,color='#666',lw=0.6,ls='--'); ax.set_xscale('symlog',linthresh=1); ax.set_xlim(-12,90)
    ax.set_xticks([-10,-1,0,1,10,50]); ax.set_xticklabels(['−10','−1','0','1','10','50'])
yt=[];yl=[]
for i,e in enumerate(E):
    y0=-i*4
    cc=c if e=='All' else c[c.eco==e]; mm=m if e=='All' else m[m.EcoType==e]
    # chambers
    y=y0+1
    a.boxplot(cc.flux,positions=[y],orientation='horizontal',widths=0.6,showfliers=False,patch_artist=True,
              boxprops=dict(facecolor='white',edgecolor=CH,lw=0.8),medianprops=dict(color=CH,lw=1.4),whiskerprops=dict(color=CH,lw=0.8),capprops=dict(color=CH,lw=0.8))
    a.scatter(cc.flux,y+rng.uniform(-.25,.25,len(cc)),s=2,color=CH,alpha=0.25,lw=0,zorder=1)
    # MeMo
    y=y0
    a.scatter(mm.soil_sink_MeMo2,y+rng.uniform(-.2,.2,len(mm)),marker='D',s=10,color=MEMO,edgecolor='white',lw=0.3,zorder=3)
    a.plot([mm.soil_sink_MeMo2.median()]*2,[y-.35,y+.35],color=MEMO,lw=1.4)
    # towers
    y=y0-1
    for meth,mk in [('GF','o'),('EC','^')]:
        t=mm[mm.method==meth]; a.scatter(t.flux,y+rng.uniform(-.25,.25,len(t)),marker=mk,s=14,c=[COL[k] for k in t.cls],edgecolor='#333',lw=0.3,zorder=3)
    a.plot([mm.flux.median()]*2,[y-.38,y+.38],color='#111',lw=1.4)
    yt+= [y0+1,y0,y0-1]; yl+=[f'Chambers (n = {len(cc)})','MeMo soil sink',f'Towers (n = {len(mm)})']
    a.text(0.01,y0+1.75,LAB[e].replace('\n',' '),transform=a.get_yaxis_transform(),ha='left',va='center',fontsize=7,fontweight='bold')
    if i: a.axhline(y0+2.3,color='#bbb',lw=0.5)
a.set_yticks(yt); a.set_yticklabels(yl,fontsize=6.5); a.set_ylim(-13.6,3.2)
a.set_xlabel('CH₄ flux (mg C m⁻² d⁻¹)')
a.set_title('A  Ecosystem flux vs soil-sink estimates',loc='left',fontweight='bold',fontsize=8.5,x=-0.3)
# B ECDF
def ecdf(x): x=np.sort(np.asarray(x)); return x,np.arange(1,len(x)+1)/len(x)
for x,lab,col,ls in [(c.flux,f'Chambers (n = {len(c)})',CH,'-'),(m.soil_sink_MeMo2,'MeMo soil sink at towers',MEMO,'-'),(m.flux,'Towers, all (n = 71)','#111','-'),
                     (m[m.method=='GF'].flux,'Towers, GF (n = 42)','#111',':'),(m[m.method=='EC'].flux,'Towers, EC (n = 29)','#111','--')]:
    xs,ys=ecdf(x); b.step(xs,ys,where='post',color=col,ls=ls,lw=1.3 if ls=='-' else 1,label=lab)
b.set_ylim(0,1.0); b.set_ylabel('Cumulative share'); b.set_xlabel('CH₄ flux (mg C m⁻² d⁻¹)')
b.legend(frameon=False,fontsize=6.2,loc='upper center',bbox_to_anchor=(0.45,-0.13),ncol=2,columnspacing=0.8,handlelength=1.8)
for lo,hi,col in ZONE[:]: pass
for x,t in [(-4,'strong\nsink'),(-0.5,'weak\nsink'),(2.2,'weak\nsource'),(25,'strong\nsource')]:
    b.text(x,1.01,t,ha='center',va='bottom',fontsize=5.8,color='#444',transform=b.get_xaxis_transform())
b.set_title('B  All uplands',loc='left',fontweight='bold',fontsize=8.5,pad=20)
fig.savefig('fig3_benchmarks.png',dpi=300); print('ok')
