import sys; sys.path.insert(0,'/home/claude/figstyle')
import figstyle as fs, pandas as pd, numpy as np, matplotlib.pyplot as plt
from scipy import stats
fs.apply(); O='/home/claude/supp/out/'
C=fs.CLASS
def cls(x): return pd.Series(np.select([x<=-1,x<0,x<=5],fs.CL[:3],fs.CL[3]),index=x.index)
# ---------- S2 storage
s=pd.read_csv('/home/claude/supp/gf_storage_site.csv').set_index('SITE_ID')
hh=pd.read_csv('/home/claude/supp/gf_storage_diel_site_hour.csv')
fig,ax=plt.subplots(1,3,figsize=(fs.W,2.6),constrained_layout=True)
a=ax[0]; a.scatter(s.canopyHeight_m,100*s.storage_frac,s=16,color=fs.NET,alpha=.8,lw=0)
r=stats.spearmanr(s.canopyHeight_m,s.storage_frac)[0]; a.set_xlabel('Canopy height (m)'); a.set_ylabel('Storage share of |flux| (%)')
a.text(.03,.95,f'ρ = {r:.2f}',transform=a.transAxes,va='top'); fs.title(a,'a','Storage vs canopy height')
a=ax[1]; ch=cls(s.total)!=cls(s.gradient)
lim=[-12,12]; a.plot(lim,lim,color=fs.GRID,lw=1,zorder=0); a.axhline(0,color=fs.GRID,lw=.6); a.axvline(0,color=fs.GRID,lw=.6)
a.scatter(s.gradient[~ch],s.total[~ch],s=16,color=fs.NET,lw=0,label='same class')
a.scatter(s.gradient[ch],s.total[ch],s=22,facecolor='none',edgecolor=fs.SOURCE,lw=1,label='class changes')
OFF={'BONA':(-28,8),'WREF':(4,8),'OAES':(-30,-10),'JERC':(4,-10),'UKFS':(4,2)}
for k in s.index[ch]: a.annotate(k,(s.gradient[k],s.total[k]),fontsize=6.5,xytext=OFF.get(k,(3,2)),textcoords='offset points')
a.set_xlim(lim);a.set_ylim(lim); a.set_xlabel('Gradient-only flux (mg C m⁻² d⁻¹)'); a.set_ylabel('Total flux (mg C m⁻² d⁻¹)')
a.legend(frameon=False,loc='lower right'); fs.title(a,'b','Total vs gradient-only')
a=ax[2]; p=hh.pivot(index='h',columns='SITE_ID',values='CH4_storage_mgC_30min')
a.plot(p.index,p.values,color=fs.GRID,lw=.6); a.plot(p.index,p.median(axis=1),color=fs.NET,lw=2)
a.axhline(0,color='#9a9994',lw=.6); a.set_ylim(-15,15); a.set_xlabel('Hour (local solar time)'); a.set_ylabel('Storage flux (mg C m⁻² d⁻¹)')
a.set_xticks([0,6,12,18,24]); fs.title(a,'c','Diel storage flux')
fig.savefig(O+'SFig2_storage.png'); plt.close()
# ---------- S3 fill sources
f=pd.read_csv('/home/claude/supp/gf_fill_source_by_site.csv')
p=f.pivot_table(index='SITE_ID',columns='fill_source_label',values='pct_halfhour_slots',fill_value=0)
order=['Observed','Site-month-hour','Site-season-hour','Site-biseason-hour','Site-annual-hour','Site annual mean']
p=p[[c for c in order if c in p]].sort_values('Observed',ascending=False)
cols=['#3a3a38','#5b9bd5','#9cc3e6','#c9ddf0','#e3e2de','#f2f1ee']
fig,a=plt.subplots(figsize=(fs.W,3.0),constrained_layout=True)
bot=np.zeros(len(p))
for c,cc in zip(p.columns,cols): a.bar(range(len(p)),p[c],bottom=bot,color=cc,width=.85,label=c,edgecolor='white',lw=.3); bot+=p[c].values
a.set_xticks(range(len(p))); a.set_xticklabels(p.index,rotation=90,fontsize=6.5); a.set_ylabel('Half-hour slots (%)'); a.set_ylim(0,100); a.set_xlim(-.6,len(p)-.4)
a.legend(ncol=6,frameon=False,loc='lower center',bbox_to_anchor=(.5,1.0),fontsize=7)
fig.savefig(O+'SFig3_fill_sources.png'); plt.close()
# ---------- S4 ERA5 vs LUT
e=pd.read_csv('/home/claude/supp/gf_era5_vs_lut.csv')
x=e.flux_scaled_daily_annual_gC_m2_yr; y=e.mean_era5_gapfilled_annual_budget_gC_m2_yr
fig,a=plt.subplots(figsize=(3.4,3.2),constrained_layout=True)
lo,hi=min(x.min(),y.min())-.5,max(x.max(),y.max())+.5
a.plot([lo,hi],[lo,hi],color=fs.GRID,lw=1,zorder=0); a.axhline(0,color=fs.GRID,lw=.6); a.axvline(0,color=fs.GRID,lw=.6)
unc=e.sign_sensitivity_class.str.contains('uncertain')
a.scatter(x[~unc],y[~unc],s=16,color=fs.NET,lw=0,label='sign stable')
a.scatter(x[unc],y[unc],s=22,facecolor='none',edgecolor=fs.SOURCE,lw=1,label='sign uncertain (bootstrap)')
for i in e.index[unc]: a.annotate(e.SITE_ID[i],(x[i],y[i]),fontsize=6.5,xytext=(3,2),textcoords='offset points')
a.set_xlabel('Lookup-table annual budget (g C m⁻² yr⁻¹)'); a.set_ylabel('ERA5-Land RF annual budget (g C m⁻² yr⁻¹)')
a.text(.03,.95,f'ρ = {stats.spearmanr(x,y)[0]:.2f}\nsign agrees at {(np.sign(x)==np.sign(y)).sum()} of {len(e)} sites',transform=a.transAxes,va='top')
a.legend(frameon=False,loc='lower right',fontsize=7)
fig.savefig(O+'SFig4_era5_vs_lookup.png'); plt.close()
# ---------- S9 GF ensemble-member spread
M=pd.read_csv('/home/claude/unc/member_means.csv'); M['dev']=(M.member_mean-M.groupby('SITE_ID').member_mean.transform('mean'))*12.011*86400/1000
d=pd.read_csv('/home/claude/matrix_memo/matrix_site_data.csv'); g=d[d.method=='GF'][['SITE_ID','flux','cls']]
x=M.merge(g,on='SITE_ID'); x['f']=x.flux+x.dev
o=g[g.SITE_ID.isin(x.SITE_ID)].sort_values('flux').reset_index(drop=True); pos=dict(zip(o.SITE_ID,range(len(o))))
fig,a=plt.subplots(figsize=(fs.W,3.2),constrained_layout=True)
a.axhline(0,color='#9a9994',lw=.6); a.axhspan(-1,5,color='#f2f1ee',zorder=0,lw=0)
a.scatter(x.SITE_ID.map(pos),x.f,s=10,facecolor='none',edgecolor=fs.NET,lw=.6,label='ensemble member')
for c in fs.CL:
    k=o.cls==c; a.scatter(o.index[k],o.flux[k],s=22,color=C[c],zorder=3,label=c)
a.set_yscale('symlog',linthresh=1); a.set_xticks(range(len(o))); a.set_xticklabels(o.SITE_ID,rotation=90,fontsize=6.5)
a.set_ylabel('Site-mean CH₄ flux (mg C m⁻² d⁻¹)'); a.set_xlim(-.7,len(o)-.3); a.legend(frameon=False,fontsize=7,ncol=5,loc='upper left')
fig.savefig(O+'SFig9_gf_sensitivity.png'); plt.close()
# ---------- S10 uncertainty components
u=pd.read_csv('/home/claude/rem/global_uncertainty_components_v3.csv')
lab={'Model coefficients (site-group bootstrap)':'Model coefficients','MeMo soil-sink class values':'MeMo class values',
 'Within-site GF ensemble spread (pairs × approaches)':'GF ensemble spread within sites','Interannual (years resampled within sites)':'Interannual variability',
 'WAD2M overlap rule':'WAD2M overlap rule','Extrapolation outside site domain':'Zero enhancement outside AOA','Tropical extrapolation':'Zero enhancement in tropics'}
rows=[(lab[c],lo,hi) for c,lo,hi in zip(u.component,u.net_lo,u.net_hi)]+[('Combined (coefficients, MeMo, years, GF spread)',13.1,92.9)]
fig,a=plt.subplots(figsize=(fs.W,2.9),constrained_layout=True)
for i,(n,lo,hi) in enumerate(rows[::-1]):
    col=fs.SOURCE if 'Zero' in n else fs.NET
    a.plot([lo,hi],[i,i],color=col,lw=5,solid_capstyle='butt',alpha=.85)
a.axvline(51.5,color=fs.NET,ls='--',lw=.8); a.axvline(0,color='#9a9994',lw=.6)
a.axvspan(-43.3,-28.7,color=fs.SOIL,alpha=.15,lw=0)
a.text(-36,len(rows)-.3,'soil sink\nalone',ha='center',va='top',fontsize=7,color=fs.SOIL)
a.text(53,len(rows)-.55,'central +51.5',fontsize=7)
a.set_yticks(range(len(rows))); a.set_yticklabels([r[0] for r in rows[::-1]]); a.set_xlabel('Net upland CH₄ (Tg CH₄ yr⁻¹)'); a.set_xlim(-50,115)
fig.savefig(O+'SFig10_budget_uncertainty.png'); plt.close()
# ---------- S11 WAD2M
m=pd.read_csv('/home/claude/wad2m/site_wad2m_monthly.csv'); gg=m.groupby('SITE_ID').Fw
fq=(gg.apply(lambda v:(v>.1).mean())*100).rename('f10')
x=d.set_index('SITE_ID').join(fq).dropna(subset=['Fw_mean'])
fig,ax=plt.subplots(2,2,figsize=(fs.W,5.4),constrained_layout=True)
for a,col,lab,t in [(ax[0,0],'Fw_mean','Mean inundated fraction (%)','a'),(ax[0,1],'Fw_max','Maximum monthly inundated fraction (%)','b')]:
    for c in fs.CL:
        k=x.cls==c; a.scatter(100*x[col][k],x.flux[k],s=16,color=C[c],lw=0,label=c)
    a.set_yscale('symlog',linthresh=1); a.axhline(0,color='#9a9994',lw=.6)
    r=stats.spearmanr(x[col],x.flux); a.text(.97,.95,f'ρ = {r[0]:.2f}, p = {r[1]:.2f}',transform=a.transAxes,ha='right',va='top')
    a.set_xlabel(lab); a.set_ylabel('Site-mean CH₄ flux (mg C m⁻² d⁻¹)')
    for j,s_ in enumerate(x[col].nlargest(4).index): a.annotate(s_,(100*x.loc[s_,col],x.loc[s_,'flux']),fontsize=6.5,xytext=(3,2+6*(j%2)),textcoords='offset points')
    fs.title(a,t,'Mean inundation' if t=='a' else 'Peak inundation')
ax[0,0].legend(frameon=False,fontsize=7,loc='lower right')
a=ax[1,0]; z=x[x.f10>0].sort_values('f10',ascending=False)
a.bar(range(len(z)),z.f10,color=[C[c] for c in z.cls],width=.75)
a.set_xticks(range(len(z))); a.set_xticklabels(z.index,rotation=90,fontsize=6.5); a.set_ylabel('Months with > 10% inundated (%)')
fs.title(a,'c','Inundation frequency')
a=ax[1,1]
a.scatter(x.sm_rz,100*x.Fw_mean,s=16,color=fs.WET,lw=0); r=stats.spearmanr(x.sm_rz,x.Fw_mean,nan_policy='omit')
a.text(.97,.95,f'ρ = {r[0]:.2f}, p = {r[1]:.2f}',transform=a.transAxes,ha='right',va='top')
a.set_xlabel('Root-zone soil moisture (m³ m⁻³)'); a.set_ylabel('Mean inundated fraction (%)'); fs.title(a,'d','Grid inundation vs soil wetness')
fig.savefig(O+'SFig11_wad2m.png'); plt.close()
print('ok')
