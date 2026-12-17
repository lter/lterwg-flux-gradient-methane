import sys; sys.path.insert(0,'/home/claude/figstyle')
import figstyle as fs, matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
fs.apply()
fig,ax=plt.subplots(figsize=(fs.W,6.4)); ax.set_xlim(0,100); ax.set_ylim(0,100); ax.axis('off')
C={'in':'#e8eef5','prod':'#fdf3d9','ana':'#e6f2ee'}; E={'in':'#5b7fa6','prod':'#c9a227','ana':'#2e8b6e'}
G='#6d6b66'
def box(x,y,w,h,title,body,k):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.3,rounding_size=1.0',fc=C[k],ec=E[k],lw=1))
    ax.text(x+0.8,y+h-0.9,title,fontsize=7.2,fontweight='bold',va='top',color=fs.INK)
    ax.text(x+0.8,y+h-4.4,body,fontsize=6.0,va='top',color=fs.INK,linespacing=1.22)
    return (x,y,w,h)
def A(p,q,ls='-'): ax.annotate('',q,p,arrowprops=dict(arrowstyle='-|>',color=G,lw=0.9,ls=ls,shrinkA=0,shrinkB=0))
def L(pts,ls='-'): ax.plot([p[0] for p in pts],[p[1] for p in pts],color=G,lw=0.9,ls=ls)
X1,W1=0.5,28; X2,W2=34.5,30; X3,W3=70,29.5
for x,t in [(X1,'Data'),(X2,'Flux products'),(X3,'Analyses and outputs')]: ax.text(x,100,t,fontsize=8.5,fontweight='bold',va='top')
gf=box(X1,76,W1,18.5,'NEON gradient flux (GF)','42 upland sites, 2021–2026\nCH₄ profiles at 0.1 Hz;\nMBR, AE and WP methods;\nheight pairs reliable for CO₂;\n+ storage below pair height','in')
ec=box(X1,58,W1,13.5,'Eddy-covariance towers (EC)','29 upland towers (AmeriFlux,\nFLUXNET-CH₄), 2008–2026\nFCH₄ + storage (SCH₄)','in')
va=box(X1,22,W1,13,'Validation towers','SE-Sto, SE-Svb, US-Uaf:\nEC and CH₄ profiles,\nprocessed as at NEON','in')
t=box(X2,81,W2,13.5,'30-min total CH₄ flux','turbulent + storage, 71 upland sites;\nobserved half-hours:\nGF 3.5%, EC 36%','prod')
od=box(X2,64,W2,13,'Observed days and months','day: ≥ 6 half-hours (GF),\n≥ 50% (EC); month: ≥ 10%\nof half-hours','prod')
bm=box(X2,47,W2,13,'Balanced site means','site-month-hour → month → site;\nsite class (strong or weak\nsink or source)','prod')
gp=box(X2,22,W2,20,'Gap-filled fluxes','lookup table → daily product;\nERA5-Land random forest →\nannual and monthly fluxes;\nchecked without the site CH₄\npredictor (Suppl. Note 2)','prod')
d1=box(X3,81,W3,13.5,'Source and sink days','share of source days, switching,\ndiel and seasonal (Figs 1–2);\ndrivers (Suppl. Note 1)','ana')
f3=box(X3,66,W3,11.5,'Tower flux vs soil sink','chamber records and MeMo by\necosystem type (Fig. 3)','ana')
en=box(X3,46,W3,16,'Enhancement model','monthly flux = MeMo soil sink\n+ wet-area hot spots\n+ vegetation-associated term;\nleave-site-out tests (Fig. 4)','ana')
gl=box(X3,22,W3,19.5,'Global upland terms','4,537 area-weighted upland\npoints, WAD2M wetland area\nremoved (Table 1, Fig. 5);\nuncertainty, applicability\n(Suppl. Notes 6, 10)','ana')
vo=box(X3,3,W3,14,'Validation','GF vs EC: sign, class, timing; no\noffset transferred; GF ensemble\nspread (Suppl. Notes 3–4)','ana')
cv=box(X1,3,W1+W2+6,12,'Covariates and benchmarks','ERA5-Land weather and soil moisture; WorldCover (10 m) wet\nfraction; MODIS LAI; root depth; water table; SoilGrids;\nWAD2M inundation; MeMo classes; upland chamber records','in')
# data -> 30-min
A((X1+W1+0.3,gf[1]+gf[3]/2),(X2-0.3,t[1]+t[3]/2+2))
L([(X1+W1+0.3,ec[1]+ec[3]/2),(31.5,ec[1]+ec[3]/2),(31.5,t[1]+t[3]/2-2)]); A((31.5,t[1]+t[3]/2-2),(X2-0.3,t[1]+t[3]/2-2))
# column 2 chain
for a,b in [(t,od),(od,bm),(bm,gp)]: A((a[0]+a[2]/2,a[1]-0.3),(b[0]+b[2]/2,b[1]+b[3]+0.3))
# to analyses
gx=67
def toR(src,y_src,dst):
    L([(X2+W2+0.3,y_src),(gx,y_src),(gx,dst[1]+dst[3]/2)]); A((gx,dst[1]+dst[3]/2),(X3-0.3,dst[1]+dst[3]/2))
L([(X2+W2+0.3,od[1]+od[3]/2),(gx-1.2,od[1]+od[3]/2),(gx-1.2,d1[1]+d1[3]/2)]); A((gx-1.2,d1[1]+d1[3]/2),(X3-0.3,d1[1]+d1[3]/2))
L([(X2+W2+0.3,bm[1]+bm[3]/2),(gx,bm[1]+bm[3]/2),(gx,f3[1]+f3[3]/2)]); A((gx,f3[1]+f3[3]/2),(X3-0.3,f3[1]+f3[3]/2))
A((X2+W2+0.3,bm[1]+bm[3]/2),(X3-0.3,bm[1]+bm[3]/2))   # site means -> enhancement (site class)
L([(X2+W2+0.3,gp[1]+gp[3]-5),(gx+1.2,gp[1]+gp[3]-5),(gx+1.2,en[1]+4)]); A((gx+1.2,en[1]+4),(X3-0.3,en[1]+4))
ax.text(X2+W2+0.8,gp[1]+gp[3]-4.4,'monthly',fontsize=5.8,color=G,va='bottom')
A((en[0]+en[2]/2,en[1]-0.3),(gl[0]+gl[2]/2,gl[1]+gl[3]+0.3))
# validation path along gap row y=21
L([(X1+W1/2,va[1]-0.3),(X1+W1/2,18.5),(gx-1.2,18.5),(gx-1.2,vo[1]+vo[3]/2)]); A((gx-1.2,vo[1]+vo[3]/2),(X3-0.3,vo[1]+vo[3]/2))
# covariates up
A((X2+W2/2,cv[1]+cv[3]+0.3),(X2+W2/2,gp[1]-0.3),'--')
L([(cv[0]+cv[2]+0.3,cv[1]+cv[3]-2),(gx+1.2,cv[1]+cv[3]-2),(gx+1.2,gl[1]+5)],'--'); A((gx+1.2,gl[1]+5),(X3-0.3,gl[1]+5),'--')
fig.savefig('SuppFig_workflow.png',dpi=300,bbox_inches='tight')
