import sys; sys.path.insert(0,'/home/claude/figstyle')
import figstyle as S; S.apply()
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
div=LinearSegmentedColormap.from_list('d',[S.SINK,S.CLASS['weak sink'],'#f2f1ee',S.CLASS['weak source'],S.SOURCE])
R=pd.read_csv('matrix_rho.csv')
GN={'Wet areas in or near footprint':('Wet areas',S.WET),'Plant activity':('Vegetation',S.VEG),
    'Transport signature in CH4 flux':('Transport\nsignature','#6b6b68'),'Soil properties':('Soil\nproperties',S.SOIL)}
subs=['All sites','Weak sites','Strong-source sites','Gradient (GF)','Eddy cov. (EC)']
hdr=['All\nsites','Weak\nsites','Strong-\nsource','GF','EC']
fig,ax=plt.subplots(figsize=(S.W,6.6)); fig.subplots_adjust(left=0.42,right=0.99,top=0.88,bottom=0.15)
M=R[subs].values
ax.imshow(M,cmap=div,vmin=-0.6,vmax=0.6,aspect='auto')
for i in range(M.shape[0]):
    for j,s in enumerate(subs):
        v=M[i,j]; p=R.loc[i,s+'_p']
        if np.isnan(v): continue
        star='**' if p<0.01 else '*' if p<0.05 else ''
        ax.text(j,i,f'{v:+.2f}{star}'.replace('-','−'),ha='center',va='center',fontsize=S.FS,color='white' if abs(v)>0.38 else S.INK,fontweight='bold' if p<0.05 else 'normal')
ax.set_xticks(range(len(subs))); ax.set_xticklabels([f"{h}\n(n = {int(R[s+'_n'].max())})" for h,s in zip(hdr,subs)])
ax.xaxis.tick_top(); ax.tick_params(length=0)
ax.set_yticks(range(len(R))); ax.set_yticklabels(R.label.str.replace('CH4','CH₄'))
prev=None
for i,g in enumerate(R.group):
    if g!=prev:
        if i>0: ax.axhline(i-0.5,color='white',lw=3)
        n=(R.group==g).sum(); lab,col=GN[g]
        ax.plot([-0.62]*2,[i-0.42,i+n-0.58],color=col,lw=4,clip_on=False,solid_capstyle='butt')
        ax.annotate(lab,xy=(0,1-(i+n/2)/len(R)),xycoords='axes fraction',xytext=(-0.415*S.W*72*0.98,0),textcoords='offset points',ha='left',va='center',fontweight='bold',color=col)
        prev=g
for sp in ax.spines.values(): sp.set_visible(False)
cb=fig.add_axes([0.5,0.075,0.4,0.016]); c=fig.colorbar(plt.cm.ScalarMappable(cmap=div,norm=plt.Normalize(-0.6,0.6)),cax=cb,orientation='horizontal')
c.set_label('Spearman ρ with departure from MeMo'); c.outline.set_visible(False)
fig.savefig('fig4_departure_correlates.png'); print('ok')
