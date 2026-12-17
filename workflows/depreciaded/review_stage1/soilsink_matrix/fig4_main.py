import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.edgecolor':'#bbbbbb'})
INK='#1f1f1e'; MUTED='#6b6b68'
div=LinearSegmentedColormap.from_list('d',['#184f95','#5598e7','#f0efec','#ec7a79','#b8302f'])
R=pd.read_csv('matrix_rho.csv'); R['group']=R.group.replace({'Plant activity':'Vegetation-\nassociated','Wet areas in or near footprint':'Wet areas\nin or near\nfootprint','Transport signature in CH4 flux':'Transport\nsignature\nin CH₄ flux','Soil properties':'Soil\nproperties'})
subs=['All sites','Weak sites','Strong-source sites','Gradient (GF)','Eddy cov. (EC)']
fig,ax=plt.subplots(figsize=(9.5,10.5))
M=R[subs].values
ax.imshow(M,cmap=div,vmin=-0.6,vmax=0.6,aspect='auto')
for i in range(M.shape[0]):
    for j,s in enumerate(subs):
        v=M[i,j]; p=R.loc[i,s+'_p']
        if np.isnan(v): continue
        star='**' if p<0.01 else '*' if p<0.05 else ''
        ax.text(j,i,f'{v:+.2f}{star}',ha='center',va='center',fontsize=10.5,color='white' if abs(v)>0.38 else INK,fontweight='bold' if p<0.05 else 'normal')
ax.set_xticks(range(len(subs))); ax.set_xticklabels([s.replace(' sites','\nsites').replace(' (','\n(') for s in subs],color=INK,fontsize=10.5)
ax.xaxis.tick_top(); ax.tick_params(length=0)
ax.set_yticks(range(len(R))); ax.set_yticklabels(R.label.str.replace('CH4','CH₄'),color=INK,fontsize=10.5)
for j,s in enumerate(subs): ax.text(j,len(R)-0.4,f"n = {int(R[s+'_n'].max())}",ha='center',va='top',fontsize=9.5,color=MUTED)
prev=None
for i,g in enumerate(R.group):
    if g!=prev:
        if i>0: ax.axhline(i-0.5,color='white',lw=4)
        n=(R.group==g).sum()
        ax.annotate(g,xy=(0,1-(i+n/2)/len(R)),xycoords='axes fraction',xytext=(-245,0),textcoords='offset points',ha='center',va='center',fontsize=10.5,fontweight='bold',color=INK)
        prev=g
for sp in ax.spines.values(): sp.set_visible(False)
cb=fig.add_axes([0.42,0.035,0.4,0.013]); c=fig.colorbar(plt.cm.ScalarMappable(cmap=div,norm=plt.Normalize(-0.6,0.6)),cax=cb,orientation='horizontal')
c.set_label('Spearman ρ with departure from the MeMo soil sink',color=INK,fontsize=10); c.ax.tick_params(labelsize=9)
fig.savefig('fig4_departure_correlates.png',dpi=300,bbox_inches='tight',facecolor='white'); print('ok')
