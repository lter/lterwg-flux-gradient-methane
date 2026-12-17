import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import figstyle as S; S.apply()
OUT = os.environ.get('OUT', 'revision_v3'); FIG = os.path.join(OUT, 'figures'); os.makedirs(FIG, exist_ok=True)
ECO = {'Forest': '#009E73', 'Grassland': '#E69F00', 'Shrubland': '#56B4E9'}     # Okabe-Ito, as in Figs 4-5 of the Dec-16 draft
def pts(ax, d, x, y, s=26):
    for e, c in ECO.items():
        for m, mk in [('GF', 'o'), ('EC', '^')]:
            q = d[(d.EcoType == e) & (d.method == m)]
            if m == 'GF': ax.scatter(q[x], q[y], s=s, color=c, edgecolor='white', lw=0.4, zorder=3)
            else: ax.scatter(q[x], q[y], s=s, facecolor='white', edgecolor=c, lw=1.1, marker='^', zorder=3)
def legend(fig, y=0.0):
    h = [Line2D([], [], ls='', marker='s', mfc=c, mec=c, ms=6, label=e) for e, c in ECO.items()] + \
        [Line2D([], [], ls='', marker='o', mfc='#555', mec='#555', ms=6, label='GF'), Line2D([], [], ls='', marker='^', mfc='white', mec='#555', ms=6, mew=1.1, label='EC')]
    fig.legend(handles=h, loc='lower center', ncol=5, frameon=False, bbox_to_anchor=(0.5, y))
