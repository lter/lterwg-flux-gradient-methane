"""Shared figure style for the TUM manuscript figures."""
import matplotlib as mpl
W = 7.087          # 180 mm, full page width (inches)
HMAX = 9.0         # max figure height that leaves room for a caption (inches)
INK = '#1f1f1e'; GRID = '#e3e2de'
# site / day classes (same everywhere)
CL = ['strong sink', 'weak sink', 'weak source', 'strong source']
CLASS = {'strong sink': '#1f4e8c', 'weak sink': '#5b9bd5', 'weak source': '#e8846b', 'strong source': '#a6262b'}
SINK, SOURCE = CLASS['strong sink'], CLASS['strong source']
# budget terms (same everywhere)
SOIL = '#8c6d46'   # soil sink (MeMo / chambers)
WET = '#14858f'    # wet-area hot spots
VEG = '#4d9221'    # vegetation-associated enhancement
NET = '#3a3a38'
# callout box
CALLOUT = dict(boxstyle='round,pad=0.35', facecolor=(0.984,0.902,0.678,0.55), edgecolor='#daa520', linewidth=1.0)
FS = 8.5           # base font size (pt) at final print size

def apply():
    mpl.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': FS, 'axes.titlesize': FS + 0.5,
        'axes.labelsize': FS, 'xtick.labelsize': FS - 0.5, 'ytick.labelsize': FS - 0.5, 'legend.fontsize': FS - 0.5,
        'axes.linewidth': 0.6, 'axes.edgecolor': '#9a9994', 'axes.labelcolor': INK, 'text.color': INK,
        'xtick.color': INK, 'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False,
        'savefig.dpi': 300, 'savefig.facecolor': 'white'})

def title(ax, letter, text, **kw):
    """Panel title: lowercase bold letter + short title, left aligned."""
    ax.set_title(f'{letter}   {text}' if letter else text, loc='left', fontweight='bold', fontsize=FS + 0.5, color=INK, **kw)

def callout(ax, x, y, text, ha='left', va='top', transform=None, fs=None, **kw):
    return None  # callouts removed (23 Nov 2026)
    return ax.text(x, y, text, ha=ha, va=va, transform=transform or ax.transAxes, fontsize=fs or FS - 0.5,
                   color=INK, bbox=CALLOUT, zorder=20, **kw)
