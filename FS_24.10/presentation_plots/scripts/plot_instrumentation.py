"""Remaining events per SBT configuration (Full / Skip 5m / Slice in y), like MuonBackground/plt_remaining.py,
read from the dis-analysis result folders. Rows: DIS in helium, DIS in SBT; columns: channel.
Filled = after PID (before SBT veto), open = after SBT veto; diamond = factorised estimate (no MC event left).
Usage: python3 plot_instrumentation.py [AR|GIT] [veto]   ('veto': only the values after the SBT veto)"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import cf_lib as c

SCRIPT = sys.argv[1] if len(sys.argv) > 1 else 'AR'
VETO_ONLY = 'veto' in sys.argv[2:]
PID, VETO = 7, 8

COLOR = {'helium': '#c64384', 'SBT(sum)': '#6fa6ea'}
REGION_LABEL = {'helium': 'DIS in helium', 'SBT(sum)': 'DIS in SBT'}
SURFACE, INK, INK2, MUTED, BASE = '#FCFCFB', '#14213D', '#3D4756', '#5B6573', '#C9C7BF'
CHANNEL_TITLE = {'full': 'Full reco (IP < 10 cm)', 'ipz': 'Partial reco, IP < IP(z)', '250': 'Partial reco, IP < 250 cm'}
DODGE = 0.14


def point(sel, region, step):
    """(value, n_MC, factorised) at a step; factorised estimate when no MC event is left."""
    w, n = sel['w'][region][step], sel['raw'][region][step]
    if n == 0 and region == 'SBT(sum)' and sel['bf'] is not None:
        return sel['bf'][step], None, True
    return w, int(n), False


def fmt(v, n):
    if v >= 1e4:
        e = int(np.floor(np.log10(v)))
        s = r'$%.1f\times10^{%d}$' % (v / 10**e, e)
    elif v >= 100:
        s = '%d' % round(v) if v >= 1000 else '%.1f' % v
    else:
        s = '%.1f' % v
    return s if n is None else '%s [%d]' % (s, n)


plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 15})
fig, axes = plt.subplots(2, 3, figsize=(16.64, 7.0), sharex=True)
fig.patch.set_facecolor(SURFACE)
x = np.arange(len(c.CONFIGS))
for j, ch in enumerate(c.CHANNELS):
    sels = [c.read_sel(SCRIPT, cfg, ch) for cfg in c.CONFIGS]
    for i, region in enumerate(['helium', 'SBT(sum)']):
        ax = axes[i, j]
        col = COLOR[region]
        for k, sel in enumerate(sels):
            steps = ((VETO, 0.0, False, 'bottom'),) if VETO_ONLY else ((PID, -DODGE, True, 'bottom'), (VETO, DODGE, False, 'top'))
            for step, dx, filled, va in steps:
                v, n, fac = point(sel, region, step)
                ax.scatter(x[k] + dx, v, marker='D' if fac else 'o', s=150 if fac else 170,
                           facecolor=col if filled else SURFACE, edgecolor=INK if filled else col,
                           linewidth=0.9 if filled else 2.4, zorder=3)
                ax.annotate(fmt(v, n), (x[k] + dx, v), xytext=(0, 11 if va == 'bottom' else -11),
                            textcoords='offset points', ha='center', va=va, fontsize=13, color=INK2)
        ax.set_yscale('log')
        ax.set_ylim((60, 4e3) if region == "helium" else ((0.5, 3e4) if VETO_ONLY else (0.2, 3e5)))
        ax.set_xlim(-0.65, len(x) - 0.4)
        ax.set_facecolor(SURFACE)
        ax.set_xticks(x)
        ax.set_xticklabels(list(c.CONFIGS.values()), color=INK, fontsize=15)
        ax.tick_params(axis='x', length=0)
        ax.tick_params(axis='y', colors=MUTED, labelsize=13)
        ax.grid(axis='y', which='major', color='#ECEBE5', linewidth=0.8, zorder=0)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        for s in ('left', 'bottom'):
            ax.spines[s].set_color(BASE)
        if i == 0:
            ax.set_title(CHANNEL_TITLE[ch], color=INK, fontsize=17, pad=12)
        if j == 0:
            ax.set_ylabel(REGION_LABEL[region] + '\nevents / 15 y', color=INK, fontsize=15)

handles = [
    Line2D([], [], marker='o', ls='None', ms=12, mfc=MUTED, mec=INK, mew=0.9, label='after PID (no veto)'),
    Line2D([], [], marker='o', ls='None', ms=13, mfc=SURFACE, mec=MUTED, mew=2.4, label='after SBT veto 90 MeV'),
    Line2D([], [], marker='D', ls='None', ms=11, mfc=SURFACE, mec=MUTED, mew=2.0, label='factorised estimate (0 MC events left)'),
]
if VETO_ONLY:
    handles = handles[1:]
fig.legend(handles=handles, loc='upper center', ncol=3, frameon=False, fontsize=15, labelcolor=INK2,
           bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(rect=(0, 0, 1, 0.93), h_pad=1.6, w_pad=2.0)
out = '%sinstrumentation%s_%s_%s.png' % (c.OUTDIR, '_veto' if VETO_ONLY else '', SCRIPT, c.TAG)
fig.savefig(out, dpi=200, facecolor=SURFACE)
print('saved', out)
