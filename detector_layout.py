#!/usr/bin/env python3
"""Detector layout read from a FairShip geo file, and the xyz plots of surviving DIS events drawn on it.

Replaces dis_surviving_xyzplots.py for geometries not centred at z = 0 (FS_26.10, TRY2026; used by
FS_26.10/dis-analysis-*.py and newMuonDIS/analysis/dis-analysis-newmudis.py). dis_surviving_xyzplots draws the
decay vessel at fixed z = -2500..2500 cm and cuts the z axis at 3800 cm; it stays for FS_24.10.
Here every position comes from the geometry (FAIRGeom): target, muon shield (MHS = MagnAbsorb,
MS1..MS7 = Magn1..7), SND (only if the geometry has one), UBT, decay volume with SBT or support structure
(none for no_SBT), straw stations T1..T4, spectrometer magnet, timing detector and calo scoring plane.
Volumes missing in a geometry are left out.

Use from the analysis:
    layout = read_layout(sgeo)                          # sgeo = fgeo["FAIRGeom"]
    generate_plots_from_data(groups, outdir_name, layout=layout, ...)
Standalone, to look at the layout only:
    python3 detector_layout.py <geo file> [out.png]
"""
import array
import re
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.patches import Polygon, Rectangle

# (regex on the node name, label, colour, kind); searched down to depth 3, first match per spec,
# except kind 'each' which takes every match (e.g. Magn1..Magn7)
COMPONENTS = [
    (r'^target_vacuum_box', 'target', '#1f2a36', 'box'),
    (r'^MagnAbsorb', 'MHS', '#9aa3b2', 'box'),
    (r'^Magn(\d+)_', 'MS{0}', '#cfd5de', 'each'),
    (r'(?i)^(snd|emulsion|SiliconTarget|MTC|SND)', 'SND', '#d08a5a', 'box'),  # only drawn if present
    (r'^Upstream_Tagger_\d', 'UBT', '#c8611f', 'box'),
    (r'^Tr(\d)_\d$', 'T{0}', '#1f2a36', 'each'),
    (r'^SHiPMagnet', 'magnet', '#b9a6d9', 'box'),
    (r'^Timing Detector', 'TD', '#2b5f9e', 'box'),
    (r'^CaloScoringPlane', 'calo plane', '#9aa3b2', 'box'),
]
VESSEL_FILL, VESSEL_EDGE, SBT_EDGE = '#eef3f9', '#2b5f9e', '#3fae6e'


def _global_bbox(node, matrix):
    sh = node.GetVolume().GetShape()
    if hasattr(sh, 'ComputeBBox'):
        sh.ComputeBBox()
    dx, dy, dz = sh.GetDX(), sh.GetDY(), sh.GetDZ()
    o = sh.GetOrigin()
    xs, ys, zs = [], [], []
    for sx in (-1, 1):
        for sy in (-1, 1):
            for sz in (-1, 1):
                loc = array.array('d', [o[0] + sx * dx, o[1] + sy * dy, o[2] + sz * dz])
                glo = array.array('d', [0, 0, 0])
                matrix.LocalToMaster(loc, glo)
                xs.append(glo[0]); ys.append(glo[1]); zs.append(glo[2])
    return dict(x0=min(xs), x1=max(xs), y0=min(ys), y1=max(ys), z0=min(zs), z1=max(zs))


def _nodes(sgeo, max_depth=3):
    """(node, global matrix, path) for all nodes down to max_depth below the top volume."""
    import ROOT
    out = []

    def walk(node, matrix, path, depth):
        for i in range(node.GetNdaughters()):
            d = node.GetDaughter(i)
            m = ROOT.TGeoHMatrix(matrix)
            m.Multiply(d.GetMatrix())
            p = f'{path}/{d.GetName()}'
            out.append((d, m, p))
            if depth + 1 < max_depth:
                walk(d, m, p, depth + 1)

    top = sgeo.GetTopNode()
    walk(top, ROOT.TGeoHMatrix(), '/' + top.GetName(), 0)
    return out


def _arb8_halfsizes(node, m):
    sh = node.GetVolume().GetShape()
    v, dz = sh.GetVertices(), sh.GetDz()
    pts = []
    for i in range(8):
        loc = array.array('d', [v[2 * i], v[2 * i + 1], -dz if i < 4 else dz])
        glo = array.array('d', [0, 0, 0])
        m.LocalToMaster(loc, glo)
        pts.append(tuple(glo))
    up, down = pts[:4], pts[4:]
    return dict(z0=up[0][2], z1=down[0][2],
                x0=max(abs(p[0]) for p in up), y0=max(abs(p[1]) for p in up),
                x1=max(abs(p[0]) for p in down), y1=max(abs(p[1]) for p in down))


# innermost hull of the decay volume, by geometry variant: SBT variants have VetoInnerWall, no_SBT and the
# support structure only the He balloon, no_SBT_no_balloon only the decay medium (all Arb8)
VESSEL_HULLS = ('VetoInnerWall', 'HeBalloon', 'decay_medium', 'decay')


def _vessel(sgeo, nodes):
    """Inner decay volume (an Arb8) and, if something surrounds it, the outer envelope: half sizes at entrance
    and exit. The envelope (SBT or support structure) has constant depth along z, taken from the bounding box
    of the DecayVolume assembly."""
    inner = None
    for hull in VESSEL_HULLS:
        for node, m, path in nodes:
            if node.GetName().startswith(hull) and node.GetVolume().GetShape().ClassName() == 'TGeoArb8':
                inner = _arb8_halfsizes(node, m)
                break
        if inner:
            break
    if not inner:
        return None
    outer, outer_label = None, None
    for node, m, path in nodes:
        if node.GetName().startswith('DecayVolume'):
            b = _global_bbox(node, m)
            tx, ty = max(abs(b['x0']), b['x1']) - inner['x1'], max(abs(b['y0']), b['y1']) - inner['y1']
            if max(tx, ty) > 1.0:  # no_SBT variants: nothing around the balloon
                outer = dict(z0=inner['z0'], z1=inner['z1'], x0=inner['x0'] + tx, y0=inner['y0'] + ty,
                             x1=inner['x1'] + tx, y1=inner['y1'] + ty)
            break
    if outer:
        names = {node.GetName().split('_')[0] for node, m, path in nodes}
        outer_label = 'SBT' if any(n.startswith(('VetoLiSc', 'LiSc', 'VetoInnerWall')) for n in names) else \
            'support structure' if any(n.startswith('VetoSteel') for n in names) else 'veto'
    return dict(inner=inner, outer=outer, outer_label=outer_label)


def read_layout(sgeo):
    """Positions of the detector components in global coordinates (cm), from the geometry."""
    nodes = _nodes(sgeo)
    # all matching nodes with the same label are merged into one box: a magnet can be one volume (Magn1_1,
    # TRY2026) or several pieces (Magn1_MiddleMagL, Magn1_MagRetR, ..., FS_26.10). Daughters of a node
    # already taken are skipped. kind 'box' = one label per spec, 'each' = one label per number (MS1..MS7).
    merged, used = {}, set()
    for regex, label, colour, kind in COMPONENTS:
        for node, m, path in nodes:
            match = re.search(regex, node.GetName())
            if not match or any(path.startswith(u + '/') for u in used):
                continue
            name = label.format(*match.groups())
            b = _global_bbox(node, m)
            if name in merged:
                c = merged[name]
                for k in ('x0', 'y0', 'z0'):
                    c[k] = min(c[k], b[k])
                for k in ('x1', 'y1', 'z1'):
                    c[k] = max(c[k], b[k])
            else:
                merged[name] = dict(label=name, colour=colour, **b)
            used.add(path)
    comps = sorted(merged.values(), key=lambda c: c['z0'])
    return dict(components=comps, vessel=_vessel(sgeo, nodes))


def _trapezoid(v, coord):
    a0, a1 = v[coord + '0'], v[coord + '1']
    return [(v['z0'], -a0), (v['z0'], a0), (v['z1'], a1), (v['z1'], -a1)]


def draw_layout(ax_zx, ax_zy, ax_xy, layout, labels=True):
    """Top view (z-x), side view (z-y) and back view (x-y) of the layout."""
    vessel = layout.get('vessel')
    for ax, coord in ((ax_zx, 'x'), (ax_zy, 'y')):
        for c in layout['components']:
            lo, hi = c[coord + '0'], c[coord + '1']
            thin = c['z1'] - c['z0'] < 30  # stations and planes: draw at least 30 cm wide
            z0 = c['z0'] - (15 if thin else 0)
            width = max(c['z1'] - c['z0'], 30)
            ax.add_patch(Rectangle((z0, lo), width, hi - lo, facecolor=c['colour'],
                                   edgecolor=c['colour'], alpha=0.85 if thin else 0.6, linewidth=1, zorder=1))
            if labels and ax is ax_zx:
                ax.text((c['z0'] + c['z1']) / 2, hi + 15, c['label'], ha='center', va='bottom', fontsize=7,
                        rotation=90 if c['z1'] - c['z0'] < 120 else 0, color='#333333')
        if vessel:
            if vessel['outer']:
                ax.add_patch(Polygon(_trapezoid(vessel['outer'], coord), fill=False, edgecolor=SBT_EDGE,
                                     linestyle='--', linewidth=1.8, zorder=2))
            ax.add_patch(Polygon(_trapezoid(vessel['inner'], coord), facecolor=VESSEL_FILL,
                                 edgecolor=VESSEL_EDGE, linewidth=1.8, zorder=2))
    if labels and vessel:
        v = vessel['inner']
        ax_zx.text((v['z0'] + v['z1']) / 2, 0, 'decay volume', ha='center', va='center', fontsize=9,
                   color=VESSEL_EDGE)
        if vessel['outer']:
            ax_zx.text((v['z0'] + v['z1']) / 2, vessel['outer']['x1'] + 15, vessel['outer_label'], ha='center',
                       va='bottom', fontsize=8, color=SBT_EDGE)

    # back view: decay volume seen from downstream, entrance (inner) and exit (outer) rectangles joined
    if vessel:
        for v, edge, ls in ((vessel['outer'], SBT_EDGE, '--'), (vessel['inner'], VESSEL_EDGE, '-')):
            if not v:
                continue
            ax_xy.add_patch(Rectangle((-v['x1'], -v['y1']), 2 * v['x1'], 2 * v['y1'],
                                      facecolor=VESSEL_FILL if ls == '-' else 'none', edgecolor=edge,
                                      linestyle=ls, linewidth=1.5))
            ax_xy.add_patch(Rectangle((-v['x0'], -v['y0']), 2 * v['x0'], 2 * v['y0'], fill=False,
                                      edgecolor=edge, linestyle=ls, linewidth=1.2))
            for sx in (-1, 1):
                for sy in (-1, 1):
                    ax_xy.plot([sx * v['x0'], sx * v['x1']], [sy * v['y0'], sy * v['y1']], color=edge,
                               linestyle=ls, linewidth=1)


def write_layout_txt(layout, path, geo_name=''):
    """Table of the detector components (z start/end and x/y extent in cm, global coordinates) as text."""
    rows = [(c['label'], c['z0'], c['z1'], c['x0'], c['x1'], c['y0'], c['y1']) for c in layout['components']]
    v = layout.get('vessel')
    if v:
        for key, label in (('inner', 'decay volume'), ('outer', v.get('outer_label') or 'veto')):
            if v.get(key):
                e = v[key]
                rows.append((label, e['z0'], e['z1'], -e['x1'], e['x1'], -e['y1'], e['y1']))
    rows.sort(key=lambda r: (r[1], r[2]))
    with open(path, 'w') as f:
        f.write('# detector layout read from the geometry (FAIRGeom)' + (f' of {geo_name}' if geo_name else '') + '\n')
        f.write('# all values in cm, global coordinates; x/y = bounding box (decay volume/SBT: at the exit)\n')
        if v:
            for key in ('inner', 'outer'):
                e = v.get(key)
                if e:
                    f.write(f"# {'decay volume' if key == 'inner' else v.get('outer_label')}: half sizes x,y at "
                            f"entrance {e['x0']:.1f}, {e['y0']:.1f} and exit {e['x1']:.1f}, {e['y1']:.1f}\n")
        f.write(f"{'component':20s} {'z_start':>9s} {'z_end':>9s} {'length':>8s} {'x_min':>8s} {'x_max':>8s} "
                f"{'y_min':>8s} {'y_max':>8s}\n")
        for label, z0, z1, x0, x1, y0, y1 in rows:
            f.write(f'{label:20s} {z0:9.1f} {z1:9.1f} {z1 - z0:8.1f} {x0:8.1f} {x1:8.1f} {y0:8.1f} {y1:8.1f}\n')
    print(f'Detector layout saved to {path}')


def axis_ranges(layout, margin=200):
    comps = layout['components']
    zmin = min(c['z0'] for c in comps) - margin
    zmax = max(c['z1'] for c in comps) + margin
    half = max(max(abs(c['x0']), c['x1'], abs(c['y0']), c['y1']) for c in comps)
    v = layout.get('vessel')
    if v and v['outer']:
        half = max(half, v['outer']['x1'], v['outer']['y1'])
    return zmin, zmax, 1.25 * half


# ---------------- plots of surviving events (same input format as dis_surviving_xyzplots) ----------------
def safe_filename(s):
    return re.sub(r'[^A-Za-z0-9_.-]+', '_', s)


def draw_one_merged(name, group, outdir, layout, mass_cut=False, sbt_veto=None):
    pts = group['pts']
    title_parts = [f"IS in {name.replace('_pos', '').replace('_', ' ')}"]
    if mass_cut:
        title_parts.append('mass cut > 0.15 GeV')
    if sbt_veto is not None:
        title_parts.append(f'SBT Veto {sbt_veto} MeV')

    fig = plt.figure(figsize=(18, 7), constrained_layout=True)
    fig.suptitle(', '.join(title_parts), fontsize=15, fontweight='bold')
    gs = gridspec.GridSpec(2, 8, figure=fig)
    zmin, zmax, half = axis_ranges(layout)

    ax_zx = fig.add_subplot(gs[0, 0:6]); ax_zx.set_title('top view')
    ax_zx.set_ylabel('x (cm)'); ax_zx.set_xlim(zmin, zmax); ax_zx.set_ylim(-half, half)
    ax_zy = fig.add_subplot(gs[1, 0:6]); ax_zy.set_title('side view')
    ax_zy.set_xlabel('z (cm)'); ax_zy.set_ylabel('y (cm)')
    ax_zy.set_xlim(zmin, zmax); ax_zy.set_ylim(-half, half)
    ax_xy = fig.add_subplot(gs[0:2, 6:8]); ax_xy.set_title('back view (decay volume)')
    ax_xy.set_xlabel('x (cm)'); ax_xy.set_ylabel('y (cm)')
    v = layout.get('vessel')
    bx, by = ((v['outer'] or v['inner'])['x1'] * 1.15, (v['outer'] or v['inner'])['y1'] * 1.15) if v else (250, 400)
    ax_xy.set_xlim(-bx, bx); ax_xy.set_ylim(-by, by); ax_xy.set_aspect('equal')

    draw_layout(ax_zx, ax_zy, ax_xy, layout)

    def scat(ax, X, Y, **kw):
        if X:
            ax.scatter(X, Y, zorder=5, **kw)

    scat(ax_zx, *pts['ip']['zx'], marker='*', s=100, color='black')
    scat(ax_zy, *pts['ip']['zy'], marker='*', s=100, color='black')
    scat(ax_xy, *pts['ip']['xy'], marker='*', s=100, color='black', label='DIS interaction point')
    scat(ax_zx, *pts['reco']['zx'], color='red', marker='x', s=100)
    scat(ax_zy, *pts['reco']['zy'], color='red', marker='x', s=100)
    scat(ax_xy, *pts['reco']['xy'], color='red', marker='x', s=100, label='reco. candidate vertex')

    handles, labels = ax_xy.get_legend_handles_labels()
    uniq = dict(zip(labels, handles))
    fig.legend(list(uniq.values()), list(uniq.keys()), loc='lower center', ncol=2,
               bbox_to_anchor=(0.45, -0.08), fontsize=14, frameon=True)

    base = Path(outdir) / safe_filename(name)
    fig.savefig(str(base) + '.png', dpi=200, bbox_inches='tight', pad_inches=0.4)
    plt.close(fig)
    print(f'saved: {base}.png')


def generate_plots_from_data(groups, outdir_name='plots_dis', layout=None, mass_cut=False, sbt_veto=None,
                             test=False):
    """Same call as dis_surviving_xyzplots.generate_plots_from_data, plus the layout from read_layout()."""
    if layout is None:
        raise ValueError('layout missing: pass read_layout(sgeo)')
    outdir = Path(outdir_name)
    if test:
        outdir = outdir.parent / (outdir.name + 'test')
    outdir.mkdir(parents=True, exist_ok=True)
    for name, grp in sorted(groups.items()):
        if len(grp['pts']['reco']['xy'][0]) + len(grp['pts']['ip']['xy'][0]) == 0:
            continue
        draw_one_merged(name, grp, outdir, layout, mass_cut=mass_cut, sbt_veto=sbt_veto)


if __name__ == '__main__':
    import sys
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.gErrorIgnoreLevel = ROOT.kError
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    f = ROOT.TFile.Open(sys.argv[1])
    layout = read_layout(f.Get('FAIRGeom'))
    for c in layout['components']:
        print(f"{c['label']:12s} z {c['z0']:8.1f} .. {c['z1']:8.1f}   x {c['x0']:7.1f} .. {c['x1']:7.1f}   "
              f"y {c['y0']:7.1f} .. {c['y1']:7.1f}")
    print('vessel', layout['vessel'])
    empty = {'reco': {'zx': [[], []], 'zy': [[], []], 'xy': [[], []]},
             'ip': {'zx': [[], []], 'zy': [[], []], 'xy': [[], []]}}
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path('layout.png')
    draw_one_merged('layout', {'pts': empty}, out.parent, layout)
