"""Readers for the dis-analysis result folders (Sel.txt, SelRaw.txt, EffCuts.txt, EffPID.txt, xy.txt)."""
import os
import re

BASE = '/eos/user/j/jaweiss/results_muonbackground/'
OUTDIR = '/afs/cern.ch/work/j/jaweiss/private/MuonBackground/FS_24.10/presentation_plots/'
TAG = 'MuonDIS2024helium'

SCRIPTS = {'AR': 'annual report', 'GIT': 'previous'}
CONFIGS = {'full': 'Full', 'skip5m': 'Skip 5m', 'slice': 'Slice in y'}
CHANNELS = {'full': 'full reco (IP < 10 cm)', 'ipz': 'partial reco, IP < IP(z)', '250': 'partial reco, IP < 250 cm'}
SBT_REGIONS = ['LiSc', 'inner_wall', 'outer_wall', 'rib']


def run_dir(script, config, channel):
    d = 'annualreport_cut_' if script == 'AR' else 'PIDatEndcut_'
    if config == 'skip5m':
        d += 'cutSBT500.0cm_'
    d += 'PID_SBTVeto90MeV_dist2iWall5.0cm_'
    if script == 'AR':
        d += 'dist2Exit5.0cm_'
    if config == 'slice':
        d += 'cutSBTDISiny_'
    d += 'PIDnoConfusion_'
    if channel == '250':
        d += 'IP250cm_'
    d += 'semilep_' if channel == 'full' else 'dilep_'
    return os.path.join(BASE, d)


def _grid_tables(path):
    """Parse tabulate grid tables: list of {'title', 'header', 'rows'} with stripped cells."""
    tables = []
    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('==='):
                tables.append({'title': line.strip('= ').strip(), 'header': None, 'rows': []})
                continue
            if not line.startswith('|'):
                continue
            cells = [c.strip() for c in line.strip().strip('|').split('|')]
            if not tables or (tables[-1]['header'] is not None and cells[0] in ('region', 'Cut', 'PID final state')):
                tables.append({'title': None, 'header': None, 'rows': []})
            t = tables[-1]
            if t['header'] is None:
                t['header'] = cells
            else:
                t['rows'].append(cells)
    return tables


def _num(s):
    s = s.rstrip('f')
    try:
        return float(s)
    except ValueError:
        return None


def mtime(script, config, channel):
    f = os.path.join(run_dir(script, config, channel), 'Sel.txt')
    return os.path.getmtime(f) if os.path.exists(f) else None


def read_sel(script, config, channel):
    """{'w': {region: [9 steps]}, 'raw': {region: [...]}, 'bf': [...] or None} or None if the run is missing."""
    d = run_dir(script, config, channel)
    if not os.path.exists(os.path.join(d, 'Sel.txt')):
        return None
    w = _grid_tables(os.path.join(d, 'Sel.txt'))[0]
    r = _grid_tables(os.path.join(d, 'SelRaw.txt'))[0]
    out = {'steps': w['header'][1:], 'w': {}, 'raw': {}, 'bf': None}
    for row in w['rows']:
        vals = [_num(x) for x in row[1:]]
        if row[0] == 'SBT(sum)_bf':
            out['bf'] = vals
        else:
            out['w'][row[0]] = vals
    for row in r['rows']:
        out['raw'][row[0]] = [_num(x) for x in row[1:]]
    return out


def read_effcuts(script, config, channel):
    """{category: {cut: {'he': %, 'sbt': %, 'he_w': w, 'sbt_w': w}}}"""
    d = run_dir(script, config, channel)
    out = {}
    for t in _grid_tables(os.path.join(d, 'EffCuts.txt')):
        out[t['title']] = {row[0]: {'he_w': _num(row[1]), 'sbt_w': _num(row[2]), 'he': _num(row[3]), 'sbt': _num(row[4])}
                           for row in t['rows']}
    return out


def read_effpid(script, config, channel):
    """{final state: {'he_w', 'sbt_w', 'he', 'sbt'}}"""
    d = run_dir(script, config, channel)
    t = _grid_tables(os.path.join(d, 'EffPID.txt'))[0]
    return {row[0]: {'he_w': _num(row[1]), 'sbt_w': _num(row[2]), 'he': _num(row[3]), 'sbt': _num(row[4])} for row in t['rows']}


def read_xy(script, config, channel):
    """{hist: (total_w, total_n, inside_w, inside_n, outside_w, outside_n)} from xy.txt"""
    d = run_dir(script, config, channel)
    out = {}
    pat = re.compile(r'(\S+): total=(\S+) \((\d+)\), inside=(\S+) \((\d+)\), outside=(\S+) \((\d+)\)')
    with open(os.path.join(d, 'xy.txt')) as f:
        for line in f:
            m = pat.search(line)
            if m:
                out[m.group(1)] = tuple(float(x) for x in m.groups()[1:])
    return out
