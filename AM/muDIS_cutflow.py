#!/usr/bin/env python3
"""Cutflow tables for AM's muon DIS replay files (disreplay_gen), per DIS material.

Selection and weighting are copied from AM's newMuonDIS/analyseEvents.py
(github.com/amagnan/FairShip, branch AM-devAna, commit 7adb7487c), without the
UBT/SBT tagger diagnostics. Reproduces the tables of muDIS_261021.pdf.

Two modes:
  process: loop over replay files, write raw sums (counts, sum w, sum w^2) to JSON
      python muDIS_cutflow.py --job 0 --njobs 100 --out job_0.json
  merge:   add up the JSON files, normalise per spill, print the tables
      python muDIS_cutflow.py --merge out/job_*.json --table-out cutflow_261017.txt

Weights (same as AM):
  - DIS daughters carry fW = wDIS = w_muon * density * length / nDIS, soft tracks carry w_muon
  - every weight is multiplied by --weight-factor (6mb placeholder cross section)
  - step 0: event weight = w_muon; pairs: soft-soft -> w_muon, else the DIS weight;
    event at step >= 1: w_muon if any surviving pair is soft-soft, else the DIS weight
  - per spill: scale = target_sum_weights / sum(prepareEvents sum_weights), every
    prepareEvents record (UUID) counted once -> only correct once ALL replay subjobs
    of a disgen file are processed
"""

import argparse
import glob
import json
import math
import os
from itertools import combinations

import numpy as np

PRODUCTION = '/eos/experiment/ship/user/ammagnan/MuonDIS/TRY2026/261017'
GEOFILE = f'{PRODUCTION}/sim_000e9149-15b3-4af4-97b0-727cd5ba0de0/1/0/geo_muonDis_cudaMu_TRY2026_evt12500_25000_evt0_250_disreplay_gen.root'
WEIGHT_FACTOR = 3.6e-6                    # from AM's production/analyse.yaml
TARGET_SUM_WEIGHTS = 6241572595.8004637   # sum of muon weights per spill, from AM's production/analyse.yaml

MATERIALS = ('AIR', 'HE', 'HeBalloon', 'MS', 'REST', 'SBTfr', 'SBTsens', 'SSTfr', 'SSTsens', 'UBT')
COMPOSITIONS = ('DIS-DIS', 'DIS-Soft', 'Soft-Soft')
STEPS = (
    'all',
    'at least two tracks: Tr1-4 + TD, p > 1 GeV/c',
    'opposite sign, backward vertex, DOCA < 1 cm',
    'inside decay helium, wall clearance >= 5 cm',
    'target-plane IP < 250 cm',
    'target-plane IP < 10 cm',
)


def is_soft(weight, muon_weight):
    return math.isclose(weight, muon_weight, rel_tol=1e-6, abs_tol=0.0)


def particle_charge(code, pdg):
    particle = pdg.GetParticle(code)
    if particle:
        return particle.Charge()
    if 1000000000 <= abs(code) < 1100000000:  # nucleus: only the sign matters
        return 3.0 * ((abs(code) // 10000) % 1000) * (1 if code > 0 else -1)
    raise ValueError(f'Unknown PDG code: {code}')


# ----------------------------------------------------------------------------- selection

def good_tracks(event, pdg):
    """Tracks with hits in Tr1-4 and TD and p > 1 GeV; position/momentum from the smallest-z Tr1 hit."""
    n_tracks = event['MCTrack'].size()
    stations, first = {}, {}
    for hit in event['strawtubesPoint']:
        index, station = hit.GetTrackID(), hit.GetDetectorID() // 1000000
        if not 0 <= index < n_tracks or station not in (1, 2, 3, 4):
            continue
        stations.setdefault(index, set()).add(station)
        if station == 1 and (index not in first or hit.GetZ() < first[index][0][2]):
            first[index] = (np.array([hit.GetX(), hit.GetY(), hit.GetZ()]),
                            np.array([hit.GetPx(), hit.GetPy(), hit.GetPz()]))
    timing = {hit.GetTrackID() for hit in event['TimeDetPoint']}

    tracks = []
    for index, seen in stations.items():
        if len(seen) != 4 or index not in timing:
            continue
        position, momentum = first[index]
        if np.linalg.norm(momentum) <= 1.0:
            continue
        mc = event['MCTrack'][index]
        tracks.append({'index': index, 'pos': position, 'mom': momentum, 'weight': mc.GetWeight(),
                       'charge': particle_charge(mc.GetPdgCode(), pdg)})
    return tracks


def make_vertex(a, b):
    """Midpoint of the closest points of the two Tr1 lines; None if parallel or not backward."""
    u = a['mom'] / np.linalg.norm(a['mom'])
    v = b['mom'] / np.linalg.norm(b['mom'])
    w = a['pos'] - b['pos']
    uv = u @ v
    denominator = 1.0 - uv * uv
    if denominator <= 1e-12:
        return None
    s = (uv * (v @ w) - (u @ w)) / denominator
    t = ((v @ w) - uv * (u @ w)) / denominator
    if s > 0 or t > 0:
        return None
    pa, pb = a['pos'] + s * u, b['pos'] + t * v
    return {'pos': (pa + pb) / 2.0, 'mom': a['mom'] + b['mom'], 'doca': np.linalg.norm(pa - pb),
            'opposite': a['charge'] * b['charge'] < 0}


def target_ip(vertex):
    """Transverse distance to (0,0) at z=0, extrapolated with the summed momentum."""
    p = vertex['mom']
    if abs(p[2]) < 1e-12:
        return math.inf
    at_target = vertex['pos'] - vertex['pos'][2] * p / p[2]
    return float(np.hypot(at_target[0], at_target[1]))


def clearance(geo, position):
    """Distance to the closest boundary if inside the decay-volume helium, else -1."""
    node = geo.FindNode(*map(float, position))
    if not node:
        return -1.0
    material = node.GetVolume().GetMaterial()
    if not material or str(material.GetName()).lower() != 'helium' or 'DecayVolume' not in str(geo.GetPath()):
        return -1.0
    return geo.GetCurrentNavigator().Safety()


# ----------------------------------------------------------------------------- bookkeeping

def empty_sums():
    return {
        'cutflow': {mat: [[0, 0.0, 0.0] for _ in STEPS] for mat in ('ALL',) + MATERIALS},
        'pairs': {mat: [{c: [0, 0.0, 0.0] for c in COMPOSITIONS} for _ in STEPS] for mat in ('ALL',) + MATERIALS},
        'normalization': {},   # [record UUID] = {stage, input_muons, sum_weights, sum_weights_squared}
        'preparation_complete': True,
        'files': [],
        'empty_files': [],
        'events': 0,
        'inconsistent_dis_weights': 0,
    }


def add(entry, weight):
    entry[0] += 1
    entry[1] += weight
    entry[2] += weight * weight


def read_normalization(tree, sums):
    metadata = tree.GetUserInfo().FindObject('muDIS_normalization')
    if not metadata:
        sums['preparation_complete'] = False
        return
    flag = metadata.FindObject('preparation_complete')
    sums['preparation_complete'] &= bool(flag and flag.GetVal())
    for item in metadata:
        if not item.InheritsFrom('TList'):
            continue
        record = {'stage': item.FindObject('stage').GetTitle()}
        for name in ('input_muons', 'sum_weights', 'sum_weights_squared'):
            record[name] = item.FindObject(name).GetVal()
        sums['normalization'][item.GetName()] = record


def process_event(event, pdg, geo, factor, sums, counters):
    """event: dict of the bound branch objects (MCTrack, strawtubesPoint, TimeDetPoint, muDIS_material)."""
    material = str(event['muDIS_material'])
    muon_weight = event['MCTrack'][0].GetWeight()

    def passed(step, weight):
        for mat in ('ALL', material):
            add(sums['cutflow'][mat][step], weight * factor)

    def pair_passed(step, pair, weight):
        composition = '-'.join(sorted('Soft' if is_soft(t['weight'], muon_weight) else 'DIS' for t in pair))
        for mat in ('ALL', material):
            add(sums['pairs'][mat][step][composition], weight * factor)

    def pair_weight(a, b):
        soft_a, soft_b = is_soft(a['weight'], muon_weight), is_soft(b['weight'], muon_weight)
        if soft_a and soft_b:
            return muon_weight
        if not soft_a and not soft_b and not math.isclose(a['weight'], b['weight'], rel_tol=1e-6):
            counters['inconsistent_dis_weights'] += 1
        return b['weight'] if soft_a else a['weight']

    def event_weight(candidates):
        weights = [c['weight'] for c in candidates]
        return muon_weight if any(is_soft(w, muon_weight) for w in weights) else weights[0]

    # step 0: all events, muon weight
    passed(0, muon_weight)

    # cheap skip: two good tracks need at least 8 straw hits and 2 TD hits
    if event['strawtubesPoint'].size() < 8 or event['TimeDetPoint'].size() < 2:
        return
    tracks = good_tracks(event, pdg)
    if len(tracks) < 2:
        return

    # step 1: at least two good tracks, all pairs
    pairs = [(a, b, pair_weight(a, b)) for a, b in combinations(tracks, 2)]
    passed(1, event_weight([{'weight': w} for _, _, w in pairs]))
    candidates = []
    for a, b, weight in pairs:
        pair_passed(1, (a, b), weight)
        vertex = make_vertex(a, b)
        if vertex is None or not vertex['opposite'] or vertex['doca'] >= 1.0:
            continue
        vertex.update(weight=weight, tracks=(a, b))
        candidates.append(vertex)

    # step 2: opposite sign, backward vertex, DOCA < 1 cm
    if not candidates:
        return
    for v in candidates:
        pair_passed(2, v['tracks'], v['weight'])
    passed(2, event_weight(candidates))

    # steps 3-5: vertex in decay helium >= 5 cm from the walls, then target-plane IP cuts
    cuts = ((3, lambda v: clearance(geo, v['pos']) >= 5.0),
            (4, lambda v: target_ip(v) < 250.0),
            (5, lambda v: target_ip(v) < 10.0))
    for step, cut in cuts:
        candidates = [v for v in candidates if cut(v)]
        if not candidates:
            return
        for v in candidates:
            pair_passed(step, v['tracks'], v['weight'])
        passed(step, event_weight(candidates))


def process(args):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    pdg = ROOT.TDatabasePDG.Instance()
    geo = ROOT.TGeoManager.Import(args.geo)

    files = args.files or sorted(glob.glob(f'{args.path}/sim_*/*/*/sim_*_disreplay_gen.root'))
    files = files[args.job::args.njobs]
    print(f'job {args.job}/{args.njobs}: {len(files)} files', flush=True)

    sums = empty_sums()
    counters = {'inconsistent_dis_weights': 0}
    for n_file, path in enumerate(files):
        f = ROOT.TFile.Open(path)
        if not f or f.IsZombie():
            raise RuntimeError(f'Cannot open {path}')
        if f.GetNkeys() == 0:  # empty subjob, normal in this production
            sums['empty_files'].append(path)
            f.Close()
            continue
        tree = f.Get('cbmsim')
        read_normalization(tree, sums)

        # read only what is used (MCTrack: weight + PDG code) and bind the branches once,
        # PyROOT's tree.<branch> lookup per event costs more than the event processing
        tree.SetBranchStatus('*', 0)
        for branch in ('MCTrack.fW', 'MCTrack.fPdgCode', 'strawtubesPoint*', 'TimeDetPoint*', 'muDIS_material*'):
            tree.SetBranchStatus(branch, 1)
        event = {'MCTrack': ROOT.std.vector('ShipMCTrack')(),
                 'strawtubesPoint': ROOT.std.vector('strawtubesPoint')(),
                 'TimeDetPoint': ROOT.std.vector('TimeDetPoint')(),
                 'muDIS_material': ROOT.TString()}
        for name, obj in event.items():
            tree.SetBranchAddress(name, obj)
        n_entries = tree.GetEntries() if args.nevents < 0 else min(args.nevents, tree.GetEntries())
        for i in range(n_entries):
            tree.GetEntry(i)
            process_event(event, pdg, geo, args.weight_factor, sums, counters)
        tree.ResetBranchAddresses()
        sums['events'] += n_entries
        sums['files'].append(path)
        print(f'  [{n_file + 1}/{len(files)}] {n_entries} events  {os.path.basename(path)}', flush=True)
        f.Close()

    sums['inconsistent_dis_weights'] = counters['inconsistent_dis_weights']
    sums['weight_factor'] = args.weight_factor
    with open(args.out, 'w') as stream:
        json.dump(sums, stream)
    print(f'written {args.out}')


# ----------------------------------------------------------------------------- merge + tables

def merge(paths):
    total = empty_sums()
    factors = set()
    for path in paths:
        with open(path) as stream:
            sums = json.load(stream)
        factors.add(sums['weight_factor'])
        for mat, steps in sums['cutflow'].items():
            for step, entry in enumerate(steps):
                total['cutflow'][mat][step] = [x + y for x, y in zip(total['cutflow'][mat][step], entry)]
        for mat, steps in sums['pairs'].items():
            for step, compositions in enumerate(steps):
                for c, entry in compositions.items():
                    total['pairs'][mat][step][c] = [x + y for x, y in zip(total['pairs'][mat][step][c], entry)]
        for uuid, record in sums['normalization'].items():  # one record per UUID, shared by all subjobs
            if uuid in total['normalization'] and total['normalization'][uuid] != record:
                raise ValueError(f'Conflicting normalization record {uuid} in {path}')
            total['normalization'][uuid] = record
        total['preparation_complete'] &= sums['preparation_complete']
        for key in ('files', 'empty_files'):
            total[key] += sums[key]
        for key in ('events', 'inconsistent_dis_weights'):
            total[key] += sums[key]
    if len(factors) != 1:
        raise ValueError(f'Different weight factors in the inputs: {factors}')
    total['weight_factor'] = factors.pop()
    return total


def fmt(sw, sw2, scale=1.0):
    return f'{sw * scale:.6g} +- {math.sqrt(sw2) * scale:.6g}'


def tables(total, target, failed_job_factor):
    prepare = [r for r in total['normalization'].values() if r['stage'] == 'prepareEvents']
    replay = [r for r in total['normalization'].values() if r['stage'] == 'NewMuDISGenerator']
    prepare_sw = math.fsum(r['sum_weights'] for r in prepare)
    scale = target / prepare_sw * failed_job_factor
    out = []

    out.append(f'Files: {len(total["files"])} (+ {len(total["empty_files"])} empty), events: {total["events"]}')
    out.append(f'preparation complete: {total["preparation_complete"]}, weight factor: {total["weight_factor"]}')
    if total['inconsistent_dis_weights']:
        out.append(f'WARNING: {total["inconsistent_dis_weights"]} DIS-DIS pairs with different weights')
    out.append(f'scale f_w = target / sum w(prepareEvents) = {scale:.9g}\n')

    out.append(f'{"Stage":20} {"input muons":>12} {"sum w":>14} {"sum w per spill":>16}')
    for stage, records in (('prepareEvents', prepare), ('NewMuDISGenerator', replay)):
        sw = math.fsum(r['sum_weights'] for r in records)
        out.append(f'{stage:20} {sum(r["input_muons"] for r in records):>12} {sw:>14.6g} {sw * scale:>16.6g}')

    sw_head, scaled_head = 'sum w +- sigma', "sum w' +- sigma' / spill"
    out.append(f'\n{"Step":4} {"N_MC":>10} {sw_head:>30} {scaled_head:>30}   selection')
    for step, (n, sw, sw2) in enumerate(total['cutflow']['ALL']):
        out.append(f'{step:<4} {n:>10} {fmt(sw, sw2):>30} {fmt(sw, sw2, scale):>30}   {STEPS[step]}')

    for step in range(len(STEPS)):
        out.append(f'\nMaterials after selection {step}: {STEPS[step]}')
        out.append(f'{"Material":10} {"Events":>9} {"Pairs":>8} {"DIS-DIS":>8} {"DIS-Soft":>8} {"Soft-Soft":>9} {scaled_head:>30}')
        for mat in MATERIALS + ('ALL',):
            n, sw, sw2 = total['cutflow'][mat][step]
            pairs = [total['pairs'][mat][step][c][0] for c in COMPOSITIONS]
            pair_cols = [sum(pairs)] + pairs if step else ['-'] * 4
            out.append(f'{mat:10} {n:>9} ' + ' '.join(f'{p:>8}' for p in pair_cols[:3])
                       + f' {pair_cols[3]:>9} {fmt(sw, sw2, scale):>30}')

    out.append(f'\n{"Step":4} {"Origins":10} {"Pairs":>8} {sw_head:>30} {scaled_head:>30}')
    for step in range(1, len(STEPS)):
        for c in COMPOSITIONS:
            n, sw, sw2 = total['pairs']['ALL'][step][c]
            out.append(f'{step:<4} {c:10} {n:>8} {fmt(sw, sw2):>30} {fmt(sw, sw2, scale):>30}')
    return '\n'.join(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--path', default=PRODUCTION, help='production folder with sim_<uuid>/<g>/<r>/ replay files')
    parser.add_argument('--files', nargs='+', help='explicit replay files instead of all files under --path')
    parser.add_argument('--geo', default=GEOFILE, help='geometry file (same for all replay files)')
    parser.add_argument('--job', type=int, default=0, help='this job takes every njobs-th file, starting at job')
    parser.add_argument('--njobs', type=int, default=1)
    parser.add_argument('--nevents', type=int, default=-1, help='max events per file, -1 = all (for testing)')
    parser.add_argument('--out', default='muDIS_cutflow.json', help='JSON output of the process step')
    parser.add_argument('--weight-factor', type=float, default=WEIGHT_FACTOR)
    parser.add_argument('--merge', nargs='+', metavar='JSON', help='merge these JSON files and print the tables')
    parser.add_argument('--target-sum-weights', type=float, default=TARGET_SUM_WEIGHTS)
    parser.add_argument('--failed-job-factor', type=float, default=1.0)
    parser.add_argument('--table-out', help='also write the tables to this text file')
    args = parser.parse_args()

    if not args.merge:
        process(args)
        return
    text = tables(merge(args.merge), args.target_sum_weights, args.failed_job_factor)
    print(text)
    if args.table_out:
        with open(args.table_out, 'w') as stream:
            stream.write(text + '\n')


if __name__ == '__main__':
    main()
