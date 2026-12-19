# What does the calo scoring plane PID do? Compares true particle type and calo PID of the reco candidates' tracks.
# run with: pixi cvmfs /afs/cern.ch/work/j/jaweiss/FairShip_support python dis-PID.py

import glob
import os
from collections import Counter

import ROOT
import shipRoot_conf  # loads libgenfit2 + headers (GenFit 02-03-00 has no rootmap/PCM)

MAX_JOBS = 3  # job folders per path, None = all

PATHS = [
    '/eos/user/j/jaweiss/2026_Muon_Production/support_structure/MuonDIS/13113591/SBT',
    '/eos/user/j/jaweiss/2026_Muon_Production/support_structure/MuonDIS/13113591/Tr',
]

CALO_SPECIES = {0: 'e', 1: 'hadron', 2: 'mu'}  # CaloScoringPlanePID::Species, -1 = unknown

track_table = Counter()  # (true type, calo PID)
cand_table = Counter()   # (true types of the pair, pid_code)


def true_type(pdg):
    if abs(pdg) == 11: return 'e'
    if abs(pdg) == 13: return 'mu'
    return 'hadron'


def calo_pid_type(event, track_index):
    """Calo PID of a fit track; None if its MC track has no scoring plane hit."""
    mc_id = event.fitTrack2MC[track_index]
    if mc_id < 0:
        return None
    for i, links in enumerate(event.digiCaloScoringPlane2MC):
        print(f"Debug: Checking digiCaloScoringPlane2MC[{i}] = {links} against mc_id = {mc_id}")
        if links[0] == mc_id:
            return CALO_SPECIES.get(event.Digi_CaloScoringPlaneHits[i].GetPid())
    return None

def pid_decision(event,candidate):
    """
    PID decision of a two track candidate from the calo PID of its tracks.

    pid_code:   0     = hadronic,
                1     = dileptonic (any leptons),
                1.1   = dileptonic ee,
                1.2   = dileptonic μμ,
                1.3   = dileptonic eμ,
                2     = semileptonic(any lepton),
                2.1   = semileptonic containing an e,
                2.2   = semileptonic containing a μ,
                3     = at least one track has unknown PID (no calo hit)

    """

    d1_reco = calo_pid_type(event, candidate.GetDaughter(0))
    d2_reco = calo_pid_type(event, candidate.GetDaughter(1))
    if d1_reco is None or d2_reco is None:
        return 3

    # Track 1
    d1_is_lepton = d1_reco in ('e', 'mu')
    d1_is_mu     = (d1_reco == 'mu')
    d1_is_e      = (d1_reco == 'e')

    # Track 2
    d2_is_lepton = d2_reco in ('e', 'mu')
    d2_is_mu     = (d2_reco == 'mu')
    d2_is_e      = (d2_reco == 'e')


    if d1_is_lepton and d2_is_lepton:                       # dileptonic final state
        if d1_is_e and d2_is_e:                             # ee
            return 1.1
        if d1_is_mu and d2_is_mu:                           # mu mu
            return 1.2
        if (d1_is_e and d2_is_mu) or (d1_is_mu and d2_is_e):    # mu e / e mu
            return 1.3
        return 1

    if d1_is_lepton or d2_is_lepton:                        # semileptonic
        if (d1_is_e or d2_is_e):
            return 2.1
        if (d1_is_mu or d2_is_mu):
            return 2.2
        return 2

    return 0


# ---------- analysis ----------#
def main_analysis(event):
    for part in event.Particles:  # candidates
        pair = []
        for d in (part.GetDaughter(0), part.GetDaughter(1)):  # their two tracks
            mc = event.fitTrack2MC[d]
            t = true_type(event.MCTrack[mc].GetPdgCode()) if mc >= 0 else 'no MC'
            pair.append(t)
            track_table[(t, calo_pid_type(event, d))] += 1
        cand_table[(tuple(sorted(pair)), pid_decision(event, part))] += 1


def Main_function():
    files = 0
    for current_path in PATHS:
        if not os.path.isdir(current_path):
            print(f"Warning: path does not exist or is not a directory: '{current_path}'. Skipping.")
            continue
        print(f"Processing path: {current_path}")

        for jobDir in sorted(os.listdir(current_path))[:MAX_JOBS]:
            sim_files = glob.glob(f'{current_path}/{jobDir}/sim_*.root')
            reco_files = glob.glob(f'{current_path}/{jobDir}/reco_*.root')
            if not sim_files or not reco_files:
                print(f'Missing sim/reco file in {current_path}/{jobDir}, skipping.')
                continue

            # MC truth (MCTrack) lives in the sim file, reco output (Particles, ...) in ship_reco_sim
            # of the reco file -> attach as friend
            f = ROOT.TFile.Open(sim_files[0])
            tree = f.Get("cbmsim")
            tree.AddFriend("ship_reco_sim", reco_files[0])

            # only read what is used here, a new branch in main_analysis has to be added
            tree.SetBranchStatus("*", 0)
            for branch in ("MCTrack*", "fitTrack2MC*", "Particles*", "Digi_CaloScoringPlaneHits*", "digiCaloScoringPlane2MC*"):
                tree.SetBranchStatus(branch, 1)

            print(files, jobDir)
            files += 1

            for event in tree:
                main_analysis(event)

            f.Close()

    for name, table in (('Tracks: (true, calo PID)', track_table), ('Candidates: (true pair, pid_code)', cand_table)):
        print(f'\n--- {name}')
        for key, n in sorted(table.items(), key=str):  # key=str because None occurs as well
            print(key, n)


Main_function()
