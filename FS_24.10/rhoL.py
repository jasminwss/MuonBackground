# works with fairship 24.10
# For every muon DIS event with the interaction in the decay volume (helium):
# prints rho*L from MC (MCTrack[2].GetWeight()) and rho*L from helium_rhoL().

import ROOT, os

paths = [
    '/eos/experiment/ship/simulation/bkg/MuonDIS_2024helium/8070735/Tr',
    '/eos/experiment/ship/simulation/bkg/MuonDIS_2024helium/8070735/SBT',
]


def helium_rhoL(event, track_index=0,
                rho_he=1.78e-4, tol=6e-5, eps=1e-4, max_hops=256): #Anupama copy paste
    """
    Return helium-only rho*L (g/cm^2) for a DIS vertex.
    Uses TGeoNavigator to follow the track in both directions from the vertex.
    """
    nav = ROOT.gGeoManager.GetCurrentNavigator()
    if not nav:
        raise RuntimeError("No TGeoNavigator; load geometry first.")

    # --- get vertex & direction ---
    v = ROOT.TVector3()
    event.MCTrack[track_index].GetStartVertex(v)
    xv, yv, zv = v.X(), v.Y(), v.Z()

    px = event.MCTrack[track_index].GetPx()
    py = event.MCTrack[track_index].GetPy()
    pz = event.MCTrack[track_index].GetPz()
    pm = ROOT.TMath.Sqrt(px*px + py*py + pz*pz) or 1.0
    dx, dy, dz = px/pm, py/pm, pz/pm

    # --- helper: is this point in helium? ---
    def in_helium(x, y, z):
        nav.SetCurrentPoint(x, y, z)
        nav.FindNode()
        node = nav.GetCurrentNode()
        if not node: return False
        try:
            rho = node.GetMedium().GetMaterial().GetDensity()
        except Exception:
            return False
        return abs(rho - rho_he) <= tol

    # quick check that vertex is in helium (nudge if needed)
    if not (in_helium(xv, yv, zv) or
            in_helium(xv + dx*eps, yv + dy*eps, zv + dz*eps) or
            in_helium(xv - dx*eps, yv - dy*eps, zv - dz*eps)):
        return 0.0

    # --- helper: integrate helium length from point along direction ---
    def helium_len_from(x0, y0, z0, dx, dy, dz):
        nav.SetCurrentPoint(x0 + dx*eps, y0 + dy*eps, z0 + dz*eps)
        nav.SetCurrentDirection(dx, dy, dz)
        nav.FindNode()
        total, seen_he = 0.0, False
        for _ in range(max_hops):
            node = nav.GetCurrentNode()
            if not node: break
            try:
                rho = node.GetMedium().GetMaterial().GetDensity()
            except Exception:
                rho = -1
            in_he = abs(rho - rho_he) <= tol
            nav.FindNextBoundaryAndStep()
            step = nav.GetStep()
            if in_he:
                total += step
                seen_he = True
            elif seen_he:
                break
            if nav.IsOutside(): break
            cp = nav.GetCurrentPoint()
            nav.SetCurrentPoint(cp[0] + dx*eps, cp[1] + dy*eps, cp[2] + dz*eps)
        return total

    # --- integrate forward + backward from vertex ---
    L_fwd = helium_len_from(xv, yv, zv,  dx,  dy,  dz)
    L_bwd = helium_len_from(xv, yv, zv, -dx, -dy, -dz)
    return rho_he * (L_fwd + L_bwd)  # g/cm^2


def dis_region_basename(event, sgeo):
    node = sgeo.FindNode(event.MCTrack[0].GetStartX(),
                         event.MCTrack[0].GetStartY(),
                         event.MCTrack[0].GetStartZ())
    if not node:
        return None
    return node.GetName().split("_")[0]


def main():
    fgeo = None
    sgeo = None
    n_dv = 0
    print(f"{'jobDir':>12} {'event':>6} {'rhoL_MC':>14} {'rhoL_helper':>14} {'helper/MC':>10}")

    for current_path in paths:
        print(f"Processing path: {current_path}")

        for jobDir in sorted(os.listdir(current_path)):
            inputFile = f'{current_path}/{jobDir}/ship.conical.muonDIS-TGeant4_rec.root'
            try:
                f = ROOT.TFile.Open(inputFile)  # raises OSError in this ROOT version if the file is missing
            except OSError:
                f = None
            if not f or f.IsZombie():
                print(f"Could not open {inputFile}, skipping.")
                continue

            if sgeo is None:  # geometry is the same for all jobs, load it once
                fgeo = ROOT.TFile(f'{current_path}/{jobDir}/geofile_full.conical.muonDIS-TGeant4.root')
                sgeo = fgeo.FAIRGeom

            for eventNr, event in enumerate(f.cbmsim):
                if dis_region_basename(event, sgeo) != 'DecayVacuum':
                    continue
                rhoL_mc = event.MCTrack[2].GetWeight()
                rhoL_helper = helium_rhoL(event)
                ratio = rhoL_helper / rhoL_mc if rhoL_mc else float('nan')
                print(f"{jobDir:>12} {eventNr:>6} {rhoL_mc:>14.6e} {rhoL_helper:>14.6e} {ratio:>10.4f}")
                n_dv += 1

            f.Close()

    if fgeo:
        fgeo.Close()
    print(f"done, {n_dv} decay volume events")


main()
