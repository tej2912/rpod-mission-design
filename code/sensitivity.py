"""
sensitivity.py - How robust is the docking-window result to the assumptions
made where a value was not fixed?

For each case the script reports the number of docking windows and the longest
interval during which all three constraints hold for a single station.
Results are written to data/sensitivity_cases.csv.
"""
import os
import numpy as np

import config as C
import astro
import attitude as att
import part1_docking_windows as P


def evaluate(u0_deg=0.0, raan_shift_deg=0.0, quat_transpose=True,
             penumbra_is_eclipse=True, min_el=5.0, propagator="secular",
             sun_band=(30.0, 60.0)):
    el = astro.initial_elements()
    el["u0"] = np.radians(u0_deg)
    el["raan"] += np.radians(raan_shift_deg)
    t0 = (C.MISSION_START - C.ORBIT_EPOCH).total_seconds()
    t1 = (C.MISSION_END - C.ORBIT_EPOCH).total_seconds()
    t = np.arange(t0, t1 + 0.5, 1.0)
    jd = el["jd0"] + t / 86400
    if propagator == "secular":
        r, v = astro.propagate_secular_j2(t, el)
    else:
        r, v = astro.propagate_cowell_j2(t, el)
    rs = astro.sun_position_eci(jd)
    sh = astro.shadow_state(r, rs)
    sunlit = sh == 0 if penumbra_is_eclipse else sh < 2
    ta, qa = att.read_stk_attitude(C.ATTITUDE_FILE)
    q = att.slerp(t, ta, qa)
    A = att.dcm_from_quat(q)
    p = np.array(C.DOCK_PORT_BODY) / np.linalg.norm(C.DOCK_PORT_BODY)
    port = np.einsum("nji,j->ni", A, p) if quat_transpose else np.einsum("nij,j->ni", A, p)
    M = astro.lvlh_basis(r, v)
    s = rs - r
    s /= np.linalg.norm(s, axis=1, keepdims=True)
    sl = np.einsum("nij,nj->ni", M, s)
    ang = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", sl, port), -1, 1)))
    illum = (ang >= sun_band[0]) & (ang <= sun_band[1])
    recef = astro.eci_to_ecef(r, jd)
    best, nwin, best_st = 0.0, 0, ""
    for name, lat, lon, alt in C.GROUND_STATIONS:
        vis = astro.elevation_deg(recef, lat, lon, alt) >= min_el
        for a, b in astro.mask_to_intervals(sunlit & illum & vis, t):
            if b - a > best:
                best, best_st = b - a, name
            nwin += (b - a) >= C.MIN_DOCK_DURATION_S
    return nwin, best, best_st


CASES = [
    ("Baseline (mean elements, u0=0, A^T q, penumbra=eclipse, el>=5)", {}),
    ("Cowell J2, osculating initial state", dict(propagator="cowell")),
    ("Penumbra counted as sunlit", dict(penumbra_is_eclipse=False)),
    ("Min. elevation 0 deg", dict(min_el=0.0)),
    ("Quaternion applied as A q (opposite convention)", dict(quat_transpose=False)),
    ("Descending node at 10:30 (LTDN)", dict(raan_shift_deg=180.0)),
] + [(f"Initial argument of latitude u0 = {u:.0f} deg", dict(u0_deg=u))
     for u in range(30, 360, 30)]


if __name__ == "__main__":
    rows = []
    for name, kw in CASES:
        n, best, st = evaluate(**kw)
        rows.append((name, n, best, st))
        print(f"{name:<62s} windows={n:3d}  longest={best/60:5.2f} min ({st})")
    with open(os.path.join(C.DATA_DIR, "sensitivity_cases.csv"), "w") as f:
        f.write("case,n_docking_windows,longest_all_constraint_interval_min,station\n")
        for name, n, best, st in rows:
            f.write(f"\"{name}\",{n},{best/60:.2f},{st}\n")
