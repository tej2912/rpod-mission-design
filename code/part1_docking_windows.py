"""
part1_docking_windows.py - Part I: docking window analysis.

Pipeline
--------
1. Target ephemeris from NASA GMAT (J2-only, RK89, Brouwer-mean initial
   state, see gmat_run.py), interpolated to a 1 s grid.  Engines "secular"
   (analytical J2) and "cowell" (own RK4) are kept as independent checks.
2. Sun from JPL DE421 (Skyfield); eclipse intervals from GMAT EclipseLocator
   (umbra + penumbra), cross-checked with an own conical shadow model.
3. Ground-station elevation from the GMAT Earth-fixed ephemeris (el >= 5 deg),
   cross-checked against GMAT ContactLocator.
4. Attitude file (body wrt LVLH, 60 s) -> SLERP to 1 s -> docking-port axis in
   LVLH -> angle to the Sun vector from the target centre.
5. A docking window is a continuous interval in which, for ONE station,
       sunlit  AND  station visible  AND  30 deg <= sun angle <= 60 deg
   holds for >= 9 min.  Any start epoch in [win_start, win_end - 9 min] is a
   valid start of the 9-minute final approach.
6. Export CSV files and a JSON summary used by the plotting / report scripts.

Run:  python gmat_run.py ; python part1_docking_windows.py  [--checks]
"""
import json
import os
import sys
import time
from datetime import timedelta

import numpy as np

import config as C
import astro
import attitude as att
import gmat_io as G


def iso(t_s):
    """Seconds since orbit epoch -> ISO UTC string."""
    return (C.ORBIT_EPOCH + timedelta(seconds=float(t_s))).strftime(
        "%Y-%m-%d %H:%M:%S")


CASES = {
    # case id : (label, RAAN shift [deg])
    "A_LTAN": ("Case A - as specified: ascending node at 10:30 LMST", 0.0),
    "B_LTDN": ("Case B - operational: descending node at 10:30 LMST", 180.0),
    # extra GMAT runs of the given orbit (see check_given_orbit.py)
    "C_LTAN_TRUESUN": ("Check C - LTAN 10:30 taken from the true Sun", 0.0),
    "D_LTAN_OSC": ("Check D - LTAN 10:30, 550 km taken as osculating altitude", 0.0),
}


def run(case="A_LTAN", propagator="gmat", export=True, verbose=True):
    t0 = time.time()
    el = astro.initial_elements()
    el["raan"] = (el["raan"] + np.radians(CASES[case][1])) % (2 * np.pi)
    t_start = (C.MISSION_START - C.ORBIT_EPOCH).total_seconds()
    t_end = (C.MISSION_END - C.ORBIT_EPOCH).total_seconds()
    t = np.arange(t_start, t_end + 0.5 * C.DT_S, C.DT_S)
    jd = el["jd0"] + t / 86400.0

    # --- 1. Orbit ---------------------------------------------------------
    checks = {}
    cl = case[0]
    if propagator == "gmat":
        r, v, r_ecef = G.load_gmat_case(cl, t)
        r_sun = G.sun_de421(t)
    else:
        if propagator == "secular":
            r, v = astro.propagate_secular_j2(t, el)
        else:
            r, v = astro.propagate_cowell_j2(t, el)
        r_sun = astro.sun_position_eci(jd)
        r_ecef = astro.eci_to_ecef(r, jd)

    # --- 2. Sun & eclipse -------------------------------------------------
    shadow = astro.shadow_state(r, r_sun)           # own conical model
    if propagator == "gmat":
        sh_g = np.zeros(len(t), dtype=np.int8)
        for a, b, typ in G.read_eclipse_typed(cl):
            i0, i1 = np.searchsorted(t, a), np.searchsorted(t, b, side="right")
            sh_g[i0:i1] = np.maximum(sh_g[i0:i1], 2 if typ == "Umbra" else 1)
        checks["eclipse_state_agreement"] = float((np.sign(sh_g) == np.sign(shadow)).mean())
        checks["eclipse_mismatch_s"] = int((np.sign(sh_g) != np.sign(shadow)).sum())
        shadow = sh_g
    sunlit = shadow == 0 if C.PENUMBRA_IS_ECLIPSE else shadow < 2

    # --- 3. Ground stations -----------------------------------------------
    elev = {}
    for name, lat, lon, alt in C.GROUND_STATIONS:
        elev[name] = astro.elevation_deg(r_ecef, lat, lon, alt)
    vis = {k: e >= C.MIN_ELEVATION_DEG for k, e in elev.items()}
    if propagator == "gmat":        # compare AOS/LOS with GMAT ContactLocator
        gc = G.read_contacts(cl)
        diffs = []
        for name in vis:
            mine = astro.mask_to_intervals(vis[name], t)
            for a, b in gc[name.replace(" ", "")]:
                if a <= t[0] + 1 or b >= t[-1] - 1:
                    continue
                k = np.argmin([abs(m[0] - a) for m in mine])
                diffs += [abs(mine[k][0] - a), abs(mine[k][1] - b)]
        checks["contact_aos_los_max_diff_s"] = float(np.max(diffs))
        checks["contact_aos_los_mean_diff_s"] = float(np.mean(diffs))
        checks["n_gmat_contacts"] = sum(len(v_) for v_ in gc.values())

    # --- 4. Attitude & sun angle -----------------------------------------
    t_att, q_att = att.read_stk_attitude(C.ATTITUDE_FILE)
    q = att.slerp(t, t_att, q_att)
    port_lvlh = att.body_vector_in_lvlh(q, C.DOCK_PORT_BODY)
    M = astro.lvlh_basis(r, v)                        # rows = LVLH axes in ECI
    s_eci = r_sun - r
    s_eci /= np.linalg.norm(s_eci, axis=1, keepdims=True)
    sun_lvlh = np.einsum("nij,nj->ni", M, s_eci)
    sun_angle = np.degrees(np.arccos(np.clip(
        np.einsum("ij,ij->i", sun_lvlh, port_lvlh), -1, 1)))
    illum = (sun_angle >= C.SUN_ANGLE_MIN_DEG) & (sun_angle <= C.SUN_ANGLE_MAX_DEG)
    # angle between the Sun and the +V-bar (spin axis) - used for interpretation
    sun_vbar_angle = np.degrees(np.arccos(np.clip(sun_lvlh[:, 1], -1, 1)))
    beta = 90.0 - np.degrees(np.arccos(np.clip(sun_lvlh[:, 2], -1, 1)))

    # --- 5. Docking windows ----------------------------------------------
    windows = []
    for name in vis:
        ok = sunlit & vis[name] & illum
        for a, b in astro.mask_to_intervals(ok, t):
            dur = b - a
            if dur >= C.MIN_DOCK_DURATION_S:
                sel = (t >= a) & (t <= b)
                # the ground-station pass that contains the window
                pa, pb = [iv for iv in astro.mask_to_intervals(vis[name], t)
                          if iv[0] <= a and iv[1] >= b][0]
                windows.append(dict(
                    station=name, start_s=a, end_s=b, duration_s=dur,
                    latest_start_s=b - C.MIN_DOCK_DURATION_S,
                    sun_angle_min=float(sun_angle[sel].min()),
                    sun_angle_max=float(sun_angle[sel].max()),
                    elev_max=float(elev[name][sel].max()),
                    pass_start_s=pa, pass_end_s=pb,
                    beta_deg=float(beta[sel].mean())))
    windows.sort(key=lambda w: w["start_s"])
    for k, w in enumerate(windows, 1):
        w["id"] = k

    # --- statistics ----------------------------------------------------------
    # near-miss intervals (all constraints, single station, >= 3 min)
    near = []
    for name in vis:
        for a, b in astro.mask_to_intervals(sunlit & vis[name] & illum, t):
            if b - a >= 180:
                near.append(dict(station=name, start_s=a, end_s=b, duration_s=b - a))
    near.sort(key=lambda w: -w["duration_s"])

    stats = dict(
        case=case, case_label=CASES[case][0],
        propagator=propagator,
        a_km=el["a"], inc_deg=np.degrees(el["i"]),
        raan0_deg=np.degrees(el["raan"]),
        period_min=2 * np.pi / astro.secular_j2_rates(el["a"], el["i"])[1] / 60,
        raan_dot_deg_day=np.degrees(astro.secular_j2_rates(el["a"], el["i"])[0]) * 86400,
        n_epochs=len(t),
        frac_sunlit=float(sunlit.mean()),
        frac_illum=float(illum.mean()),
        frac_any_gs=float(np.any(np.stack(list(vis.values())), 0).mean()),
        frac_all=float((sunlit & illum & np.any(np.stack(list(vis.values())), 0)).mean()),
        beta_min=float(beta.min()), beta_max=float(beta.max()),
        port_cone_deg=float(np.degrees(np.arccos(port_lvlh[:, 1])).max()),
        port_cone_min_deg=float(np.degrees(np.arccos(port_lvlh[:, 1])).min()),
        spin_rate_deg_s=float(att.spin_characteristics(t_att, q_att)[0].mean()),
        n_windows=len(windows),
        checks=checks,
        runtime_s=time.time() - t0,
    )

    if verbose:
        print(f"[{case} / {propagator}] a={el['a']:.3f} km  i={stats['inc_deg']:.4f} deg  "
              f"RAAN0={stats['raan0_deg']:.3f} deg  P={stats['period_min']:.3f} min")
        print(f"  sunlit {stats['frac_sunlit']*100:.1f}%  illum {stats['frac_illum']*100:.1f}%  "
              f"GS {stats['frac_any_gs']*100:.1f}%  all {stats['frac_all']*100:.2f}%")
        print(f"  beta {stats['beta_min']:.2f}..{stats['beta_max']:.2f} deg; "
              f"port cone {stats['port_cone_min_deg']:.2f}..{stats['port_cone_deg']:.2f} deg; "
              f"spin {stats['spin_rate_deg_s']:.4f} deg/s")
        print(f"  {len(windows)} docking windows:")
        for w in windows:
            print(f"   #{w['id']:2d} {w['station']:<12s} {iso(w['start_s'])} -> "
                  f"{iso(w['end_s'])}  {w['duration_s']/60:6.2f} min  "
                  f"sun {w['sun_angle_min']:.1f}-{w['sun_angle_max']:.1f}  "
                  f"elmax {w['elev_max']:.1f}")
        print(f"  checks {checks}")
        print(f"  runtime {stats['runtime_s']:.1f} s")

    result = dict(t=t, jd=jd, r=r, v=v, r_ecef=r_ecef, r_sun=r_sun, shadow=shadow,
                  sunlit=sunlit, elev=elev, vis=vis, sun_angle=sun_angle,
                  illum=illum, sun_lvlh=sun_lvlh, port_lvlh=port_lvlh,
                  sun_vbar_angle=sun_vbar_angle, beta=beta, windows=windows,
                  stats=stats, el=el, near=near, case=case)
    if export:
        export_files(result)
    return result


# ---------------------------------------------------------------------------
# CSV / JSON export
# ---------------------------------------------------------------------------
def export_files(res):
    out = os.path.join(C.DATA_DIR, res["case"])
    os.makedirs(out, exist_ok=True)
    t = res["t"]

    # Ground-station passes
    with open(os.path.join(out, "ground_station_passes.csv"), "w") as f:
        f.write("pass_id,station,AOS_UTC,LOS_UTC,duration_min,max_elevation_deg,"
                "meets_9min\n")
        rows = []
        for name in res["vis"]:
            for a, b in astro.mask_to_intervals(res["vis"][name], t):
                sel = (t >= a) & (t <= b)
                rows.append((a, name, b, res["elev"][name][sel].max()))
        rows.sort()
        for k, (a, name, b, em) in enumerate(rows, 1):
            f.write(f"{k},{name},{iso(a)},{iso(b)},{(b-a)/60:.2f},{em:.2f},"
                    f"{'YES' if b-a >= C.MIN_DOCK_DURATION_S else 'NO'}\n")

    # Eclipse windows (penumbra + umbra)
    with open(os.path.join(out, "eclipse_windows.csv"), "w") as f:
        f.write("eclipse_id,entry_UTC(penumbra),umbra_entry_UTC,umbra_exit_UTC,"
                "exit_UTC(penumbra),total_duration_min,umbra_duration_min\n")
        ecl = astro.mask_to_intervals(res["shadow"] > 0, t)
        for k, (a, b) in enumerate(ecl, 1):
            sel = (t >= a) & (t <= b)
            um = astro.mask_to_intervals(res["shadow"][sel] == 2, t[sel])
            ua, ub = (um[0][0], um[-1][1]) if um else (np.nan, np.nan)
            f.write(f"{k},{iso(a)},{iso(ua) if um else ''},{iso(ub) if um else ''},"
                    f"{iso(b)},{(b-a)/60:.2f},{(ub-ua)/60 if um else 0:.2f}\n")

    # Sun-angle / constraint time history (10 s)
    step = int(round(C.CSV_DT_S / C.DT_S))
    sl = slice(0, len(t), step)
    names = list(res["vis"].keys())
    with open(os.path.join(out, "sun_angle_timeseries_10s.csv"), "w") as f:
        f.write("UTC,t_from_epoch_s,sun_LVLH_x,sun_LVLH_y,sun_LVLH_z,"
                "port_LVLH_x,port_LVLH_y,port_LVLH_z,sun_angle_deg,"
                "illumination_ok,shadow_state(0=sun;1=penumbra;2=umbra),"
                + ",".join(f"elev_{n.replace(' ', '_')}_deg" for n in names)
                + ",any_gs_visible\n")
        S, P = res["sun_lvlh"][sl], res["port_lvlh"][sl]
        ang, il, sh = res["sun_angle"][sl], res["illum"][sl], res["shadow"][sl]
        E = np.stack([res["elev"][n][sl] for n in names], 1)
        anyv = (E >= C.MIN_ELEVATION_DEG).any(1)
        for k, tk in enumerate(t[sl]):
            f.write(f"{iso(tk)},{tk:.0f},{S[k,0]:.6f},{S[k,1]:.6f},{S[k,2]:.6f},"
                    f"{P[k,0]:.6f},{P[k,1]:.6f},{P[k,2]:.6f},{ang[k]:.3f},"
                    f"{int(il[k])},{sh[k]},"
                    + ",".join(f"{e:.3f}" for e in E[k]) + f",{int(anyv[k])}\n")

    # Illumination intervals (1 s resolution)
    with open(os.path.join(out, "illumination_intervals.csv"), "w") as f:
        f.write("id,start_UTC,end_UTC,duration_s,sunlit_throughout\n")
        for k, (a, b) in enumerate(astro.mask_to_intervals(res["illum"], t), 1):
            sel = (t >= a) & (t <= b)
            f.write(f"{k},{iso(a)},{iso(b)},{b-a:.0f},"
                    f"{'YES' if res['sunlit'][sel].all() else 'NO'}\n")

    # Docking windows
    with open(os.path.join(out, "docking_windows.csv"), "w") as f:
        f.write("window_id,ground_station,window_start_UTC,window_end_UTC,"
                "duration_min,latest_approach_start_UTC,start_epoch_margin_min,"
                "sun_angle_min_deg,sun_angle_max_deg,max_elevation_deg,"
                "gs_pass_AOS_UTC,gs_pass_LOS_UTC,beta_deg\n")
        for w in res["windows"]:
            f.write(f"{w['id']},{w['station']},{iso(w['start_s'])},{iso(w['end_s'])},"
                    f"{w['duration_s']/60:.2f},{iso(w['latest_start_s'])},"
                    f"{(w['latest_start_s']-w['start_s'])/60:.2f},"
                    f"{w['sun_angle_min']:.2f},{w['sun_angle_max']:.2f},"
                    f"{w['elev_max']:.2f},{iso(w['pass_start_s'])},"
                    f"{iso(w['pass_end_s'])},{w['beta_deg']:.2f}\n")

    with open(os.path.join(out, "near_miss_intervals.csv"), "w") as f:
        f.write("rank,ground_station,start_UTC,end_UTC,all_constraints_duration_min\n")
        for k, w in enumerate(res["near"], 1):
            f.write(f"{k},{w['station']},{iso(w['start_s'])},{iso(w['end_s'])},"
                    f"{w['duration_s']/60:.2f}\n")

    summary = dict(stats=res["stats"],
                   near_miss=[{**w, "start_utc": iso(w["start_s"]),
                               "end_utc": iso(w["end_s"])} for w in res["near"][:10]],
                   windows=[{**w, "start_utc": iso(w["start_s"]),
                             "end_utc": iso(w["end_s"]),
                             "latest_start_utc": iso(w["latest_start_s"])}
                            for w in res["windows"]])
    with open(os.path.join(out, "part1_summary.json"), "w") as f:
        json.dump(summary, f, indent=2, default=float)


if __name__ == "__main__":
    for case in CASES:
        run(case)
        if "--checks" in sys.argv:
            run(case, "secular", export=False)
            run(case, "cowell", export=False)
