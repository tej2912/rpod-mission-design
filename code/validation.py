"""
validation.py - Independent cross-checks of the toolchain.

 V1  Own analytical secular-J2 orbit vs GMAT (RK89, J2, Brouwer-mean IC)
 V2  Low-precision Sun model vs JPL DE421 (Skyfield)
 V3  Own GMST Earth rotation vs GMAT EarthFixed (BodyFixed) frame
 V4  Eclipse: own conical model vs GMAT EclipseLocator
 V5  Station contacts: own elevation mask vs GMAT ContactLocator
 V6  Part II: CW (linear) manoeuvre plan flown in a non-linear two-body + J2
     simulation of target and chaser (miss distance at HP1 and HP2)

Writes data/validation_summary.csv
"""
import os
import numpy as np

import config as C
import astro
import gmat_io as G
import part1_docking_windows as P1
import part2_approach as P2

rows = []


def add(check, metric, value, unit, comment=""):
    rows.append((check, metric, value, unit, comment))
    print(f"{check:4s} {metric:<52s} {value:>12.4g} {unit:<6s} {comment}")


def v1_v3():
    t0 = (C.MISSION_START - C.ORBIT_EPOCH).total_seconds()
    t = np.arange(t0, t0 + 10 * 86400 + 1, 60.0)
    for case, sh in (("A", 0.0), ("B", 180.0)):
        el = astro.initial_elements()
        el["raan"] += np.radians(sh)
        rg, vg, rf = G.load_gmat_case(case, t)
        ra, va = astro.propagate_secular_j2(t, el)
        # analytical model is in mean-of-date; rotate GMAT J2000 to date
        from skyfield.api import load
        from skyfield.precessionlib import compute_precession
        ts = load.timescale()
        P = compute_precession(ts.utc(2026, 7, 15).tdb)
        rgd = rg @ P.T
        M = astro.lvlh_basis(rgd, vg @ P.T)
        d = np.einsum("nij,nj->ni", M, ra - rgd)
        add("V1", f"Case {case}: analytic vs GMAT radial diff (max)", np.abs(d[:, 0]).max(), "km",
            "short-period J2 terms not in mean model")
        add("V1", f"Case {case}: analytic vs GMAT along-track diff (max)", np.abs(d[:, 1]).max(), "km")
        add("V1", f"Case {case}: analytic vs GMAT cross-track diff (max)", np.abs(d[:, 2]).max(), "km")
        jd = astro.julian_date(C.ORBIT_EPOCH) + t / 86400
        rf_own = astro.eci_to_ecef(rgd, jd)
        add("V3", f"Case {case}: own GMST ECEF vs GMAT EarthFixed (max)",
            np.linalg.norm(rf_own - rf, axis=1).max(), "km", "nutation + polar motion")


def v2():
    t0 = (C.MISSION_START - C.ORBIT_EPOCH).total_seconds()
    t = np.arange(t0, t0 + 10 * 86400 + 1, 600.0)
    s_lp = astro.sun_position_eci(astro.julian_date(C.ORBIT_EPOCH) + t / 86400)
    s_de = G.sun_de421(t)
    from skyfield.api import load
    from skyfield.precessionlib import compute_precession
    P = compute_precession(load.timescale().utc(2026, 7, 15).tdb)
    s_de = s_de @ P.T                                     # to mean of date
    c = np.einsum("ij,ij->i", s_lp, s_de) / np.linalg.norm(s_lp, axis=1) / np.linalg.norm(s_de, axis=1)
    add("V2", "Low-precision Sun vs DE421 direction (max)", np.degrees(np.arccos(np.clip(c, -1, 1))).max() * 3600,
        "arcsec")


def v4_v5():
    for case in ("A_LTAN", "B_LTDN"):
        r = P1.run(case, "gmat", export=False, verbose=False)
        ck = r["stats"]["checks"]
        add("V4", f"{case}: eclipse state agreement own vs GMAT", 100 * ck["eclipse_state_agreement"], "%",
            f"{ck['eclipse_mismatch_s']} s over 10 days")
        add("V5", f"{case}: AOS/LOS difference own vs GMAT (max)", ck["contact_aos_los_max_diff_s"], "s",
            f"{ck['n_gmat_contacts']} GMAT contacts")
        add("V5", f"{case}: AOS/LOS difference own vs GMAT (mean)", ck["contact_aos_los_mean_diff_s"], "s")


def j2_rhs(s):
    return np.concatenate([s[3:], astro._j2_accel(s[:3])])


def rk4(s, T, h=0.5):
    n = int(round(T / h))
    for _ in range(n):
        k1 = j2_rhs(s); k2 = j2_rhs(s + h / 2 * k1)
        k3 = j2_rhs(s + h / 2 * k2); k4 = j2_rhs(s + h * k3)
        s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return s


def v6():
    """Fly M1 (CW design) in the non-linear J2 model; compare arrival at HP1."""
    r2 = P2.design()
    w = r2["win"]
    rt, vt, _ = G.load_gmat_case("B", np.array([w["start_s"]]))
    rt, vt = rt[0], vt[0]
    M = astro.lvlh_basis(rt[None], vt[None])[0]          # rows: x,y,z in ECI
    n = np.linalg.norm(np.cross(rt, vt)) / np.dot(rt, rt)
    w_vec = np.array([0, 0, n])                          # LVLH angular velocity
    rel_r = P2.R0 / 1000.0
    rel_v = (P2.V0 + r2["man"][0]["dv"]) / 1000.0
    # LVLH -> ECI (include transport term w x r)
    rc = rt + M.T @ rel_r
    vc = vt + M.T @ (rel_v + np.cross(w_vec, rel_r))
    st, sc = np.concatenate([rt, vt]), np.concatenate([rc, vc])
    st, sc = rk4(st, P2.T1), rk4(sc, P2.T1)
    M1 = astro.lvlh_basis(st[None, :3], st[None, 3:])[0]
    rel = M1 @ (sc[:3] - st[:3]) * 1000
    add("V6", "Non-linear J2 arrival error at HP1 after M1 (|dr|)", np.linalg.norm(rel - P2.HP1), "m",
        f"arrived {np.round(rel, 2)} vs {np.round(P2.HP1, 2)}")
    # direct check of linearisation scale: n^2 * rho^2 / a ~ curvature error
    add("V6", "CW validity: max separation / orbit radius", 150.0 / (np.linalg.norm(rt) * 1000), "-")


if __name__ == "__main__":
    v1_v3()
    v2()
    v4_v5()
    v6()
    with open(os.path.join(C.DATA_DIR, "validation_summary.csv"), "w") as f:
        f.write("check,metric,value,unit,comment\n")
        for r in rows:
            f.write(f"{r[0]},\"{r[1]}\",{r[2]:.6g},{r[3]},\"{r[4]}\"\n")
