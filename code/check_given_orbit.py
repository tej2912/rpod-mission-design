"""
check_given_orbit.py - Before saying the given orbit (LTAN 10:30) has no
docking window, check it a few more ways in GMAT.

  1. Is the GMAT orbit really LTAN 10:30?  The local time of every ascending
     node between 10 and 20 Jul is measured from the GMAT ephemeris
     (against the mean Sun and against the true Sun).
  2. Check C: LTAN 10:30 measured from the true Sun instead of the mean Sun
     (about 1 deg different node, equation of time).
  3. Check D: 550 km read as the osculating (instantaneous) altitude instead
     of the mean altitude (Keplerian start state in GMAT).

Checks C and D are propagated by GMAT with the same J2-only model, then put
through the same window search as Case A.  Output:
results/given_orbit_checks.csv

Run:  python check_given_orbit.py   (after gmat_run.py)
"""
import csv
import os
from datetime import timedelta

import numpy as np
from skyfield.api import load
from skyfield.precessionlib import compute_precession

import config as C
import astro
import gmat_io as G
import gmat_run
import part1_docking_windows as P1

SCRIPT = os.path.join(gmat_run.GMAT_DIR, "Given_Orbit_Checks.script")
OUT = os.path.join(C.DATA_DIR, "given_orbit_checks.csv")

ts = load.timescale()
eph = load(os.path.join(C.ROOT, "inputs", "de421.bsp"))


def true_minus_mean_sun_deg(dt):
    """Right ascension of the true (apparent) Sun minus the mean Sun, of date."""
    t = ts.from_datetime(dt)
    ra, _, _ = eph["earth"].at(t).observe(eph["sun"]).apparent().radec(epoch="date")
    d = ra.hours * 15.0 - np.degrees(astro.mean_sun_ra_rad(astro.julian_date(dt)))
    return (d + 180.0) % 360.0 - 180.0


def node_local_times(letter):
    """Local time of each ascending node in the mission window (hours)."""
    te, re, ve = G.read_stk_ephemeris(os.path.join(G.GMAT_OUT, f"Target{letter}_J2000.e"))
    out = []
    for k in np.where((re[:-1, 2] < 0) & (re[1:, 2] >= 0))[0]:
        f = -re[k, 2] / (re[k + 1, 2] - re[k, 2])
        tn = te[k] + f * (te[k + 1] - te[k])
        rn = re[k] + f * (re[k + 1] - re[k])
        dt = C.ORBIT_EPOCH + timedelta(seconds=float(tn))
        t = ts.from_datetime(dt)
        rd = compute_precession(t.tdb) @ rn                 # J2000 -> of date
        ra_node = np.degrees(np.arctan2(rd[1], rd[0]))
        ra_mean = np.degrees(astro.mean_sun_ra_rad(astro.julian_date(dt)))
        ra_true = ra_mean + true_minus_mean_sun_deg(dt)
        lt_mean = (12.0 + ((ra_node - ra_mean + 180) % 360 - 180) / 15.0)
        lt_true = (12.0 + ((ra_node - ra_true + 180) % 360 - 180) / 15.0)
        out.append((tn, lt_mean, lt_true))
    return np.array(out)


def main():
    shift_c = true_minus_mean_sun_deg(C.ORBIT_EPOCH)
    print(f"true Sun - mean Sun at epoch: {shift_c:+.3f} deg ({shift_c * 4:+.1f} min)")
    gmat_run.build_script(cases={"C": shift_c, "D": 0.0}, script=SCRIPT, osculating=("D",))
    gmat_run.run_gmat(SCRIPT)

    rows = []
    for letter, case, label in [("A", "A_LTAN", "Case A as specified (mean Sun, mean 550 km)"),
                                ("C", "C_LTAN_TRUESUN", "Check C: node from the true Sun"),
                                ("D", "D_LTAN_OSC", "Check D: 550 km osculating")]:
        nl = node_local_times(letter)
        win = nl[nl[:, 0] >= (C.MISSION_START - C.ORBIT_EPOCH).total_seconds()]
        res = P1.run(case, propagator="gmat", export=False, verbose=False)
        best = res["near"][0] if res["near"] else None
        rows.append(dict(
            run=label,
            ltan_mean_sun_min=f"{win[:, 1].min():.4f}", ltan_mean_sun_max=f"{win[:, 1].max():.4f}",
            ltan_true_sun_min=f"{win[:, 2].min():.4f}", ltan_true_sun_max=f"{win[:, 2].max():.4f}",
            n_windows=res["stats"]["n_windows"],
            longest_all_ok_min=f"{best['duration_s'] / 60:.2f}" if best else "0",
            longest_station=best["station"] if best else "-",
            longest_start_utc=P1.iso(best["start_s"]) if best else "-"))
        print(rows[-1])
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("written", OUT)


if __name__ == "__main__":
    main()
