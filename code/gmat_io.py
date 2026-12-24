"""
gmat_io.py - Readers for the GMAT output files and the Skyfield/DE421 Sun.

  read_stk_ephemeris : GMAT EphemerisFile (STK-TimePosVel) -> t, r, v
  hermite            : cubic Hermite interpolation of position/velocity
  read_eclipse       : GMAT EclipseLocator report -> list of (start, end, type)
  read_contacts      : GMAT ContactLocator report -> {station: [(start, end)]}
  sun_de421          : geocentric Sun vector (J2000/GCRS) from JPL DE421 via Skyfield
"""
import os
from datetime import datetime, timezone

import numpy as np

import config as C

GMAT_OUT = os.path.join(C.ROOT, "gmat", "output")
DE421 = os.path.join(C.ROOT, "inputs", "de421.bsp")
if not os.path.exists(DE421):
    DE421 = r"B:\GMAT\data\planetary_ephem\spk\de421.bsp"


def _t_from_epoch(s):
    d = datetime.strptime(s.strip(), "%d %b %Y %H:%M:%S.%f").replace(tzinfo=timezone.utc)
    return (d - C.ORBIT_EPOCH).total_seconds()


def read_stk_ephemeris(path):
    """Return t [s from ORBIT_EPOCH], r [km], v [km/s]."""
    rows, scen, on = [], None, False
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s.startswith("ScenarioEpoch"):
                scen = _t_from_epoch(s.split(None, 1)[1])
            elif s.startswith("EphemerisTimePosVel"):
                on = True
            elif s.startswith("END"):
                break
            elif on and s:
                rows.append([float(x) for x in s.split()])
    a = np.array(rows)
    return a[:, 0] + scen, a[:, 1:4], a[:, 4:7]


def hermite(tq, t, r, v):
    """Cubic Hermite interpolation using position and velocity."""
    tq = np.asarray(tq, float)
    i = np.clip(np.searchsorted(t, tq, side="right") - 1, 0, len(t) - 2)
    h = (t[i + 1] - t[i])[:, None]
    s = ((tq - t[i])[:, None]) / h
    p0, p1, m0, m1 = r[i], r[i + 1], v[i] * h, v[i + 1] * h
    rq = ((2 * s ** 3 - 3 * s ** 2 + 1) * p0 + (s ** 3 - 2 * s ** 2 + s) * m0
          + (-2 * s ** 3 + 3 * s ** 2) * p1 + (s ** 3 - s ** 2) * m1)
    vq = ((6 * s ** 2 - 6 * s) * p0 + (3 * s ** 2 - 4 * s + 1) * m0
          + (-6 * s ** 2 + 6 * s) * p1 + (3 * s ** 2 - 2 * s) * m1) / h
    return rq, vq


def load_gmat_case(case_letter, t):
    """GMAT ephemeris of Target<case> interpolated on t (J2000 and ECEF)."""
    te, re, ve = read_stk_ephemeris(os.path.join(GMAT_OUT, f"Target{case_letter}_J2000.e"))
    r, v = hermite(t, te, re, ve)
    tf, rf, vf = read_stk_ephemeris(os.path.join(GMAT_OUT, f"Target{case_letter}_ECEF.e"))
    r_ecef, _ = hermite(t, tf, rf, vf)
    return r, v, r_ecef


def read_eclipse_typed(case_letter):
    """List of (start, end, type)."""
    out = []
    with open(os.path.join(GMAT_OUT, f"Eclipse_Target{case_letter}.txt")) as f:
        for line in f:
            p = line.split()
            if len(p) >= 11 and p[0].isdigit():
                a = _t_from_epoch(" ".join(p[0:4]))
                b = _t_from_epoch(" ".join(p[4:8]))
                out.append((a, b, p[10]))
    return out


def read_contacts(case_letter):
    res, cur = {}, None
    with open(os.path.join(GMAT_OUT, f"Contacts_Target{case_letter}.txt")) as f:
        for line in f:
            s = line.strip()
            if s.startswith("Observer:"):
                cur = s.split(":", 1)[1].strip()
                res[cur] = []
            p = s.split()
            if cur and len(p) >= 9 and p[0].isdigit():
                res[cur].append((_t_from_epoch(" ".join(p[0:4])),
                                 _t_from_epoch(" ".join(p[4:8]))))
    return res


def sun_de421(t):
    """Geocentric Sun position [km] in GCRS (~J2000) from DE421, (N,3)."""
    from skyfield.api import load
    ts = load.timescale()
    eph = load(DE421)
    sec = C.ORBIT_EPOCH.second + np.asarray(t, float)
    tt = ts.utc(C.ORBIT_EPOCH.year, C.ORBIT_EPOCH.month, C.ORBIT_EPOCH.day,
                C.ORBIT_EPOCH.hour, C.ORBIT_EPOCH.minute, sec)
    return (eph["sun"] - eph["earth"]).at(tt).position.km.T
