"""
astro.py - Time systems, Sun ephemeris, orbit propagation (J2), reference
frames, eclipse and ground-station geometry.

All routines are vectorised with NumPy so a 10-day mission can be evaluated
at a 1 s step (864 001 epochs) in a few seconds.

Frame convention
----------------
ECI  : mean equator and mean equinox of date (consistent with the low-precision
       Sun model and with GMST used for Earth rotation).
ECEF : ECI rotated about Z by GMST (polar motion and UT1-UTC neglected).
LVLH : STK definition used by the attitude file:
         X = r / |r|              (radial, zenith, "R-bar")
         Z = (r x v) / |r x v|    (orbit normal, "H-bar")
         Y = Z x X                (along-track, ~velocity, "V-bar")
"""
import numpy as np
from datetime import datetime, timezone

import config as C

DEG = np.pi / 180.0


# ---------------------------------------------------------------------------
# Time
# ---------------------------------------------------------------------------
def julian_date(dt: datetime) -> float:
    """Julian date (UTC) of a timezone-aware datetime."""
    j2000 = datetime(2000, 1, 1, 12, 0, 0, tzinfo=timezone.utc)
    return 2451545.0 + (dt - j2000).total_seconds() / 86400.0


def gmst_rad(jd):
    """Greenwich mean sidereal time (IAU-1982), UT1 ~ UTC. jd may be an array."""
    t = (jd - 2451545.0) / 36525.0
    gmst_s = (67310.54841 + (876600.0 * 3600.0 + 8640184.812866) * t
              + 0.093104 * t ** 2 - 6.2e-6 * t ** 3)
    return np.mod(gmst_s * (2 * np.pi / 86400.0), 2 * np.pi)


# ---------------------------------------------------------------------------
# Sun (Astronomical Almanac low-precision model, ~0.01 deg, 1950-2050)
# ---------------------------------------------------------------------------
def sun_position_eci(jd):
    """Geocentric Sun position [km] in mean-of-date ECI. Returns (N,3)."""
    n = np.atleast_1d(jd) - 2451545.0
    L = np.mod(280.460 + 0.9856474 * n, 360.0) * DEG
    g = np.mod(357.528 + 0.9856003 * n, 360.0) * DEG
    lam = L + (1.915 * np.sin(g) + 0.020 * np.sin(2 * g)) * DEG
    eps = (23.439 - 4.0e-7 * n) * DEG
    r_au = 1.00014 - 0.01671 * np.cos(g) - 0.00014 * np.cos(2 * g)
    r = r_au * C.AU
    return np.stack([r * np.cos(lam),
                     r * np.cos(eps) * np.sin(lam),
                     r * np.sin(eps) * np.sin(lam)], axis=-1)


def mean_sun_ra_rad(jd):
    """Right ascension of the fictitious mean Sun (used to set LTAN)."""
    n = jd - 2451545.0
    return np.mod(280.460 + 0.9856474 * n, 360.0) * DEG


# ---------------------------------------------------------------------------
# Sun-synchronous orbit design
# ---------------------------------------------------------------------------
def sso_inclination_rad(a_km):
    """Inclination giving a nodal rate equal to the mean motion of the Sun."""
    n = np.sqrt(C.MU_EARTH / a_km ** 3)
    omega_dot_req = 2 * np.pi / (C.SIDEREAL_YEAR_DAYS * 86400.0)
    cos_i = -omega_dot_req / (1.5 * n * C.J2 * (C.R_EARTH / a_km) ** 2)
    return np.arccos(cos_i)


def initial_elements():
    """Mean elements of the target at the orbit epoch."""
    a = C.R_EARTH + C.ALTITUDE_KM
    inc = sso_inclination_rad(a)
    jd0 = julian_date(C.ORBIT_EPOCH)
    # LTAN 10:30 -> node is 1.5 h (22.5 deg) west of the mean Sun
    raan = np.mod(mean_sun_ra_rad(jd0) + (C.LTAN_HOURS - 12.0) * 15.0 * DEG,
                  2 * np.pi)
    return dict(a=a, e=C.ECC, i=inc, raan=raan, u0=C.ARG_LAT_0_DEG * DEG,
                jd0=jd0)


def secular_j2_rates(a, inc):
    """Secular J2 rates for a circular orbit [rad/s]: (raan_dot, u_dot)."""
    n = np.sqrt(C.MU_EARTH / a ** 3)
    k = C.J2 * (C.R_EARTH / a) ** 2
    raan_dot = -1.5 * n * k * np.cos(inc)
    argp_dot = 0.75 * n * k * (5 * np.cos(inc) ** 2 - 1)
    m_dot = n * (1 + 0.75 * k * (3 * np.cos(inc) ** 2 - 1))
    return raan_dot, m_dot + argp_dot


def propagate_secular_j2(t_since_epoch_s, el):
    """
    Analytical propagation of a circular orbit with secular J2 drift of the
    node and argument of latitude. Returns r, v in ECI [km, km/s], (N,3).
    """
    t = np.atleast_1d(t_since_epoch_s).astype(float)
    a, inc = el["a"], el["i"]
    raan_dot, u_dot = secular_j2_rates(a, inc)
    raan = el["raan"] + raan_dot * t
    u = el["u0"] + u_dot * t
    cO, sO, cu, su, ci, si = (np.cos(raan), np.sin(raan), np.cos(u),
                              np.sin(u), np.cos(inc), np.sin(inc))
    r = a * np.stack([cO * cu - sO * su * ci,
                      sO * cu + cO * su * ci,
                      su * si], axis=-1)
    # d r / d t = (dr/du) u_dot + (dr/dRAAN) raan_dot
    dr_du = a * np.stack([-cO * su - sO * cu * ci,
                          -sO * su + cO * cu * ci,
                          cu * si], axis=-1)
    dr_dO = a * np.stack([-sO * cu - cO * su * ci,
                          cO * cu - sO * su * ci,
                          np.zeros_like(u)], axis=-1)
    v = dr_du * u_dot + dr_dO * raan_dot
    return r, v


def _j2_accel(r):
    x, y, z = r
    rn = np.sqrt(x * x + y * y + z * z)
    k = 1.5 * C.J2 * C.MU_EARTH * C.R_EARTH ** 2 / rn ** 5
    zz = 5 * z * z / (rn * rn)
    a_kep = -C.MU_EARTH / rn ** 3 * r
    return a_kep + k * np.array([x * (zz - 1), y * (zz - 1), z * (zz - 3)])


def propagate_cowell_j2(t_out_s, el, step_s=10.0):
    """
    Numerical (Cowell, fixed-step RK4) integration of two-body + J2, starting
    from the *osculating* state built from the same elements. Used only as a
    sensitivity check of the mean/osculating interpretation. Output is
    interpolated (cubic Hermite) on t_out_s.
    """
    r0, v0 = propagate_secular_j2(0.0, el)
    y = np.concatenate([r0[0], v0[0]])
    t_end = float(np.max(t_out_s))
    nstep = int(np.ceil(t_end / step_s))
    T = np.arange(nstep + 1) * step_s
    Y = np.empty((nstep + 1, 6))
    Y[0] = y

    def f(s):
        return np.concatenate([s[3:], _j2_accel(s[:3])])

    h = step_s
    for k in range(nstep):
        k1 = f(y)
        k2 = f(y + 0.5 * h * k1)
        k3 = f(y + 0.5 * h * k2)
        k4 = f(y + h * k3)
        y = y + h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        Y[k + 1] = y
    # cubic Hermite interpolation using position + velocity
    t = np.asarray(t_out_s, float)
    idx = np.clip((t // h).astype(int), 0, nstep - 1)
    s = (t - T[idx]) / h
    p0, p1 = Y[idx, :3], Y[idx + 1, :3]
    m0, m1 = Y[idx, 3:] * h, Y[idx + 1, 3:] * h
    s = s[:, None]
    h00 = 2 * s ** 3 - 3 * s ** 2 + 1
    h10 = s ** 3 - 2 * s ** 2 + s
    h01 = -2 * s ** 3 + 3 * s ** 2
    h11 = s ** 3 - s ** 2
    r = h00 * p0 + h10 * m0 + h01 * p1 + h11 * m1
    v = ((6 * s ** 2 - 6 * s) * p0 + (3 * s ** 2 - 4 * s + 1) * m0
         + (-6 * s ** 2 + 6 * s) * p1 + (3 * s ** 2 - 2 * s) * m1) / h
    return r, v


# ---------------------------------------------------------------------------
# Frames
# ---------------------------------------------------------------------------
def lvlh_basis(r, v):
    """Rows of the returned (N,3,3) matrix are LVLH X, Y, Z in ECI (STK LVLH)."""
    x = r / np.linalg.norm(r, axis=1, keepdims=True)
    h = np.cross(r, v)
    z = h / np.linalg.norm(h, axis=1, keepdims=True)
    y = np.cross(z, x)
    return np.stack([x, y, z], axis=1)


def eci_to_ecef(r_eci, jd):
    th = gmst_rad(jd)
    c, s = np.cos(th), np.sin(th)
    x = c * r_eci[:, 0] + s * r_eci[:, 1]
    y = -s * r_eci[:, 0] + c * r_eci[:, 1]
    return np.stack([x, y, r_eci[:, 2]], axis=-1)


def geodetic_to_ecef(lat_deg, lon_deg, alt_km):
    lat, lon = lat_deg * DEG, lon_deg * DEG
    e2 = C.F_WGS84 * (2 - C.F_WGS84)
    N = C.R_EARTH / np.sqrt(1 - e2 * np.sin(lat) ** 2)
    return np.array([(N + alt_km) * np.cos(lat) * np.cos(lon),
                     (N + alt_km) * np.cos(lat) * np.sin(lon),
                     (N * (1 - e2) + alt_km) * np.sin(lat)])


def elevation_deg(r_ecef, lat_deg, lon_deg, alt_km):
    """Elevation of the satellite above the local (geodetic) horizon."""
    gs = geodetic_to_ecef(lat_deg, lon_deg, alt_km)
    lat, lon = lat_deg * DEG, lon_deg * DEG
    up = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon),
                   np.sin(lat)])
    rho = r_ecef - gs
    return np.degrees(np.arcsin(rho @ up / np.linalg.norm(rho, axis=1)))


# ---------------------------------------------------------------------------
# Eclipse (conical shadow, spherical Earth)
# ---------------------------------------------------------------------------
def shadow_state(r_sat, r_sun):
    """
    0 = full sunlight, 1 = penumbra, 2 = umbra (or antumbra).
    Uses apparent angular radii of Sun and Earth seen from the satellite.
    """
    d_sun = r_sun - r_sat
    dn = np.linalg.norm(d_sun, axis=1)
    rn = np.linalg.norm(r_sat, axis=1)
    th_s = np.arcsin(C.R_SUN / dn)
    th_e = np.arcsin(C.R_EARTH / rn)
    cosang = np.einsum("ij,ij->i", -r_sat, d_sun) / (rn * dn)
    th = np.arccos(np.clip(cosang, -1, 1))
    state = np.zeros(len(r_sat), dtype=np.int8)
    state[th < th_e + th_s] = 1
    state[th <= th_e - th_s] = 2
    return state


# ---------------------------------------------------------------------------
# Interval helpers
# ---------------------------------------------------------------------------
def mask_to_intervals(mask, t):
    """Contiguous True runs of a boolean mask -> list of (t_start, t_end)."""
    m = np.asarray(mask, dtype=np.int8)
    d = np.diff(np.concatenate([[0], m, [0]]))
    starts = np.where(d == 1)[0]
    ends = np.where(d == -1)[0] - 1
    return [(t[s], t[e]) for s, e in zip(starts, ends)]
