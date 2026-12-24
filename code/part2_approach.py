"""
part2_approach.py - Part II: close-range approach design with the
Clohessy-Wiltshire (Hill) equations.

LVLH axes (same as Part I / STK):
    x : radial (+ up, R-bar)      y : along-track (+ velocity, V-bar)
    z : orbit normal (H-bar)
CW equations (circular target orbit, mean motion n):
    x'' - 3 n^2 x - 2 n y' = a_x
    y'' + 2 n x'           = a_y
    z'' + n^2 z            = a_z

Initial state at the start of the first docking window:
    chaser 120 m ahead (+y), 80 m below (-x), 20 m cross-track (+z, sign assumed)
    relative velocity = 0 (ASSUMED - chaser held at this point by the previous
    phase; the sensitivity to a natural drift state is also computed).

Strategy selected: +V-bar approach (docking port re-oriented to +V-bar).
Sequence (all inside the 9.07 min first window of Case B):
    M1  t=0      CW two-impulse transfer, departure burn  S0 -> HP1 (+V-bar, 30 m)
    M2  t=T1     arrival burn at HP1 + start of straight-line V-bar closing
    C1  T1..T1+T2 continuous radial thrust for straight-line motion 30 m -> 10 m
    M3  t=T1+T2  stop burn at the final hold point HP2 (10 m in front of port)
    --  hold     V-bar hold point is a natural equilibrium (zero dV)
    M4  t=...    final translation start 10 m -> contact
    C2           continuous radial thrust for straight-line final translation
    contact      residual closing velocity absorbed by the docking mechanism
"""
import json
import os
from datetime import timedelta, datetime, timezone

import numpy as np

import config as C
import astro
import gmat_io as G

# ---------------------------------------------------------------------------
# Design parameters
# ---------------------------------------------------------------------------
A_KM = C.R_EARTH + C.ALTITUDE_KM
N = np.sqrt(C.MU_EARTH / A_KM ** 3)          # rad/s
R0 = np.array([-80.0, 120.0, 20.0])          # m  (x radial, y along, z cross)
V0 = np.zeros(3)                             # m/s ASSUMED
# Docking-port re-orientation for the approach: target body X aligned with
# +V-bar and body Z with -H-bar.  The port normal [0.9962, 0, 0.0872]_B is then
# canted 5 deg from +V-bar toward -H-bar - this keeps the Sun at 32-59 deg from
# the port during the whole approach (pure +V-bar would give 28.5 deg).
CANT = np.radians(5.0)
AX = np.array([0.0, np.cos(CANT), -np.sin(CANT)])   # approach (port) axis, LVLH
HP1 = 30.0 * AX                              # corridor entry / hold point 1
HP2 = 10.0 * AX                              # final hold point (10 m from port)
T1 = 210.0                                   # s   transfer time S0 -> HP1
V_CLOSE1 = 0.125                             # m/s straight-line speed 30 -> 10 m
T_HOLD = 30.0                                # s   hold / go-no-go at HP2
V_CLOSE2 = 0.08                              # m/s final translation speed 10 -> 0 m
CAM_DV = 0.10                                # m/s collision-avoidance burn size

# first docking window (Case B, window #1) - read from Part I output
WIN_FILE = os.path.join(C.DATA_DIR, "B_LTDN", "part1_summary.json")


# ---------------------------------------------------------------------------
# CW state transition matrix
# ---------------------------------------------------------------------------
def cw_stm(t, n=N):
    s, c = np.sin(n * t), np.cos(n * t)
    rr = np.array([[4 - 3 * c, 0, 0],
                   [6 * (s - n * t), 1, 0],
                   [0, 0, c]])
    rv = np.array([[s / n, 2 * (1 - c) / n, 0],
                   [2 * (c - 1) / n, (4 * s - 3 * n * t) / n, 0],
                   [0, 0, s / n]])
    vr = np.array([[3 * n * s, 0, 0],
                   [6 * n * (c - 1), 0, 0],
                   [0, 0, -n * s]])
    vv = np.array([[c, 2 * s, 0],
                   [-2 * s, 4 * c - 3, 0],
                   [0, 0, c]])
    return rr, rv, vr, vv


def cw_propagate(r0, v0, t):
    """Free CW motion sampled at times t (array). Returns r (N,3), v (N,3)."""
    R, V = [], []
    for tk in np.atleast_1d(t):
        rr, rv, vr, vv = cw_stm(tk)
        R.append(rr @ r0 + rv @ v0)
        V.append(vr @ r0 + vv @ v0)
    return np.array(R), np.array(V)


def two_impulse(r0, v0_minus, rf, vf_plus, tof):
    """Classical CW two-impulse rendezvous (Lambert-type for linear model)."""
    rr, rv, vr, vv = cw_stm(tof)
    v0_plus = np.linalg.solve(rv, rf - rr @ r0)
    vf_minus = vr @ r0 + vv @ v0_plus
    return v0_plus - v0_minus, vf_plus - vf_minus, v0_plus, vf_minus


def forced_vbar_line(y_start, y_end, speed):
    """
    Straight-line motion along the V-bar (x=z=0) at constant speed.
    Required acceleration from the CW equations: a_x = -2 n y' , a_y = 0.
    Returns duration [s], radial acceleration [m/s^2], continuous dV [m/s].
    """
    ydot = -speed * np.sign(y_start - y_end)
    T = abs(y_start - y_end) / speed
    ax = -2 * N * ydot
    return T, ax, abs(ax) * T


def forced_line(r_start, r_end, speed, n=N, steps=2000):
    """
    Straight-line motion at constant velocity between two LVLH points.
    Acceleration that the thrusters must supply (from the CW equations with
    r'' = 0):  a_x = -3 n^2 x - 2 n y',  a_y = 2 n x',  a_z = n^2 z.
    Returns duration, constant velocity, continuous dV vector-integral |a| dt.
    """
    d = r_end - r_start
    T = np.linalg.norm(d) / speed
    vel = d / T
    t = np.linspace(0, T, steps)
    r = r_start + np.outer(t, vel)
    a = np.column_stack([-3 * n ** 2 * r[:, 0] - 2 * n * vel[1],
                         2 * n * vel[0] * np.ones_like(t),
                         n ** 2 * r[:, 2]])
    amag = np.linalg.norm(a, axis=1)
    dv = np.trapz(amag, t)
    dv_vec = np.trapz(a, t, axis=0)
    return T, vel, dv, dv_vec


def min_range(r0, v0, horizon_s, dt=1.0):
    t = np.arange(0, horizon_s + dt, dt)
    r, _ = cw_propagate(r0, v0, t)
    d = np.linalg.norm(r, axis=1)
    k = int(np.argmin(d))
    return d[k], t[k], r


# ---------------------------------------------------------------------------
# Sun geometry in the first window
# ---------------------------------------------------------------------------
def sun_geometry(win, t_span=None):
    # Case B target ephemeris from GMAT, Sun from JPL DE421 (Skyfield)
    t_end = win["end_s"] if t_span is None else win["start_s"] + t_span
    ts = np.arange(win["start_s"], t_end + 1, 1.0)
    r, v, _ = G.load_gmat_case("B", ts)
    rs = G.sun_de421(ts)
    s = rs - r
    s /= np.linalg.norm(s, axis=1, keepdims=True)
    M = astro.lvlh_basis(r, v)
    sl = np.einsum("nij,nj->ni", M, s)
    axes = {"+V-bar (approach from ahead)": [0, 1, 0],
            "-V-bar (approach from behind)": [0, -1, 0],
            "-R-bar (port to nadir, approach from below)": [-1, 0, 0],
            "+R-bar (port to zenith, approach from above)": [1, 0, 0],
            "+H-bar (approach from +cross-track)": [0, 0, 1],
            "-H-bar (approach from -cross-track)": [0, 0, -1],
            "SELECTED: +V-bar, port canted 5 deg to -H": list(AX)}
    out = {}
    for k, a in axes.items():
        ang = np.degrees(np.arccos(np.clip(sl @ np.array(a, float), -1, 1)))
        out[k] = dict(min=float(ang.min()), max=float(ang.max()),
                      start=float(ang[0]), end=float(ang[-1]),
                      ok=bool((ang.min() >= 30) & (ang.max() <= 60)))
    lat = np.degrees(np.arcsin(r[:, 2] / np.linalg.norm(r, axis=1)))
    return out, sl, ts, lat


# ---------------------------------------------------------------------------
def design():
    with open(WIN_FILE) as f:
        win = json.load(f)["windows"][0]
    # ----- Leg 1: two-impulse transfer S0 -> HP1, arrive with closing speed
    v_arr = -V_CLOSE1 * AX                           # leave HP1 on the straight line
    dv1, dv2_combined, v0p, vfm = two_impulse(R0, V0, HP1, v_arr, T1)
    # split M2 into "arrival (null)" and "line start" for reporting
    dv2_null = -vfm
    dv2_start = v_arr
    # ----- Leg 2: straight-line 30 -> 10 m
    T2, _, dvc1, dvc1_vec = forced_line(HP1, HP2, V_CLOSE1)
    dv3 = V_CLOSE1 * AX                              # stop at HP2
    # hold at HP2: off-V-bar by 0.87 m cross-track -> a_z = n^2 z
    dv_hold = N ** 2 * abs(HP2[2]) * T_HOLD
    # ----- Final translation 10 -> 0 m
    T4, _, dvc2, dvc2_vec = forced_line(HP2, np.zeros(3), V_CLOSE2)
    dv4 = -V_CLOSE2 * AX

    t_m2 = T1
    t_m3 = T1 + T2
    t_m4 = t_m3 + T_HOLD
    t_contact = t_m4 + T4
    win_len = win["end_s"] - win["start_s"]
    sun_tab, sun_lvlh, ts, lat = sun_geometry(win, t_contact)

    man = [
        dict(id="M1", t=0.0, name="Transfer departure burn (S0 -> HP1, 30 m on approach axis)",
             dv=dv1, kind="impulse"),
        dict(id="M2", t=t_m2, name="HP1 arrival + start of straight-line closing (combined)",
             dv=dv2_combined, kind="impulse"),
        dict(id="C1", t=t_m2, name=f"Continuous radial thrust, straight line 30 -> 10 m ({T2:.0f} s)",
             dv=dvc1_vec, kind="continuous", dv_override=dvc1),
        dict(id="M3", t=t_m3, name="Braking burn at final hold point HP2 (10 m)",
             dv=dv3, kind="impulse"),
        dict(id="H", t=t_m3, name=f"Hold at HP2 ({T_HOLD:.0f} s), cross-track offset compensation",
             dv=np.array([0, 0, dv_hold]), kind="hold"),
        dict(id="M4", t=t_m4, name="Final translation start (10 m -> contact)",
             dv=dv4, kind="impulse"),
        dict(id="C2", t=t_m4, name=f"Continuous radial thrust, final translation ({T4:.0f} s)",
             dv=dvc2_vec, kind="continuous", dv_override=dvc2),
    ]
    for m in man:
        m["dv_mag"] = float(m.get("dv_override", np.linalg.norm(m["dv"])))
    total = sum(m["dv_mag"] for m in man)
    to_hp2 = sum(m["dv_mag"] for m in man if m["id"] in ("M1", "M2", "C1", "M3"))

    # ----- trajectory for plotting
    traj = []
    t_leg1 = np.arange(0, T1 + 1, 1.0)
    r1, _ = cw_propagate(R0, v0p, t_leg1)
    traj.append(np.column_stack([t_leg1, r1]))
    t_leg2 = np.arange(0, T2 + 1, 1.0)
    traj.append(np.column_stack([T1 + t_leg2, HP1 - V_CLOSE1 * np.outer(t_leg2, AX)]))
    t_h = np.arange(0, T_HOLD + 1, 1.0)
    traj.append(np.column_stack([t_m3 + t_h, np.tile(HP2, (len(t_h), 1))]))
    t_leg4 = np.arange(0, T4 + 1, 1.0)
    traj.append(np.column_stack([t_m4 + t_leg4, HP2 - V_CLOSE2 * np.outer(t_leg4, AX)]))
    traj = np.vstack(traj)

    # ----- passive-safety (failure) cases: free drift for one orbit
    P = 2 * np.pi / N
    safety = []
    d, tm, rA = min_range(R0, v0p, P)                 # M2 not executed
    safety.append(dict(case="M2 missed: free drift after M1", min_range=d, t_min=tm, r=rA))
    d, tm, rB = min_range(HP1, v_arr, P)               # radial thrust lost at HP1
    safety.append(dict(case="Radial thrust lost at start of 30->10 m line", min_range=d, t_min=tm, r=rB))
    d, tm, rC = min_range(HP2, np.zeros(3), P)        # hold point
    safety.append(dict(case="Hold at HP2 (perturbed by 1 cm/s radial-up)",
                       min_range=min_range(HP2, np.array([0.01, 0, 0]), P)[0],
                       t_min=min_range(HP2, np.array([0.01, 0, 0]), P)[1],
                       r=min_range(HP2, np.array([0.01, 0, 0]), P)[2]))
    # CAM from HP2: choose best direction among candidates
    cams = {"Radial-down (-R)": [-1, 0, 0], "Retrograde (-V)": [0, -1, 0],
            "Posigrade (+V)": [0, 1, 0], "Radial-up (+R)": [1, 0, 0],
            "Down + retro (-R,-V)/sqrt2": [-0.7071, -0.7071, 0],
            "Down + posigrade (-R,+V)/sqrt2": [-0.7071, 0.7071, 0]}
    cam_res = {}
    for k, u in cams.items():
        dmin, tmin, rr = min_range(HP2, CAM_DV * np.array(u), P)
        cam_res[k] = dict(min_range=dmin, final_range=float(np.linalg.norm(rr[-1])), r=rr)

    # ----- alternative strategies for comparison
    alt = {}
    # (a) R-bar approach from below: S0 -> (-30,0,0) two-impulse, R-bar line to -10 m
    R_hp1 = np.array([-30.0, 0, 0])
    v_arr_r = np.array([V_CLOSE1, 0, 0])
    a1, a2, _, _ = two_impulse(R0, V0, R_hp1, v_arr_r, T1)
    # straight line on R-bar: x'' = 0 -> a_x = -3 n^2 x, a_y = 2 n x' (constant)
    Tr = 20 / V_CLOSE1
    xs = np.linspace(-30, -10, 500)
    dv_r_line = 3 * N ** 2 * np.trapz(np.abs(xs), dx=(xs[1] - xs[0])) / V_CLOSE1 \
        + 2 * N * V_CLOSE1 * Tr
    dv_r_hold = 3 * N ** 2 * 10 * T_HOLD
    Tr4 = 10 / V_CLOSE2
    xs4 = np.linspace(-10, 0, 500)
    dv_r_fin = 3 * N ** 2 * np.trapz(np.abs(xs4), dx=(xs4[1] - xs4[0])) / V_CLOSE2 \
        + 2 * N * V_CLOSE2 * Tr4
    alt["R-bar (from below)"] = (np.linalg.norm(a1) + np.linalg.norm(a2) + dv_r_line
                                 + V_CLOSE1 + dv_r_hold + V_CLOSE2 + dv_r_fin)
    # (b) direct two-impulse S0 -> HP2 in the same total time to HP2
    b1, b2, _, _ = two_impulse(R0, V0, HP2, np.zeros(3), t_m3)
    alt["Direct 2-impulse S0 -> HP2 (no straight line)"] = np.linalg.norm(b1) + np.linalg.norm(b2)
    alt["+V-bar (selected)"] = total

    # ----- trade: transfer time vs dV of leg 1
    trade_T = np.arange(60, 1201, 10.0)
    trade_dv = []
    for T in trade_T:
        x1, x2, _, _ = two_impulse(R0, V0, HP1, v_arr, T)
        trade_dv.append(np.linalg.norm(x1) + np.linalg.norm(x2))

    # ----- sensitivity: chaser on natural co-elliptic drift instead of at rest
    v_drift = np.array([0.0, -1.5 * N * R0[0], 0.0])
    s1, s2, _, _ = two_impulse(R0, v_drift, HP1, v_arr, T1)

    return dict(win=win, sun_tab=sun_tab, sun_lvlh=sun_lvlh, ts=ts, lat=lat,
                man=man, total=total, to_hp2=to_hp2, traj=traj, safety=safety,
                cam=cam_res, alt=alt, trade_T=trade_T, trade_dv=np.array(trade_dv),
                drift=dict(v=v_drift, dv1=s1, dv2=s2,
                           total=np.linalg.norm(s1) + np.linalg.norm(s2)),
                timeline=dict(T1=T1, T2=T2, t_m3=t_m3, t_m4=t_m4, T4=T4,
                              t_contact=t_contact, win_len=win_len),
                v0p=v0p, vfm=vfm, n=N, period=P)


def export(res):
    out = os.path.join(C.DATA_DIR, "part2")
    os.makedirs(out, exist_ok=True)
    w0 = C.ORBIT_EPOCH + timedelta(seconds=res["win"]["start_s"])
    with open(os.path.join(out, "maneuver_plan.csv"), "w") as f:
        f.write("id,epoch_UTC,t_from_window_start_s,description,type,"
                "dv_radial_mps,dv_alongtrack_mps,dv_crosstrack_mps,dv_magnitude_mps\n")
        for m in res["man"]:
            e = (w0 + timedelta(seconds=m["t"])).strftime("%Y-%m-%d %H:%M:%S")
            f.write(f"{m['id']},{e},{m['t']:.0f},\"{m['name']}\",{m['kind']},"
                    f"{m['dv'][0]:.5f},{m['dv'][1]:.5f},{m['dv'][2]:.5f},{m['dv_mag']:.5f}\n")
        f.write(f"TOTAL,,,,,,,,{res['total']:.5f}\n")
    with open(os.path.join(out, "approach_trajectory_lvlh.csv"), "w") as f:
        f.write("t_from_window_start_s,x_radial_m,y_alongtrack_m,z_crosstrack_m\n")
        for row in res["traj"]:
            f.write(f"{row[0]:.0f},{row[1]:.4f},{row[2]:.4f},{row[3]:.4f}\n")
    with open(os.path.join(out, "sun_angle_candidate_axes_window1.csv"), "w") as f:
        f.write("docking_axis,sun_angle_start_deg,sun_angle_end_deg,min_deg,max_deg,meets_30_60\n")
        for k, v in res["sun_tab"].items():
            f.write(f"\"{k}\",{v['start']:.2f},{v['end']:.2f},{v['min']:.2f},{v['max']:.2f},{v['ok']}\n")


def main():
    res = design()
    export(res)
    tl = res["timeline"]
    print(f"n = {res['n']:.6e} rad/s, period {res['period']/60:.2f} min")
    print("Window:", res["win"]["start_utc"], "->", res["win"]["end_utc"],
          f"({tl['win_len']:.0f} s)")
    for k, v in res["sun_tab"].items():
        print(f"  {k:<48s} {v['min']:6.2f}-{v['max']:6.2f}  ok={v['ok']}")
    print("v0+ after M1:", res["v0p"], " v- at HP1:", res["vfm"])
    for m in res["man"]:
        print(f"  {m['id']:3s} t={m['t']:6.0f}s  dv=({m['dv'][0]:+.4f},{m['dv'][1]:+.4f},"
              f"{m['dv'][2]:+.4f})  |dv|={m['dv_mag']:.4f}  {m['name']}")
    print(f"  to HP2: {res['to_hp2']:.4f} m/s   total incl. final translation: {res['total']:.4f} m/s")
    print(f"  contact at t={tl['t_contact']:.0f}s, window {tl['win_len']:.0f}s")
    for s in res["safety"]:
        print(f"  safety: {s['case']:<55s} min range {s['min_range']:.2f} m at {s['t_min']:.0f}s")
    for k, v in res["cam"].items():
        print(f"  CAM {k:<32s} min {v['min_range']:.2f} m  after 1 orbit {v['final_range']:.1f} m")
    for k, v in res["alt"].items():
        print(f"  ALT {k:<45s} {v:.4f} m/s")
    print("  drift sensitivity:", res["drift"]["total"], res["drift"]["v"])
    k = np.argmin(res["trade_dv"])
    print("  trade min dv", res["trade_dv"][k], "at T", res["trade_T"][k])
    return res


if __name__ == "__main__":
    main()
