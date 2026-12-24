"""
make_figures.py - All figures used in the report (saved to ../figures).
Run after part1_docking_windows.py (it re-runs the fast analysis in memory).
"""
import os
from datetime import timedelta

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.patches import Patch

import config as C
import astro
import attitude as att
import part1_docking_windows as P1
import part2_approach as P2

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "axes.grid": True, "grid.alpha": 0.3,
                     "axes.spines.top": False, "axes.spines.right": False})
COL = dict(sun="#F2B134", illum="#7A5195", gs="#2F6690", ok="#2A9D55",
           ecl="#404040", bad="#C0392B", grey="#9AA5B1")
os.makedirs(C.FIG_DIR, exist_ok=True)


def dt(t_s):
    return C.ORBIT_EPOCH + timedelta(seconds=float(t_s))


def save(fig, name):
    fig.savefig(os.path.join(C.FIG_DIR, name), dpi=200, bbox_inches="tight")
    plt.close(fig)


def bars(ax, mask, t, y, h, color, step=1):
    iv = astro.mask_to_intervals(mask, t)
    ax.broken_barh([(mdates.date2num(dt(a)), (b - a + step) / 86400) for a, b in iv],
                   (y - h / 2, h), facecolors=color, edgecolor="none")


# ---------------------------------------------------------------------------
def fig_spin(res):
    t, pl, ang = res["t"], res["port_lvlh"], res["sun_angle"]
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
    sel = slice(0, 600)
    ax[0].plot(pl[sel, 0], pl[sel, 2], color=COL["illum"])
    ax[0].set_xlabel("Port axis  X$_{LVLH}$ (radial)")
    ax[0].set_ylabel("Port axis  Z$_{LVLH}$ (cross-track)")
    ax[0].set_aspect("equal")
    ax[0].set_title("Port axis tip seen along +V-bar (10 min)")
    cone = np.degrees(np.arccos(pl[:, 1]))
    hrs = (t - t[0]) / 3600
    ax[1].plot(hrs[:6 * 3600], cone[:6 * 3600], lw=0.6, color=COL["gs"])
    ax[1].set_xlabel("Hours from mission start")
    ax[1].set_ylabel("Port axis angle from +V-bar [deg]")
    ax[1].set_title("Coning (nutation) of the port axis")
    k = slice(0, 96 * 60)
    ax[2].plot(hrs[k] * 60, ang[k], lw=0.5, color=COL["illum"], label="Sun angle at port")
    ax[2].plot(hrs[k] * 60, res["sun_vbar_angle"][k], lw=1.5, color=COL["sun"],
               label="Sun angle to +V-bar")
    ax[2].axhspan(30, 60, color=COL["ok"], alpha=0.15, label="30-60 deg band")
    ax[2].fill_between(hrs[k] * 60, 0, 180, where=~res["sunlit"][k], color=COL["ecl"],
                       alpha=0.15, label="Eclipse")
    ax[2].set_xlabel("Minutes from mission start")
    ax[2].set_ylabel("Angle [deg]")
    ax[2].set_ylim(0, 180)
    ax[2].set_title("Sun angle over one orbit")
    ax[2].legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    save(fig, "target_spinning.png")


def fig_groundtrack(resA, resB):
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.9), sharey=True)
    for ax, res, title in [(axs[0], resA, "Case A - LTAN 10:30 (as specified)"),
                           (axs[1], resB, "Case B - LTDN 10:30")]:
        recef = res["r_ecef"]
        lat = np.degrees(np.arcsin(recef[:, 2] / np.linalg.norm(recef, axis=1)))
        lon = np.degrees(np.arctan2(recef[:, 1], recef[:, 0]))
        s = slice(0, len(lat), 20)
        ax.scatter(lon[s], lat[s], s=0.2, color=COL["grey"], alpha=0.25)
        good = res["illum"] & res["sunlit"]
        ax.scatter(lon[good][::10], lat[good][::10], s=0.6, color=COL["illum"],
                   label="Sunlit & 30-60 deg illumination")
        # 5-deg visibility footprint (central angle)
        rs = C.R_EARTH + C.ALTITUDE_KM
        e = np.radians(5)
        lam = np.pi / 2 - e - np.arcsin(C.R_EARTH / rs * np.cos(e))
        for name, la, lo, _ in C.GROUND_STATIONS:
            az = np.linspace(0, 2 * np.pi, 361)
            la0, lo0 = np.radians(la), np.radians(lo)
            plat = np.arcsin(np.sin(la0) * np.cos(lam) + np.cos(la0) * np.sin(lam) * np.cos(az))
            plon = lo0 + np.arctan2(np.sin(az) * np.sin(lam) * np.cos(la0),
                                    np.cos(lam) - np.sin(la0) * np.sin(plat))
            plon = (np.degrees(plon) + 180) % 360 - 180
            brk = np.where(np.abs(np.diff(plon)) > 180)[0] + 1
            for seg_lo, seg_la in zip(np.split(plon, brk), np.split(np.degrees(plat), brk)):
                ax.plot(seg_lo, seg_la, color=COL["gs"], lw=1)
            ax.plot(lo, la, "^", color=COL["gs"], ms=6)
            ax.text(lo + 3, la + 3, name, fontsize=7, color=COL["gs"])
        for w in res["windows"]:
            sel = (res["t"] >= w["start_s"]) & (res["t"] <= w["end_s"])
            ax.plot(lon[sel], lat[sel], color=COL["ok"], lw=3)
        ax.set_xlim(-180, 180)
        ax.set_ylim(-90, 90)
        ax.set_xlabel("Longitude [deg]")
        ax.set_title(title)
    axs[0].set_ylabel("Latitude [deg]")
    h = [Patch(color=COL["illum"], label="Sunlit + illumination OK"),
         Patch(color=COL["gs"], label="5 deg GS footprint"),
         Patch(color=COL["ok"], label="Valid docking window")]
    axs[1].legend(handles=h, fontsize=7, loc="lower left")
    fig.tight_layout()
    save(fig, "ground_track.png")


def gantt_overview(res, name, title):
    t = res["t"]
    rows = [("Sunlit (no eclipse)", res["sunlit"], COL["sun"]),
            ("Illumination 30-60 deg", res["illum"], COL["illum"])]
    for st in res["vis"]:
        rows.append((f"GS {st}", res["vis"][st], COL["gs"]))
    fig, ax = plt.subplots(figsize=(11, 3.8))
    n = len(rows)
    for k, (lab, m, c) in enumerate(rows):
        bars(ax, m, t, n - k, 0.7, c)
    # valid windows
    for w in res["windows"]:
        x = mdates.date2num(dt(w["start_s"]))
        ax.broken_barh([(x, w["duration_s"] / 86400)], (-0.35, 0.7),
                       facecolors=COL["ok"])
        ax.axvline(x, color=COL["ok"], lw=0.8, ls="--")
        ax.annotate(f"W{w['id']}\n{dt(w['start_s']):%d %b %H:%M}", (x, 0.45),
                    fontsize=7, color=COL["ok"], ha="center", va="bottom")
    if not res["windows"]:
        ax.text(0.5, 0.0, "NO VALID DOCKING WINDOW (all constraints >= 9 min)",
                transform=ax.get_yaxis_transform(), ha="center", va="center",
                color=COL["bad"], fontsize=9, fontweight="bold")
        for k, w in enumerate(res["near"][:3]):
            x = mdates.date2num(dt(w["start_s"]))
            ax.broken_barh([(x, w["duration_s"] / 86400)], (-0.35, 0.7),
                           facecolors=COL["bad"])
            ax.annotate(f"{w['duration_s']/60:.1f} min", (x, -0.45), fontsize=6,
                        color=COL["bad"], ha="center", va="top")
    ax.set_yticks(list(range(n, 0, -1)) + [0])
    ax.set_yticklabels([r[0] for r in rows] + ["VALID WINDOW (>= 9 min)"])
    ax.xaxis.set_major_locator(mdates.DayLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    ax.set_xlim(mdates.date2num(C.MISSION_START), mdates.date2num(C.MISSION_END))
    ax.set_ylim(-1, n + 0.6)
    ax.grid(axis="y", alpha=0)
    ax.set_title(title, fontsize=10)
    fig.tight_layout()
    save(fig, name)


def gantt_zoom(res, items, name, title, pad=600):
    t = res["t"]
    fig, axs = plt.subplots(len(items), 1, figsize=(11, 2.35 * len(items)), squeeze=False)
    for ax, (lab, a, b, st) in zip(axs[:, 0], items):
        sel = (t >= a - pad) & (t <= b + pad)
        tt = t[sel]
        rows = [("Sunlit", res["sunlit"][sel], COL["sun"]),
                ("Illum. 30-60 deg", res["illum"][sel], COL["illum"]),
                (f"GS {st}", res["vis"][st][sel], COL["gs"])]
        allok = res["sunlit"][sel] & res["illum"][sel] & res["vis"][st][sel]
        rows.append(("All constraints", allok, COL["ok"]))
        for k, (rl, m, c) in enumerate(rows):
            bars(ax, m, tt, 4 - k, 0.7, c)
        ax.broken_barh([(mdates.date2num(dt(a)), C.MIN_DOCK_DURATION_S / 86400)],
                       (-0.35, 0.7), facecolors="none", edgecolor="k", hatch="///")
        ax.set_yticks([4, 3, 2, 1, 0])
        ax.set_yticklabels([r[0] for r in rows] + ["9-min approach"])
        ax2 = ax.twinx()
        ax2.plot([dt(x) for x in tt], res["sun_angle"][sel], color="k", lw=0.5, alpha=0.6)
        ax2.axhline(30, color="k", ls=":", lw=0.6)
        ax2.axhline(60, color="k", ls=":", lw=0.6)
        ax2.set_ylim(0, 180)
        ax2.set_ylabel("Sun angle [deg]", fontsize=7)
        ax2.grid(False)
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
        ax.set_xlim(mdates.date2num(dt(a - pad)), mdates.date2num(dt(b + pad)))
        ax.set_ylim(-0.8, 4.6)
        ax.set_title(lab, fontsize=9, loc="left")
        ax.grid(axis="y", alpha=0)
    axs[-1, 0].set_xlabel("UTC")
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    save(fig, name)


# ---------------------------------------------------------------------------
def fig_part2(r2):
    tr = r2["traj"]
    man = [m for m in r2["man"] if m["kind"] == "impulse"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.0))
    # in-plane (V-bar horizontal, R-bar vertical)
    ax[0].plot(tr[:, 2], tr[:, 1], color=COL["gs"], lw=2, label="Planned path")
    for s, lab in zip(r2["safety"][:2], ["Drift if M2 fails", "Drift if radial thrust fails (30 m)"]):
        ax[0].plot(s["r"][:1500, 1], s["r"][:1500, 0], ls="--", lw=0.9, alpha=0.8,
                   label=lab)
    for m in man:
        k = np.argmin(np.abs(tr[:, 0] - m["t"]))
        ax[0].plot(tr[k, 2], tr[k, 1], "o", color=COL["bad"], ms=5)
        if m["id"] == "M4":
            continue
        lab = "M3/M4 (HP2)" if m["id"] == "M3" else ("M2 (HP1)" if m["id"] == "M2" else m["id"])
        ax[0].annotate(lab, (tr[k, 2], tr[k, 1]), xytext=(2, 7),
                       textcoords="offset points", fontsize=8, color=COL["bad"])
    ax[0].plot(0, 0, "s", color="k", ms=9)
    ax[0].annotate("Target", (0, 0), xytext=(-10, -14), textcoords="offset points", fontsize=8)
    ax[0].annotate("S0 (120, -80)", (120, -80), xytext=(-40, -12), textcoords="offset points", fontsize=8)
    ax[0].add_patch(plt.Circle((0, 0), 10, fill=False, ls=":", color="k"))
    ax[0].set_xlabel("Along-track y  (+V-bar)  [m]")
    ax[0].set_ylabel("Radial x  (+R-bar, up)  [m]")
    ax[0].set_title("Approach in the orbital plane (LVLH)")
    ax[0].set_xlim(-60, 160)
    ax[0].set_ylim(-110, 60)
    ax[0].set_aspect("equal")
    ax[0].legend(fontsize=6.5, loc="upper right")
    # time histories
    ax[1].plot(tr[:, 0], tr[:, 1], label="x radial")
    ax[1].plot(tr[:, 0], tr[:, 2], label="y along-track")
    ax[1].plot(tr[:, 0], tr[:, 3], label="z cross-track")
    ax[1].plot(tr[:, 0], np.linalg.norm(tr[:, 1:], axis=1), "k--", lw=1, label="range")
    for m in man:
        ax[1].axvline(m["t"], color=COL["bad"], lw=0.7, ls=":")
        ax[1].text(m["t"], 125, m["id"], fontsize=7, color=COL["bad"], ha="center")
    ax[1].axvspan(r2["timeline"]["t_m3"], r2["timeline"]["t_m4"], color=COL["ok"], alpha=0.15)
    ax[1].text(r2["timeline"]["t_m3"] + 2, -95, "hold\nHP2", fontsize=7, color=COL["ok"])
    ax[1].axvline(r2["timeline"]["win_len"], color="k", lw=1.2)
    ax[1].text(r2["timeline"]["win_len"] - 5, -60, "window\nclose", fontsize=7, ha="right")
    ax[1].set_xlabel("Time from window start [s]")
    ax[1].set_ylabel("Relative position [m]")
    ax[1].set_title("Relative position history")
    ax[1].legend(fontsize=7, loc="right")
    fig.tight_layout()
    save(fig, "approach_path.png")

    # 3D view
    fig = plt.figure(figsize=(6, 4.6))
    ax = fig.add_subplot(projection="3d")
    ax.plot(tr[:, 2], tr[:, 3], tr[:, 1], color=COL["gs"], lw=2)
    for m in man:
        k = np.argmin(np.abs(tr[:, 0] - m["t"]))
        ax.scatter(tr[k, 2], tr[k, 3], tr[k, 1], color=COL["bad"])
        ax.text(tr[k, 2], tr[k, 3], tr[k, 1] + 4, m["id"], fontsize=8)
    ax.scatter(0, 0, 0, marker="s", color="k", s=40)
    ax.quiver(0, 0, 0, 25 * P2.AX[1], 25 * P2.AX[2], 25 * P2.AX[0], color=COL["illum"])
    ax.text(26, -3, 3, "port axis", fontsize=7, color=COL["illum"])
    sv = r2["sun_lvlh"][0]
    ax.quiver(0, 0, 0, 40 * sv[1], 40 * sv[2], 40 * sv[0], color=COL["sun"])
    ax.text(40 * sv[1], 40 * sv[2], 40 * sv[0], "Sun (t0)", fontsize=7, color="#a0700a")
    ax.set_xlabel("y along-track [m]")
    ax.set_ylabel("z cross-track [m]")
    ax.set_zlabel("x radial [m]")
    ax.set_title("3-D approach, port axis and Sun direction")
    ax.view_init(22, -60)
    save(fig, "approach_3d.png")

    # dV breakdown + trade
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.4))
    ids = [m["id"] for m in r2["man"] if m["dv_mag"] > 1e-4]
    vals = [m["dv_mag"] for m in r2["man"] if m["dv_mag"] > 1e-4]
    cols = [COL["gs"] if m["kind"] == "impulse" else COL["illum"]
            for m in r2["man"] if m["dv_mag"] > 1e-4]
    b = ax[0].bar(ids, vals, color=cols)
    ax[0].bar_label(b, fmt="%.3f", fontsize=7)
    ax[0].set_ylabel("dV [m/s]")
    ax[0].set_title(f"dV per manoeuvre (total {r2['total']:.3f} m/s)")
    ax[0].legend(handles=[Patch(color=COL["gs"], label="Impulsive"),
                          Patch(color=COL["illum"], label="Continuous (forced line)")], fontsize=7)
    ax[1].plot(r2["trade_T"], r2["trade_dv"], color=COL["gs"])
    ax[1].axvline(P2.T1, color=COL["bad"], ls="--")
    ax[1].text(P2.T1 + 10, max(r2["trade_dv"]) * 0.8, f"selected T1 = {P2.T1:.0f} s\n(window-limited)",
               fontsize=7, color=COL["bad"])
    ax[1].set_xlabel("Transfer time S0 -> HP1, T1 [s]")
    ax[1].set_ylabel("M1 + M2 dV [m/s]")
    ax[1].set_title("Transfer-time trade (CW two-impulse)")
    ax[1].set_ylim(0, 3)
    fig.tight_layout()
    save(fig, "fuel_used.png")

    # CAM
    fig, ax = plt.subplots(figsize=(6, 3.8))
    for k, v in r2["cam"].items():
        ax.plot(v["r"][:, 1], v["r"][:, 0], lw=1, label=f"{k}: min {v['min_range']:.1f} m")
    ax.plot(0, 0, "ks")
    ax.set_xlabel("Along-track y [m]")
    ax.set_ylabel("Radial x [m]")
    ax.set_title(f"Collision-avoidance options from HP2 ({P2.CAM_DV} m/s, 1 orbit)")
    ax.legend(fontsize=6.5)
    save(fig, "escape_burns.png")


def main():
    resA = P1.run("A_LTAN", export=False, verbose=False)
    resB = P1.run("B_LTDN", export=False, verbose=False)
    fig_spin(resB)
    fig_groundtrack(resA, resB)
    gantt_overview(resA, "given_orbit_timeline.png",
                   "Case A (LTAN 10:30, as specified) - constraint timeline 10-20 Jul 2026")
    gantt_overview(resB, "other_orbit_timeline.png",
                   "Case B (LTDN 10:30) - constraint timeline and valid docking windows")
    gantt_zoom(resB, [(f"Window W{w['id']}  {dt(w['start_s']):%d %b %Y %H:%M:%S} - "
                       f"{dt(w['end_s']):%H:%M:%S} UTC  ({w['duration_s']/60:.2f} min, {w['station']})",
                       w["start_s"], w["end_s"], w["station"]) for w in resB["windows"]],
               "other_orbit_windows_zoomed.png", "Case B - zoom on each valid docking window")
    gantt_zoom(resA, [(f"Near-miss #{k+1}  {dt(w['start_s']):%d %b %Y %H:%M:%S} UTC  "
                       f"(all constraints only {w['duration_s']/60:.2f} min, {w['station']})",
                       w["start_s"], w["end_s"], w["station"]) for k, w in enumerate(resA["near"][:2])],
               "given_orbit_almost.png", "Case A - best near-miss intervals")
    r2 = P2.design()
    fig_part2(r2)
    print("figures written to", C.FIG_DIR)


if __name__ == "__main__":
    main()
