"""
export_plot_data.py - Writes every data series needed by the MATLAB plotting
scripts (../matlab/*.m) to data/plot/*.csv.  Times are seconds from the orbit
epoch (1 Jul 2026 06:30:00 UTC) unless stated otherwise.
"""
import os
import numpy as np

import config as C
import astro
import part1_docking_windows as P1
import part2_approach as P2

OUT = os.path.join(C.DATA_DIR, "plot")
os.makedirs(OUT, exist_ok=True)


def save(name, header, arr, fmt="%.6f"):
    np.savetxt(os.path.join(OUT, name), arr, delimiter=",", header=header,
               comments="", fmt=fmt)


def intervals(res, tag):
    """All constraint intervals as rows: type_id, start_s, end_s."""
    t = res["t"]
    rows = []
    rows += [(1, a, b) for a, b in astro.mask_to_intervals(res["sunlit"], t)]
    rows += [(2, a, b) for a, b in astro.mask_to_intervals(res["illum"], t)]
    for k, (name, *_ ) in enumerate(C.GROUND_STATIONS):
        rows += [(3 + k, a, b) for a, b in astro.mask_to_intervals(res["vis"][name], t)]
    rows += [(7, w["start_s"], w["end_s"]) for w in res["windows"]]
    rows += [(8, w["start_s"], w["end_s"]) for w in res["near"][:3]]
    save(f"gantt_intervals_{tag}.csv", "type,start_s,end_s", np.array(rows), "%.0f")


def zooms(res, tag, items, pad=600):
    t = res["t"]
    for k, (a, b, st) in enumerate(items, 1):
        sel = (t >= a - pad) & (t <= b + pad)
        allok = res["sunlit"] & res["illum"] & res["vis"][st]
        arr = np.column_stack([t[sel], res["sunlit"][sel], res["illum"][sel],
                               res["vis"][st][sel], allok[sel], res["sun_angle"][sel],
                               res["elev"][st][sel]])
        save(f"zoom_{tag}_{k}.csv", "t_s,sunlit,illum,gs_visible,all_ok,sun_angle_deg,elev_deg",
             arr, "%.3f")
        with open(os.path.join(OUT, f"zoom_{tag}_{k}_meta.txt"), "w") as f:
            f.write(f"{a:.0f},{b:.0f},{st}\n")


def groundtrack(res, tag):
    rf = res["r_ecef"]
    lat = np.degrees(np.arcsin(rf[:, 2] / np.linalg.norm(rf, axis=1)))
    lon = np.degrees(np.arctan2(rf[:, 1], rf[:, 0]))
    good = res["illum"] & res["sunlit"]
    win = np.zeros(len(lat), bool)
    for w in res["windows"]:
        win |= (res["t"] >= w["start_s"]) & (res["t"] <= w["end_s"])
    s = slice(0, len(lat), 10)
    save(f"groundtrack_{tag}.csv", "t_s,lat_deg,lon_deg,illum_and_sunlit,in_window",
         np.column_stack([res["t"][s], lat[s], lon[s], good[s], win[s]]), "%.4f")


def main():
    resA = P1.run("A_LTAN", export=False, verbose=False)
    resB = P1.run("B_LTDN", export=False, verbose=False)

    # attitude / spin (Case B geometry; port vector identical in both cases)
    t, pl = resB["t"], resB["port_lvlh"]
    save("spin_port_10min.csv", "t_s,port_x,port_y,port_z",
         np.column_stack([t[:600], pl[:600]]))
    cone = np.degrees(np.arccos(pl[:, 1]))
    save("spin_cone_6h.csv", "t_s,cone_deg", np.column_stack([t[:6 * 3600:5], cone[:6 * 3600:5]]))
    k = slice(0, 96 * 60)
    save("sun_angle_one_orbit.csv", "t_s,sun_angle_deg,sun_vbar_deg,sunlit",
         np.column_stack([t[k], resB["sun_angle"][k], resB["sun_vbar_angle"][k], resB["sunlit"][k]]))

    for res, tag in ((resA, "A"), (resB, "B")):
        intervals(res, tag)
        groundtrack(res, tag)
    zooms(resB, "B", [(w["start_s"], w["end_s"], w["station"]) for w in resB["windows"]])
    zooms(resA, "A", [(w["start_s"], w["end_s"], w["station"]) for w in resA["near"][:2]])

    # ground stations
    with open(os.path.join(OUT, "ground_stations.csv"), "w") as f:
        f.write("name,lat_deg,lon_deg\n")
        for n, la, lo, _ in C.GROUND_STATIONS:
            f.write(f"{n},{la},{lo}\n")

    # Part II
    r2 = P2.design()
    save("p2_trajectory.csv", "t_s,x_m,y_m,z_m", r2["traj"])
    for i, s in enumerate(r2["safety"], 1):
        save(f"p2_drift_{i}.csv", "x_m,y_m,z_m", s["r"][:3000])
    names = list(r2["cam"].keys())
    for i, kname in enumerate(names, 1):
        save(f"p2_cam_{i}.csv", "x_m,y_m,z_m", r2["cam"][kname]["r"])
    with open(os.path.join(OUT, "p2_cam_names.csv"), "w") as f:
        f.write("id,name,min_range_m,range_after_orbit_m\n")
        for i, kname in enumerate(names, 1):
            f.write(f"{i},\"{kname}\",{r2['cam'][kname]['min_range']:.3f},"
                    f"{r2['cam'][kname]['final_range']:.1f}\n")
    with open(os.path.join(OUT, "p2_maneuvers.csv"), "w") as f:
        f.write("id,t_s,kind,dvx,dvy,dvz,dv_mag\n")
        for m in r2["man"]:
            f.write(f"{m['id']},{m['t']:.0f},{m['kind']},{m['dv'][0]:.6f},{m['dv'][1]:.6f},"
                    f"{m['dv'][2]:.6f},{m['dv_mag']:.6f}\n")
    save("p2_trade.csv", "T1_s,dv_mps", np.column_stack([r2["trade_T"], r2["trade_dv"]]))
    tl = r2["timeline"]
    with open(os.path.join(OUT, "p2_meta.csv"), "w") as f:
        f.write("T1,t_m3,t_m4,t_contact,win_len,total_dv,sun_x,sun_y,sun_z,ax_x,ax_y,ax_z\n")
        sv = r2["sun_lvlh"][0]
        f.write(f"{P2.T1},{tl['t_m3']},{tl['t_m4']},{tl['t_contact']},{tl['win_len']},"
                f"{r2['total']:.6f},{sv[0]:.6f},{sv[1]:.6f},{sv[2]:.6f},"
                f"{P2.AX[0]:.6f},{P2.AX[1]:.6f},{P2.AX[2]:.6f}\n")
    # sun angle at port for each candidate axis during the approach
    sl = r2["sun_lvlh"]
    axes = [[0, 1, 0], [0, -1, 0], [-1, 0, 0], [1, 0, 0], [0, 0, 1], [0, 0, -1], list(P2.AX)]
    ang = np.column_stack([np.degrees(np.arccos(np.clip(sl @ np.array(a, float), -1, 1))) for a in axes])
    save("p2_sun_angle_axes.csv", "t_s,pVbar,mVbar,mRbar,pRbar,pHbar,mHbar,selected",
         np.column_stack([r2["ts"] - r2["ts"][0], ang]), "%.4f")
    print("plot data written to", OUT, len(os.listdir(OUT)), "files")


if __name__ == "__main__":
    main()
