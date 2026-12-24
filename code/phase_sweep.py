"""
phase_sweep.py - The starting position of the target is not fixed along its
orbit at the 1 July epoch. This script tries every starting position from 0 to
359 deg (1 deg steps) for the given orbit (LTAN 10:30) with the fast formula
model and records the number of docking windows and the longest stretch in
which all three conditions hold.  Output: results/phase_sweep_given_orbit.csv
"""
import os
import config as C
import sensitivity as S

if __name__ == "__main__":
    out = os.path.join(C.DATA_DIR, "phase_sweep_given_orbit.csv")
    with open(out, "w") as f:
        f.write("u0_deg,n_docking_windows,longest_all_conditions_min,station\n")
        for u in range(0, 360):
            n, best, st = S.evaluate(u0_deg=u)
            f.write(f"{u},{n},{best/60:.3f},{st}\n")
            f.flush()
            print(u, n, round(best / 60, 2), st, flush=True)
    print("written", out)
