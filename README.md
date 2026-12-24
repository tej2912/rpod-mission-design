<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/banner-dark.svg">
  <img src="assets/banner-light.svg" alt="RPOD mission design: docking windows and approach" width="100%">
</picture>

# RPOD mission design: docking windows and approach

Finds when a spinning target in a 550 km sun-synchronous orbit can be docked with, then plans the final approach. A window needs sunlight, a ground-station pass and a 30-60 deg sun angle on the docking port, all for at least 9 minutes.

<table>
<tr>
<td width="50%"><img src="plots/approach_3d.png" alt="Final approach in 3D"><br>Final approach in 3D</td>
<td width="50%"><img src="plots/target_spinning.png" alt="How the target spins"><br>How the target spins</td>
</tr>
<tr>
<td width="50%"><img src="plots/ground_track.png" alt="Ground tracks and stations"><br>Ground tracks and stations</td>
<td width="50%"><img src="plots/other_orbit_timeline.png" alt="Docking windows on the alternate orbit"><br>Docking windows on the alternate orbit</td>
</tr>
</table>

## Results

| Case | Outcome |
|---|---|
| Baseline orbit (LTAN 10:30) | No valid window. The best stretch is 7.70 min, over Wellington |
| Alternate orbit (LTDN 10:30) | Two windows over Svalbard. The first is 2026-07-11, 09:30:09 to 09:39:15 UTC |
| +V-bar approach | 1.254 m/s to the 10 m hold point, 1.356 m/s to contact |

## Folders

- `code/`: analysis scripts; settings and assumptions are in `config.py`
- `gmat/`: GMAT scripts and event reports
- `inputs/`: target attitude profile and DE421 ephemeris
- `results/`: CSV and JSON output
- `matlab_plots/`, `plots/`: plotting script and figures

## Running

Needs GMAT R2022a, Python 3.9 (NumPy, Skyfield) and MATLAB for the plots. Set `GMAT_EXE` in `code/gmat_run.py`, then run from `code/`:

    python gmat_run.py
    python part1_docking_windows.py --checks
    python check_given_orbit.py
    python sensitivity.py
    python phase_sweep.py
    python part2_approach.py
    python validation.py
    python export_plot_data.py

Then run `make_all_plots.m` from `matlab_plots/`.

The GMAT ephemerides (`gmat/output/*.e`) are not in the repository. `gmat_run.py` writes them, along with a fresh copy of the GMAT script with full output paths.
