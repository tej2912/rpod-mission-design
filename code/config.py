"""
config.py - Mission parameters, physical constants and analysis settings.

Every value that is *assumed* is marked
"ASSUMED" so it can be traced to the Assumptions table of the report.
"""
from datetime import datetime, timezone
import os

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT, "results")
FIG_DIR = os.path.join(ROOT, "plots")
REPORT_DIR = os.path.join(ROOT, "report")
ATTITUDE_FILE = os.path.join(ROOT, "inputs", "Target_Attitude_Profile.a")

# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------
MU_EARTH = 398600.4418          # km^3/s^2   (EGM96 / WGS84)
R_EARTH = 6378.137              # km         equatorial radius (WGS84)
J2 = 1.08262668e-3              # -          (EGM96 normalised -> unnormalised)
F_WGS84 = 1.0 / 298.257223563   # -          flattening (ground stations only)
OMEGA_EARTH = 7.2921150e-5      # rad/s
R_SUN = 696000.0                # km         solar radius
AU = 149597870.7                # km
SIDEREAL_YEAR_DAYS = 365.2421897  # tropical year used for the SSO node rate

# ---------------------------------------------------------------------------
# Target orbit
# ---------------------------------------------------------------------------
ALTITUDE_KM = 550.0             # circular
LTAN_HOURS = 10.5               # local time of ascending node 10:30
ORBIT_EPOCH = datetime(2026, 7, 1, 6, 30, 0, tzinfo=timezone.utc)
ECC = 0.0
# ASSUMED: target is at the ascending node (argument of latitude u = 0) at epoch
ARG_LAT_0_DEG = 0.0
# ASSUMED: 550 km is the *mean* (Kozai) altitude; elements propagated with
# secular J2 rates (same idea as STK's "J2Perturbation" propagator).
# A Cowell (numerical) J2 run is used as a sensitivity check.

# ---------------------------------------------------------------------------
# Mission window
# ---------------------------------------------------------------------------
MISSION_START = datetime(2026, 7, 10, 6, 30, 0, tzinfo=timezone.utc)
MISSION_END = datetime(2026, 7, 20, 6, 30, 0, tzinfo=timezone.utc)

# ---------------------------------------------------------------------------
# Ground stations - (name, lat deg, lon deg east, alt km)
# ASSUMED: station altitude 0 km above the WGS84 ellipsoid
# ---------------------------------------------------------------------------
GROUND_STATIONS = [
    ("Svalbard", 78.2329, 15.3818, 0.0),
    ("Bengaluru", 13.0348, 77.5117, 0.0),
    ("Wellington", -41.152, 175.505, 0.0),
    ("Los Angeles", 34.0312, -118.457, 0.0),
]
MIN_ELEVATION_DEG = 5.0

# ---------------------------------------------------------------------------
# Docking constraints
# ---------------------------------------------------------------------------
DOCK_PORT_BODY = (0.9962, 0.0, 0.0872)   # outward normal in target body frame
SUN_ANGLE_MIN_DEG = 30.0
SUN_ANGLE_MAX_DEG = 60.0
MIN_DOCK_DURATION_S = 9 * 60             # 9 minutes

# ---------------------------------------------------------------------------
# Analysis settings
# ---------------------------------------------------------------------------
DT_S = 1.0               # constraint evaluation step [s] (target spins 1.31 deg/s)
CSV_DT_S = 10.0          # sampling of the exported sun-angle time history [s]
# ASSUMED: penumbra counted as eclipse (conservative - full sunlight required)
PENUMBRA_IS_ECLIPSE = True
