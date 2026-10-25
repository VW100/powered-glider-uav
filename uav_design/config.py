"""
config.py - EVERY design input of the Powered Glider UAV lives here.

Workflow:  edit a number here  ->  python run_design.py  ->  all calculations,
plots, XFLR5 files and the design report in results/ are regenerated.

Conventions (same as XFLR5):
  * Units SI (m, kg, s, N, W) unless the key says otherwise (_deg, _g, _mAh, _in).
  * Geometry datum: origin at the WING ROOT LEADING EDGE.
    x positive AFT, y positive to the RIGHT wing, z positive UP.
"""

# --------------------------------------------------------------------------
# 1. SITE / ATMOSPHERE   (density sets speeds and Reynolds numbers)
# --------------------------------------------------------------------------
SITE = {
    "name": "IIIT Hyderabad flying field (approx.)",
    "elevation_m": 540.0,        # Hyderabad is roughly 500-560 m above sea level
    "temperature_C": 30.0,       # typical daytime temperature -> lower air density
    "g": 9.81,
}

# --------------------------------------------------------------------------
# 2. MISSION REQUIREMENTS  (from the project sheet, made measurable)
# --------------------------------------------------------------------------
MISSION = {
    "launch": "hand launch (no landing gear, lower drag and mass)",
    "landing": "belly landing on grass, motor off, folding propeller",
    "test_altitude_agl_m": 30.0,         # altitude held during the demonstration
    "altitude_hold_duration_s": 120.0,   # 'hold altitude for a set duration'
    "altitude_hold_tolerance_m": 3.0,    # pass/fail band for the altitude hold
    "turn_bank_deg": 30.0,               # 'turn or roll left and right under control'
    "max_wind_mps": 4.0,                 # do not fly the demo in more wind than this
    "target_climb_rate_mps": 2.5,        # powered climb after launch
    "min_static_thrust_to_weight": 0.55, # needed for a confident hand launch
    "stall_speed_margin": 1.25,          # V_operating >= 1.25 * V_stall (safety)
    "max_stall_speed_mps": 7.0,          # what we call 'low speed' for this class
    "endurance_target_min": 15.0,        # level-flight endurance target
    "battery_usable_fraction": 0.80,     # never discharge a LiPo below ~20 %
    "energy_reserve_fraction": 0.25,     # mission must leave 25 % of usable energy
    "glide_test_height_m": 30.0,         # motor-off glide segment (sink-rate test)
}

# --------------------------------------------------------------------------
# 3. MARKET SURVEY  (Lecture 2 method: start from comparable aircraft)
#    Values from manufacturer / retailer listings (sources in docs).
# --------------------------------------------------------------------------
MARKET_SURVEY = [
    {"name": "E-flite Night Radian 2.0m", "span_m": 2.00, "length_m": 1.14,
     "area_m2": 0.355, "mass_kg": 1.20, "note": "manual: 35.5 dm2, 1200 g with 3S 2200"},
    {"name": "Volantex Phoenix 2000 (759-2)", "span_m": 2.00, "length_m": 1.16,
     "area_m2": None, "mass_kg": 0.98, "note": "HobbyKing listing, area not published"},
    {"name": "HobbyKing Bixler 1.1", "span_m": 1.40, "length_m": 0.925,
     "area_m2": 0.26, "mass_kg": 0.65, "note": "26 dm2, 25 g/dm2"},
    {"name": "HobbyKing Bixler 3", "span_m": 1.55, "length_m": None,
     "area_m2": None, "mass_kg": 0.89, "note": "flying weight only"},
]

# --------------------------------------------------------------------------
# 4. AIRFOIL TRADE STUDY  (deliverable: airfoil selection with justification)
# --------------------------------------------------------------------------
AIRFOIL_CANDIDATES = ["sd7037", "e387", "s3021", "e205", "clarky",
                      "naca2412", "mh32", "ag35"]
# Weights of the decision matrix (must sum to 1.0). Each metric is scaled 0..1.
AIRFOIL_WEIGHTS = {
    "endurance_factor": 0.30,   # mean Cl^1.5/Cd over the Cl band -> minimum power, low-speed efficiency
    "ld_max": 0.15,             # max Cl/Cd up to the top of the band -> best glide
    "cl_max": 0.20,             # high Clmax     -> low stall speed
    "cm_low": 0.10,             # small |Cm|     -> small trim drag, light tail
    "low_re_robust": 0.15,      # keeps performance at the low-Re tip
    "buildability": 0.10,       # thickness for a spar, no deep under-camber
}
AIRFOIL_DESIGN_CL = 0.70        # section Cl used to compare cruise Cd and Cm
# Section Cl band the wing actually flies at: from the operating point
# (CL ~0.75 at 1.25 x V_stall) up to the minimum-power point (CL ~1.05).
# Endurance factor and L/D are AVERAGED over this band. Judging a low-Re airfoil
# by the peak of its polar rewards a narrow drag dip just below stall that
# the aircraft never uses (E387 at Re 75k is the classic example).
AIRFOIL_CL_BAND = (0.6, 1.0)
TAIL_AIRFOIL = "naca0009"       # thin symmetric tail section (can also be flat depron)

# XFLR5 drives the airfoil choice: run_design.py runs XFLR5's own XFoil batch
# through its command-line script mode (xflr5.exe -s script.xml, v6.62+),
# in a separate instance, and scores the airfoils on XFLR5's polars.
# NeuralFoil is kept as a cross-check.
# Where is xflr5.exe? Set the environment variable XFLR5_EXE, or type the path
# below. If XFLR5 is not found, the polars saved in xflr5/xflr5_batch/ are reused;
# only when those are missing too does the study fall back to NeuralFoil.
import os as _os
XFLR5 = {
    "exe": _os.environ.get("XFLR5_EXE", ""),
    "use_for_airfoil_trade": True,
    "re_grid": list(range(20000, 300001, 10000)),   # also the polar mesh for XFLR5's plane analysis
    "alpha_deg": (-6.0, 16.0, 0.5),
    "panels": 200,
}
NCRIT = 9.0                     # XFOIL/XFLR5 transition parameter (9 = standard)

# --------------------------------------------------------------------------
# 5. WING  (deliverable: wing geometry and aspect ratio)
#    Double trapezoid = rectangular centre panel + tapered outer panel.
#    It approximates an elliptic load (low induced drag) and is easy to cut.
# --------------------------------------------------------------------------
WING = {
    "airfoil": "auto",          # "auto" = winner of the trade study, or e.g. "sd7037"
    "span_m": 2.00,             # two 1.0 m halves -> transportable, fits foam sheets
    "root_chord_m": 0.200,
    "kink_eta": 0.50,           # centre panel ends at 50 % of the semi-span
    "tip_chord_m": 0.120,
    "dihedral_deg": 8.0,        # each half. The dihedral trade (report section 7) shows the
                                # spiral mode doubles in ~3 s at 4 deg but ~10 s at 8 deg,
                                # while Dutch-roll damping barely changes -> 8 deg.
    "washout_deg": -2.0,        # tip twist (nose down): root stalls first, gentle stall
    "incidence_deg": None,      # None -> chosen so the fuselage flies level at cruise
    "aileron": {"eta_start": 0.55, "eta_end": 0.95, "chord_frac": 0.25},
    "z_m": 0.0,
}
# Aspect-ratio trade: fixed wing area, vary span (same planform shape).
AR_TRADE = {"aspect_ratios": [6, 7, 8, 9, 10, 11, 12, 13, 14, 16],
            "max_span_m": 2.0}   # transport / fabrication limit

# --------------------------------------------------------------------------
# 6. TAILS  (Lecture 14: tail volume ratios; sailplane VH ~0.5, VV ~0.02)
# --------------------------------------------------------------------------
TAIL = {
    "horizontal_volume": 0.50,
    "vertical_volume": 0.030,    # a bit above the sailplane value: low speed, rudder turns
    "tail_arm_m": 0.75,          # wing MAC 1/4-chord -> tail MAC 1/4-chord
    "h_aspect_ratio": 4.5, "h_taper": 0.70,
    "v_aspect_ratio": 1.6, "v_taper": 0.60, "v_le_sweep_deg": 20.0,
    "elevator_chord_frac": 0.35, # Lecture 14: 25-50 % of tail chord
    "rudder_chord_frac": 0.40,
    "h_z_m": -0.035,             # tail on the boom, below the wing wake
    "h_incidence_deg": None,     # None -> solved so the aircraft trims with elevator neutral
}

# --------------------------------------------------------------------------
# 7. FUSELAGE (pod + carbon boom) - used for parasite drag and mass
# --------------------------------------------------------------------------
FUSELAGE = {
    "nose_x_m": -0.30,
    "pod_length_m": 0.45, "pod_width_m": 0.060, "pod_height_m": 0.070,
    "boom_diameter_m": 0.012,
    "misc_drag_factor": 1.10,    # +10 % for pitot, horns, gaps (Raymer)
    "profile_drag_factor": 1.00, # >1 to mimic a rough hand-built wing surface
    # Where the wing sits on the pod. The x positions below (nose, components,
    # battery tray) are a REFERENCE layout; the design loop slides the whole
    # pod aft by pod_shift_m so the CG lands at NP - SM x MAC with the battery
    # in the middle of its tray. None = solve it; a number = force it.
    "pod_shift_m": None,
}

# --------------------------------------------------------------------------
# 8. STRUCTURE MASS MODEL  (foam wing with carbon tube spar)
# --------------------------------------------------------------------------
STRUCTURE = {
    "wing_areal_density_kg_m2": 0.55,   # foam + tape/covering + glue
    "spar_linear_density_kg_m": 0.022,  # 8 mm carbon tube at the reference span
    "spar_reference_span_m": 2.0,       # spar mass scales with span^2 (bending)
    "tail_areal_density_kg_m2": 0.30,   # 3 mm depron + carbon strip
    "pod_mass_kg": 0.090,
    "boom_linear_density_kg_m": 0.030,  # 12 mm carbon tube
    "mass_margin_fraction": 0.08,       # glue, paint, Velcro, the unexpected
}

# --------------------------------------------------------------------------
# 9. ON-BOARD COMPONENTS  (Lecture 4/5: component identification)
#    (name, mass_g, x_m, y_m, z_m).  The battery is chosen by the propulsion
#    loop and moved inside BATTERY_SLOT_X to put the CG where stability wants it.
# --------------------------------------------------------------------------
COMPONENTS = [
    ("Motor 2212-class outrunner",            52.0, -0.300, 0.0,  0.000),
    ("Folding prop + spinner + adapter",      18.0, -0.320, 0.0,  0.000),
    ("ESC 30 A (with BEC)",                   25.0, -0.230, 0.0, -0.010),
    ("Flight controller (ArduPlane wing FC)", 28.0,  0.020, 0.0, -0.010),
    ("GPS + compass module",                  20.0,  0.120, 0.0,  0.020),
    ("Airspeed sensor + pitot",               10.0, -0.060, 0.0,  0.000),
    ("RC receiver",                            8.0,  0.060, 0.0, -0.015),
    ("Telemetry radio (air)",                 15.0,  0.140, 0.0, -0.015),
    ("Aileron servos (2 x 9 g)",              18.0,  0.080, 0.0,  0.000),
    ("Elevator + rudder servos (2 x 9 g)",    18.0,  0.170, 0.0, -0.010),
    ("Wiring, connectors, extensions",        30.0, -0.080, 0.0, -0.010),
]
BATTERY_SLOT_X = (-0.26, -0.02)   # battery tray limits inside the pod
BALLAST_X = -0.28                 # where nose ballast would go if ever needed

BATTERY_CATALOG = [   # 3S LiPo packs (typical masses)
    {"name": "3S 1000 mAh 25C", "cells": 3, "capacity_mAh": 1000, "C": 25, "mass_g": 85},
    {"name": "3S 1300 mAh 25C", "cells": 3, "capacity_mAh": 1300, "C": 25, "mass_g": 110},
    {"name": "3S 1500 mAh 25C", "cells": 3, "capacity_mAh": 1500, "C": 25, "mass_g": 125},
    {"name": "3S 1800 mAh 25C", "cells": 3, "capacity_mAh": 1800, "C": 25, "mass_g": 150},
    {"name": "3S 2200 mAh 25C", "cells": 3, "capacity_mAh": 2200, "C": 25, "mass_g": 180},
]

# --------------------------------------------------------------------------
# 10. PROPULSION  (Lecture 2: T = Ct rho n^2 D^4, P = T V / eta)
# --------------------------------------------------------------------------
PROPULSION = {
    "prop_candidates_in": [(9, 6), (10, 6), (10, 7), (11, 6), (11, 7), (12, 6)],
    "max_prop_diameter_in": 11.0,   # folding blades must fold flat along the pod
    "eta_prop_cruise": 0.55,        # Lecture 2 quotes 60-70 %; small props at low J are worse
    "eta_prop_climb": 0.60,
    "figure_of_merit_static": 0.55, # static (V=0) efficiency vs momentum theory
    "eta_motor": 0.75,              # Lecture 2: 75-85 %
    "eta_esc": 0.95,
    "avionics_power_W": 3.0,        # FC + GPS + RX + telemetry + servos
    "motor_kv_options": [800, 900, 1000, 1100, 1200, 1400],
    "rpm_load_factor": 0.85,        # loaded rpm ~ 85 % of KV * V
    "throttle_headroom": 1.10,      # max rpm 10 % above what the worst case needs
    "J0_over_pd": 1.10,             # zero-thrust advance ratio ~ 1.1 * pitch/diameter
    "min_pitch_speed_ratio": 2.0,   # pitch speed >= 2 x cruise speed (good climb)
    "esc_options_A": [12, 20, 25, 30, 40],
    "cell_voltage_nominal": 3.7,
}

# --------------------------------------------------------------------------
# 11. STABILITY  (Lecture 12/13/14: CG ahead of neutral point)
# --------------------------------------------------------------------------
STABILITY = {
    "static_margin_target": 0.10,   # 10 % MAC: stable but still responsive
    "tail_efficiency": 0.90,        # dynamic pressure ratio at the tail
}

# --------------------------------------------------------------------------
# 12. NUMERICS of the Python VLM  (XFLR5 has its own panel settings, see docs)
# --------------------------------------------------------------------------
ANALYSIS = {
    # BODY (fuselage) angle of attack, as in XFLR5; the wing sees alpha + incidence
    "alpha_sweep_deg": (-8.0, 12.0, 0.5),
    "wing_chordwise_panels": 8,
    "wing_spanwise_panels": (8, 12),   # per half-wing: centre panel, outer panel
    "tail_chordwise_panels": 6,
    "htail_spanwise_panels": 8,        # per half
    "fin_spanwise_panels": 8,
    "reynolds_grid": [20e3, 30e3, 40e3, 60e3, 80e3, 100e3, 130e3, 170e3, 220e3, 300e3],
    "design_iterations": 6,
}
