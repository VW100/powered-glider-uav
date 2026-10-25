"""Flight performance from the trimmed level-flight polar
(deliverable: low-speed operating point; demonstration: altitude hold,
turns, take-off and landing).

Lecture formulas used:
  L = W = CL 1/2 rho V^2 S          ->  V = sqrt(2W / (rho S CL))
  D = W CD/CL,  P_req = D V          (power to hold altitude)
  endurance ~ max CL^1.5/CD  (min power = min sink)
  range     ~ max CL/CD      (best glide)
  turn:  n = 1/cos(phi),  R = V^2 / (g tan(phi)),  omega = g tan(phi) / V
"""
import math
import numpy as np
from scipy.interpolate import CubicSpline


def _fine(pol, key_x="alpha", n=400):
    a = pol[key_x]
    order = np.argsort(a)
    a = a[order]
    af = np.linspace(a[0], a[-1], n)
    out = {key_x: af}
    for k, v in pol.items():
        if k == key_x:
            continue
        out[k] = CubicSpline(a, v[order])(af)
    return out


def operating_points(pol, stall, W, rho, S, mission):
    """pol: level polar (dict of arrays over alpha). stall: from clmax_and_stall."""
    a_st = stall["alpha_stall"]
    keep = pol["alpha"] <= a_st + 1e-9
    p = {k: v[keep] for k, v in pol.items()}
    f = _fine(p)
    ef = f["CL"] ** 1.5 / f["CD"]
    i_mp = int(np.argmax(ef))            # min power  = max CL^1.5/CD
    i_md = int(np.argmax(f["L_over_D"]))  # min drag   = max CL/CD
    Vs = stall["V_stall"]
    V_floor = mission["stall_speed_margin"] * Vs
    V_mp, V_md = f["V"][i_mp], f["V"][i_md]
    V_op = max(V_mp, V_floor)
    # V decreases monotonically with alpha on the front side -> interpolate
    order = np.argsort(f["V"])
    a_op = float(np.interp(V_op, f["V"][order], f["alpha"][order]))
    at = lambda i: {k: float(v[i]) for k, v in f.items()}
    op = {k: float(np.interp(a_op, f["alpha"], v)) for k, v in f.items()}
    op["alpha"] = a_op
    return {
        "V_stall": Vs, "CLmax": stall["CLmax"], "alpha_stall": a_st,
        "min_power": at(i_mp), "max_LD": at(i_md),
        "V_min_power": V_mp, "V_max_LD": V_md, "V_floor": V_floor,
        "operating": op, "V_op": V_op,
        "op_rule": ("V_op = V_min_power" if V_mp >= V_floor else
                    f"V_op = {mission['stall_speed_margin']:.2f} x V_stall (min-power speed too close to stall)"),
        "fine": f,
    }


def drag_function(pol, W, alpha_max):
    keep = pol["alpha"] <= alpha_max + 1e-9
    V, CL, CD = pol["V"][keep], pol["CL"][keep], pol["CD"][keep]
    D = W * CD / CL
    order = np.argsort(V)
    V, D = V[order], D[order]

    def fn(v):
        if v <= V[0]:
            return float(D[0])
        if v >= V[-1]:                       # beyond the polar: D ~ V^2 (parasite dominated)
            return float(D[-1] * (v / V[-1]) ** 2)
        return float(np.interp(v, V, D))
    return fn


def cd_of_cl(pol, alpha_max):
    keep = pol["alpha"] <= alpha_max + 1e-9
    CL, CD = pol["CL"][keep], pol["CD"][keep]
    o = np.argsort(CL)
    return lambda cl: float(np.interp(cl, CL[o], CD[o]))


def glide(pol, alpha_max):
    keep = pol["alpha"] <= alpha_max + 1e-9
    V, sink = pol["V"][keep], pol["sink"][keep]
    o = np.argsort(V)
    return {"V": V[o], "sink": sink[o], "glide_ratio": V[o] / sink[o]}


def turn_table(pol, alpha_max, W, rho, S, V, CLmax, banks_deg, g=9.81):
    cdf = cd_of_cl(pol, alpha_max)
    rows = []
    for phi in banks_deg:
        ph = math.radians(phi)
        n = 1.0 / math.cos(ph)
        q = 0.5 * rho * V ** 2
        CL = n * W / (q * S)
        CD = cdf(CL)
        D = q * S * CD
        rows.append({"bank_deg": phi, "load_factor": n, "V": V, "CL": CL,
                     "CL_margin": CLmax / CL, "V_stall_turn": math.sqrt(2 * n * W / (rho * S * CLmax)),
                     "radius_m": V ** 2 / (g * math.tan(ph)) if phi > 0 else float("inf"),
                     "turn_rate_deg_s": math.degrees(g * math.tan(ph) / V),
                     "time_360_s": 2 * math.pi * V / (g * math.tan(ph)) if phi > 0 else float("inf"),
                     "drag_N": D, "P_aero_W": D * V})
    return rows


def roll_performance(dv, V, b, da_max_deg=15.0, bank_target_deg=30.0, tau_s=None):
    """Steady roll rate for a full aileron input (single-degree-of-freedom roll):
        p_ss = -(Cl_da / Cl_p) * da * 2V / b"""
    da = math.radians(da_max_deg)
    p_hat = -dv["Clda"] * da / dv["Clp"]
    p = p_hat * 2 * V / b
    return {"aileron_deg": da_max_deg, "p_ss_rad_s": p, "p_ss_deg_s": math.degrees(p),
            "pb_2V": p_hat, "time_to_bank_s": math.radians(bank_target_deg) / abs(p) if p else float("inf")}


def max_level_speed(prop, n_max, drag_fn, v_lo, v_hi=30.0):
    vs = np.linspace(v_lo, v_hi, 300)
    excess = np.array([prop.thrust(n_max, v) - drag_fn(v) for v in vs])
    idx = np.where(excess < 0)[0]
    if len(idx) == 0:
        return float(v_hi)
    i = idx[0]
    if i == 0:
        return float(v_lo)
    t = excess[i - 1] / (excess[i - 1] - excess[i])
    return float(vs[i - 1] + t * (vs[i] - vs[i - 1]))


def mission_profile(cfg, W, V_op, V_climb, drag_fn, turn_rows, sink_min, P_turn_extra=0.0):
    """CONOPS energy budget (Lecture 2: sum of P_i t_i / eta).  The demo
    flight of the project sheet, segment by segment."""
    M, P = cfg.MISSION, cfg.PROPULSION
    chain = P["eta_motor"] * P["eta_esc"]
    av = P["avionics_power_W"]
    RC = M["target_climb_rate_mps"]
    h = M["test_altitude_agl_m"]

    def elec(P_aero, eta_p):
        return P_aero / (eta_p * chain) + av

    P_cruise_aero = drag_fn(V_op) * V_op
    P_climb_aero = drag_fn(V_climb) * V_climb + W * RC
    turn30 = next((r for r in turn_rows if abs(r["bank_deg"] - M["turn_bank_deg"]) < 1e-6), turn_rows[-1])
    segs = [
        ("Ground: arming, GPS lock, pre-flight checks", 60.0, av, "avionics only"),
        ("Hand launch + climb to test altitude", h / RC, elec(P_climb_aero, P["eta_prop_climb"]),
         f"climb {RC:.1f} m/s at {V_climb:.1f} m/s"),
        ("Altitude hold (FBWB / CRUISE)", M["altitude_hold_duration_s"],
         elec(P_cruise_aero, P["eta_prop_cruise"]), f"level at V_op = {V_op:.1f} m/s"),
        ("Turns: 360 deg left + 360 deg right", 2 * turn30["time_360_s"],
         elec(turn30["P_aero_W"], P["eta_prop_cruise"]), f"{M['turn_bank_deg']:.0f} deg bank"),
        ("Positioning / circuits", 180.0, elec(P_cruise_aero, P["eta_prop_cruise"]), "level cruise"),
        ("Motor-off glide test (sink-rate data)", M["glide_test_height_m"] / sink_min, av,
         f"min sink {sink_min:.2f} m/s"),
        ("Re-climb after glide test", M["glide_test_height_m"] / RC,
         elec(P_climb_aero, P["eta_prop_climb"]), "climb"),
        ("Approach + landing (power off/low)", 60.0, 0.3 * elec(P_cruise_aero, P["eta_prop_cruise"]) + 0.7 * av,
         "descending circuit, belly landing"),
    ]
    rows = [{"segment": s, "duration_s": t, "P_elec_W": p, "energy_J": p * t, "energy_Wh": p * t / 3600, "note": n}
            for s, t, p, n in segs]
    E = sum(r["energy_J"] for r in rows)
    T = sum(r["duration_s"] for r in rows)
    return {"rows": rows, "energy_J": E, "energy_Wh": E / 3600, "duration_s": T,
            "P_cruise_elec_W": elec(P_cruise_aero, P["eta_prop_cruise"]),
            "P_cruise_aero_W": P_cruise_aero, "P_climb_elec_W": elec(P_climb_aero, P["eta_prop_climb"])}


def wing_loading_survey(survey):
    rows = []
    for a in survey:
        if a.get("area_m2") and a.get("mass_kg"):
            rows.append({"name": a["name"], "AR": a["span_m"] ** 2 / a["area_m2"],
                         "W_S_N_m2": a["mass_kg"] * 9.81 / a["area_m2"],
                         "W_S_g_dm2": a["mass_kg"] * 1000 / (a["area_m2"] * 100)})
    return rows
