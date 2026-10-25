"""The design wheel (Lecture 1, slide 'Design process'): requirements ->
sizing -> component identification -> analysis -> iterate until nothing moves.

    airfoil trade (at the design Reynolds number)
      -> aircraft geometry (wing, tails sized by volume ratio)
      -> neutral point (VLM)          -> CG target = NP - SM x MAC
      -> mass build-up, pod position and battery position (CG design)
      -> trimmed level-flight polar   -> stall, min-power, best-L/D speeds
      -> operating point V_op         -> wing incidence (fuselage level)
                                      -> tail incidence (elevator neutral)
      -> propulsion sizing, mission energy -> battery choice (changes mass)
      -> repeat until mass, battery, incidences and pod position are frozen.
"""
import copy
import math
import time
import types
import numpy as np

from . import airfoils as af
from . import geometry as geo
from . import weights as wt
from . import propulsion as prp
from . import performance as perf
from . import stability as stab
from .atmosphere import air_properties, reynolds
from .aircraft import Aircraft


def cfg_copy(cfg, **over):
    ns = types.SimpleNamespace(**{k: copy.deepcopy(getattr(cfg, k)) for k in dir(cfg) if k.isupper()})
    for k, v in over.items():
        setattr(ns, k, v)
    return ns


def round_to(v, step):
    return round(v / step) * step


def flap_effectiveness(cf_over_c):
    """Thin-airfoil flap effectiveness tau = d(alpha_0)/d(delta)."""
    th = math.acos(2 * cf_over_c - 1)
    return 1 - (th - math.sin(th)) / math.pi


def make_polars(keys, cfg):
    return {k: af.PolarTable(k, cfg.ANALYSIS["reynolds_grid"], cfg.NCRIT) for k in keys}


def _log(msg, verbose):
    if verbose:
        print(msg, flush=True)


# ---------------------------------------------------------------------------
def initial_estimate(cfg, air, foil_guess="sd7037", CLmax_guess=1.10):
    """First pass of the wheel without aerodynamics: mass from the component
    list + structure model, speed from the stall requirement."""
    wing = geo.build_wing(cfg.WING, foil_guess, 0.0)
    dims = geo.size_tails(wing, cfg.TAIL)
    ht = geo.build_htail(dims, wing, cfg.TAIL, cfg.TAIL_AIRFOIL, 0.0)
    fin = geo.build_fin(dims, ht, cfg.TAIL, cfg.TAIL_AIRFOIL)
    batt = cfg.BATTERY_CATALOG[len(cfg.BATTERY_CATALOG) // 2]
    bal = wt.balance(wing, ht, fin, cfg, batt, wing.x_ac + 0.2 * wing.mac)
    W = bal["mass"] * cfg.SITE["g"]
    Vs = math.sqrt(2 * W / (air["rho"] * wing.area * CLmax_guess))
    V = cfg.MISSION["stall_speed_margin"] * Vs
    c_mean = wing.area / wing.span
    return {"mass": bal["mass"], "W": W, "V_stall": Vs, "V": V, "S": wing.area,
            "Re_mean": reynolds(air["rho"], V, c_mean, air["mu"]),
            "Re_tip": reynolds(air["rho"], V, cfg.WING["tip_chord_m"], air["mu"]),
            "wing_loading_N_m2": W / wing.area, "battery": batt["name"]}


def airfoil_trade(cfg, air, V, xflr5_polars=None):
    """Airfoil decision matrix at the Reynolds numbers of speed V.
    With xflr5_polars (an xflr5_run.XflrPolars) the scores come from XFLR5's
    own XFoil runs and a NeuralFoil trade is attached as a cross-check."""
    wing = geo.build_wing(cfg.WING, "sd7037", 0.0)
    c_mean = wing.area / wing.span
    Re_d = reynolds(air["rho"], V, c_mean, air["mu"])
    Re_t = reynolds(air["rho"], V, cfg.WING["tip_chord_m"], air["mu"])
    args = (cfg.AIRFOIL_CANDIDATES, Re_d, Re_t, cfg.AIRFOIL_WEIGHTS, cfg.AIRFOIL_DESIGN_CL, cfg.NCRIT,
            cfg.AIRFOIL_CL_BAND)
    nf = af.trade_study(*args)
    if xflr5_polars is None:
        return nf
    missing = [k for k in cfg.AIRFOIL_CANDIDATES if k not in xflr5_polars.keys()]
    if missing:
        raise RuntimeError(f"XFLR5 batch has no polars for {missing}; check xflr5/xflr5_batch/*.log")
    tr = af.trade_study(*args, polar_fn=xflr5_polars.polar, source="XFLR5 6.62 (XFoil), run by script")
    tr["crosscheck"] = nf
    return tr


# ---------------------------------------------------------------------------
def converge(cfg, air, polars, foil, verbose=True, alphas=None):
    """Iterate the design wheel for a given wing airfoil."""
    M = cfg.MISSION
    g = cfg.SITE["g"]
    SM = cfg.STABILITY["static_margin_target"]
    tau = flap_effectiveness(cfg.TAIL["elevator_chord_frac"])
    alphas = np.arange(-3.0, 14.01, 1.0) if alphas is None else alphas
    i_w = cfg.WING["incidence_deg"] if cfg.WING["incidence_deg"] is not None else 2.0
    i_t = cfg.TAIL["h_incidence_deg"] if cfg.TAIL["h_incidence_deg"] is not None else 0.0
    battery = cfg.BATTERY_CATALOG[len(cfg.BATTERY_CATALOG) // 2]
    pod_shift = cfg.FUSELAGE["pod_shift_m"] if cfg.FUSELAGE["pod_shift_m"] is not None else 0.0
    V_op, a_op = 8.0, 2.0
    ref = None                      # NP is taken about the latest CG estimate
    prev_np = None
    history = []
    for it in range(1, cfg.ANALYSIS["design_iterations"] + 1):
        t0 = time.time()
        battery_used = battery
        ac = Aircraft(cfg, air, polars, foil, i_w, i_t, V_ref=V_op, pod_shift=pod_shift)
        xr, zr = ref if ref is not None else (ac.wing.x_ac, 0.0)
        x_np, CLa, Cma = ac.neutral_point(a_op, V_op, xr, zr)
        x_target = x_np - SM * ac.c
        bal = wt.balance(ac.wing, ac.htail, ac.fin, cfg, battery, x_target,
                         pod_shift=cfg.FUSELAGE["pod_shift_m"])
        x_cg, z_cg = bal["cg"][0], bal["cg"][2]
        ref = (x_cg, z_cg)
        W = bal["mass"] * g
        pol = ac.level_polar(alphas, W, x_cg, z_cg)
        stall = ac.stall_from_polar(pol, W)
        ops = perf.operating_points(pol, stall, W, air["rho"], ac.S, M)
        op = ops["operating"]
        drag_fn = perf.drag_function(pol, W, stall["alpha_stall"])
        V_climb = ops["V_op"]
        P = prp.size(W, ops["V_op"], V_climb, drag_fn, cfg, air["rho"], M)
        turns = perf.turn_table(pol, stall["alpha_stall"], W, air["rho"], ac.S, ops["V_op"],
                                stall["CLmax"], [0.0, 15.0, 30.0, 45.0])
        mis = perf.mission_profile(cfg, W, ops["V_op"], V_climb, drag_fn, turns,
                                   ops["min_power"]["sink"])
        bat_new, bat_rows = prp.select_battery(cfg.BATTERY_CATALOG, mis["energy_J"],
                                               mis["P_cruise_elec_W"], P["selected"]["I_max_A"], M, cfg)
        rec = {"iter": it, "foil": foil, "i_wing": i_w, "i_tail": i_t, "pod_shift": bal["pod_shift"],
               "mass_kg": bal["mass"], "x_np": x_np, "x_cg": x_cg, "static_margin": (x_np - x_cg) / ac.c,
               "V_stall": stall["V_stall"], "V_op": ops["V_op"], "alpha_op": op["alpha"], "de_op": op["de"],
               "battery": battery["name"], "battery_next": bat_new["name"],
               "prop": P["selected"]["prop"], "kv": P["selected"]["kv"], "time_s": time.time() - t0,
               "cg_status": bal["status"]}
        history.append(rec)
        _log(f"  iter {it}: m={bal['mass']*1000:6.1f} g  NP={x_np*1000:5.1f} mm  CG={x_cg*1000:5.1f} mm  "
             f"pod_shift={bal['pod_shift']*1000:+4.0f} mm  Vs={stall['V_stall']:.2f}  Vop={ops['V_op']:.2f} m/s  "
             f"a_op={op['alpha']:+.2f}  de={op['de']:+.2f}  i_w={i_w:.2f}  i_t={i_t:.2f}  "
             f"batt={battery['name']}->{bat_new['name']}  ({rec['time_s']:.1f} s)", verbose)
        # ---- update the design variables -------------------------------
        new_iw = i_w if cfg.WING["incidence_deg"] is not None else round_to(i_w + op["alpha"], 0.25)
        d_iw = new_iw - i_w
        new_it = i_t if cfg.TAIL["h_incidence_deg"] is not None else \
            round_to(i_t + d_iw + tau * op["de"], 0.25)
        np_moved = prev_np is None or abs(x_np - prev_np) > 5e-4    # NP settled to 0.5 mm
        prev_np = x_np
        changed = (abs(new_iw - i_w) > 1e-9 or abs(new_it - i_t) > 1e-9 or
                   bat_new["name"] != battery["name"] or abs(bal["pod_shift"] - pod_shift) > 1e-9 or np_moved)
        a_op = op["alpha"] - d_iw
        V_op = ops["V_op"]
        if not changed:
            break
        i_w, i_t, battery, pod_shift = new_iw, new_it, bat_new, bal["pod_shift"]
    return {"ac": ac, "bal": bal, "battery": battery_used, "x_np": x_np, "CLa": CLa, "Cma": Cma,
            "x_target": x_target, "history": history, "converged": not changed,
            "i_wing": ac.i_wing, "i_tail": ac.i_tail, "pod_shift": bal["pod_shift"], "tau_elevator": tau}


# ---------------------------------------------------------------------------
def final_analysis(cfg, air, polars, conv, verbose=True):
    """Everything the report, the XFLR5 comparison and the flight test need,
    at the converged design."""
    M, g = cfg.MISSION, cfg.SITE["g"]
    ac, bal, battery = conv["ac"], conv["bal"], conv["battery"]
    x_cg, z_cg = bal["cg"][0], bal["cg"][2]
    W = bal["mass"] * g
    rho, S = air["rho"], ac.S
    a0, a1, da = cfg.ANALYSIS["alpha_sweep_deg"]
    alphas = np.arange(a0, a1 + 1e-9, da)
    _log("  level-flight (Type 2) polar ...", verbose)
    pol = ac.level_polar(alphas, W, x_cg, z_cg)
    stall = ac.stall_from_polar(pol, W)
    ops = perf.operating_points(pol, stall, W, rho, S, M)
    op = ops["operating"]
    V_op, a_op = ops["V_op"], op["alpha"]
    drag_fn = perf.drag_function(pol, W, stall["alpha_stall"])
    x_np, CLa, Cma = ac.neutral_point(a_op, V_op, x_cg, z_cg)
    # ---- untrimmed fixed-speed polars at three CG positions (XFLR5 Type 1 style)
    _log("  Cm-alpha at three CG positions ...", verbose)
    cg_cases = {"CG forward (SM 20 %)": x_np - 0.20 * ac.c,
                "Design CG": x_cg,
                "CG at neutral point": x_np}
    cm_curves = {}
    a_cm = np.arange(-4.0, 12.01, 1.0)
    for name, xc in cg_cases.items():
        cm_curves[name] = {"x_cg": xc, "alpha": a_cm,
                           "Cm": np.array([ac.aero(a, V_op, xc, z_cg)["Cm"] for a in a_cm]),
                           "CL": np.array([ac.aero(a, V_op, xc, z_cg)["CL"] for a in a_cm])}
    # ---- spanwise loading (stall pattern)
    span = {}
    for label, a in (("Operating point", a_op), ("Near stall", stall["alpha_stall"])):
        r = ac.level_point(a, W, x_cg, z_cg)
        if r is None:
            continue
        wing = ac.vlm.s_kind == "wing"
        span[label] = {"y": ac.vlm.s_y[wing], "cl": r["strip_cl"][wing], "clmax": r["strip_clmax"][wing],
                       "Re": r["strip_Re"][wing], "V": r["V"], "alpha": a}
    # ---- stability
    _log("  stability derivatives and modes ...", verbose)
    dv = stab.derivatives(ac, a_op, V_op, x_cg, z_cg)
    lon = stab.longitudinal(dv, bal["mass"], bal["Iyy"], V_op, rho, S, ac.c, g)
    lat = stab.lateral(dv, bal["mass"], bal["Ixx"], bal["Izz"], V_op, rho, S, ac.b, g)
    checks = stab.static_checks(dv, x_np, x_cg, ac.c, ac, op["CL"])
    roll = perf.roll_performance(dv, V_op, ac.b, 15.0, M["turn_bank_deg"])
    # ---- propulsion, climb, top speed
    P = prp.size(W, V_op, V_op, drag_fn, cfg, rho, M)
    sel, prop = P["selected"], P["prop_obj"]
    Vgrid = np.linspace(stall["V_stall"], 22.0, 60)
    climb = prp.climb_performance(prop, sel["n_max_rps"], W, drag_fn, Vgrid)
    V_max = perf.max_level_speed(prop, sel["n_max_rps"], drag_fn, stall["V_stall"], 30.0)
    turns = perf.turn_table(pol, stall["alpha_stall"], W, rho, S, V_op, stall["CLmax"],
                            [0.0, 15.0, 30.0, 45.0])
    mis = perf.mission_profile(cfg, W, V_op, V_op, drag_fn, turns, ops["min_power"]["sink"])
    bat_choice, bat_rows = prp.select_battery(cfg.BATTERY_CATALOG, mis["energy_J"], mis["P_cruise_elec_W"],
                                              sel["I_max_A"], M, cfg)
    Vb = P["battery_voltage"]
    E_use = Vb * battery["capacity_mAh"] / 1000 * 3600 * M["battery_usable_fraction"]
    endurance_min = E_use / mis["P_cruise_elec_W"] / 60
    md = ops["max_LD"]
    P_md_elec = prp.electrical_power(drag_fn(md["V"]) * md["V"], cfg.PROPULSION["eta_prop_cruise"], cfg)
    range_km = E_use / P_md_elec * md["V"] / 1000
    n_cruise = prop.rps_for_thrust(drag_fn(V_op), V_op)
    throttle_cruise = n_cruise / sel["n_max_rps"]
    gl = perf.glide(pol, stall["alpha_stall"])
    elev_trim = {"V": pol["V"], "de": pol["de"], "alpha": pol["alpha"]}
    return {
        "W": W, "rho": rho, "polar": pol, "stall": stall, "ops": ops, "x_np": x_np, "CLa": CLa, "Cma": Cma,
        "static_margin": (x_np - x_cg) / ac.c, "cm_curves": cm_curves, "span": span,
        "deriv": dv, "lon": lon, "lat": lat, "checks": checks, "roll": roll,
        "prop": P, "climb": climb, "V_max": V_max, "turns": turns, "mission": mis,
        "battery_rows": bat_rows, "battery_check": bat_choice, "endurance_min": endurance_min,
        "range_km": range_km, "throttle_cruise": throttle_cruise, "glide": gl, "elev_trim": elev_trim,
        "drag_fn": drag_fn,
    }


# ---------------------------------------------------------------------------
def ar_trade(cfg, air, polars, foil, i_w, i_t, battery, verbose=True):
    """Aspect-ratio trade at constant wing area (deliverable: wing geometry
    and aspect ratio).  Higher AR lowers induced drag (CDi = CL^2/(pi AR e))
    but shrinks the chord (lower Re -> more profile drag, lower Clmax) and
    makes the spar heavier (bending ~ span^2).  The span limit closes it."""
    S = geo.build_wing(cfg.WING, foil, 0.0).area
    g, M, SM = cfg.SITE["g"], cfg.MISSION, cfg.STABILITY["static_margin_target"]
    rows = []
    alphas = np.arange(-1.0, 13.01, 1.0)
    for AR in cfg.AR_TRADE["aspect_ratios"]:
        b = math.sqrt(AR * S)
        cr, ct = geo.wing_chords_for_area(cfg.WING, S, b)
        wing_cfg = dict(cfg.WING, span_m=b, root_chord_m=cr, tip_chord_m=ct)
        c2 = cfg_copy(cfg, WING=wing_cfg)
        ac = Aircraft(c2, air, polars, foil, i_w, i_t)
        x_np, _, _ = ac.neutral_point(2.0, 8.0, ac.wing.x_ac)
        bal = wt.balance(ac.wing, ac.htail, ac.fin, c2, battery, x_np - SM * ac.c)
        W = bal["mass"] * g
        pol = ac.level_polar(alphas, W, bal["cg"][0], bal["cg"][2])
        st = ac.stall_from_polar(pol, W)
        ops = perf.operating_points(pol, st, W, air["rho"], S, M)
        mp, md = ops["min_power"], ops["max_LD"]
        wing_struct = wt.wing_structure_mass(b, S, cfg.STRUCTURE) * (1 + cfg.STRUCTURE["mass_margin_fraction"])
        rows.append({"AR": AR, "span_m": b, "root_chord_m": cr, "tip_chord_m": ct, "mac_m": ac.c,
                     "Re_mac_at_Vop": reynolds(air["rho"], ops["V_op"], ac.c, air["mu"]),
                     "mass_kg": bal["mass"], "wing_mass_kg": wing_struct,
                     "V_stall": st["V_stall"], "V_op": ops["V_op"], "LD_max": md["L_over_D"],
                     "P_min_W": mp["P_req"], "sink_min": mp["sink"],
                     "P_at_Vop_W": ops["operating"]["P_req"],
                     "CDi_share_at_mp": mp["CDi"] / mp["CD"],
                     "feasible": b <= cfg.AR_TRADE["max_span_m"] + 1e-6})
        _log(f"  AR {AR:4.1f}: b={b:.2f} m  c_r={cr*1000:.0f} mm  m={bal['mass']*1000:.0f} g  "
             f"L/D={md['L_over_D']:.1f}  Pmin={mp['P_req']:.2f} W  Vs={st['V_stall']:.2f}", verbose)
    return rows


# ---------------------------------------------------------------------------
def dihedral_trade(cfg, air, polars, foil, conv, fa, dihedrals=(2.0, 4.0, 6.0, 8.0, 10.0)):
    """Lateral-directional trade: dihedral vs spiral and Dutch-roll modes.
    Spiral stability needs  Cl_beta * Cn_r > Cn_beta * Cl_r  (more dihedral,
    less fin); Dutch-roll damping wants the opposite. Mass and CG are held
    at the converged design (dihedral hardly moves them)."""
    bal, g = conv["bal"], cfg.SITE["g"]
    x_cg, z_cg = bal["cg"][0], bal["cg"][2]
    V, a = fa["ops"]["V_op"], fa["ops"]["operating"]["alpha"]
    rows = []
    for G in dihedrals:
        c2 = cfg_copy(cfg, WING=dict(cfg.WING, dihedral_deg=G))
        ac = Aircraft(c2, air, polars, foil, conv["i_wing"], conv["i_tail"], pod_shift=conv["pod_shift"])
        dv = stab.derivatives(ac, a, V, x_cg, z_cg)
        lat = stab.lateral(dv, bal["mass"], bal["Ixx"], bal["Izz"], V, air["rho"], ac.S, ac.b, g)
        sp, dr = lat["modes"].get("spiral", {}), lat["modes"].get("dutch_roll", {})
        rows.append({"dihedral_deg": G, "Clb": dv["Clb"], "Cnb": dv["Cnb"], "Clr": dv["Clr"], "Cnr": dv["Cnr"],
                     "spiral_real": sp.get("real", float("nan")),
                     "spiral_t_double_s": sp.get("t_double_s", float("inf")),
                     "spiral_t_half_s": sp.get("t_half_s", float("inf")),
                     "dutch_zeta": dr.get("zeta", float("nan")), "dutch_period_s": dr.get("period_s", float("nan")),
                     "blaine_rhodes_B": (ac.fin.x_ac - x_cg) * G / (ac.b * fa["ops"]["operating"]["CL"])})
    return rows
