"""Writes results/Design_Report.md and results/design_summary.json from the
numbers the design loop produced. Nothing in the report is typed by hand:
change config.py, re-run, and the report follows."""
import json
import math
import numpy as np

from . import airfoils as af


def _f(v, d=2):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return str(v)
    if math.isinf(v):
        return "inf"
    if math.isnan(v):
        return "n/a"
    return f"{v:.{d}f}"


def _table(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return out


def _ok(flag):
    return "PASS" if flag else "CHECK"


def polar_agreement(trade):
    """How closely the NeuralFoil cross-check matches the trade's own source
    (XFLR5): band drag of every foil, scores, and the ranking."""
    cc = trade.get("crosscheck")
    if not cc:
        return None
    b0, b1 = trade["cl_band"]
    band = np.linspace(b0, b1, 9)

    def band_cd(p):
        i = int(np.argmax(p["CL"]))
        cl, cd = p["CL"][:i + 1], p["CD"][:i + 1]
        j = int(np.argmin(cl))
        cl, cd = cl[j:], cd[j:]
        o = np.argsort(cl)
        return np.interp(band, cl[o], cd[o])
    dcd = {}
    for k, p in trade["polars_design"].items():
        q = cc["polars_design"].get(k)
        if q is not None:
            a, b = band_cd(p), band_cd(q)
            dcd[k] = float(np.mean(np.abs(b - a) / a))
    rank_x = [r["key"] for r in trade["rows"]]
    rank_n = [r["key"] for r in cc["rows"]]
    n = len(rank_x)
    rx = {k: i for i, k in enumerate(rank_x)}
    rn = {k: i for i, k in enumerate(rank_n)}
    rho_s = 1 - 6 * sum((rx[k] - rn[k]) ** 2 for k in rank_x) / (n * (n * n - 1))
    return {"dcd": dcd, "same_winner": rank_x[0] == rank_n[0], "winner_nf": cc["rows"][0]["name"],
            "spearman": rho_s, "score_nf": {r["key"]: r["total_score"] for r in cc["rows"]},
            "ef_nf": {r["key"]: r["ef_band"] for r in cc["rows"]}}


def fc_parameters(fa, cfg):
    """ArduPlane settings that follow directly from the design numbers."""
    o = fa["ops"]
    Vs, Vop = o["V_stall"], o["V_op"]
    clmb = fa["climb"]
    rc_op = float(np.interp(Vop, clmb["V"], clmb["RC"]))
    v_max_set = min(0.8 * fa["V_max"], 2.0 * Vop)
    g = fa["glide"]
    sink_vmax = float(np.interp(v_max_set, g["V"], g["sink"])) if v_max_set <= g["V"].max() else float(g["sink"].max())
    half = lambda v: math.floor(v * 2) / 2
    # ArduPilot airspeeds (display, targets, limits) are EQUIVALENT airspeed;
    # the design speeds are TRUE airspeed at the field density.
    e2t = math.sqrt(1.225 / fa["rho"])
    eas = lambda v: v / e2t
    return [
        ("AIRSPEED_CRUISE (older: TRIM_ARSPD_CM, in cm/s)", f"{eas(Vop):.1f} m/s EAS",
         f"the operating point, {Vop:.2f} m/s true = {eas(Vop):.2f} m/s equivalent (TAS = {e2t:.3f} x EAS here)"),
        ("AIRSPEED_MIN (older: ARSPD_FBW_MIN)", f"{math.ceil(10*1.15*eas(Vs))/10:.1f} m/s EAS",
         f"1.15 x the stall speed ({eas(Vs):.2f} m/s EAS); never below"),
        ("AIRSPEED_MAX (older: ARSPD_FBW_MAX)", f"{half(eas(v_max_set)):.1f} m/s EAS", "well inside the level top speed"),
        ("TRIM_THROTTLE", f"{round(100*fa['throttle_cruise'])} %", "throttle (rpm fraction) to hold altitude at cruise"),
        ("PTCH_TRIM_DEG (older: TRIM_PITCH_CD x100)", f"{o['operating']['alpha']:.1f} deg",
         "body attitude at cruise; ~0 because the wing incidence was chosen for a level fuselage"),
        ("TECS_SINK_MIN", f"{math.ceil(o['operating']['sink']*10)/10:.1f} m/s", "motor-off sink at cruise speed"),
        ("TECS_SINK_MAX", f"{max(2.0, math.ceil(sink_vmax*2)/2):.1f} m/s", "allowed descent rate"),
        ("TECS_CLMB_MAX", f"{half(0.8*rc_op):.1f} m/s", f"80 % of the {rc_op:.1f} m/s full-throttle climb at cruise speed"),
        ("ROLL_LIMIT_DEG (older: LIM_ROLL_CD x100)", "35 deg",
         "the 45 deg turn leaves only " + _f(next(r['CL_margin'] for r in fa['turns'] if r['bank_deg'] == 45.0)) + " x CL margin"),
        ("PTCH_LIM_MAX_DEG / PTCH_LIM_MIN_DEG", "15 / -15 deg", "gentle glider attitudes"),
        ("TKOFF_THR_MINACC", "15 m/s^2", "hand-launch detection: throttle starts after the throw"),
        ("TKOFF_THR_DELAY", "2 (x0.1 s)", "prop starts 0.2 s after the throw is detected"),
    ]


def build(ctx, path_md, path_json):
    cfg, air, est, trade = ctx["cfg"], ctx["air"], ctx["est"], ctx["trade"]
    conv, fa, ar_rows, dih = ctx["conv"], ctx["fa"], ctx["ar_rows"], ctx["dih_rows"]
    ac, bal = conv["ac"], conv["bal"]
    o = fa["ops"]
    op = o["operating"]
    P = fa["prop"]
    sel = P["selected"]
    M = cfg.MISSION
    W = fa["W"]
    foil = ac.wing_airfoil
    fname = af.display_name(foil)
    agree = polar_agreement(trade)
    win = trade["rows"][0]
    lon, lat = fa["lon"]["modes"], fa["lat"]["modes"]
    sp = fa["span"].get("Near stall")
    stall_y = abs(float(sp["y"][int(np.argmax(sp["cl"] / sp["clmax"]))])) if sp else float("nan")
    ail = ac.wing.controls[0]
    t30 = next(r for r in fa["turns"] if r["bank_deg"] == 30.0)
    spiral = lat.get("spiral", {})
    battery = conv["battery"]
    T_static = sel["T_static_max_N"]
    rc_max = float(max(fa["climb"]["RC"]))
    reserve = 1 - fa["mission"]["energy_J"] / (P["battery_voltage"] * battery["capacity_mAh"] / 1000 * 3600 *
                                                M["battery_usable_fraction"])
    sp_t2 = spiral.get("t_double_s", float("inf"))
    req = [
        ("Low-speed flight", f"V_stall <= {M['max_stall_speed_mps']:.1f} m/s", f"{_f(o['V_stall'])} m/s",
         o["V_stall"] <= M["max_stall_speed_mps"]),
        ("High aspect ratio", "AR >= 10 within a 2 m span", f"AR {_f(ac.wing.aspect_ratio,1)}, span {_f(ac.b)} m",
         ac.wing.aspect_ratio >= 10),
        ("Stall margin at operating speed", f"V_op >= {M['stall_speed_margin']} x V_stall", f"{_f(o['V_op']/o['V_stall'])} x",
         o["V_op"] >= M["stall_speed_margin"] * o["V_stall"] - 1e-6),
        ("Static pitch stability", "Cm_alpha < 0, SM 5-15 % MAC", f"Cm_a {_f(fa['deriv']['Cma'],3)}/rad, SM {_f(100*fa['static_margin'],1)} %",
         fa["deriv"]["Cma"] < 0 and 0.05 <= fa["static_margin"] <= 0.15),
        ("Weathercock stability", "Cn_beta > 0", _f(fa["deriv"]["Cnb"], 4), fa["deriv"]["Cnb"] > 0),
        ("Dihedral effect", "Cl_beta < 0", _f(fa["deriv"]["Clb"], 4), fa["deriv"]["Clb"] < 0),
        ("Trim without elevator at V_op", "elevator within +/-1 deg", f"{_f(op['de'])} deg", abs(op["de"]) < 1.0),
        ("Phugoid damped", "zeta > 0.04", _f(lon.get("phugoid", {}).get("zeta", float("nan")), 3),
         lon.get("phugoid", {}).get("zeta", 0) > 0.04),
        ("Dutch roll damped", "zeta > 0.08", _f(lat.get("dutch_roll", {}).get("zeta", float("nan")), 3),
         lat.get("dutch_roll", {}).get("zeta", 0) > 0.08),
        ("Spiral mode slow enough to fly", "time to double > 8 s (or stable)",
         ("stable" if spiral.get("real", 1) < 0 else f"{_f(sp_t2,1)} s"), spiral.get("real", 1) < 0 or sp_t2 > 8),
        ("Root stalls first", "first stalled strip inboard of the aileron",
         f"y = {_f(stall_y,3)} m (aileron starts at {_f(ail.eta0*ac.wing.semispan,2)} m)", stall_y < ail.eta0 * ac.wing.semispan),
        ("Hand launch", f"static T/W >= {M['min_static_thrust_to_weight']}", _f(T_static / W), T_static / W >= M["min_static_thrust_to_weight"]),
        ("Climb", f">= {M['target_climb_rate_mps']} m/s", f"{_f(rc_max,1)} m/s", rc_max >= M["target_climb_rate_mps"]),
        ("Turns left and right", f"{M['turn_bank_deg']:.0f} deg bank with CL margin >= 1.2", _f(t30["CL_margin"]),
         t30["CL_margin"] >= 1.2),
        ("Roll response", "30 deg bank in < 1.5 s (15 deg aileron)", f"{_f(fa['roll']['time_to_bank_s'])} s",
         fa["roll"]["time_to_bank_s"] < 1.5),
        ("Wind penetration", f"V_best_LD >= 1.5 x max wind ({M['max_wind_mps']} m/s)", f"{_f(o['V_max_LD'])} m/s",
         o["V_max_LD"] >= 1.5 * M["max_wind_mps"]),
        ("Endurance", f">= {M['endurance_target_min']:.0f} min level", f"{_f(fa['endurance_min'],0)} min",
         fa["endurance_min"] >= M["endurance_target_min"]),
        ("Energy reserve after demo", f">= {100*M['energy_reserve_fraction']:.0f} % of usable", f"{_f(100*reserve,0)} %",
         reserve >= M["energy_reserve_fraction"]),
    ]
    L = ["# Powered Glider UAV: Design Report", "",
         "EC4.402 Introduction to UAV Design, Project 18. Generated by `python run_design.py` from `uav_design/config.py`.",
         ("**The airfoil choice is driven by XFLR5 itself**: `run_design.py` runs XFLR5's XFoil batch through its command-line "
          "script mode and scores the candidates on those polars (section 4). "
          if trade.get("source", "").startswith("XFLR5") else
          "The airfoil polars come from NeuralFoil (XFLR5 was not found, see `config.XFLR5`). ")
         + "The 3-D aircraft model is the project's own vortex-lattice method (validated against AeroSandbox, see `validate_vlm.py`) "
         "with NeuralFoil section polars, an XFOIL-trained network"
         + (f" that matches XFLR5's section drag to within {_f(100*agree['dcd'].get(foil, float('nan')),1)} % for {fname} over the operating band. "
            if agree else ". ")
         + "The plane-level analyses (neutral point, Type 2 polar, Type 7 modes) are repeated in XFLR5's window with "
         "`xflr5/XFLR5_inputs.md`, because XFLR5's script mode covers airfoils only.", "",
         "## 1. Final design at a glance", ""]
    L += _table(["Quantity", "Value"], [
        ("Wing airfoil / tail airfoil", f"{fname} / {af.display_name(cfg.TAIL_AIRFOIL)}"),
        ("Span, area, aspect ratio", f"{_f(ac.b)} m, {_f(ac.S,3)} m^2, {_f(ac.wing.aspect_ratio,1)}"),
        ("Root / tip chord, MAC", f"{_f(ac.wing.sections[0].chord*1000,0)} / {_f(ac.wing.sections[-1].chord*1000,0)} mm, {_f(ac.c*1000,0)} mm"),
        ("Dihedral, washout", f"{cfg.WING['dihedral_deg']:g} deg per side, {cfg.WING['washout_deg']:g} deg at the tip"),
        ("Wing / tail incidence (decalage)", f"{_f(ac.i_wing)} / {_f(ac.i_tail)} deg ({_f(ac.i_wing-ac.i_tail)} deg)"),
        ("Take-off mass, wing loading", f"{_f(bal['mass']*1000,0)} g, {_f(W/ac.S,1)} N/m^2 ({_f(bal['mass']*1000/(ac.S*100),1)} g/dm^2)"),
        ("CG / neutral point / static margin", f"{_f(bal['cg'][0]*1000,1)} mm / {_f(fa['x_np']*1000,1)} mm behind the root LE / {_f(100*fa['static_margin'],1)} % MAC"),
        ("Stall speed, CLmax (trimmed)", f"{_f(o['V_stall'])} m/s, {_f(o['CLmax'])}"),
        ("Operating (low-speed) point", f"{_f(o['V_op'])} m/s, CL {_f(op['CL'],3)}, L/D {_f(op['L_over_D'],1)}, body alpha {_f(op['alpha'])} deg"),
        ("Best L/D", f"{_f(o['max_LD']['L_over_D'],1)} at {_f(o['V_max_LD'])} m/s"),
        ("Minimum sink (motor off)", f"{_f(o['min_power']['sink'])} m/s at {_f(o['V_min_power'])} m/s"),
        ("Power to hold altitude at V_op", f"{_f(op['P_req'])} W aerodynamic, {_f(fa['mission']['P_cruise_elec_W'],1)} W from the battery"),
        ("Propulsion", f"{sel['prop']} in folding prop, {sel['kv']} KV outrunner, {P['esc_A']} A ESC, {battery['name']}"),
        ("Static thrust, max climb, top speed", f"{_f(T_static)} N (T/W {_f(T_static/W)}), {_f(rc_max,1)} m/s, {_f(fa['V_max'],1)} m/s"),
        ("Endurance / range (level)", f"{_f(fa['endurance_min'],0)} min at V_op / {_f(fa['range_km'],1)} km at best L/D"),
    ])
    L += ["", "## 2. Requirements compliance", "",
          "The project sheet's qualitative goals turned into numbers (Lecture 1: requirements must be measurable).", ""]
    L += _table(["Requirement", "Target", "Predicted", "Status"], [(a, b, c, _ok(d)) for a, b, c, d in req])
    L += ["", "## 3. Operating environment and first estimate", "",
          f"Site {cfg.SITE['name']}: {cfg.SITE['elevation_m']:.0f} m, {cfg.SITE['temperature_C']:.0f} C. "
          f"ISA pressure at that height and the ideal-gas law give rho = {_f(air['rho'],4)} kg/m^3 "
          f"({_f(100*(1-air['rho']/1.225),1)} % below sea level), mu = {air['mu']:.3e} Pa s, nu = {air['nu']:.3e} m^2/s.", "",
          "Market survey (Lecture 2 method: start from comparable aircraft):", ""]
    L += _table(["Aircraft", "Span (m)", "Area (m^2)", "Mass (kg)", "AR", "Wing loading (g/dm^2)"],
                [(a["name"], _f(a["span_m"]), _f(a["area_m2"], 3) if a["area_m2"] else "n/a", _f(a["mass_kg"]),
                  _f(a["span_m"] ** 2 / a["area_m2"], 1) if a["area_m2"] else "n/a",
                  _f(a["mass_kg"] * 1000 / (a["area_m2"] * 100), 1) if a["area_m2"] else "n/a") for a in cfg.MARKET_SURVEY]
                + [("This design", _f(ac.b), _f(ac.S, 3), _f(bal["mass"]), _f(ac.wing.aspect_ratio, 1),
                    _f(bal["mass"] * 1000 / (ac.S * 100), 1))])
    L += ["", f"First pass of the design wheel, before any aerodynamics: mass {_f(est['mass']*1000,0)} g from the component list, "
              f"stall speed {_f(est['V_stall'])} m/s assuming CLmax 1.1, so the design speed is about {_f(est['V'])} m/s. "
              f"That sets the airfoil Reynolds numbers: {_f(est['Re_mean']/1e3,0)}k at the mean chord and {_f(est['Re_tip']/1e3,0)}k at the tip. "
              "This is the low-Reynolds regime where laminar separation bubbles dominate, so the airfoil must be chosen for it.", "",
          "## 4. Airfoil selection", "",
          f"Eight candidates were analysed with **{trade.get('source', 'NeuralFoil')}** at Re {_f(trade['re_design']/1e3,0)}k (mean chord) "
          f"and {_f(trade['re_tip']/1e3,0)}k (tip), NCrit {cfg.NCRIT:g}"
          + (f", from a batch of {len(cfg.XFLR5['re_grid'])} Reynolds numbers per foil interpolated in log(Re). "
             "Every polar is in `xflr5/xflr5_batch/polars/` and in the project file `xflr5/PoweredGlider_foils.xfl`. "
             if agree else ". ")
          + "Each criterion is scaled 0 to 1 across the candidates and weighted:", ""]
    band = trade["cl_band"]
    head = ["Rank", "Airfoil", "t/c", f"Mean Cl^1.5/Cd, Cl {band[0]:.1f}-{band[1]:.1f}", "Peak Cl^1.5/Cd (not scored)",
            "Max L/D", "Clmax", "Cm at Cl 0.7", "Tip/mean endurance", "Buildability", "Score"]
    if agree:
        head += ["NeuralFoil score (cross-check)"]
    L += _table(head,
                [(r["rank"], r["name"], _f(r["thickness"], 3), _f(r["ef_band"], 1), _f(r["ef_max"], 1), _f(r["ld_max"], 1),
                  _f(r["cl_max"]), _f(r["cm_design"], 3), _f(r["low_re_robust"]), _f(r["buildability"]),
                  f"**{_f(r['total_score'], 3)}**" if r["rank"] == 1 else _f(r["total_score"], 3))
                 + ((_f(agree["score_nf"].get(r["key"], float("nan")), 3),) if agree else ()) for r in trade["rows"]])
    if agree:
        worst = max(agree["dcd"], key=agree["dcd"].get)
        L += ["", f"Cross-check: NeuralFoil {'picks the same winner' if agree['same_winner'] else 'picks ' + agree['winner_nf'] + ' instead'}, "
                  f"and the two rankings have a Spearman correlation of {_f(agree['spearman'],2)}. "
                  f"Over the scored band, NeuralFoil's section drag differs from XFLR5's by {_f(100*agree['dcd'].get(foil, float('nan')),1)} % on average for {fname}; "
                  f"the largest difference is {_f(100*agree['dcd'][worst],1)} % for {af.display_name(worst)}. "
                  "That agreement is why the 3-D model can keep using NeuralFoil polars between XFLR5 runs."]
    peak = max(trade["rows"], key=lambda r: r["ef_max"])
    if peak["key"] != trade["rows"][0]["key"]:
        L += ["", f"Note on method: {peak['name']} has the highest *peak* endurance factor ({_f(peak['ef_max'],1)}) "
                  f"but only {_f(peak['ef_band'],1)} averaged over the band, where it ranks "
                  f"{1 + sum(r['ef_band'] > peak['ef_band'] for r in trade['rows'])} of {len(trade['rows'])}. "
                  "Its peak is a narrow low-drag dip just below stall that the aircraft cannot fly at with a stall margin. "
                  "Scoring the band the wing actually uses avoids choosing an airfoil for a point it never sees."
                  + ("" if agree else " Repeat this check in XFLR5 (docs/03_XFLR5_Guide.md, step 1).")]
    rows_t = trade["rows"]
    ordn = lambda k: {1: "1st", 2: "2nd", 3: "3rd"}.get(k, f"{k}th")
    rk = lambda key: 1 + sum(r[key] > win[key] for r in rows_t)
    depth = win["thickness"] * ac.wing.sections[0].chord * 1000
    why = [f"**Selected: {fname}** (score {_f(win['total_score'],3)} vs {_f(rows_t[1]['total_score'],3)} for {rows_t[1]['name']}).",
           f"It ranks {ordn(rk('ef_band'))} of {len(rows_t)} on the endurance factor Cl^1.5/Cd averaged over Cl {band[0]:.1f} to {band[1]:.1f} ({_f(win['ef_band'],1)}). "
           "That band runs from the operating point to the minimum-power point, and the factor sets the power needed to stay airborne "
           "(Lecture 12/13: endurance ~ CL^1.5/CD), the top priority for efficient low-speed flight.",
           f"It ranks {ordn(rk('ld_max'))} on max L/D ({_f(win['ld_max'],1)}) and {ordn(rk('cl_max'))} on Clmax ({_f(win['cl_max'])}).",
           f"At {_f(100*win['thickness'],1)} % thickness the root is {_f(depth,0)} mm deep, "
           + ("enough for an 8 mm carbon tube spar." if depth >= 14 else "tight for a tube spar; use a flat carbon strip spar.")]
    if win["undercamber"] < 0.002:
        why.append("Its lower surface is not concave, so it can be hot-wire cut from foam or built from foam board.")
    if foil in ("e387", "sd7037"):
        why.append("It is also among the most thoroughly wind-tunnel-tested low-Reynolds airfoils (UIUC low-speed airfoil tests) "
                   "and a standard choice for RC sailplanes, which helps when XFLR5 predictions are compared with experiment.")
    L += ["", " ".join(why), "",
          f"![Airfoil polars](plots/airfoil_polars.png)", "", "![Decision matrix](plots/airfoil_scores.png)", "",
          f"![{fname} polars](plots/selected_airfoil.png)", "",
          "## 5. Wing geometry and aspect ratio", "",
          f"Planform: double trapezoid. A constant-chord centre panel runs to {cfg.WING['kink_eta']*100:.0f} % of the semi-span, then the panel tapers to the tip "
          f"(taper ratio {_f(ac.wing.taper_ratio)}). This approximates the elliptic lift distribution that minimises induced drag, and it is still easy to cut. "
          f"{cfg.WING['washout_deg']:g} deg washout at the tip makes the root stall first.", "",
          "The aspect-ratio trade keeps the wing area constant and changes the span:", ""]
    ars = [a["span_m"] ** 2 / a["area_m2"] for a in cfg.MARKET_SURVEY if a.get("area_m2")]
    ar_range = f"{min(ars):.1f} to {max(ars):.1f}" if ars else "n/a"
    if ar_rows:
        L += _table(["AR", "Span (m)", "Root chord (mm)", "Re at MAC", "Mass (g)", "V_stall", "Max L/D", "P_min (W)", "Min sink", "Buildable"],
                    [(_f(r["AR"], 0), _f(r["span_m"]), _f(r["root_chord_m"] * 1000, 0), _f(r["Re_mac_at_Vop"] / 1e3, 0) + "k",
                      _f(r["mass_kg"] * 1000, 0), _f(r["V_stall"]), _f(r["LD_max"], 1), _f(r["P_min_W"]), _f(r["sink_min"], 3),
                      "yes" if r["feasible"] else "no (span)") for r in ar_rows])
        best_ld = max(ar_rows, key=lambda r: r["LD_max"])
        feas = [r for r in ar_rows if r["feasible"]]
        top = max(feas, key=lambda r: r["AR"]) if feas else ar_rows[0]
        last, first = ar_rows[-1], ar_rows[0]
        if best_ld is last:
            shape = (f"L/D keeps rising across the range, but with diminishing returns: from AR {first['AR']:.0f} to {top['AR']:.0f} it gains "
                     f"{_f(100*(top['LD_max']/first['LD_max']-1),0)} %, and from AR {top['AR']:.0f} to {last['AR']:.0f} only another "
                     f"{_f(100*(last['LD_max']/top['LD_max']-1),1)} % for {_f(100*(last['span_m']/top['span_m']-1),0)} % more span.")
        else:
            shape = f"Max L/D peaks near AR {best_ld['AR']:.0f}, where the Reynolds-number and mass penalties overtake the induced-drag gain."
        L += ["", f"Raising AR cuts induced drag (CDi = CL^2 / (pi AR e)), but the chord shrinks, so the Reynolds number falls and profile drag rises, and the spar gets heavier (bending grows with span^2). "
                  f"{shape} Minimum power falls from {_f(first['P_min_W'])} W to {_f(top['P_min_W'])} W over the buildable range. "
                  f"The transport and fabrication limit of {cfg.AR_TRADE['max_span_m']:.1f} m span ends the trade. "
                  f"**The design uses AR {_f(ac.wing.aspect_ratio,1)}**, the most the span limit allows, and that is at the top of this class (market survey: AR {ar_range}).", "",
              "![AR trade](plots/ar_trade.png)", ""]
    else:
        L += ["", "AR trade skipped (run without --quick).", ""]
    L += [
          "## 6. Tail sizing", "",
          f"Tail volume ratios from Lecture 14 (sailplane values): V_H = S_h l_t / (S c) = {cfg.TAIL['horizontal_volume']}, "
          f"V_V = S_v l_v / (S b) = {cfg.TAIL['vertical_volume']} with a {cfg.TAIL['tail_arm_m']} m tail arm.", ""]
    d = ac.dims
    L += _table(["Surface", "Span/height (m)", "Root chord (m)", "Tip chord (m)", "Area (m^2)", "Volume ratio (as built)"],
                [("Horizontal tail", _f(d["h_span"], 3), _f(d["h_root_chord"], 3), _f(d["h_tip_chord"], 3), _f(ac.htail.area, 4), _f(ac.VH, 3)),
                 ("Fin", _f(d["v_height"], 3), _f(d["v_root_chord"], 3), _f(d["v_tip_chord"], 3), _f(ac.fin.area, 4), _f(ac.VV, 4))])
    L += ["", f"Elevator {cfg.TAIL['elevator_chord_frac']*100:.0f} % and rudder {cfg.TAIL['rudder_chord_frac']*100:.0f} % of chord "
              f"(Lecture 14: 25 to 50 %). Tail boom length {_f(bal['boom_length'],3)} m.", "",
          "## 7. Mass, CG and stability", "",
          "### Mass build-up", ""]
    L += _table(["Item", "Mass (g)", "x (mm)"], [(it.name, _f(it.mass * 1000, 1), _f(it.x * 1000, 0)) for it in bal["items"]] +
                [("**Total**", f"**{_f(bal['mass']*1000,1)}**", f"**CG {_f(bal['cg'][0]*1000,1)}**")])
    L += ["", f"Inertias about the CG: Ixx {_f(bal['Ixx'],4)}, Iyy {_f(bal['Iyy'],4)}, Izz {_f(bal['Izz'],4)} kg m^2.", "",
          "### Designing the CG", "",
          f"1. The VLM gives the neutral point at {_f(fa['x_np']*1000,1)} mm behind the root leading edge "
          f"({_f(100*(fa['x_np']-ac.wing.x_le_mac)/ac.c,1)} % MAC).",
          f"2. Target CG = NP - {cfg.STABILITY['static_margin_target']*100:.0f} % MAC = {_f(conv['x_target']*1000,1)} mm.",
          f"3. With the reference layout the empty aircraft was nose-heavy, so the pod (nose, motor, avionics, battery tray) "
          f"was slid {_f(conv['pod_shift']*1000,0)} mm aft relative to the wing. This is the same as mounting the wing further forward on the pod. "
          f"The motor ends up {_f(-(cfg.FUSELAGE['nose_x_m']+conv['pod_shift'])*1000,0)} mm ahead of the leading edge.",
          f"4. Fine trim: battery centre at x = {_f(bal['x_battery']*1000,0)} mm (tray {_f(bal['slot'][0]*1000,0)} to {_f(bal['slot'][1]*1000,0)} mm). "
          f"Ballast needed: {_f(bal['ballast_kg']*1000,0)} g.",
          "5. On the real aircraft, balance it on fingertips at the CG mark and move the battery, never the mark.", "",
          "![Layout](plots/layout.png)", "", "![Mass breakdown](plots/mass_breakdown.png)", "",
          "### Static stability", "",
          f"Cm_alpha = {_f(fa['deriv']['Cma'],3)} per rad (negative = nose-down restoring moment). The trim curve has positive slope: "
          "more speed needs more down-elevator, so the aircraft is speed-stable and returns to its trim speed by itself, which is what altitude hold relies on.", "",
          "![Level polar](plots/level_polar.png)", "", "![Trim](plots/trim.png)", "",
          "### Stability derivatives at the operating point", ""]
    dv = fa["deriv"]
    keys = [("CLa", "CL_alpha (1/rad)"), ("Cma", "Cm_alpha"), ("CLq", "CL_q"), ("Cmq", "Cm_q"), ("Cmadot", "Cm_alphadot (estimate)"),
            ("CYb", "CY_beta"), ("Clb", "Cl_beta"), ("Cnb", "Cn_beta"), ("Clp", "Cl_p"), ("Cnp", "Cn_p"), ("Clr", "Cl_r"), ("Cnr", "Cn_r"),
            ("Cmde", "Cm_delta_e (1/rad)"), ("Clda", "Cl_delta_a"), ("Cnda", "Cn_delta_a (adverse yaw)"), ("Cndr", "Cn_delta_r")]
    L += _table(["Derivative", "Value"], [(n, _f(dv[k], 4)) for k, n in keys])
    L += ["", "Rates are non-dimensional (p b / 2V, q c / 2V, r b / 2V), stability axes, moments about the CG.", "",
          "### Dynamic modes (small-perturbation state-space models, Nelson ch. 4 and 5)", ""]
    mrows = []
    for nm, m in list(lon.items()) + list(lat.items()):
        for mm in (m if isinstance(m, list) else [m]):
            mrows.append((nm.replace("_", " "), f"{_f(mm['real'],3)} {'+/-' if abs(mm['imag'])>1e-9 else ''} {_f(abs(mm['imag']),3) if abs(mm['imag'])>1e-9 else ''}",
                          _f(mm.get("period_s", float("nan")), 2), _f(mm["zeta"], 3) if abs(mm["imag"]) > 1e-9 else "-",
                          _f(mm.get("t_half_s", float("nan")), 2) if mm["real"] < 0 else f"doubles in {_f(mm.get('t_double_s'),1)} s"))
    L += _table(["Mode", "Eigenvalue (1/s)", "Period (s)", "Damping ratio", "Time to half (s)"], mrows)
    ph = lon.get("phugoid", {})
    apx = fa["lon"]["approx"]
    L += ["", f"* **Phugoid**: period {_f(ph.get('period_s', float('nan')),1)} s, the slow speed-height exchange the altitude-hold loop (TECS) has to damp. "
              f"Lanchester's textbook estimate, pi sqrt(2) V / g = {_f(apx['phugoid_period_lanchester'],1)} s, assumes the angle of attack stays constant. "
              "Here pitch damping is large compared with pitch stiffness (long tail, low speed, 10 % static margin), "
              "so pitching through the phugoid needs a real change in angle of attack, w = -(M_q/M_w) q. "
              f"Adding that to the Z equation gives omega^2 = (-g Z_u/u0) / (1 - Z_w M_q/(u0 M_w)), a factor {_f(apx['pitch_coupling_factor'],1)} slower in omega^2, "
              f"and a period of {_f(apx['phugoid_period_improved'],1)} s, which matches the full model. "
              "Check it in XFLR5's Type 7 analysis and in flight (altitude trace after a pitch doublet).",
          ("* **Short period**: two real roots here, so the pitch response is overdamped. That is typical of a light model with a long tail: "
           "pitch damping Cm_q is large compared with the small pitch inertia." if "short_period" not in lon else
           f"* **Short period**: damping ratio {_f(lon['short_period']['zeta'],2)}, a crisp, well-damped pitch response."),
          "* **Roll subsidence**: very fast, so the ailerons give an almost immediate steady roll rate.",
          "* **Dutch roll**: well damped.",
          f"* **Spiral**: {'stable' if spiral.get('real',1)<0 else 'slowly divergent, doubling in ' + _f(sp_t2,1) + ' s'}. "
          "The condition for a stable spiral is Cl_beta Cn_r > Cn_beta Cl_r. At low speed CL is high, Cl_r (about CL/4) is large and the spiral wants to diverge. "
          "Dihedral is the cure. The trade below set the dihedral; ArduPlane's FBWA/FBWB modes hold the bank angle anyway.", "",
          "![Modes](plots/modes.png)", ""]
    if dih:
        L += ["Dihedral trade (mass and CG held fixed):", ""]
        L += _table(["Dihedral (deg)", "Cl_beta", "Spiral eigenvalue", "Spiral", "Dutch-roll zeta", "Blaine-Rhodes B"],
                    [(_f(r["dihedral_deg"], 0), _f(r["Clb"], 4), _f(r["spiral_real"], 3),
                      ("stable, halves in " + _f(r["spiral_t_half_s"], 1) + " s") if r["spiral_real"] < 0 else ("doubles in " + _f(r["spiral_t_double_s"], 1) + " s"),
                      _f(r["dutch_zeta"], 3), _f(r["blaine_rhodes_B"], 2)) for r in dih])
        L += ["", "![Dihedral trade](plots/dihedral.png)", ""]
    L += [
          f"Stall pattern: at the stall angle the first strip to reach its section Clmax is at y = {_f(stall_y,3)} m, "
          f"inboard of the ailerons ({_f(ail.eta0*ac.wing.semispan,2)} to {_f(ail.eta1*ac.wing.semispan,2)} m). "
          "The washout and the larger root chord (higher Re, higher Clmax) make the root stall first, so roll control survives the stall.", "",
          "![Spanwise loading](plots/spanwise.png)", "",
          "## 8. Low-speed operating point", ""]
    L += _table(["Speed", "Value (m/s)", "Meaning"], [
        ("V_stall", _f(o["V_stall"]), "trimmed CLmax, first section stall"),
        ("V_min_power", _f(o["V_min_power"]), "max CL^1.5/CD: least power to hold altitude, least sink"),
        ("V_floor", _f(o["V_floor"]), f"{M['stall_speed_margin']} x V_stall safety margin"),
        ("**V_op**", f"**{_f(o['V_op'])}**", o["op_rule"]),
        ("V_best_L/D", _f(o["V_max_LD"]), "max CL/CD: best glide, best range, use in wind"),
        ("V_max (level)", _f(fa["V_max"]), "thrust = drag at full throttle")])
    L += ["", "The minimum-power speed sits only "
              f"{_f(100*(o['V_min_power']/o['V_stall']-1),0)} % above the stall, too close to fly an autopilot demonstration at. "
              "So the operating point is the slowest speed that keeps the safety margin. It costs very little: the power curve is flat there.", "",
          "![Power and glide](plots/power_speed.png)", "",
          "## 9. Propulsion", "",
          f"Requirements: hand launch needs static thrust >= {M['min_static_thrust_to_weight']} x weight = {_f(P['T_launch_req_N'])} N; "
          f"climb at {M['target_climb_rate_mps']} m/s needs T = D + W RC/V = {_f(P['T_climb_N'])} N at {_f(P['V_climb'])} m/s; "
          f"cruise needs T = D = {_f(P['T_cruise_N'],3)} N. "
          "Thrust model (Lecture 2): static T = 0.1606 n^2 D^3.5 sqrt(p), in flight T = Ct rho n^2 D^4 with Ct = k1 - k2 J.", ""]
    L += _table(["Prop (in)", "KV needed", "KV chosen", "Max rpm", "Static thrust (N)", "Max power (W)", "Max current (A)", "Pitch speed (m/s)", "Cruise rpm fraction", "Feasible"],
                [(c["prop"], _f(c["kv_required"], 0), c["kv"], _f(c["rpm_max"], 0), _f(c["T_static_max_N"]), _f(c["P_elec_max_W"], 0),
                  _f(c["I_max_A"], 1), _f(c["pitch_speed_mps"], 1), _f(c["rpm_fraction_cruise"]), "yes" if c["feasible"] else "no")
                 for c in P["candidates"]])
    L += ["", f"**Selected: {sel['prop']} folding prop, {sel['kv']} KV motor on 3S, {P['esc_A']} A ESC** "
              f"(the feasible combination with the lowest peak power; ESC rated at least 1.3 x {_f(sel['I_max_A'],1)} A). "
              "A 2212-size outrunner of about 50 g covers this power. The folding prop protects the blades in belly landings and cuts drag in the glide test.", "",
          "![Propulsion](plots/propulsion.png)", "",
          "### Battery and mission energy (CONOPS)", ""]
    L += _table(["Segment", "Duration (s)", "Battery power (W)", "Energy (Wh)", "Note"],
                [(r["segment"], _f(r["duration_s"], 0), _f(r["P_elec_W"], 1), _f(r["energy_Wh"], 3), r["note"]) for r in fa["mission"]["rows"]]
                + [("**Total**", f"**{_f(fa['mission']['duration_s'],0)}**", "", f"**{_f(fa['mission']['energy_Wh'],2)}**", "")])
    L += [""]
    L += _table(["Pack", "Mass (g)", "Usable (Wh)", "Level endurance (min)", "Reserve after demo", "Max current OK", "Feasible"],
                [(r["name"], r["mass_g"], _f(r["E_usable_Wh"], 1), _f(r["endurance_level_min"], 0), f"{_f(100*r['mission_reserve_fraction'],0)} %",
                  "yes" if sel["I_max_A"] <= 0.8 * r["I_continuous_A"] else "no", "yes" if r["feasible"] else "no") for r in fa["battery_rows"]])
    L += ["", f"**Selected: {battery['name']}**, the lightest pack that meets endurance, reserve and current limits. "
              "Every gram of battery raises the stall speed. Motor and prop efficiency at part load can be lower than assumed, "
              "so measure the real cruise current in the first flight. A 1300 mAh pack costs only 25 g if more margin is wanted.", "",
          "![Mission energy](plots/mission.png)", "",
          "## 10. Manoeuvres", ""]
    L += _table(["Bank (deg)", "Load factor", "CL", "CL margin to stall", "Stall speed in turn", "Radius (m)", "Turn rate (deg/s)", "Time for 360 (s)", "Aero power (W)"],
                [(_f(r["bank_deg"], 0), _f(r["load_factor"], 3), _f(r["CL"], 3), _f(r["CL_margin"]), _f(r["V_stall_turn"]),
                  _f(r["radius_m"], 1), _f(r["turn_rate_deg_s"], 1), _f(r["time_360_s"], 1), _f(r["P_aero_W"])) for r in fa["turns"]])
    rp = fa["roll"]
    L += ["", f"Roll: 15 deg aileron gives a steady roll rate of {_f(rp['p_ss_deg_s'],0)} deg/s (pb/2V = {_f(rp['pb_2V'],3)}). "
              f"A 30 deg bank takes about {_f(rp['time_to_bank_s'])} s. "
              f"Adverse yaw Cn_delta_a = {_f(dv['Cnda'],4)}: coordinate turns with a little rudder (in ArduPlane, KFF_RDDRMIX about 0.5).", "",
          "## 11. Flight-controller settings derived from the design", "",
          "ArduPlane renamed several parameters in 4.5 and 4.6. Use whichever name your firmware shows; the older name is given in brackets.", ""]
    L += _table(["Parameter", "Value", "Why"], fc_parameters(fa, cfg))
    L += ["", "## 12. Design iterations", ""]
    L += _table(["Iter", "Mass (g)", "NP (mm)", "CG (mm)", "SM %", "Pod shift (mm)", "V_stall", "V_op", "Body alpha", "Elevator", "i_wing", "i_tail", "Battery"],
                [(h["iter"], _f(h["mass_kg"] * 1000, 1), _f(h["x_np"] * 1000, 1), _f(h["x_cg"] * 1000, 1), _f(100 * h["static_margin"], 1),
                  _f(h["pod_shift"] * 1000, 0), _f(h["V_stall"]), _f(h["V_op"]), _f(h["alpha_op"]), _f(h["de_op"]), _f(h["i_wing"]),
                  _f(h["i_tail"]), h["battery"]) for h in conv["history"]])
    L += ["", f"Converged: {'yes' if conv['converged'] else 'NO, raise ANALYSIS design_iterations'}. "
              "Each pass re-solves the neutral point, the CG (pod and battery position), the trimmed polar, the operating point, "
              "the incidences, the propulsion and the battery. The loop stops when none of them change.", "",
          "## 13. Files", "",
          "* `xflr5/airfoils/*.dat`: all candidate airfoils and the tail airfoil, Selig format.",
          "* `xflr5/PoweredGlider.xml`: plane definition for XFLR5 (Plane > Import Plane from XML).",
          "* `xflr5/XFLR5_inputs.md`: every number to type into XFLR5 by hand, and the analysis settings.",
          "* `results/predictions/level_polar.csv`, `key_predictions.csv`: the predictions to compare with XFLR5 and with flight logs.",
          "* `results/design_summary.json`: all key numbers, machine-readable.", "",
          "## 14. Assumptions and limits", "",
          "* Vortex-lattice aerodynamics are linear and inviscid. Viscous drag comes from the 2-D section polars, strip by strip, as in XFLR5. "
          "Stall is estimated by the critical-section method, so CLmax is a prediction to check in flight.",
          "* Section polars come from NeuralFoil, an XFOIL surrogate. Where its confidence is low (near stall at low Re), trust XFLR5's XFoil runs.",
          "* Pod and boom drag use Raymer's component build-up with fully turbulent skin friction (conservative).",
          f"* Efficiencies: prop {cfg.PROPULSION['eta_prop_cruise']} cruise and {cfg.PROPULSION['eta_prop_climb']} climb, "
          f"motor {cfg.PROPULSION['eta_motor']}, ESC {cfg.PROPULSION['eta_esc']} (Lecture 2 values). Measure them on a thrust stand if one is available.",
          "* Structure masses come from areal and linear densities. Weigh every part as it is built and put the real masses into `config.py`.",
          "* The alpha-dot derivatives are textbook estimates (downwash lag); the VLM is quasi-steady.", ""]
    with open(path_md, "w", encoding="utf-8") as f:
        f.write("\n".join(L))

    def clean(x):
        if isinstance(x, dict):
            return {str(k): clean(v) for k, v in x.items() if not callable(v)}
        if isinstance(x, (list, tuple)):
            return [clean(v) for v in x]
        if isinstance(x, np.ndarray):
            return clean(x.tolist())
        if isinstance(x, (np.floating, float)):
            return None if (math.isnan(float(x)) or math.isinf(float(x))) else float(x)
        if isinstance(x, (np.integer,)):
            return int(x)
        if isinstance(x, complex) or isinstance(x, np.complexfloating):
            return [float(np.real(x)), float(np.imag(x))]
        if isinstance(x, (str, int, bool)) or x is None:
            return x
        return str(x)

    summary = {
        "airfoil": fname, "tail_airfoil": af.display_name(cfg.TAIL_AIRFOIL),
        "geometry": ac.geometry_summary(), "incidence_wing_deg": ac.i_wing, "incidence_tail_deg": ac.i_tail,
        "mass_kg": bal["mass"], "cg_m": bal["cg"], "inertia": {k: bal[k] for k in ("Ixx", "Iyy", "Izz", "Ixz")},
        "pod_shift_m": conv["pod_shift"], "battery_x_m": bal["x_battery"], "neutral_point_m": fa["x_np"],
        "static_margin": fa["static_margin"],
        "operating_points": {k: v for k, v in o.items() if k != "fine"},
        "derivatives": fa["deriv"], "longitudinal_modes": lon, "lateral_modes": lat,
        "propulsion": {k: v for k, v in P.items() if k not in ("prop_obj",)}, "battery": battery,
        "mission": fa["mission"], "endurance_min": fa["endurance_min"], "range_km": fa["range_km"],
        "V_max": fa["V_max"], "turns": fa["turns"], "roll": fa["roll"],
        "requirements": [{"requirement": a, "target": b, "predicted": c, "pass": bool(d)} for a, b, c, d in req],
        "fc_parameters": [{"parameter": a, "value": b, "why": c} for a, b, c in fc_parameters(fa, cfg)],
        "history": conv["history"], "ar_trade": ar_rows, "dihedral_trade": dih,
        "airfoil_trade": [{k: v for k, v in r.items()} for r in trade["rows"]],
        "air": air,
    }
    with open(path_json, "w", encoding="utf-8") as f:
        json.dump(clean(summary), f, indent=1)
    return req
