"""Files for XFLR5 (the project requires XFLR5 to drive the design).

  xflr5/airfoils/*.dat          Selig coordinates of every candidate + tail foil
  xflr5/PoweredGlider.xml       plane definition (XFLR5 'explane' XML: Plane ->
                                Import Plane from XML). If your XFLR5 build
                                rejects it, type the plane in by hand from:
  xflr5/XFLR5_inputs.md         every number XFLR5 asks for, in its own order
  results/predictions/*.csv     the Python predictions to compare with XFLR5
                                and with the flight logs
"""
import csv
import math
import os
from xml.sax.saxutils import escape

from . import airfoils as af

COLORS = {"MAINWING": (42, 120, 214), "ELEVATOR": (235, 104, 52), "FIN": (27, 175, 122)}


def write_airfoils(keys, folder):
    os.makedirs(folder, exist_ok=True)
    return [af.write_dat(k, os.path.join(folder, f"{af.display_name(k).replace(' ', '_')}.dat")) for k in keys]


def _panels(surf, kind):
    """Panel counts per XFLR5 section (applies to the panel outboard of it)."""
    if kind == "MAINWING":
        return [(13, "COSINE", 12, "UNIFORM"), (13, "COSINE", 16, "INVERSE SINE"), (13, "COSINE", 1, "UNIFORM")]
    n = len(surf.sections)
    return [(7, "COSINE", 8, "UNIFORM")] * (n - 1) + [(7, "COSINE", 1, "UNIFORM")]


def _wing_xml(surf, kind, struct_mass, ind="        "):
    r, g, b = COLORS[kind]
    foil = af.display_name(surf.sections[0].airfoil)
    out = [f"{ind}<wing>",
           f"{ind}    <Name>{escape(surf.name)}</Name>",
           f"{ind}    <Type>{kind}</Type>",
           f"{ind}    <Color>",
           f"{ind}        <red>{r}</red>", f"{ind}        <green>{g}</green>",
           f"{ind}        <blue>{b}</blue>", f"{ind}        <alpha>255</alpha>",
           f"{ind}    </Color>",
           f"{ind}    <Description></Description>",
           f"{ind}    <Position>{surf.origin[0]:.5f}, {surf.origin[1]:.5f}, {surf.origin[2]:.5f}</Position>",
           f"{ind}    <Tilt_angle>{surf.incidence_deg:.3f}</Tilt_angle>",
           f"{ind}    <Symetric>{'true' if surf.symmetric else 'false'}</Symetric>",
           f"{ind}    <isFin>{'true' if surf.is_fin else 'false'}</isFin>",
           f"{ind}    <isDoubleFin>false</isDoubleFin>",
           f"{ind}    <isSymFin>false</isSymFin>",
           f"{ind}    <Inertia>",
           f"{ind}        <Volume_Mass>{struct_mass:.5f}</Volume_Mass>",
           f"{ind}    </Inertia>",
           f"{ind}    <Sections>"]
    pans = _panels(surf, kind)
    for k, s in enumerate(surf.sections):
        dih = surf.dihedral_deg[k] if k < len(surf.dihedral_deg) else 0.0
        nx, dx, ny, dy = pans[min(k, len(pans) - 1)]
        f = af.display_name(s.airfoil)
        out += [f"{ind}        <Section>",
                f"{ind}            <y_position>{s.y:.5f}</y_position>",
                f"{ind}            <Chord>{s.chord:.5f}</Chord>",
                f"{ind}            <xOffset>{s.x_le:.5f}</xOffset>",
                f"{ind}            <Dihedral>{dih:.3f}</Dihedral>",
                f"{ind}            <Twist>{s.twist_deg:.3f}</Twist>",
                f"{ind}            <x_number_of_panels>{nx}</x_number_of_panels>",
                f"{ind}            <x_panel_distribution>{dx}</x_panel_distribution>",
                f"{ind}            <y_number_of_panels>{ny}</y_number_of_panels>",
                f"{ind}            <y_panel_distribution>{dy}</y_panel_distribution>",
                f"{ind}            <Left_Side_FoilName>{escape(f)}</Left_Side_FoilName>",
                f"{ind}            <Right_Side_FoilName>{escape(f)}</Right_Side_FoilName>",
                f"{ind}        </Section>"]
    out += [f"{ind}    </Sections>", f"{ind}</wing>"]
    return out


def _structure_masses(bal):
    m = {it.name: it.mass for it in bal["items"]}
    return (m.get("Wing (foam + covering + carbon spar)", 0.0), m.get("Horizontal tail", 0.0),
            m.get("Vertical tail (fin)", 0.0))


def point_masses(bal):
    """Every item that is not a lifting surface becomes an XFLR5 point mass
    (distributed items are lumped at their own CG)."""
    skip = {"Wing (foam + covering + carbon spar)", "Horizontal tail", "Vertical tail (fin)"}
    pts = []
    for it in bal["items"]:
        if it.name in skip:
            continue
        x = sum(p[0] * p[1] for p in it.points) / it.mass
        y = sum(p[0] * p[2] for p in it.points) / it.mass
        z = sum(p[0] * p[3] for p in it.points) / it.mass
        pts.append((it.name, it.mass, x, y, z))
    return pts


def write_plane_xml(ac, bal, path, name="PoweredGlider"):
    mw, mh, mf = _structure_masses(bal)
    L = ['<?xml version="1.0" encoding="UTF-8"?>', "<!DOCTYPE explane>", '<explane version="1.0">',
         "    <Units>", "        <length_unit_to_meter>1</length_unit_to_meter>",
         "        <mass_unit_to_kg>1</mass_unit_to_kg>", "    </Units>",
         "    <Plane>", f"        <Name>{name}</Name>",
         "        <Description>Generated by uav_design (EC4.402 Project 18). Units: m, kg.</Description>",
         "        <Inertia>"]
    for tag, m, x, y, z in point_masses(bal):
        L += ["            <Point_Mass>", f"                <Tag>{escape(tag)}</Tag>",
              f"                <Mass>{m:.5f}</Mass>",
              f"                <coordinates>{x:.5f}, {y:.5f}, {z:.5f}</coordinates>",
              "            </Point_Mass>"]
    L += ["        </Inertia>", "        <has_body>false</has_body>"]
    L += _wing_xml(ac.wing, "MAINWING", mw)
    L += _wing_xml(ac.htail, "ELEVATOR", mh)
    L += _wing_xml(ac.fin, "FIN", mf)
    L += ["    </Plane>", "</explane>", ""]
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(L))
    return path


def write_inputs_md(ac, bal, air, fa, cfg, path, plane_name="PoweredGlider", project_xfl=None):
    q_op = 0.5 * air["rho"] * fa["ops"]["V_op"] ** 2
    extra_area = ac.parasite["DoverQ_total"]
    mw, mh, mf = _structure_masses(bal)
    foil = af.display_name(ac.wing_airfoil)
    tfoil = af.display_name(cfg.TAIL_AIRFOIL)
    re_lo = 0.6 * air["rho"] * fa["stall"]["V_stall"] * ac.htail.sections[-1].chord / air["mu"]
    re_hi = 1.2 * air["rho"] * fa["V_max"] * ac.wing.sections[0].chord / air["mu"]
    out = [f"# XFLR5 input sheet: {plane_name}", "",
           "Generated by `run_design.py`. Every number below is what XFLR5 asks for, in the order it asks.",
           "Units: metres, kilograms, degrees. Origin at the wing-root leading edge, x aft, z up.", "",
           "## 1. Airfoils (File > Open, then XFoil Direct Analysis)", ""] + (
           [f"**Already done for you:** `run_design.py` ran this batch through XFLR5's script mode. "
            f"Open `xflr5/{project_xfl}` (File > Open) and the foils and all polars are loaded; skip to section 2. "
            "The steps below are for doing it by hand.", ""] if project_xfl else []) + [
           f"* Load `xflr5/airfoils/{foil.replace(' ', '_')}.dat` and `xflr5/airfoils/{tfoil.replace(' ', '_')}.dat`.",
           "* Refine each foil: Design > Refine globally, 200 panels.",
           "* Analysis > Multi-threaded batch analysis: Type 1 polars, "
           f"Re from {max(10e3, round(re_lo, -4)):.0f} to {round(re_hi, -4):.0f} step 10 000, "
           f"Mach 0, NCrit {cfg.NCRIT:g}, alpha -6 to 14 step 0.5.",
           "* The wider the Re range, the fewer 'point out of the polar mesh' warnings in the plane analysis.", "",
           "## 2. Plane definition (Plane > Define a new plane)", "",
           "### Main wing", "",
           f"Tilt angle (incidence): **{ac.i_wing:.2f} deg**. Symmetric. Structural mass (Inertia tab, 'Volume mass'): **{mw:.4f} kg**.", "",
           "| Section | y (m) | Chord (m) | Offset (m) | Dihedral (deg) | Twist (deg) | Foil | x-panels | x-dist | y-panels | y-dist |",
           "|---|---|---|---|---|---|---|---|---|---|---|"]
    for k, s in enumerate(ac.wing.sections):
        dih = ac.wing.dihedral_deg[k] if k < len(ac.wing.dihedral_deg) else 0.0
        nx, dx, ny, dy = _panels(ac.wing, "MAINWING")[k]
        out.append(f"| {k+1} | {s.y:.4f} | {s.chord:.4f} | {s.x_le:.4f} | {dih:.2f} | {s.twist_deg:.2f} | {foil} | "
                   f"{nx} | {dx} | {ny if k < len(ac.wing.sections)-1 else '-'} | {dy if k < len(ac.wing.sections)-1 else '-'} |")
    a = ac.wing.controls[0]
    out += ["", f"Ailerons: from {a.eta0*100:.0f} % to {a.eta1*100:.0f} % of the semi-span, "
                f"hinge at {100*(1-a.chord_frac):.0f} % chord. In XFLR5 a control surface is modelled with a "
                "flapped copy of the foil (Foil Design > Set Flap, hinge at that x/c) on the sections that bound the aileron.", "",
            "### Elevator (horizontal tail)", "",
            f"Position x = **{ac.htail.origin[0]:.4f} m**, z = **{ac.htail.origin[2]:.4f} m**. "
            f"Tilt angle: **{ac.i_tail:.2f} deg**. Structural mass **{mh:.4f} kg**.", "",
            "| Section | y (m) | Chord (m) | Offset (m) | Dihedral | Twist | Foil | x-panels | y-panels |",
            "|---|---|---|---|---|---|---|---|---|"]
    for k, s in enumerate(ac.htail.sections):
        out.append(f"| {k+1} | {s.y:.4f} | {s.chord:.4f} | {s.x_le:.4f} | 0 | 0 | {tfoil} | 7 | {8 if k == 0 else '-'} |")
    out += ["", "### Fin", "",
            f"Position x = **{ac.fin.origin[0]:.4f} m**, z = **{ac.fin.origin[2]:.4f} m**. Not symmetric, 'is fin' checked. "
            f"Structural mass **{mf:.4f} kg**.", "",
            "| Section | height (m) | Chord (m) | Offset (m) | Foil | x-panels | y-panels |",
            "|---|---|---|---|---|---|---|"]
    for k, s in enumerate(ac.fin.sections):
        out.append(f"| {k+1} | {s.y:.4f} | {s.chord:.4f} | {s.x_le:.4f} | {tfoil} | 7 | {8 if k == 0 else '-'} |")
    out += ["", "### Point masses (Plane > Inertia)", "",
            "| Item | Mass (kg) | x (m) | y (m) | z (m) |", "|---|---|---|---|---|"]
    for tag, m, x, y, z in point_masses(bal):
        out.append(f"| {tag} | {m:.4f} | {x:.4f} | {y:.4f} | {z:.4f} |")
    out += ["", f"Total mass **{bal['mass']:.4f} kg**; CG computed by Python at x = **{bal['cg'][0]:.4f} m**, "
                f"z = **{bal['cg'][2]:.4f} m**. XFLR5 should report almost the same CoG in the Inertia dialog "
                "(it spreads surface mass by volume; Python by chord squared).", "",
            "## 3. Analyses", "",
            "### A. Type 2 (fixed lift) polar: speed, L/D, power, sink", "",
            "| Setting | Value |", "|---|---|",
            "| Polar type | Type 2 (Fixed lift) |",
            "| Method | VLM2 (ring vortex); also try VLM1 for comparison |",
            "| Viscous | on |", "| Tilted geometry | off (small angles) |",
            "| Use plane inertia | on (mass and CoG from section 2) |",
            f"| Density | {air['rho']:.4f} kg/m^3 |",
            f"| Kinematic viscosity | {air['nu']:.3e} m^2/s |",
            "| Reference area / span | Planform area / planform span of the main wing |",
            f"| Extra drag (pod + boom) | area {extra_area:.5f} m^2 x coefficient 1.0 (= D/q from Raymer build-up, CD0 {ac.parasite['CD0_extra']:.4f}) |",
            f"| Alpha sweep | {cfg.ANALYSIS['alpha_sweep_deg'][0]:g} to {cfg.ANALYSIS['alpha_sweep_deg'][1]:g} deg, step 0.5 |", "",
            "Read from the polar graph: CL, CD, Cm vs alpha; CL/CD; CL^1.5/CD; VInf; Vz (sink). "
            "The alpha where Cm = 0 is the trim point. Compare with `results/predictions/level_polar.csv`.", "",
            "### B. Neutral point", "",
            f"Python predicts **x_NP = {fa['x_np']:.4f} m**. Two ways to get it from XFLR5:", "",
            f"1. Run a Type 1 (fixed speed) polar at {fa['ops']['V_op']:.1f} m/s, inertia NOT from the plane, "
            "CoG x = 0. Plot Cm and CL against alpha and take the slopes near the operating alpha: "
            "x_NP = x_CoG - (dCm/dalpha) / (dCL/dalpha) x MAC (the same formula the Python code uses).",
            "2. Or repeat the Type 1 polar with the CoG moved aft in 5 mm steps. "
            "The CoG at which the Cm-alpha line turns flat is the neutral point. "
            "Recent XFLR5 versions also list an 'XNP' value with the operating-point results; if yours does, it should agree.", "",
            f"Then set the CoG at x_NP - {cfg.STABILITY['static_margin_target']*100:.0f} % MAC = {bal['cg'][0]:.4f} m "
            "and check that Cm = 0 occurs at a positive CL with a negative slope.", "",
            "### C. Type 7 (stability) analysis: dynamic modes", "",
            "1. Define a stability polar (Analysis > Define a Stability Analysis), viscous, plane inertia, same density and viscosity.",
            "2. Controls: leave all gains zero for the trimmed modes.",
            "3. Run; XFLR5 finds the trimmed alpha and speed, then shows the eigenvalues in the root-locus view.",
            f"4. Python predicts: phugoid period {fa['lon']['modes'].get('phugoid', {}).get('period_s', float('nan')):.1f} s, "
            f"Dutch-roll period {fa['lat']['modes'].get('dutch_roll', {}).get('period_s', float('nan')):.2f} s, "
            f"spiral eigenvalue {fa['lat']['modes'].get('spiral', {}).get('real', float('nan')):+.3f} 1/s.", "",
            "### D. Operating point to report", "",
            f"Trimmed body alpha {fa['ops']['operating']['alpha']:.2f} deg, V = {fa['ops']['V_op']:.2f} m/s, "
            f"CL = {fa['ops']['operating']['CL']:.3f}, L/D = {fa['ops']['operating']['L_over_D']:.1f}, "
            f"dynamic pressure {q_op:.1f} Pa.", ""]
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(out))
    return path


def write_predictions(fa, cfg, folder):
    os.makedirs(folder, exist_ok=True)
    P = cfg.PROPULSION
    chain = P["eta_prop_cruise"] * P["eta_motor"] * P["eta_esc"]
    pol = fa["polar"]
    p1 = os.path.join(folder, "level_polar.csv")
    keys = ["alpha", "V", "CL", "CD", "CDi", "CDv", "CDextra", "Cm", "de", "L_over_D", "sink", "P_req", "stall_ratio"]
    with open(p1, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["alpha_body_deg", "V_mps", "CL", "CD", "CDi", "CDv", "CD_extra", "Cm", "elevator_trim_deg",
                    "L_over_D", "sink_mps", "P_aero_W", "P_battery_W", "stall_ratio", "beyond_stall"])
        for i in range(len(pol["alpha"])):
            row = [float(pol[k][i]) for k in keys]
            Pb = row[11] / chain + P["avionics_power_W"]
            w.writerow([f"{v:.6g}" for v in row[:12]] + [f"{Pb:.4g}", f"{row[12]:.4g}",
                                                           int(pol["alpha"][i] > fa["ops"]["alpha_stall"])])
    p2 = os.path.join(folder, "key_predictions.csv")
    o = fa["ops"]
    rows = [("V_stall_mps", o["V_stall"]), ("CL_max_trimmed", o["CLmax"]), ("V_min_power_mps", o["V_min_power"]),
            ("V_best_LD_mps", o["V_max_LD"]), ("V_operating_mps", o["V_op"]), ("LD_max", o["max_LD"]["L_over_D"]),
            ("sink_min_mps", o["min_power"]["sink"]), ("sink_at_Vop_mps", o["operating"]["sink"]),
            ("P_aero_at_Vop_W", o["operating"]["P_req"]), ("P_battery_at_Vop_W", fa["mission"]["P_cruise_elec_W"]),
            ("x_neutral_point_m", fa["x_np"]), ("static_margin", fa["static_margin"]),
            ("throttle_rpm_fraction_cruise", fa["throttle_cruise"]), ("V_max_level_mps", fa["V_max"]),
            ("climb_rate_max_mps", float(max(fa["climb"]["RC"]))), ("endurance_level_min", fa["endurance_min"]),
            ("turn_radius_30deg_m", next(r["radius_m"] for r in fa["turns"] if r["bank_deg"] == 30.0)),
            ("roll_rate_15deg_aileron_deg_s", fa["roll"]["p_ss_deg_s"])]
    with open(p2, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["quantity", "predicted"])
        for k, v in rows:
            w.writerow([k, f"{float(v):.5g}"])
    return p1, p2
