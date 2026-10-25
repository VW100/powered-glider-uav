"""All design plots (PNG, results/plots).  One style for every figure:
fixed categorical colour order, 2 px lines, recessive grid, one y-axis per
panel, legend whenever there are two or more series."""
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle

SURF, INK, INK2, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
SEQ = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#104281", "#0d366b"]
NEUTRAL = "#c9c8c2"
GOOD, CRIT = "#0ca30c", "#d03b3b"

plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": NEUTRAL, "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "axes.titlesize": 11, "axes.titleweight": "bold", "axes.labelsize": 9.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.7,
    "xtick.color": INK2, "ytick.color": INK2, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "lines.linewidth": 2.0, "lines.markersize": 7, "legend.frameon": False, "legend.fontsize": 8.5,
    "font.family": "DejaVu Sans", "text.color": INK,
})


def _save(fig, path, tight=True):
    if tight:
        fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def _vrange(fa):
    """Speed range worth looking at: stall to a little past top speed."""
    return fa["ops"]["V_stall"] - 0.5, min(22.0, 1.1 * fa["V_max"])


def _vline(ax, x, label, color=MUTED, y=0.97):
    ax.axvline(x, color=color, lw=1.0, ls="--", zorder=1)
    ax.text(x, y, " " + label, transform=ax.get_xaxis_transform(), color=INK2, fontsize=8,
            va="top", ha="left", rotation=0, bbox=dict(fc=SURF, ec="none", pad=1.0))


# ------------------------------------------------------------------ airfoils
def airfoil_polars(trade, winner, path):
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
    keys = [r["key"] for r in sorted(trade["rows"], key=lambda r: r["key"])]
    names = {r["key"]: r["name"] for r in trade["rows"]}
    for i, k in enumerate(keys):
        p = trade["polars_design"][k]
        imax = int(np.argmax(p["CL"]))
        sl = slice(0, imax + 1)
        lw = 2.6 if k == winner else 1.6
        lab = names[k] + ("  (selected)" if k == winner else "")
        axs[0].plot(p["CD"][sl], p["CL"][sl], color=SERIES[i % 8], lw=lw, label=lab)
        cl = p["CL"][sl]
        i0 = int(np.argmin(cl))
        cl, cd = cl[i0:], p["CD"][sl][i0:]
        pos = cl > 0.05
        axs[1].plot(cl[pos], cl[pos] ** 1.5 / cd[pos], color=SERIES[i % 8], lw=lw, label=lab)
    b0, b1 = trade.get("cl_band", (0.6, 1.0))
    axs[0].axhspan(b0, b1, color=GRID, alpha=0.7, lw=0)
    axs[1].axvspan(b0, b1, color=GRID, alpha=0.7, lw=0)
    axs[0].text(0.049, (b0 + b1) / 2, "Cl band the\nwing flies at", ha="right", va="center", fontsize=8, color=INK2)
    axs[1].text((b0 + b1) / 2, 0.03, "scored band", ha="center", fontsize=8, color=INK2,
                transform=axs[1].get_xaxis_transform())
    src = trade.get("source", "").split(" (")[0]
    axs[0].set(xlabel="Section drag coefficient Cd", ylabel="Section lift coefficient Cl",
               title=f"Drag polars at Re = {trade['re_design']/1e3:.0f}k ({src})", xlim=(0, 0.05))
    axs[1].set(xlabel="Section lift coefficient Cl", ylabel="Cl^1.5 / Cd  (endurance factor)",
               title="Endurance factor: higher = less power to fly", xlim=(0, None))
    axs[1].legend(loc="upper left", ncol=2)
    return _save(fig, path)


def airfoil_scores(trade, path):
    rows = sorted(trade["rows"], key=lambda r: r["total_score"])
    crit = list(trade["weights"].keys())
    labels = {"endurance_factor": "Endurance Cl^1.5/Cd (band mean)", "ld_max": "Max L/D", "cl_max": "Clmax",
              "cm_low": "Low |Cm|", "low_re_robust": "Low-Re robustness", "buildability": "Buildability"}
    fig, ax = plt.subplots(figsize=(10, 4.6))
    y = np.arange(len(rows))
    left = np.zeros(len(rows))
    for j, c in enumerate(crit):
        vals = np.array([trade["weights"][c] * r["scores"][c] for r in rows])
        ax.barh(y, vals, left=left, color=SERIES[j], height=0.62, edgecolor=SURF, linewidth=2,
                label=f"{labels.get(c, c)} (w = {trade['weights'][c]:.2f})")
        left += vals
    for i, r in enumerate(rows):
        ax.text(left[i] + 0.008, y[i], f"{r['total_score']:.3f}", va="center", fontsize=8.5, color=INK)
    ax.set_yticks(y, [r["name"] for r in rows])
    ax.set(xlabel="Weighted score (0 to 1)", title="Airfoil decision matrix (top = selected)",
           xlim=(0, max(left) * 1.15))
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower right", fontsize=7.5)
    return _save(fig, path)


def selected_airfoil(key, name, polars_by_re, path, source="NeuralFoil"):
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.2))
    for i, (Re, p) in enumerate(sorted(polars_by_re.items())):
        col = SEQ[min(i, len(SEQ) - 1)]
        lab = f"Re {Re/1e3:.0f}k"
        axs[0].plot(p["alpha"], p["CL"], color=col, label=lab)
        imax = int(np.argmax(p["CL"]))
        axs[1].plot(p["CD"][:imax + 1], p["CL"][:imax + 1], color=col, label=lab)
        axs[2].plot(p["alpha"], p["CM"], color=col, label=lab)
    axs[0].set(xlabel="Alpha (deg)", ylabel="Cl", title=f"{name}: lift curve ({source})")
    axs[1].set(xlabel="Cd", ylabel="Cl", title="Drag polar", xlim=(0, 0.05))
    axs[2].set(xlabel="Alpha (deg)", ylabel="Cm about c/4", title="Pitching moment")
    axs[0].legend(loc="lower right")
    return _save(fig, path)


# ------------------------------------------------------------------ AR trade
def ar_trade(rows, chosen_AR, max_span, path):
    AR = np.array([r["AR"] for r in rows])
    feas = np.array([r["feasible"] for r in rows])
    panels = [("LD_max", "Max L/D", "Best glide ratio"),
              ("P_min_W", "Minimum power to fly (W)", "Power for level flight (aero)"),
              ("mass_kg", "Take-off mass (kg)", "Mass (spar mass grows with span^2)"),
              ("V_stall", "Stall speed (m/s)", "Stall speed")]
    fig, axs = plt.subplots(2, 2, figsize=(11, 7))
    lim = AR[feas].max() if feas.any() else AR.min()
    for ax, (k, yl, t) in zip(axs.flat, panels):
        v = np.array([r[k] for r in rows])
        ax.axvspan(lim + 0.5, AR.max() + 0.5, color=GRID, alpha=0.8, lw=0,
                   label=f"Span > {max_span:.1f} m: not buildable or transportable")
        ax.plot(AR, v, color=SERIES[0], marker="o", ms=6, mec=SURF, mew=2)
        i = int(np.argmin(abs(AR - chosen_AR)))
        ax.plot([AR[i]], [v[i]], marker="o", ms=10, color=SERIES[1], mec=SURF, mew=2, ls="none",
                label=f"Selected design, AR {chosen_AR:.1f}")
        ax.set(xlabel="Aspect ratio (constant wing area)", ylabel=yl, title=t)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="lower center", ncol=2)
    return _save(fig, path, tight=False)


# ------------------------------------------------------------------ layout
def layout(ac, bal, x_np, cfg, path):
    fig, axs = plt.subplots(2, 1, figsize=(11, 9), gridspec_kw={"height_ratios": [2.2, 1]})
    ax = axs[0]

    def planform(surf, color):
        xs = [surf.origin[0] + s.x_le for s in surf.sections]
        ys = [s.y for s in surf.sections]
        cs = [s.chord for s in surf.sections]
        le = list(zip(ys, xs))
        te = list(zip(ys[::-1], [x + c for x, c in zip(xs[::-1], cs[::-1])]))
        for sgn in (1, -1):
            pts = [(sgn * y, -x) for y, x in le + te]
            ax.add_patch(Polygon(pts, closed=True, fc=color, ec=INK2, lw=1, alpha=0.9))
        return xs, ys, cs

    planform(ac.wing, "#dcE8f8")
    planform(ac.htail, "#dcE8f8")
    # ailerons / elevator
    for surf, ctrl in ((ac.wing, ac.wing.controls[0]), (ac.htail, ac.htail.controls[0])):
        s = surf.semispan
        ys = np.linspace(ctrl.eta0 * s, ctrl.eta1 * s, 20)
        yy = [sec.y for sec in surf.sections]
        c = np.interp(ys, yy, [sec.chord for sec in surf.sections])
        xl = np.interp(ys, yy, [sec.x_le for sec in surf.sections]) + surf.origin[0]
        for sgn in (1, -1):
            pts = list(zip(sgn * ys, -(xl + c * (1 - ctrl.chord_frac)))) + list(zip(sgn * ys[::-1], -(xl + c)[::-1]))
            ax.add_patch(Polygon(pts, closed=True, fc="#9ec5f4", ec=INK2, lw=0.8))
    sh = bal["pod_shift"]
    x0 = cfg.FUSELAGE["nose_x_m"] + sh
    L, wpod = cfg.FUSELAGE["pod_length_m"], cfg.FUSELAGE["pod_width_m"]
    ax.add_patch(Rectangle((-wpod / 2, -(x0 + L)), wpod, L, fc="#eceae4", ec=INK2, lw=1))
    xb0 = x0 + L - 0.05
    xb1 = ac.htail.origin[0] + ac.htail.sections[0].chord
    ax.plot([0, 0], [-xb0, -xb1], color=INK2, lw=3)
    # masses
    for it in bal["items"]:
        if it.group in ("structure",):
            continue
        ax.plot(0.0, -it.x, marker="s", ms=4 + 40 * it.mass ** 0.5 / 3,
                color=NEUTRAL, mec=INK2, mew=0.6, zorder=3)
    x_cg = bal["cg"][0]
    ax.plot(0, -x_cg, marker="o", ms=13, color=SERIES[1], mec=SURF, mew=2, zorder=5, ls="none",
            label=f"CG  x = {x_cg*1000:.0f} mm")
    ax.plot(0, -x_np, marker="D", ms=10, color=SERIES[0], mec=SURF, mew=2, zorder=5, ls="none",
            label=f"Neutral point  x = {x_np*1000:.0f} mm")
    ymac, xmac = ac.wing.y_mac, ac.wing.x_le_mac
    ax.plot([ymac, ymac], [-xmac, -(xmac + ac.c)], color=SERIES[2], lw=2.5,
            label=f"MAC = {ac.c*1000:.0f} mm at y = {ymac*1000:.0f} mm")
    txt = [("Battery", it) for it in bal["items"] if it.group == "energy"] + \
          [("Motor", it) for it in bal["items"] if it.name.lower().startswith("motor")]
    for lab, it in txt:
        ax.annotate(lab, (0, -it.x), xytext=(0.18, -it.x), fontsize=8, color=INK2,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8), va="center")
    ax.set_aspect("equal")
    ax.set(xlabel="y (m), right wing positive", ylabel="-x (m), nose up the page",
           title=f"Top view: span {ac.b:.2f} m, AR {ac.wing.aspect_ratio:.1f}, "
                 f"static margin {(x_np - x_cg)/ac.c*100:.1f} % MAC")
    ax.legend(loc="lower left")
    ax.set_xlim(-ac.b / 2 - 0.05, ac.b / 2 + 0.05)
    # side view
    ax = axs[1]
    hpod = cfg.FUSELAGE["pod_height_m"]
    ax.add_patch(Rectangle((x0, -hpod / 2 - 0.01), L, hpod, fc="#eceae4", ec=INK2, lw=1))
    ax.plot([xb0, xb1], [ac.htail.origin[2]] * 2, color=INK2, lw=3)
    iw = math.radians(ac.i_wing)
    c0 = ac.wing.sections[0].chord
    ax.plot([0, c0 * math.cos(iw)], [0.01 + 0, 0.01 - c0 * math.sin(iw)], color=SERIES[0], lw=3,
            label=f"Wing root, incidence {ac.i_wing:+.2f} deg")
    it_ = math.radians(ac.i_tail)
    ch = ac.htail.sections[0].chord
    xo, zo = ac.htail.origin[0], ac.htail.origin[2]
    ax.plot([xo, xo + ch * math.cos(it_)], [zo, zo - ch * math.sin(it_)], color=SERIES[1], lw=3,
            label=f"Tailplane, incidence {ac.i_tail:+.2f} deg")
    fin = ac.fin
    s0, s1 = fin.sections
    pts = [(fin.origin[0] + s0.x_le, fin.origin[2]), (fin.origin[0] + s1.x_le, fin.origin[2] + s1.y),
           (fin.origin[0] + s1.x_le + s1.chord, fin.origin[2] + s1.y), (fin.origin[0] + s0.chord, fin.origin[2])]
    ax.add_patch(Polygon(pts, closed=True, fc="#dcE8f8", ec=INK2, lw=1))
    ax.plot(x_cg, bal["cg"][2], marker="o", ms=11, color=SERIES[1], mec=SURF, mew=2, ls="none")
    ax.set_aspect("equal")
    ax.set(xlabel="x (m), aft positive, origin = wing root leading edge", ylabel="z (m)",
           title="Side view (true scale)")
    ax.legend(loc="upper right")
    ax.set_ylim(-0.12, 0.30)
    return _save(fig, path)


# ------------------------------------------------------------------ polars
def level_polar(fa, path):
    pol, ops = fa["polar"], fa["ops"]
    ok = pol["alpha"] <= ops["alpha_stall"] + 1e-9
    fig, axs = plt.subplots(2, 2, figsize=(11, 8))
    ax = axs[0, 0]
    ax.plot(pol["CD"][ok], pol["CL"][ok], color=SERIES[0], label="Total CD")
    ax.plot(pol["CDi"][ok], pol["CL"][ok], color=SERIES[1], label="Induced CDi (Trefftz)")
    ax.plot((pol["CDv"] + pol["CDextra"])[ok], pol["CL"][ok], color=SERIES[2], label="Profile + pod/boom")
    ax.set(xlabel="CD", ylabel="CL", title="Trimmed aircraft drag polar")
    ax.legend(loc="lower right")
    ax = axs[0, 1]
    ax.plot(pol["V"][ok], pol["L_over_D"][ok], color=SERIES[0])
    md = ops["max_LD"]
    ax.plot(md["V"], md["L_over_D"], marker="o", color=SERIES[1], mec=SURF, mew=2, ls="none",
            label=f"Max L/D {md['L_over_D']:.1f} at {md['V']:.1f} m/s")
    o = ops["operating"]
    ax.plot(o["V"], o["L_over_D"], marker="D", color=SERIES[2], mec=SURF, mew=2, ls="none",
            label=f"Operating point {o['L_over_D']:.1f} at {o['V']:.1f} m/s")
    ax.set(xlabel="Airspeed (m/s)", ylabel="L/D", title="Lift-to-drag ratio in level flight", xlim=_vrange(fa))
    ax.legend(loc="lower right")
    ax = axs[1, 0]
    ax.axvspan(ops["alpha_stall"], pol["alpha"].max(), color=GRID, alpha=0.7, lw=0)
    ax.text(ops["alpha_stall"] + 0.2, 0.05, "past predicted stall\n(linear VLM not valid)", fontsize=7.5,
            color=INK2, transform=ax.get_xaxis_transform())
    ax.plot(pol["alpha"], pol["CL"], color=SERIES[0], label="Trimmed CL")
    ax.axhline(ops["CLmax"], color=MUTED, lw=1, ls="--")
    ax.text(pol["alpha"][0], ops["CLmax"], f" CLmax {ops['CLmax']:.2f} (first section reaches Clmax)",
            va="bottom", fontsize=8, color=INK2)
    ax.set(xlabel="Body angle of attack (deg)", ylabel="CL", title="Lift curve (wing incidence included)")
    ax = axs[1, 1]
    a_hi = max(c["alpha"].max() for c in fa["cm_curves"].values())
    ax.axvspan(ops["alpha_stall"], a_hi, color=GRID, alpha=0.7, lw=0)
    for i, (name, c) in enumerate(fa["cm_curves"].items()):
        ax.plot(c["alpha"], c["Cm"], color=SERIES[i], label=f"{name}  (x = {c['x_cg']*1000:.0f} mm)")
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set(xlabel="Body angle of attack (deg)", ylabel="Cm about CG (elevator neutral)",
           title="Pitch stability: negative slope = stable")
    ax.legend(loc="upper right")
    return _save(fig, path)


def power_speed(fa, cfg, path):
    pol, ops = fa["polar"], fa["ops"]
    ok = pol["alpha"] <= ops["alpha_stall"] + 1e-9
    V, Pa = pol["V"][ok], pol["P_req"][ok]
    fv, fp = ops["fine"]["V"], ops["fine"]["P_req"]       # spline through the polar
    V, Pa = np.concatenate([fv, V]), np.concatenate([fp, Pa])
    o = np.argsort(V)
    V, Pa = V[o], Pa[o]
    P = cfg.PROPULSION
    Pe = Pa / (P["eta_prop_cruise"] * P["eta_motor"] * P["eta_esc"]) + P["avionics_power_W"]
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    ax = axs[0]
    v0, v1 = _vrange(fa)
    ax.plot(V, Pe, color=SERIES[0], label="Battery power (incl. prop, motor, ESC, avionics)")
    ax.plot(V, Pa, color=SERIES[1], label="Aerodynamic power D x V")
    ax.set_xlim(v0, v1)
    ax.set_ylim(0, max(Pe[V <= v1]) * 1.15)
    marks = ((ops["V_stall"], f"V stall {ops['V_stall']:.1f}"),
             (ops["V_min_power"], f"V min power {ops['V_min_power']:.1f}"),
             (ops["V_op"], f"V op {ops['V_op']:.1f}"),
             (ops["V_max_LD"], f"V best L/D {ops['V_max_LD']:.1f}"))
    for k, (x, lab) in enumerate(marks):
        _vline(ax, x, lab, y=0.98 - 0.07 * k)
    ax.set(xlabel="Airspeed (m/s)", ylabel="Power (W)", title="Power required for level flight")
    ax.legend(loc="lower right")
    ax = axs[1]
    g = fa["glide"]
    gv = np.concatenate([ops["fine"]["V"], g["V"]])
    gs = np.concatenate([ops["fine"]["sink"], g["sink"]])
    o = np.argsort(gv)
    ax.plot(gv[o], -gs[o], color=SERIES[0], label="Motor-off sink rate")
    md = ops["max_LD"]
    vv = np.linspace(0, g["V"].max(), 10)
    ax.plot(vv, -vv * md["sink"] / md["V"], color=MUTED, lw=1, ls="--",
            label=f"Tangent: best glide {md['L_over_D']:.1f}:1 at {md['V']:.1f} m/s")
    mp = ops["min_power"]
    ax.plot(mp["V"], -mp["sink"], marker="o", color=SERIES[1], mec=SURF, mew=2, ls="none",
            label=f"Min sink {mp['sink']:.2f} m/s at {mp['V']:.1f} m/s")
    ax.set(xlabel="Airspeed (m/s)", ylabel="Vertical speed (m/s)", title="Glide polar (sink rate vs speed)",
           xlim=(0, v1), ylim=(-1.15 * max(gs[o][gv[o] <= v1]), 0.2))
    ax.legend(loc="lower left")
    return _save(fig, path)


def spanwise(fa, ac, path):
    fig, ax = plt.subplots(figsize=(10, 4.4))
    for i, (lab, d) in enumerate(fa["span"].items()):
        o = np.argsort(d["y"])
        ax.plot(d["y"][o], d["cl"][o], color=SERIES[i],
                label=f"{lab}: local cl  (alpha {d['alpha']:.1f} deg, V {d['V']:.1f} m/s)")
    d = list(fa["span"].values())[-1]
    o = np.argsort(d["y"])
    ax.plot(d["y"][o], d["clmax"][o], color=INK2, lw=1.2, ls="--", label="Section Clmax at local Re")
    a = ac.wing.controls[0]
    s = ac.wing.semispan
    for sg in (1, -1):
        ax.axvspan(sg * a.eta0 * s, sg * a.eta1 * s, color=GRID, alpha=0.6, lw=0)
    ax.text(0.75 * s, 0.05, "aileron", ha="center", fontsize=8, color=INK2, transform=ax.get_xaxis_transform())
    ax.set(xlabel="Span position y (m)", ylabel="Section lift coefficient",
           title="Spanwise loading: the root must reach Clmax before the ailerons do")
    ax.legend(loc="lower center", fontsize=8)
    return _save(fig, path)


def trim(fa, path):
    t = fa["elev_trim"]
    ok = t["alpha"] <= fa["ops"]["alpha_stall"] + 1e-9
    o = np.argsort(t["V"][ok])
    fig, ax = plt.subplots(figsize=(8, 4.2))
    ax.plot(t["V"][ok][o], t["de"][ok][o], color=SERIES[0])
    ax.set_xlim(*_vrange(fa))
    ax.axhline(0, color=INK2, lw=0.8)
    _vline(ax, fa["ops"]["V_op"], "V op")
    ax.set(xlabel="Airspeed (m/s)", ylabel="Elevator for trim (deg, + = trailing edge down)",
           title="Elevator trim curve: stick-fixed speed stability (slope > 0)")
    return _save(fig, path)


def propulsion(fa, path):
    c = fa["climb"]
    sel = fa["prop"]["selected"]
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.4))
    ax = axs[0]
    ax.plot(c["V"], c["T_avail"], color=SERIES[0], label=f"Thrust at full throttle ({sel['prop']} in, {sel['kv']} KV, 3S)")
    ax.plot(c["V"], c["D"], color=SERIES[1], label="Drag in level flight")
    _vline(ax, fa["V_max"], f"V max {fa['V_max']:.1f}")
    ax.set(xlabel="Airspeed (m/s)", ylabel="Force (N)", title="Thrust available vs drag")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.16))
    ax = axs[1]
    ax.plot(c["V"], c["RC"], color=SERIES[0])
    i = int(np.argmax(c["RC"]))
    ax.plot(c["V"][i], c["RC"][i], marker="o", color=SERIES[1], mec=SURF, mew=2, ls="none",
            label=f"Best climb {c['RC'][i]:.1f} m/s at {c['V'][i]:.1f} m/s")
    ax.set(xlabel="Airspeed (m/s)", ylabel="Rate of climb (m/s)", title="Climb performance at full throttle")
    ax.legend(loc="upper right")
    return _save(fig, path)


def mass_breakdown(bal, path):
    items = sorted(bal["items"], key=lambda it: it.mass)
    groups = ["structure", "propulsion", "avionics", "energy", "ballast"]
    fig, ax = plt.subplots(figsize=(10, 6))
    y = np.arange(len(items))
    for g_i, g in enumerate(groups):
        idx = [i for i, it in enumerate(items) if it.group == g]
        if idx:
            ax.barh(y[idx], [items[i].mass * 1000 for i in idx], color=SERIES[g_i], height=0.66,
                    label=g.capitalize())
    for i, it in enumerate(items):
        ax.text(it.mass * 1000 + 3, i, f"{it.mass*1000:.0f} g", va="center", fontsize=8, color=INK)
    ax.set_yticks(y, [it.name for it in items], fontsize=8)
    ax.grid(axis="y", visible=False)
    ax.set(xlabel="Mass (g), 8 % margin included",
           title=f"Mass build-up: total {bal['mass']*1000:.0f} g")
    ax.legend(loc="lower right")
    return _save(fig, path)


def modes(fa, path):
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    for ax, key, title in ((axs[0], "lon", "Longitudinal modes"), (axs[1], "lat", "Lateral-directional modes")):
        e = fa[key]["eigs"]
        named = fa[key]["modes"]
        i = 0
        for name, m in named.items():
            ms = m if isinstance(m, list) else [m]
            re = [mm["real"] for mm in ms]
            im = [mm["imag"] for mm in ms]
            if any(abs(v) > 1e-9 for v in im):
                re = re + re
                im = im + [-v for v in im]
            ax.plot(re, im, marker="x" if "spiral" not in name else "o", mew=2.5, ms=10,
                    color=SERIES[i], ls="none", label=name.replace("_", " "))
            i += 1
        ax.axvline(0, color=INK2, lw=0.9)
        ax.axhline(0, color=INK2, lw=0.6)
        ax.set(xlabel="Real part (1/s): left of zero = stable", ylabel="Imaginary part (rad/s)", title=title)
        ax.legend(loc="upper left")
    return _save(fig, path)


def mission(fa, path):
    rows = fa["mission"]["rows"]
    fig, ax = plt.subplots(figsize=(10, 4.4))
    y = np.arange(len(rows))[::-1]
    ax.barh(y, [r["energy_Wh"] for r in rows], color=SERIES[0], height=0.62)
    for yi, r in zip(y, rows):
        ax.text(r["energy_Wh"] + 0.005, yi, f"{r['energy_Wh']:.2f} Wh  ({r['duration_s']:.0f} s at {r['P_elec_W']:.1f} W)",
                va="center", fontsize=8)
    ax.set_yticks(y, [r["segment"] for r in rows], fontsize=8)
    ax.grid(axis="y", visible=False)
    ax.set(xlabel="Battery energy (Wh)", title=f"Demonstration-flight energy budget: {fa['mission']['energy_Wh']:.2f} Wh",
           xlim=(0, max(r["energy_Wh"] for r in rows) * 1.6))
    return _save(fig, path)


def dihedral(rows, chosen, path):
    G = np.array([r["dihedral_deg"] for r in rows])
    sp = np.array([r["spiral_real"] for r in rows])
    dz = np.array([r["dutch_zeta"] for r in rows])
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    ax = axs[0]
    ax.plot(G, sp, color=SERIES[0], marker="o", mec=SURF, mew=2)
    ax.axhline(0, color=INK2, lw=0.9)
    ax.text(G[0], 0, "  above zero = spiral diverges", va="bottom", fontsize=8, color=INK2)
    _vline(ax, chosen, "design")
    ax.set(xlabel="Dihedral per side (deg)", ylabel="Spiral eigenvalue (1/s)", title="Spiral mode vs dihedral")
    ax = axs[1]
    ax.plot(G, dz, color=SERIES[0], marker="o", mec=SURF, mew=2)
    _vline(ax, chosen, "design")
    ax.set(xlabel="Dihedral per side (deg)", ylabel="Dutch-roll damping ratio", title="Dutch roll vs dihedral")
    return _save(fig, path)
