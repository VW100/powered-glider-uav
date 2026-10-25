"""run_design.py - the whole Powered Glider design, end to end.

    python run_design.py            full run (about a minute)
    python run_design.py --quick    skip the aspect-ratio and dihedral trades

Reads uav_design/config.py, writes:
    results/Design_Report.md, results/design_summary.json, results/plots/*.png,
    results/predictions/*.csv, xflr5/airfoils/*.dat, xflr5/PoweredGlider.xml,
    xflr5/XFLR5_inputs.md
"""
import argparse
import os
import time
import numpy as np

from uav_design import config as cfg
from uav_design import design as D
from uav_design import plots as PL
from uav_design import xflr5_export as XF
from uav_design import report as R
from uav_design import airfoils as af
from uav_design import xflr5_run as XR
from uav_design.atmosphere import air_properties

ROOT = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="skip the AR and dihedral trade studies")
    args = ap.parse_args()
    d = {k: os.path.join(ROOT, v) for k, v in
         dict(results="results", plots=os.path.join("results", "plots"), pred=os.path.join("results", "predictions"),
              xflr5="xflr5", foils=os.path.join("xflr5", "airfoils")).items()}
    for p in d.values():
        os.makedirs(p, exist_ok=True)
    t0 = time.time()
    step = lambda n, s: print(f"\n[{n}/9] {s}  ({time.time()-t0:.0f} s)", flush=True)

    step(1, "Atmosphere at the flying site")
    air = air_properties(cfg.SITE["elevation_m"], cfg.SITE["temperature_C"])
    print(f"  rho = {air['rho']:.4f} kg/m^3, mu = {air['mu']:.3e} Pa s, nu = {air['nu']:.3e} m^2/s")

    step(2, "First estimate (mass from components, speed from stall requirement)")
    est = D.initial_estimate(cfg, air)
    print(f"  mass {est['mass']*1000:.0f} g, V_stall {est['V_stall']:.2f} m/s, design speed {est['V']:.2f} m/s, "
          f"Re {est['Re_mean']/1e3:.0f}k (mean chord) / {est['Re_tip']/1e3:.0f}k (tip)")

    step(3, "Airfoil trade study")
    X = getattr(cfg, "XFLR5", {})
    xsrc = None
    batch_dir = os.path.join(d["xflr5"], "xflr5_batch")
    keys = list(dict.fromkeys(cfg.AIRFOIL_CANDIDATES + [cfg.TAIL_AIRFOIL]))
    exe = XR.find_exe(X.get("exe"), batch_dir)
    cache = XR.cache_state(batch_dir, keys, X.get("re_grid"), cfg.NCRIT, X.get("alpha_deg"), X.get("panels"))
    if X.get("use_for_airfoil_trade") and exe:
        XR.run_batch(exe, keys, d["foils"], batch_dir, X["re_grid"], cfg.NCRIT, X["alpha_deg"], X["panels"],
                     project_copy=os.path.join(d["xflr5"], "PoweredGlider_foils.xfl"))
        xsrc = XR.XflrPolars(batch_dir)
    elif X.get("use_for_airfoil_trade") and cache != "none":
        print("  XFLR5 not found on this computer: reusing the saved XFLR5 polars in xflr5/xflr5_batch")
        if cache == "stale":
            print("  WARNING: the saved polars were made with different foils or settings than config.py;"
                  " set XFLR5_EXE to re-run them")
        xsrc = XR.XflrPolars(batch_dir)
    if xsrc is not None:
        print(f"  polar source: XFLR5 ({xsrc.count_points()} converged XFoil points); NeuralFoil as cross-check")
    else:
        print("  polar source: NeuralFoil (no XFLR5 and no saved XFLR5 polars; see config.XFLR5)")
    trade = D.airfoil_trade(cfg, air, est["V"], xsrc)
    foil = trade["rows"][0]["key"] if cfg.WING["airfoil"] == "auto" else cfg.WING["airfoil"]
    for r in trade["rows"]:
        print(f"  {r['rank']}. {r['name']:10s} score {r['total_score']:.3f}")
    polars = D.make_polars([foil, cfg.TAIL_AIRFOIL], cfg)

    step(4, f"Design loop with {af.display_name(foil)}")
    conv = D.converge(cfg, air, polars, foil)
    if cfg.WING["airfoil"] == "auto":
        trade2 = D.airfoil_trade(cfg, air, conv["history"][-1]["V_op"], xsrc)
        if trade2["rows"][0]["key"] != foil:
            foil = trade2["rows"][0]["key"]
            print(f"  airfoil ranking changed at the converged speed -> re-running with {af.display_name(foil)}")
            polars = D.make_polars([foil, cfg.TAIL_AIRFOIL], cfg)
            conv = D.converge(cfg, air, polars, foil)
            trade2 = D.airfoil_trade(cfg, air, conv["history"][-1]["V_op"], xsrc)
        else:
            print(f"  airfoil choice confirmed at the converged speed ({conv['history'][-1]['V_op']:.2f} m/s)")
        trade = trade2

    step(5, "Final analysis: polars, stability, propulsion, performance")
    fa = D.final_analysis(cfg, air, polars, conv)

    ar_rows, dih_rows = [], []
    if not args.quick:
        step(6, "Aspect-ratio trade study")
        ar_rows = D.ar_trade(cfg, air, polars, foil, conv["i_wing"], conv["i_tail"], conv["battery"])
        print("  dihedral trade ...")
        dih_rows = D.dihedral_trade(cfg, air, polars, foil, conv, fa)
    else:
        step(6, "Trade studies skipped (--quick)")

    step(7, "Plots")
    ac, bal = conv["ac"], conv["bal"]
    P = d["plots"]
    PL.airfoil_polars(trade, foil, os.path.join(P, "airfoil_polars.png"))
    PL.airfoil_scores(trade, os.path.join(P, "airfoil_scores.png"))
    alpha = np.arange(-6.0, 16.01, 0.25)
    pfun = xsrc.polar if (xsrc is not None and foil in xsrc.keys()) else af.polar
    by_re = {Re: pfun(foil, Re, alpha, cfg.NCRIT) for Re in (40e3, 60e3, 80e3, 120e3, 160e3)}
    PL.selected_airfoil(foil, af.display_name(foil), by_re, os.path.join(P, "selected_airfoil.png"),
                        source="XFLR5" if pfun is not af.polar else "NeuralFoil")
    if ar_rows:
        PL.ar_trade(ar_rows, ac.wing.aspect_ratio, cfg.AR_TRADE["max_span_m"], os.path.join(P, "ar_trade.png"))
    if dih_rows:
        PL.dihedral(dih_rows, cfg.WING["dihedral_deg"], os.path.join(P, "dihedral.png"))
    PL.layout(ac, bal, fa["x_np"], cfg, os.path.join(P, "layout.png"))
    PL.level_polar(fa, os.path.join(P, "level_polar.png"))
    PL.power_speed(fa, cfg, os.path.join(P, "power_speed.png"))
    PL.spanwise(fa, ac, os.path.join(P, "spanwise.png"))
    PL.trim(fa, os.path.join(P, "trim.png"))
    PL.propulsion(fa, os.path.join(P, "propulsion.png"))
    PL.mass_breakdown(bal, os.path.join(P, "mass_breakdown.png"))
    PL.modes(fa, os.path.join(P, "modes.png"))
    PL.mission(fa, os.path.join(P, "mission.png"))

    step(8, "XFLR5 files and prediction tables")
    XF.write_airfoils(list(dict.fromkeys(cfg.AIRFOIL_CANDIDATES + [foil, cfg.TAIL_AIRFOIL])), d["foils"])
    XF.write_plane_xml(ac, bal, os.path.join(d["xflr5"], "PoweredGlider.xml"))
    XF.write_inputs_md(ac, bal, air, fa, cfg, os.path.join(d["xflr5"], "XFLR5_inputs.md"),
                       project_xfl="PoweredGlider_foils.xfl" if xsrc is not None else None)
    XF.write_predictions(fa, cfg, d["pred"])

    step(9, "Design report")
    req = R.build({"cfg": cfg, "air": air, "est": est, "trade": trade, "conv": conv, "fa": fa,
                   "ar_rows": ar_rows, "dih_rows": dih_rows},
                  os.path.join(d["results"], "Design_Report.md"), os.path.join(d["results"], "design_summary.json"))

    o = fa["ops"]
    print("\n" + "=" * 72)
    print(f" {af.display_name(foil)} wing, span {ac.b:.2f} m, AR {ac.wing.aspect_ratio:.1f}, mass {bal['mass']*1000:.0f} g")
    print(f" V_stall {o['V_stall']:.2f} m/s | V_op {o['V_op']:.2f} m/s | best L/D {o['max_LD']['L_over_D']:.1f} "
          f"at {o['V_max_LD']:.2f} m/s | min sink {o['min_power']['sink']:.2f} m/s")
    print(f" static margin {fa['static_margin']*100:.1f} % MAC | prop {fa['prop']['selected']['prop']} "
          f"{fa['prop']['selected']['kv']} KV | {conv['battery']['name']} | endurance {fa['endurance_min']:.0f} min")
    for a, b, c, ok in req:
        print(f"  [{'PASS ' if ok else 'CHECK'}] {a}: {c}  (target {b})")
    print("=" * 72)
    print(f" Report: results/Design_Report.md   ({time.time()-t0:.0f} s total)")


if __name__ == "__main__":
    main()
