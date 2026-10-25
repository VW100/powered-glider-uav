"""analyze_flight_log.py - compare flight-test data with the predictions
(deliverable: 'comparison of XFLR5 predictions with flight results').

Inputs (one of):
  --bin  flight.bin          ArduPilot DataFlash log (needs: pip install pymavlink)
  --csv-dir folder           per-message CSVs made with
                             mavlogdump.py --format csv --types ARSP flight.bin > ARSP.csv
                             (same for CTUN, BAT, BARO, ATT, TECS, MODE)
  --demo                     SYNTHETIC data generated from the predictions with
                             noise and a deliberate drag error. It only shows
                             how the pipeline works. It is NOT flight data.

Predictions (from run_design.py or exported from XFLR5):
  --pred results/predictions/level_polar.csv   (default)
  --xflr5 my_xflr5_polar.csv                   optional XFLR5 Type 2 export
                                               (columns alpha, CL, CD, VInf, Vz ... see docs)

What it extracts:
  1. Motor-off glide segments  -> sink rate vs airspeed (the glide polar)
  2. Level powered segments    -> battery power vs airspeed (power curve)
  3. Altitude-hold quality     -> RMS and peak altitude error in FBWB/CRUISE
  4. Turn check                -> measured turn rate vs g tan(phi)/V
and writes results/flight_comparison/ (plots + comparison.md).
"""
import argparse
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from uav_design import config as cfg                     # noqa: E402
from uav_design.atmosphere import air_properties          # noqa: E402
from uav_design.plots import SERIES, SURF, INK2, GRID, MUTED   # noqa: E402  (shared style)

FIELDS = {   # message -> {our name: [candidate field names in ArduPlane logs]}
    "ARSP": {"airspeed": ["Airspeed"]},
    "CTUN": {"throttle": ["ThO", "ThrOut"], "airspeed_est": ["As", "Aspd"], "e2t": ["E2T"]},
    "BAT": {"volt": ["Volt", "VoltR"], "curr": ["Curr"]},
    "BARO": {"alt": ["Alt"], "climb": ["CRt"]},
    "ATT": {"roll": ["Roll"], "pitch": ["Pitch"], "yaw": ["Yaw"]},
    "TECS": {"h": ["h"], "hdem": ["hdem"]},
    "MODE": {"mode": ["Mode"], "modenum": ["ModeNum"]},
}
PLANE_MODES = {0: "MANUAL", 2: "STABILIZE", 5: "FBWA", 6: "FBWB", 7: "CRUISE", 10: "AUTO", 11: "RTL", 12: "LOITER"}


# ----------------------------------------------------------------- reading
def _pick(cols, names):
    for n in names:
        if n in cols:
            return n
    return None


def read_bin(path):
    try:
        from pymavlink import mavutil
    except ImportError:
        sys.exit("pymavlink is not installed: pip install pymavlink   (or export CSVs with mavlogdump.py)")
    m = mavutil.mavlink_connection(path)
    data = {k: {"t": []} for k in FIELDS}
    while True:
        msg = m.recv_match(type=list(FIELDS.keys()))
        if msg is None:
            break
        typ = msg.get_type()
        d = msg.to_dict()
        rec = data[typ]
        rec["t"].append(d.get("TimeUS", 0) * 1e-6)
        for ours, cands in FIELDS[typ].items():
            f = _pick(d, cands)
            rec.setdefault(ours, []).append(float(d[f]) if f is not None and not isinstance(d[f], str) else np.nan)
    return {k: {kk: np.asarray(vv, dtype=float) for kk, vv in v.items()} for k, v in data.items() if len(v["t"])}


def read_csv_dir(folder):
    data = {}
    for typ, fields in FIELDS.items():
        p = os.path.join(folder, f"{typ}.csv")
        if not os.path.exists(p):
            continue
        with open(p, newline="") as f:
            rows = list(csv.DictReader(f))
        if not rows:
            continue
        cols = rows[0].keys()
        tcol = _pick(cols, ["TimeUS", "timestamp"])
        scale = 1e-6 if tcol == "TimeUS" else 1.0
        rec = {"t": np.array([float(r[tcol]) * scale for r in rows])}
        for ours, cands in fields.items():
            c = _pick(cols, cands)
            if c is not None:
                rec[ours] = np.array([float(r[c]) if r[c] not in ("", None) else np.nan for r in rows])
        data[typ] = rec
    if not data:
        sys.exit(f"No ARSP/CTUN/BAT/BARO/ATT CSVs found in {folder}")
    return data


def to_timeline(data, rate=10.0):
    """Resample every signal on one uniform time base (linear interpolation)."""
    t0 = max(v["t"].min() for v in data.values() if len(v["t"]))
    t1 = min(v["t"].max() for k, v in data.items() if k not in ("MODE",) and len(v["t"]))
    t = np.arange(t0, t1, 1.0 / rate)
    out = {"t": t - t0}
    for typ, rec in data.items():
        for k, v in rec.items():
            if k == "t":
                continue
            if typ == "MODE":     # step signal
                idx = np.clip(np.searchsorted(rec["t"], t, side="right") - 1, 0, len(v) - 1)
                out[k] = v[idx]
            else:
                ok = np.isfinite(v)
                if ok.sum() > 1:
                    out[k] = np.interp(t, rec["t"][ok], v[ok])
    if "airspeed" not in out and "airspeed_est" in out:
        out["airspeed"] = out["airspeed_est"]
    if "climb" not in out and "alt" in out:
        out["climb"] = np.gradient(out["alt"], out["t"])
    return out


# ----------------------------------------------------------------- demo data
def synthetic_log(pred, rho, seed=1, drag_error=1.15):
    """Fake 'flight' built from the prediction, with the drag 15 % higher than
    predicted and sensor noise, so the comparison has something to find.
    Clearly labelled everywhere as synthetic."""
    rng = np.random.default_rng(seed)
    V, sink, Pb = pred["V_mps"], pred["sink_mps"], pred["P_battery_W"]
    o = np.argsort(V)
    V, sink, Pb = V[o], sink[o], Pb[o]
    t, rows = 0.0, []
    FBWA, FBWB = 5.0, 6.0

    def add(n, v_air, climb, thr, power, roll, alt0, mode, alt_noise=0.4):
        nonlocal t
        alt = alt0
        for _ in range(n):
            alt += climb * 0.1
            rows.append((t, v_air + rng.normal(0, 0.25), climb + rng.normal(0, 0.12), thr,
                         11.4 - 0.0005 * t, power / (11.4 - 0.0005 * t) + rng.normal(0, 0.05),
                         alt + rng.normal(0, alt_noise), roll + rng.normal(0, 2.0), mode))
            t += 0.1
        return alt
    alt = 30.0
    alt = add(1200, 7.0, 0.0, 40.0, float(np.interp(7.0, V, Pb)) * drag_error, 0.0, alt, FBWB)   # 120 s hold
    for vg in (6.0, 6.5, 7.0, 7.5, 8.0, 9.0, 10.0, 11.0):         # glide test points
        s = float(np.interp(vg, V, sink)) * drag_error
        alt = add(80, vg, -s, 0.0, cfg.PROPULSION["avionics_power_W"], 0.0, alt, FBWA)
        alt = add(60, 9.0, (30.0 - alt) / 6.0, 70.0, 45.0, 0.0, alt, FBWA)
    for vl in (7.0, 8.0, 9.0, 10.0):                                 # level power points
        alt = add(150, vl, 0.0, 40.0, float(np.interp(vl, V, Pb)) * drag_error, 0.0, alt, FBWB)
    for phi in (30.0, -30.0):                                        # turns
        alt = add(100, 7.0, 0.0, 45.0, 12.0, phi, alt, FBWA)
    a = np.array(rows)
    yaw = np.zeros(len(a))
    for i in range(1, len(a)):
        yaw[i] = yaw[i - 1] + math.degrees(9.81 * math.tan(math.radians(a[i, 7])) / max(a[i, 1], 3.0)) * 0.1
    return {"t": a[:, 0], "airspeed": a[:, 1], "climb": a[:, 2], "throttle": a[:, 3], "volt": a[:, 4],
            "curr": a[:, 5], "alt": a[:, 6], "roll": a[:, 7], "yaw": yaw, "modenum": a[:, 8],
            "h": a[:, 6], "hdem": np.full(len(a), 30.0)}


# ----------------------------------------------------------------- analysis
def steady_mask(x, rate, win_s=3.0, tol=0.6):
    n = max(3, int(win_s * rate))
    k = np.ones(n) / n
    m = np.convolve(x, k, mode="same")
    s = np.sqrt(np.maximum(np.convolve(x ** 2, k, mode="same") - m ** 2, 0))
    return s < tol


def bin_by_speed(V, y, edges):
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (V >= lo) & (V < hi) & np.isfinite(y)
        if sel.sum() >= 10:
            rows.append(((lo + hi) / 2, float(np.mean(y[sel])), float(np.std(y[sel])), int(sel.sum())))
    return np.array(rows) if rows else np.zeros((0, 4))


def load_pred(path):
    with open(path, newline="") as f:
        rows = [r for r in csv.DictReader(f) if r.get("beyond_stall", "0") in ("0", "")]
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0].keys() if k != "beyond_stall"}


def load_xflr5(path, W, S, rho):
    """XFLR5 Type 2 polar exported as text/CSV. Needs CL and CD; speed is
    rebuilt from lift = weight if VInf is not present."""
    import re
    rows, head = [], None
    with open(path) as f:
        for line in f:
            parts = [p for p in re.split(r"[,\s]+", line.strip()) if p]
            if not parts:
                continue
            if head is None and "CL" in parts and "CD" in parts:
                head = parts
                continue
            if head is not None and len(parts) == len(head):
                try:
                    rows.append([float(p) for p in parts])
                except ValueError:
                    pass
    if head is None or not rows:
        print(f"  could not read an XFLR5 polar from {path}")
        return None
    a = np.array(rows)
    col = {h: a[:, i] for i, h in enumerate(head)}
    CL, CD = col["CL"], col["CD"]
    ok = CL > 0.05
    V = col["VInf"][ok] if "VInf" in col else np.sqrt(2 * W / (rho * S * CL[ok]))
    return {"V_mps": V, "sink_mps": V * CD[ok] / CL[ok], "CL": CL[ok], "CD": CD[ok]}


def analyse(log, pred, rho, rate=10.0):
    eas2tas = math.sqrt(1.225 / rho)
    V = log["airspeed"] * (1.0 if log.get("_is_tas") else eas2tas)
    roll = log.get("roll", np.zeros_like(V))
    thr = log.get("throttle", np.zeros_like(V))
    climb = log["climb"]
    steadyV = steady_mask(V, rate)
    wings_level = np.abs(roll) < 10
    res = {"eas2tas": eas2tas}
    # glide: motor off, wings level, steady speed
    g = (thr < 2) & wings_level & steadyV
    edges = np.arange(4.0, 16.01, 0.5)
    res["glide_bins"] = bin_by_speed(V[g], -climb[g], edges)
    res["glide_n"] = int(g.sum())
    # level: powered, |climb| small, wings level, steady speed
    lv = (thr > 5) & wings_level & steadyV & (np.abs(climb) < 0.3)
    if "volt" in log and "curr" in log:
        P = log["volt"] * log["curr"]
        res["power_bins"] = bin_by_speed(V[lv], P[lv], edges)
        res["throttle_bins"] = bin_by_speed(V[lv], thr[lv], edges)
    res["level_n"] = int(lv.sum())
    # altitude hold in FBWB (6) / CRUISE (7)
    if "modenum" in log:
        ah = np.isin(log["modenum"], [6, 7]) & (np.abs(roll) < 10) & (thr > 5)
        if ah.sum() > 50:
            err = (log["h"] - log["hdem"]) if ("h" in log and "hdem" in log) else (log["alt"] - np.median(log["alt"][ah]))
            res["alt_hold"] = {"duration_s": ah.sum() / rate, "rms_m": float(np.sqrt(np.mean(err[ah] ** 2))),
                               "max_abs_m": float(np.max(np.abs(err[ah])))}
    # turns: measured yaw rate vs g tan(phi)/V
    if "yaw" in log:
        yaw = np.unwrap(np.radians(log["yaw"]))
        r = np.gradient(yaw, log["t"])
        tr = (np.abs(roll) > 20) & (np.abs(roll) < 40) & steadyV
        if tr.sum() > 30:
            pred_r = 9.81 * np.tan(np.radians(roll[tr])) / V[tr]
            res["turn"] = {"n": int(tr.sum()), "measured_deg_s": float(np.degrees(np.mean(np.abs(r[tr])))),
                           "predicted_deg_s": float(np.degrees(np.mean(np.abs(pred_r))))}
    res["V"], res["climb"], res["t"] = V, climb, log["t"]
    res["alt"] = log.get("alt")
    return res


def pct(m, p):
    return 100.0 * (m - p) / p if p else float("nan")


def compare(res, pred, xf):
    rows = []
    Vp, sp, Pp = pred["V_mps"], pred["sink_mps"], pred["P_battery_W"]
    o = np.argsort(Vp)
    Vp, sp, Pp = Vp[o], sp[o], Pp[o]
    gb = res["glide_bins"]
    if len(gb):
        i = int(np.argmin(gb[:, 1]))
        k_p = int(np.argmin(sp))
        rows.append(("Minimum sink (m/s)", sp[k_p], gb[i, 1]))
        rows.append(("Speed for minimum sink (m/s)", Vp[k_p], gb[i, 0]))
        ld_m = gb[:, 0] / gb[:, 1]
        j = int(np.argmax(ld_m))
        rows.append(("Best glide ratio", float(np.max(Vp / sp)), float(ld_m[j])))
        rows.append(("Speed for best glide (m/s)", float(Vp[np.argmax(Vp / sp)]), float(gb[j, 0])))
    pb = res.get("power_bins", np.zeros((0, 4)))
    Vop = cfg_vop()
    if len(pb):
        k = int(np.argmin(np.abs(pb[:, 0] - Vop)))
        rows.append((f"Battery power at {pb[k,0]:.1f} m/s (W)", float(np.interp(pb[k, 0], Vp, Pp)), pb[k, 1]))
    if "alt_hold" in res:
        a = res["alt_hold"]
        rows.append(("Altitude-hold RMS error (m)", float("nan"), a["rms_m"]))
        rows.append(("Altitude-hold max error (m), limit", cfg.MISSION["altitude_hold_tolerance_m"], a["max_abs_m"]))
    if "turn" in res:
        rows.append(("Turn rate at ~30 deg bank (deg/s)", res["turn"]["predicted_deg_s"], res["turn"]["measured_deg_s"]))
    if xf is not None:
        k_x = int(np.argmin(xf["sink_mps"]))
        rows.append(("XFLR5 minimum sink (m/s)", xf["sink_mps"][k_x], gb[int(np.argmin(gb[:, 1])), 1] if len(gb) else float("nan")))
    return rows


def cfg_vop():
    p = os.path.join(ROOT, "results", "predictions", "key_predictions.csv")
    if os.path.exists(p):
        with open(p) as f:
            for r in csv.DictReader(f):
                if r["quantity"] == "V_operating_mps":
                    return float(r["predicted"])
    return 7.0


def plots(res, pred, xf, out, demo):
    tag = ""
    Vp, sp, Pp = pred["V_mps"], pred["sink_mps"], pred["P_battery_W"]
    o = np.argsort(Vp)
    vis = Vp <= 14.0
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
    if demo:
        fig.suptitle("SYNTHETIC DEMO DATA, NOT A REAL FLIGHT", color="#d03b3b", fontweight="bold")
    ax = axs[0]
    ax.plot(Vp[o], -sp[o], color=SERIES[0], label="Predicted (Python VLM)")
    if xf is not None:
        ox = np.argsort(xf["V_mps"])
        ax.plot(xf["V_mps"][ox], -xf["sink_mps"][ox], color=SERIES[2], label="Predicted (XFLR5)")
    gb = res["glide_bins"]
    if len(gb):
        ax.errorbar(gb[:, 0], -gb[:, 1], yerr=gb[:, 2], fmt="o", color=SERIES[1], ms=7, mec=SURF, mew=1.5,
                    capsize=3, label="Flight test, motor off (mean +/- 1 sd)")
    lo = min(-sp[vis].max(), -(gb[:, 1] + gb[:, 2]).max() if len(gb) else 0)
    ax.set(xlabel="True airspeed (m/s)", ylabel="Vertical speed (m/s)", title="Glide polar" + tag, xlim=(4, 14),
           ylim=(1.15 * lo, 0.1))
    ax.legend(loc="lower left")
    ax = axs[1]
    ax.plot(Vp[o], Pp[o], color=SERIES[0], label="Predicted battery power")
    pb = res.get("power_bins", np.zeros((0, 4)))
    if len(pb):
        ax.errorbar(pb[:, 0], pb[:, 1], yerr=pb[:, 2], fmt="o", color=SERIES[1], ms=7, mec=SURF, mew=1.5,
                    capsize=3, label="Flight test, level flight")
    hi = max(Pp[vis].max(), (pb[:, 1] + pb[:, 2]).max() if len(pb) else 0)
    ax.set(xlabel="True airspeed (m/s)", ylabel="Battery power V x I (W)", title="Power to hold altitude" + tag,
           xlim=(4, 14), ylim=(0, 1.15 * hi))
    ax.legend(loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "glide_and_power.png"), dpi=150)
    plt.close(fig)
    if res.get("alt") is not None:
        fig, ax = plt.subplots(figsize=(12, 3.6))
        ax.plot(res["t"], res["alt"], color=SERIES[0], lw=1.5, label="Altitude (baro)")
        ax.set(xlabel="Time (s)", ylabel="Altitude (m)",
               title="Altitude trace" + ("  (SYNTHETIC DEMO DATA)" if demo else ""))
        ax.legend(loc="lower right")
        fig.tight_layout()
        fig.savefig(os.path.join(out, "altitude.png"), dpi=150)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--bin")
    src.add_argument("--csv-dir")
    src.add_argument("--demo", action="store_true")
    ap.add_argument("--pred", default=os.path.join(ROOT, "results", "predictions", "level_polar.csv"))
    ap.add_argument("--xflr5", default=None)
    ap.add_argument("--mass-kg", type=float, default=None, help="measured flying mass (for the XFLR5 speed rebuild)")
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "flight_comparison"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    if not os.path.exists(a.pred):
        sys.exit("No predictions found. Run  python run_design.py  first.")
    air = air_properties(cfg.SITE["elevation_m"], cfg.SITE["temperature_C"])
    pred = load_pred(a.pred)
    if a.demo:
        log = synthetic_log(pred, air["rho"])
        log["airspeed"] = log["airspeed"] / math.sqrt(1.225 / air["rho"])     # store as EAS like ArduPilot
    else:
        raw = read_bin(a.bin) if a.bin else read_csv_dir(a.csv_dir)
        log = to_timeline(raw)
    xf = None
    if a.xflr5:
        S = 0.36
        sp = os.path.join(ROOT, "results", "design_summary.json")
        m = a.mass_kg
        if os.path.exists(sp):
            import json
            js = json.load(open(sp))
            S = js["geometry"]["wing"]["area_m2"]
            m = m or js["mass_kg"]
        xf = load_xflr5(a.xflr5, (m or 0.75) * 9.81, S, air["rho"])
    res = analyse(log, pred, air["rho"])
    rows = compare(res, pred, xf)
    plots(res, pred, xf, a.out, a.demo)
    L = ["# Flight test vs prediction", ""]
    if a.demo:
        L += ["> **SYNTHETIC DEMO DATA.** These numbers come from `--demo`, which fakes a flight from the prediction",
              "> with 15 % extra drag and sensor noise. They show how the comparison works. They are not results.", ""]
    L += [f"Airspeed converted from EAS to TAS with factor {res['eas2tas']:.3f} (rho = {air['rho']:.4f} kg/m^3).",
          f"Samples used: {res['glide_n']} motor-off glide, {res['level_n']} level powered.", "",
          "| Quantity | Predicted | Measured | Error |", "|---|---|---|---|"]
    for name, p, m in rows:
        err = "n/a" if (p is None or not np.isfinite(p)) else f"{pct(m, p):+.1f} %"
        if name.endswith("limit"):
            err = "PASS" if m <= p else "FAIL"
        ps = "n/a" if (p is None or not np.isfinite(p)) else f"{p:.3f}"
        L.append(f"| {name} | {ps} | {m:.3f} | {err} |")
    if "alt_hold" in res:
        ok = res["alt_hold"]["max_abs_m"] <= cfg.MISSION["altitude_hold_tolerance_m"]
        L += ["", f"Altitude hold: {res['alt_hold']['duration_s']:.0f} s in FBWB/CRUISE, RMS {res['alt_hold']['rms_m']:.2f} m, "
                  f"max {res['alt_hold']['max_abs_m']:.2f} m against +/-{cfg.MISSION['altitude_hold_tolerance_m']:.0f} m: "
                  f"**{'PASS' if ok else 'FAIL'}**."]
    L += ["", "![Glide and power](glide_and_power.png)", "", "![Altitude](altitude.png)", "",
          "How to read it: a measured sink rate higher than predicted at every speed means more drag than modelled "
          "(rough surface, gaps, the pod, a prop that does not fold flat). A shift of the minimum-sink speed means "
          "the real mass or CLmax differs. Fit a drag factor and put it in config.py (FUSELAGE profile_drag_factor), "
          "re-run the design, and report the corrected prediction next to the original one."]
    with open(os.path.join(a.out, "comparison.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(L))
    print("\n".join(L[:30]))
    print(f"\nWritten to {a.out}")


if __name__ == "__main__":
    main()
