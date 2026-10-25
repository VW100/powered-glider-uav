"""Airfoil data, polar tables and the airfoil trade study.

Section (2-D) polars come from NeuralFoil, a neural network trained on tens of
millions of XFOIL runs. XFLR5's airfoil module *is* XFOIL, so these polars are
the same kind of data you will see in XFLR5's "XFoil Direct Analysis" - use
them as a cross-check of your own XFLR5 batch runs.
"""
import numpy as np
import aerosandbox as asb

DISPLAY_NAMES = {
    "sd7037": "SD7037", "e387": "E387", "s3021": "S3021", "e205": "E205",
    "clarky": "CLARK Y", "naca2412": "NACA 2412", "mh32": "MH32", "ag35": "AG35",
    "naca0009": "NACA 0009", "naca0008": "NACA 0008", "naca4412": "NACA 4412",
}

_AIRFOILS = {}


def display_name(key: str) -> str:
    return DISPLAY_NAMES.get(key, key.upper())


def get(key: str) -> asb.Airfoil:
    if key not in _AIRFOILS:
        _AIRFOILS[key] = asb.Airfoil(key)
    return _AIRFOILS[key]


def polar(key, Re, alpha_deg, ncrit=9.0):
    """Cl, Cd, Cm (and NeuralFoil's confidence) for one Reynolds number."""
    alpha_deg = np.atleast_1d(np.asarray(alpha_deg, dtype=float))
    out = get(key).get_aero_from_neuralfoil(
        alpha=alpha_deg, Re=float(Re), mach=0.0, n_crit=ncrit, model_size="xlarge")
    res = {k: np.atleast_1d(np.asarray(out[k], dtype=float)) for k in ("CL", "CD", "CM")}
    conf = out.get("analysis_confidence", np.ones_like(alpha_deg))
    res["confidence"] = np.atleast_1d(np.asarray(conf, dtype=float))
    res["alpha"] = alpha_deg
    return res


def camber(key, x_over_c):
    """Mean camber line z/c at x/c (used by the VLM for camber normals)."""
    return np.asarray(get(key).local_camber(x_over_c=np.asarray(x_over_c)), dtype=float)


class PolarTable:
    """Polar 'mesh' over Reynolds number - the same idea as XFLR5's polar mesh
    that its viscous VLM interpolates (local Cl, local Re) -> profile Cd."""

    def __init__(self, key, re_grid, ncrit=9.0, alpha=None):
        self.key = key
        self.re = np.array(sorted(re_grid), dtype=float)
        self.logre = np.log(self.re)
        self.alpha = np.arange(-8.0, 18.01, 0.25) if alpha is None else np.asarray(alpha)
        CL, CD, CM = [], [], []
        for Re in self.re:
            p = polar(key, Re, self.alpha, ncrit)
            CL.append(p["CL"]); CD.append(p["CD"]); CM.append(p["CM"])
        self.CL, self.CD, self.CM = map(np.array, (CL, CD, CM))
        # pre-stall branch of each polar: Cl must increase monotonically
        self.branches = []
        for i in range(len(self.re)):
            cl = self.CL[i]
            imax = int(np.argmax(np.where(self.alpha <= 16.0, cl, -9)))
            imin = int(np.argmin(cl[: imax + 1]))
            clb = np.maximum.accumulate(cl[imin: imax + 1]) + 1e-9 * np.arange(imax + 1 - imin)
            self.branches.append((clb, self.CD[i, imin: imax + 1],
                                  self.alpha[imin: imax + 1], self.CM[i, imin: imax + 1]))
        self.clmax_re = np.array([b[0][-1] for b in self.branches])

    def _w(self, Re):
        lr = np.clip(np.log(max(Re, 1.0)), self.logre[0], self.logre[-1])
        j = int(np.clip(np.searchsorted(self.logre, lr) - 1, 0, len(self.re) - 2))
        t = (lr - self.logre[j]) / (self.logre[j + 1] - self.logre[j])
        return j, t

    def _row_cd(self, i, cl):
        clb, cdb, _, _ = self.branches[i]
        if cl > clb[-1]:          # beyond Clmax: steep penalty (stall)
            return cdb[-1] * (1.0 + 4.0 * (cl - clb[-1])) + 2.0 * (cl - clb[-1]) ** 2
        if cl < clb[0]:
            return cdb[0] * (1.0 + 4.0 * (clb[0] - cl))
        return float(np.interp(cl, clb, cdb))

    def cd(self, cl, Re):
        j, t = self._w(Re)
        return (1 - t) * self._row_cd(j, cl) + t * self._row_cd(j + 1, cl)

    def clmax(self, Re):
        j, t = self._w(Re)
        return (1 - t) * self.clmax_re[j] + t * self.clmax_re[j + 1]

    def alpha_at_cl(self, cl, Re):
        j, t = self._w(Re)
        a = [np.interp(cl, self.branches[k][0], self.branches[k][2]) for k in (j, j + 1)]
        return (1 - t) * a[0] + t * a[1]

    def cm_at_cl(self, cl, Re):
        j, t = self._w(Re)
        c = [np.interp(cl, self.branches[k][0], self.branches[k][3]) for k in (j, j + 1)]
        return (1 - t) * c[0] + t * c[1]


def _polar_metrics(p, design_cl, cl_band=(0.6, 1.0)):
    """Section metrics. Performance is judged over the Cl BAND the wing really
    flies at (operating point ... minimum-power point), not at the polar's
    peak: low-Re polars often show a narrow drag dip just before stall that
    the aircraft can never use, and a peak value would reward it."""
    a, CL, CD, CM = p["alpha"], p["CL"], p["CD"], p["CM"]
    imax = int(np.argmax(CL))
    pre = slice(0, imax + 1)
    cl, cd, cm, al = CL[pre], CD[pre], CM[pre], a[pre]
    i0 = int(np.argmin(cl))
    cl, cd, cm, al = cl[i0:], cd[i0:], cm[i0:], al[i0:]
    pos = cl > 0.05
    ld = np.where(pos, cl / cd, 0.0)
    ef = np.where(pos, np.clip(cl, 0, None) ** 1.5 / cd, 0.0)
    i_ld, i_ef = int(np.argmax(ld)), int(np.argmax(ef))
    order = np.argsort(cl)
    band = np.linspace(cl_band[0], min(cl_band[1], 0.98 * CL[imax]), 11)
    cd_b = np.interp(band, cl[order], cd[order])
    usable = cl <= cl_band[1]
    return {
        "ef_band": float(np.mean(band ** 1.5 / cd_b)), "ld_band": float(np.mean(band / cd_b)),
        "ld_max": float(np.max(ld[usable])) if np.any(usable) else float(ld[i_ld]),
        "ld_max_any": float(ld[i_ld]), "alpha_ld_max": float(al[i_ld]), "cl_ld_max": float(cl[i_ld]),
        "ef_max": float(ef[i_ef]), "alpha_ef_max": float(al[i_ef]), "cl_ef_max": float(cl[i_ef]),
        "cl_max": float(CL[imax]), "alpha_cl_max": float(a[imax]),
        "cd_min": float(cd.min()),
        "cd_design": float(np.interp(design_cl, cl[order], cd[order])),
        "cm_design": float(np.interp(design_cl, cl[order], cm[order])),
        "alpha_zero_lift": float(np.interp(0.0, cl[order], al[order])),
        "confidence_min": float(np.min(p["confidence"][pre])),
        "confidence_band": float(np.mean(p["confidence"][pre][i0:][(cl >= cl_band[0]) & (cl <= cl_band[1])]))
        if np.any((cl >= cl_band[0]) & (cl <= cl_band[1])) else float("nan"),
    }


def _buildability(key):
    af = get(key)
    t = float(af.max_thickness())
    low = af.lower_coordinates()
    sel = (low[:, 0] > 0.30) & (low[:, 0] < 0.90)
    undercamber = float(max(0.0, np.max(low[sel, 1]))) if np.any(sel) else 0.0
    thick_score = float(np.clip((t - 0.07) / (0.12 - 0.07), 0.0, 1.0))
    concave_penalty = float(np.clip(undercamber / 0.02, 0.0, 1.0))
    return t, float(af.max_camber()), undercamber, thick_score * (1.0 - concave_penalty)


def trade_study(candidates, re_design, re_tip, weights, design_cl=0.7, ncrit=9.0, cl_band=(0.6, 1.0),
                polar_fn=None, source="NeuralFoil (XFOIL-trained)"):
    """Weighted decision matrix for the wing airfoil.

    Every metric is computed at the design Reynolds number (mean chord, cruise
    speed) except 'low_re_robust', which compares the tip Reynolds number.
    Endurance and L/D are averaged over cl_band (see _polar_metrics).
    polar_fn(key, Re, alpha, ncrit) supplies the polars: NeuralFoil by
    default, or XFLR5's own XFoil runs (xflr5_run.XflrPolars.polar)."""
    pf = polar_fn or polar
    alpha = np.arange(-6.0, 16.01, 0.25)
    rows, polars_design, polars_tip = [], {}, {}
    for key in candidates:
        pd_ = pf(key, re_design, alpha, ncrit)
        pt_ = pf(key, re_tip, alpha, ncrit)
        polars_design[key], polars_tip[key] = pd_, pt_
        md, mt = _polar_metrics(pd_, design_cl, cl_band), _polar_metrics(pt_, design_cl, cl_band)
        t, cam, under, build = _buildability(key)
        rows.append({
            "key": key, "name": display_name(key), "thickness": t, "camber": cam,
            "undercamber": under, "buildability": build,
            **{k: v for k, v in md.items()},
            "ef_band_tip": mt["ef_band"], "ld_max_tip": mt["ld_max"], "cl_max_tip": mt["cl_max"],
            "low_re_robust": mt["ef_band"] / md["ef_band"],
        })

    def scale(vals, higher_is_better=True):
        v = np.asarray(vals, dtype=float)
        lo, hi = v.min(), v.max()
        s = (v - lo) / (hi - lo) if hi > lo else np.ones_like(v)
        return s if higher_is_better else 1.0 - s

    s = {
        "endurance_factor": scale([r["ef_band"] for r in rows]),
        "ld_max": scale([r["ld_max"] for r in rows]),
        "cl_max": scale([r["cl_max"] for r in rows]),
        "cm_low": scale([abs(r["cm_design"]) for r in rows], higher_is_better=False),
        "low_re_robust": scale([r["low_re_robust"] for r in rows]),
        "buildability": np.array([r["buildability"] for r in rows]),
    }
    for i, r in enumerate(rows):
        r["scores"] = {k: float(s[k][i]) for k in s}
        r["total_score"] = float(sum(weights[k] * s[k][i] for k in weights))
    rows.sort(key=lambda r: r["total_score"], reverse=True)
    for rank, r in enumerate(rows, 1):
        r["rank"] = rank
    return {"rows": rows, "re_design": re_design, "re_tip": re_tip, "alpha": alpha,
            "polars_design": polars_design, "polars_tip": polars_tip,
            "weights": dict(weights), "design_cl": design_cl, "cl_band": tuple(cl_band), "source": source}


def write_dat(key, path, n_per_side=100):
    """Selig-format .dat that XFLR5 can open (first line = foil name).
    The name on line 1 must match the foil name used in the plane XML."""
    af = get(key).repanel(n_points_per_side=n_per_side)
    with open(path, "w") as f:
        f.write(display_name(key) + "\n")
        for x, y in af.coordinates:
            f.write(f"{x: .6f} {y: .6f}\n")
    return path
