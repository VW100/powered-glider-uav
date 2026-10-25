"""The complete aircraft: geometry + parasite drag + VLM, with the operations
the design needs - neutral point, elevator trim and the level-flight
('fixed-lift', XFLR5 Type 2) polar."""
import math
import numpy as np

from . import geometry as geo
from .vlm import VLM


def parasite_drag(cfg_fuse, boom_length, S_ref, rho, mu, V):
    """Raymer component build-up for parts XFLR5's VLM does not model
    (enter the result in XFLR5 as 'extra drag' = area x CD).
        CD0_i = Cf * FF * Q * S_wet / S_ref"""
    def cf_turb(Re):
        return 0.455 / (math.log10(Re) ** 2.58)
    L, w, h = cfg_fuse["pod_length_m"], cfg_fuse["pod_width_m"], cfg_fuse["pod_height_m"]
    d = math.sqrt(w * h)
    f = L / d
    pod_swet = 1.36 * L * (w + h)                       # Raymer: 3.4 x mean projected area
    pod_ff = 1 + 60 / f ** 3 + f / 400
    pod_cf = cf_turb(rho * V * L / mu)
    pod_dq = pod_cf * pod_ff * 1.10 * pod_swet           # Q = 1.10 wing-pod interference
    db = cfg_fuse["boom_diameter_m"]
    boom_swet = math.pi * db * boom_length
    boom_cf = cf_turb(rho * V * boom_length / mu)
    boom_dq = boom_cf * 1.05 * 1.0 * boom_swet
    total_dq = (pod_dq + boom_dq) * cfg_fuse["misc_drag_factor"]
    return {"pod_swet": pod_swet, "pod_ff": pod_ff, "pod_cf": pod_cf, "pod_DoverQ": pod_dq,
            "boom_swet": boom_swet, "boom_cf": boom_cf, "boom_DoverQ": boom_dq,
            "DoverQ_total": total_dq, "CD0_extra": total_dq / S_ref, "V_ref": V}


class Aircraft:
    def __init__(self, cfg, air, polars, wing_airfoil, i_wing, i_tail, V_ref=9.0, pod_shift=0.0):
        A = cfg.ANALYSIS
        self.cfg, self.air = cfg, air
        self.wing_airfoil = wing_airfoil
        self.i_wing, self.i_tail = i_wing, i_tail
        self.pod_shift = pod_shift
        self.wing = geo.build_wing(cfg.WING, wing_airfoil, i_wing,
                                   nspan=A["wing_spanwise_panels"], nchord=A["wing_chordwise_panels"])
        self.dims = geo.size_tails(self.wing, cfg.TAIL)
        self.htail = geo.build_htail(self.dims, self.wing, cfg.TAIL, cfg.TAIL_AIRFOIL, i_tail,
                                     nspan=A["htail_spanwise_panels"], nchord=A["tail_chordwise_panels"])
        self.fin = geo.build_fin(self.dims, self.htail, cfg.TAIL, cfg.TAIL_AIRFOIL,
                                 nspan=A["fin_spanwise_panels"], nchord=A["tail_chordwise_panels"])
        self.S, self.c, self.b = self.wing.area, self.wing.mac, self.wing.span
        self.boom_length = (self.htail.origin[0] + self.htail.sections[0].chord) - \
            (cfg.FUSELAGE["nose_x_m"] + pod_shift + cfg.FUSELAGE["pod_length_m"] - 0.05)
        self.parasite = parasite_drag(cfg.FUSELAGE, self.boom_length, self.S, air["rho"], air["mu"], V_ref)
        self.vlm = VLM([self.wing, self.htail, self.fin], self.S, self.c, self.b,
                       air["rho"], air["mu"], polars, cd_extra=self.parasite["CD0_extra"],
                       profile_drag_factor=cfg.FUSELAGE["profile_drag_factor"])
        lt = self.htail.x_ac - self.wing.x_ac
        self.VH = self.htail.area * lt / (self.S * self.c)
        self.VV = self.fin.area * (self.fin.x_ac - self.wing.x_ac) / (self.S * self.b)

    # ------------------------------------------------------------------
    def aero(self, alpha, V, x_cg, z_cg=0.0, de=0.0, da=0.0, dr=0.0, beta=0.0,
             p=0.0, q=0.0, r=0.0, viscous=True):
        defl = {"elevator": de, "aileron": da, "rudder": dr}
        return self.vlm.solve(V, alpha, beta, p, q, r, defl, ref=(x_cg, 0.0, z_cg), viscous=viscous)

    def neutral_point(self, alpha, V, x_ref, z_ref=0.0):
        r1 = self.aero(alpha - 0.5, V, x_ref, z_ref)
        r2 = self.aero(alpha + 0.5, V, x_ref, z_ref)
        CLa = (r2["CL"] - r1["CL"]) / math.radians(1.0)
        Cma = (r2["Cm"] - r1["Cm"]) / math.radians(1.0)
        return x_ref - Cma / CLa * self.c, CLa, Cma

    def trim(self, alpha, V, x_cg, z_cg=0.0):
        r0 = self.aero(alpha, V, x_cg, z_cg, de=0.0)
        r1 = self.aero(alpha, V, x_cg, z_cg, de=2.0)
        dCm = (r1["Cm"] - r0["Cm"]) / 2.0
        de = -r0["Cm"] / dCm
        r = self.aero(alpha, V, x_cg, z_cg, de=de)
        r["de"] = de
        r["Cm_de"] = dCm * 180 / math.pi
        return r

    def level_point(self, alpha, W, x_cg, z_cg=0.0, trimmed=True):
        """Speed at which lift = weight for this alpha (XFLR5 'Type 2')."""
        rho = self.air["rho"]
        r = self.aero(alpha, 9.0, x_cg, z_cg)
        if r["CL"] <= 0.02:
            return None
        V = math.sqrt(2 * W / (rho * self.S * r["CL"]))
        for _ in range(3):
            r = self.trim(alpha, V, x_cg, z_cg) if trimmed else self.aero(alpha, V, x_cg, z_cg)
            if r["CL"] <= 0.02:
                return None
            V = math.sqrt(2 * W / (rho * self.S * r["CL"]))
        r.setdefault("de", 0.0)
        r["V"] = V
        r["P_req"] = W * V * r["CD"] / r["CL"]          # aerodynamic power D*V [W]
        r["sink"] = V * r["CD"] / r["CL"]               # power-off sink rate [m/s]
        return r

    def level_polar(self, alphas, W, x_cg, z_cg=0.0, trimmed=True):
        pts = []
        for a in alphas:
            r = self.level_point(a, W, x_cg, z_cg, trimmed)
            if r is not None:
                pts.append(r)
        keys = ("alpha", "V", "CL", "CD", "CDi", "CDv", "CDextra", "Cm", "de", "L_over_D",
                "P_req", "sink", "stall_ratio")
        return {k: np.array([p[k] for p in pts]) for k in keys}

    def clmax_and_stall(self, W, x_cg, z_cg=0.0, a_lo=4.0, a_hi=16.0):
        """Critical-section method: the wing 'stalls' when the first spanwise
        strip reaches its section Clmax at its own Reynolds number."""
        alphas = np.arange(a_lo, a_hi + 0.01, 0.5)
        return self.stall_from_polar(self.level_polar(alphas, W, x_cg, z_cg), W)

    def stall_from_polar(self, pol, W):
        sr = pol["stall_ratio"]
        idx = np.where(sr >= 1.0)[0]
        if len(idx) == 0:
            i = len(sr) - 1
            CLmax, a_st = pol["CL"][i], pol["alpha"][i]
        else:
            i = idx[0]
            if i == 0:
                CLmax, a_st = pol["CL"][0], pol["alpha"][0]
            else:
                t = (1.0 - sr[i - 1]) / (sr[i] - sr[i - 1])
                CLmax = pol["CL"][i - 1] + t * (pol["CL"][i] - pol["CL"][i - 1])
                a_st = pol["alpha"][i - 1] + t * (pol["alpha"][i] - pol["alpha"][i - 1])
        Vs = math.sqrt(2 * W / (self.air["rho"] * self.S * CLmax))
        return {"CLmax": CLmax, "alpha_stall": a_st, "V_stall": Vs}

    def geometry_summary(self):
        return {"wing": self.wing.summary(), "htail": self.htail.summary(), "fin": self.fin.summary(),
                "tail_dims": self.dims, "VH_actual": self.VH, "VV_actual": self.VV,
                "boom_length": self.boom_length, "panels": self.vlm.N}
