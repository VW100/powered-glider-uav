"""Lifting-surface geometry, defined exactly the way XFLR5 defines a wing:
a list of sections (span position, chord, leading-edge offset, twist, foil)
plus a dihedral per panel, a position (origin) and a tilt (incidence) angle.

Axes: origin at wing root LE, x aft, y right, z up (XFLR5 convention).
"""
from dataclasses import dataclass, field
import math
import numpy as np


@dataclass
class Section:
    y: float            # span station measured along the panel (fin: height)
    chord: float
    x_le: float         # LE offset relative to the surface origin
    twist_deg: float = 0.0
    airfoil: str = "naca0009"


@dataclass
class Control:
    name: str           # 'aileron' | 'elevator' | 'rudder'
    eta0: float         # start, fraction of semi-span (fin: of height)
    eta1: float
    chord_frac: float


@dataclass
class Surface:
    name: str
    kind: str                       # 'wing' | 'htail' | 'fin'
    sections: list
    origin: tuple = (0.0, 0.0, 0.0)
    dihedral_deg: list = None       # one value per panel (between sections)
    incidence_deg: float = 0.0      # XFLR5 'tilt angle' about the y axis
    symmetric: bool = True
    is_fin: bool = False
    controls: list = field(default_factory=list)
    nspan: list = None              # VLM spanwise strips per panel (per side)
    nchord: int = 8

    def __post_init__(self):
        n = len(self.sections) - 1
        if self.dihedral_deg is None:
            self.dihedral_deg = [0.0] * n
        if self.nspan is None:
            self.nspan = [8] * n

    # ---- planform properties (exact for piecewise-linear chord) -------------
    def _panel_integrals(self):
        I_c = I_c2 = I_cy = 0.0
        for a, b in zip(self.sections[:-1], self.sections[1:]):
            d, c0, dc = b.y - a.y, a.chord, b.chord - a.chord
            I_c += d * (c0 + dc / 2)
            I_c2 += d * (a.chord ** 2 + a.chord * b.chord + b.chord ** 2) / 3
            I_cy += d * (c0 * a.y + c0 * d / 2 + dc * a.y / 2 + dc * d / 3)
        return I_c, I_c2, I_cy

    @property
    def semispan(self):
        return self.sections[-1].y

    @property
    def span(self):
        return 2 * self.semispan if self.symmetric else self.semispan

    @property
    def area(self):
        return self._panel_integrals()[0] * (2 if self.symmetric else 1)

    @property
    def aspect_ratio(self):
        return self.span ** 2 / self.area

    @property
    def mac(self):
        I_c, I_c2, _ = self._panel_integrals()
        return I_c2 / I_c

    @property
    def y_mac(self):
        I_c, _, I_cy = self._panel_integrals()
        return I_cy / I_c

    @property
    def x_le_mac(self):
        ys = [s.y for s in self.sections]
        return float(np.interp(self.y_mac, ys, [s.x_le for s in self.sections]))

    @property
    def x_ac(self):
        """Quarter chord of the MAC in aircraft axes (planform estimate)."""
        return self.origin[0] + self.x_le_mac + 0.25 * self.mac

    @property
    def taper_ratio(self):
        return self.sections[-1].chord / self.sections[0].chord

    def summary(self):
        return {"name": self.name, "span_m": self.span, "area_m2": self.area,
                "aspect_ratio": self.aspect_ratio, "mac_m": self.mac,
                "y_mac_m": self.y_mac, "x_ac_m": self.x_ac,
                "root_chord_m": self.sections[0].chord,
                "tip_chord_m": self.sections[-1].chord,
                "taper_ratio": self.taper_ratio, "incidence_deg": self.incidence_deg,
                "origin": tuple(self.origin)}


# --------------------------------------------------------------------------
def build_wing(cfg_wing, airfoil, incidence_deg=0.0, span=None, root_chord=None,
               tip_chord=None, nspan=(8, 12), nchord=8):
    """Double-trapezoid wing with a straight (unswept) quarter-chord line."""
    b = cfg_wing["span_m"] if span is None else span
    cr = cfg_wing["root_chord_m"] if root_chord is None else root_chord
    ct = cfg_wing["tip_chord_m"] if tip_chord is None else tip_chord
    s = b / 2
    yk = cfg_wing["kink_eta"] * s
    wo = cfg_wing["washout_deg"]
    secs = [Section(0.0, cr, 0.25 * (cr - cr), 0.0, airfoil),
            Section(yk, cr, 0.0, 0.0, airfoil),
            Section(s, ct, 0.25 * (cr - ct), wo, airfoil)]
    ail = cfg_wing["aileron"]
    return Surface("Main wing", "wing", secs, origin=(0.0, 0.0, cfg_wing.get("z_m", 0.0)),
                   dihedral_deg=[cfg_wing["dihedral_deg"]] * 2, incidence_deg=incidence_deg,
                   symmetric=True,
                   controls=[Control("aileron", ail["eta_start"], ail["eta_end"], ail["chord_frac"])],
                   nspan=list(nspan), nchord=nchord)


def wing_chords_for_area(cfg_wing, area, span):
    """Scale root & tip chord to give 'area' at 'span' keeping the planform shape."""
    lam = cfg_wing["tip_chord_m"] / cfg_wing["root_chord_m"]
    ek = cfg_wing["kink_eta"]
    cr = area / (span * (ek + (1 - ek) * (1 + lam) / 2))
    return cr, lam * cr


def _round(v, step):
    return round(v / step) * step


def size_tails(wing: Surface, cfg_tail: dict) -> dict:
    """Tail sizing from the volume ratios (Lecture 14):
        V_H = S_h l_t / (S_w c_bar)      V_V = S_v l_v / (S_w b)"""
    S, c, b = wing.area, wing.mac, wing.span
    lt = cfg_tail["tail_arm_m"]
    Sh = cfg_tail["horizontal_volume"] * S * c / lt
    bh = math.sqrt(cfg_tail["h_aspect_ratio"] * Sh)
    crh = 2 * Sh / (bh * (1 + cfg_tail["h_taper"]))
    bh, crh = _round(bh, 0.01), _round(crh, 0.005)
    cth = _round(crh * cfg_tail["h_taper"], 0.005)
    Sv = cfg_tail["vertical_volume"] * S * b / lt
    hv = math.sqrt(cfg_tail["v_aspect_ratio"] * Sv)
    crv = 2 * Sv / (hv * (1 + cfg_tail["v_taper"]))
    hv, crv = _round(hv, 0.01), _round(crv, 0.005)
    ctv = _round(crv * cfg_tail["v_taper"], 0.005)
    return {"Sh_required": Sh, "Sv_required": Sv,
            "h_span": bh, "h_root_chord": crh, "h_tip_chord": cth,
            "v_height": hv, "v_root_chord": crv, "v_tip_chord": ctv,
            "tail_arm": lt}


def build_htail(dims, wing: Surface, cfg_tail, airfoil, incidence_deg, nspan=8, nchord=6):
    crh, cth, s = dims["h_root_chord"], dims["h_tip_chord"], dims["h_span"] / 2
    secs = [Section(0.0, crh, 0.0, 0.0, airfoil),
            Section(s, cth, 0.25 * (crh - cth), 0.0, airfoil)]   # straight 1/4-chord
    tmp = Surface("Elevator", "htail", secs)
    x_origin = wing.x_ac + dims["tail_arm"] - (tmp.x_le_mac + 0.25 * tmp.mac)
    return Surface("Elevator", "htail", secs, origin=(x_origin, 0.0, cfg_tail["h_z_m"]),
                   dihedral_deg=[0.0], incidence_deg=incidence_deg, symmetric=True,
                   controls=[Control("elevator", 0.0, 1.0, cfg_tail["elevator_chord_frac"])],
                   nspan=[nspan], nchord=nchord)


def build_fin(dims, htail: Surface, cfg_tail, airfoil, nspan=8, nchord=6):
    crv, ctv, h = dims["v_root_chord"], dims["v_tip_chord"], dims["v_height"]
    xt = h * math.tan(math.radians(cfg_tail["v_le_sweep_deg"]))
    secs = [Section(0.0, crv, 0.0, 0.0, airfoil), Section(h, ctv, xt, 0.0, airfoil)]
    tmp = Surface("Fin", "fin", secs, symmetric=False, is_fin=True)
    x_origin = htail.x_ac - (tmp.x_le_mac + 0.25 * tmp.mac)   # fin AC above tail AC
    return Surface("Fin", "fin", secs, origin=(x_origin, 0.0, cfg_tail["h_z_m"]),
                   dihedral_deg=[0.0], incidence_deg=0.0, symmetric=False, is_fin=True,
                   controls=[Control("rudder", 0.0, 1.0, cfg_tail["rudder_chord_frac"])],
                   nspan=[nspan], nchord=nchord)


def fin_area(fin: Surface):
    return fin.area      # single surface (not mirrored)
