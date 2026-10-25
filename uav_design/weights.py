"""Mass build-up, centre of gravity and moments of inertia (Lecture 5 style
weight table, extended with positions so the CG can be designed, not guessed).

Every item is a list of point masses (distributed items such as the wing are
split into many points), so the inertia tensor needed for the dynamic
stability analysis (and by XFLR5) comes out of the same table.
"""
from dataclasses import dataclass, field
import math
import numpy as np


@dataclass
class MassItem:
    name: str
    group: str                      # 'structure' | 'propulsion' | 'avionics' | 'energy' | 'ballast'
    points: list = field(default_factory=list)   # [(m, x, y, z), ...]

    @property
    def mass(self):
        return sum(p[0] for p in self.points)

    @property
    def x(self):
        return sum(p[0] * p[1] for p in self.points) / self.mass

    @property
    def z(self):
        return sum(p[0] * p[3] for p in self.points) / self.mass


def _surface_points(surf, total_mass, n_per_panel=6):
    """Distribute a surface's mass ~ chord^2 (i.e. ~ volume, as XFLR5 does)
    at 40 % chord, following dihedral."""
    pts, y_acc, z_acc = [], 0.0, 0.0
    raw = []
    for k in range(len(surf.sections) - 1):
        s0, s1 = surf.sections[k], surf.sections[k + 1]
        G = math.radians(surf.dihedral_deg[k])
        for t in (np.arange(n_per_panel) + 0.5) / n_per_panel:
            c = s0.chord + t * (s1.chord - s0.chord)
            xle = s0.x_le + t * (s1.x_le - s0.x_le)
            d = (s1.y - s0.y) * t
            ds = (s1.y - s0.y) / n_per_panel
            if surf.is_fin:
                raw.append((c * c * ds, surf.origin[0] + xle + 0.4 * c, 0.0, surf.origin[2] + s0.y + d))
            else:
                yy = y_acc + d * math.cos(G)
                zz = z_acc + d * math.sin(G)
                raw.append((c * c * ds, surf.origin[0] + xle + 0.4 * c, yy, surf.origin[2] + zz))
        if not surf.is_fin:
            y_acc += (s1.y - s0.y) * math.cos(G)
            z_acc += (s1.y - s0.y) * math.sin(G)
    wsum = sum(r[0] for r in raw) * (2 if surf.symmetric else 1)
    for w, x, y, z in raw:
        m = total_mass * w / wsum
        pts.append((m, x, y, z))
        if surf.symmetric:
            pts.append((m, x, -y, z))
    return pts


def wing_structure_mass(span, area, cs):
    spar = cs["spar_linear_density_kg_m"] * span * (span / cs["spar_reference_span_m"])
    return cs["wing_areal_density_kg_m2"] * area + spar


def build_items(wing, htail, fin, cfg, pod_shift=0.0):
    """pod_shift slides the whole pod (nose, motor, ESC, avionics, battery
    tray) aft by this amount relative to the wing. It is the same as choosing
    where the wing sits on the fuselage, and it is how the CG is designed."""
    cs, cf = cfg.STRUCTURE, cfg.FUSELAGE
    items = []
    items.append(MassItem("Wing (foam + covering + carbon spar)", "structure",
                          _surface_points(wing, wing_structure_mass(wing.span, wing.area, cs))))
    items.append(MassItem("Horizontal tail", "structure",
                          _surface_points(htail, cs["tail_areal_density_kg_m2"] * htail.area)))
    items.append(MassItem("Vertical tail (fin)", "structure",
                          _surface_points(fin, cs["tail_areal_density_kg_m2"] * fin.area)))
    L, x0 = cf["pod_length_m"], cf["nose_x_m"] + pod_shift
    items.append(MassItem("Fuselage pod", "structure",
                          [(cs["pod_mass_kg"] / 5, x0 + L * (i + 0.5) / 5, 0.0, -0.02) for i in range(5)]))
    x_b0 = x0 + L - 0.05
    x_b1 = htail.origin[0] + htail.sections[0].chord
    lb = x_b1 - x_b0
    mb = cs["boom_linear_density_kg_m"] * lb
    items.append(MassItem("Tail boom (carbon tube)", "structure",
                          [(mb / 8, x_b0 + lb * (i + 0.5) / 8, 0.0, htail.origin[2]) for i in range(8)]))
    for name, mg, x, y, z in cfg.COMPONENTS:
        low = name.lower()
        grp = "propulsion" if any(k in low for k in ("motor", "prop", "esc")) else "avionics"
        items.append(MassItem(name, grp, [(mg / 1000.0, x + pod_shift, y, z)]))
    margin = cs["mass_margin_fraction"]
    for it in items:                         # margin scales everything -> CG unchanged
        it.points = [(m * (1 + margin), x, y, z) for (m, x, y, z) in it.points]
    return items, lb


def totals(items):
    P = np.array([p for it in items for p in it.points])
    m = P[:, 0].sum()
    cg = (P[:, 0, None] * P[:, 1:]).sum(0) / m
    d = P[:, 1:] - cg
    w = P[:, 0]
    Ixx = np.sum(w * (d[:, 1] ** 2 + d[:, 2] ** 2))
    Iyy = np.sum(w * (d[:, 0] ** 2 + d[:, 2] ** 2))
    Izz = np.sum(w * (d[:, 0] ** 2 + d[:, 1] ** 2))
    Ixz = np.sum(w * d[:, 0] * d[:, 2])     # same sign in body axes (x and z both flip)
    return {"mass": m, "cg": cg, "Ixx": Ixx, "Iyy": Iyy, "Izz": Izz, "Ixz": Ixz}


def battery_item(battery, xb):
    return MassItem(f"Battery ({battery['name']})", "energy",
                    [(battery["mass_g"] / 1000.0, xb, 0.0, -0.01)])


def place_battery(items, battery, x_target, slot, ballast_x):
    """Fine CG trim: slide the battery inside its tray so the CG lands on
    x_target.
      * CG too far AFT even with the battery fully forward -> clamp and add
        the smallest nose ballast that fixes it.
      * CG too far FORWARD even with the battery fully aft -> clamp and
        report it (status 'cg_forward'); the design loop then moves the pod
        instead, because tail ballast is dead weight at the worst place.
    Returns (items, x_battery, ballast_kg, status)."""
    base = totals(items)
    mb = battery["mass_g"] / 1000.0
    xb = (x_target * (base["mass"] + mb) - base["cg"][0] * base["mass"]) / mb
    ballast, status = 0.0, "ok"
    if xb < slot[0]:
        xb = slot[0]
        M = base["mass"] + mb
        mom = base["cg"][0] * base["mass"] + mb * xb
        ballast = max(0.0, (x_target * M - mom) / (ballast_x - x_target))
        status = "nose_ballast"
    elif xb > slot[1]:
        xb = slot[1]
        status = "cg_forward"
    new = list(items) + [battery_item(battery, xb)]
    if ballast > 1e-4:
        new.append(MassItem("Nose ballast", "ballast", [(ballast, ballast_x, 0.0, 0.0)]))
    return new, xb, ballast, status


def balance(wing, htail, fin, cfg, battery, x_target, pod_shift=None, step=0.005):
    """Design the CG.  1) slide the pod (wing position on the fuselage) so the
    CG is on target with the battery in the MIDDLE of its tray, rounded to
    5 mm (a buildable number);  2) trim exactly with the battery position.
    The CG moves linearly with the pod shift, so a secant step converges in
    two or three passes (the boom length changes a little with the shift)."""
    slot0 = cfg.BATTERY_SLOT_X
    mid0 = 0.5 * (slot0[0] + slot0[1])
    if pod_shift is None:
        s = 0.0
        for _ in range(4):
            items, _ = build_items(wing, htail, fin, cfg, s)
            items = items + [battery_item(battery, mid0 + s)]
            T = totals(items)
            m_pod = sum(it.mass for it in items
                        if it.group in ("propulsion", "avionics", "energy") or it.name == "Fuselage pod")
            s += (x_target - T["cg"][0]) * T["mass"] / m_pod
        pod_shift = round(s / step) * step
    items, lb = build_items(wing, htail, fin, cfg, pod_shift)
    slot = (slot0[0] + pod_shift, slot0[1] + pod_shift)
    items, xb, ballast, status = place_battery(items, battery, x_target, slot,
                                               cfg.BALLAST_X + pod_shift)
    return {"items": items, "boom_length": lb, "pod_shift": pod_shift, "x_battery": xb,
            "slot": slot, "ballast_kg": ballast, "status": status, **totals(items)}
