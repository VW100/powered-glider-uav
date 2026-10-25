"""Vortex Lattice Method (VLM) - the same family of method XFLR5 uses.

How it works (Katz & Plotkin, 'Low-Speed Aerodynamics', ch. 12):
  1. Each lifting surface is cut into panels (spanwise strips x chordwise).
  2. Every panel carries a horseshoe vortex: a bound segment on the panel's
     1/4-chord line plus two trailing legs running aft to 'infinity'.
  3. At each panel's 3/4-chord control point the flow must be tangent to the
     cambered surface:  (V_freestream + V_induced) . n = 0.  This gives one
     linear equation per panel -> solve A * Gamma = rhs.
  4. Lift / side force / moments: Kutta-Joukowski  F = rho * Gamma * (V x l).
  5. Induced drag: Trefftz plane (far wake), robust and standard.
  6. Viscous (profile) drag: each spanwise strip's local Cl and local Re are
     looked up in the 2-D airfoil polar -> Cd.  This is what XFLR5 does when
     you tick 'Viscous' in a polar definition.
Control surfaces are modelled by rotating panel normals aft of the hinge line.
Body rates p, q, r add the local velocity -Omega x r, which gives the damping
derivatives needed for the dynamic-stability analysis.

Axes: x aft, y right, z up (XFLR5 / geometry axes).  Body axes (x fwd, y right,
z down) are used only for reporting moments: L = -Mx, M = My, N = -Mz.
"""
import math
import numpy as np
from scipy.linalg import lu_factor, lu_solve
from . import airfoils as afm

RC = 1.0e-4          # vortex core radius [m] (removes the Biot-Savart singularity)


def _cosspace(n):
    return 0.5 * (1.0 - np.cos(np.linspace(0.0, math.pi, n + 1)))


def _rot_y(theta):
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


def _unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _rodrigues(v, axis, ang):
    """Rotate vectors v (N,3) about unit axes (N,3) by angles ang (N,)."""
    c, s = np.cos(ang)[:, None], np.sin(ang)[:, None]
    return v * c + np.cross(axis, v) * s + axis * np.sum(axis * v, axis=1)[:, None] * (1 - c)


def segment_velocity(P, A, B):
    """Velocity at points P (Np,3) induced by unit-strength straight vortex
    segments A->B (Ns,3).  Returns (Np, Ns, 3).  Biot-Savart with a core."""
    r0 = B - A
    r1 = P[:, None, :] - A[None, :, :]
    r2 = P[:, None, :] - B[None, :, :]
    cr = np.cross(r1, r2)
    cr2 = np.einsum("ijk,ijk->ij", cr, cr)
    n1 = np.sqrt(np.einsum("ijk,ijk->ij", r1, r1)) + 1e-12
    n2 = np.sqrt(np.einsum("ijk,ijk->ij", r2, r2)) + 1e-12
    l0sq = np.einsum("jk,jk->j", r0, r0)
    dot = np.einsum("jk,ijk->ij", r0, r1 / n1[..., None] - r2 / n2[..., None])
    coef = dot / (4.0 * math.pi * (cr2 + l0sq[None, :] * RC ** 2))
    return cr * coef[..., None]


# ---------------------------------------------------------------------------
def mesh_surface(surf, surf_id, n_chord=None):
    """Panel a Surface.  Returns dict of per-panel and per-strip arrays."""
    m = surf.nchord if n_chord is None else n_chord
    xi = _cosspace(m)
    # section leading edges in the surface's local frame (before tilt)
    pts, y_acc, z_acc = [], 0.0, 0.0
    for i, sec in enumerate(surf.sections):
        if i > 0:
            d = sec.y - surf.sections[i - 1].y
            G = math.radians(surf.dihedral_deg[i - 1])
            y_acc += d * math.cos(G)
            z_acc += d * math.sin(G)
        pts.append(np.array([sec.x_le, 0.0, sec.y]) if surf.is_fin
                   else np.array([sec.x_le, y_acc, z_acc]))
    R = _rot_y(math.radians(surf.incidence_deg))
    O = np.array(surf.origin, dtype=float)
    xhat = np.array([1.0, 0.0, 0.0])

    P = {k: [] for k in ("A", "B", "cp", "n", "strip", "ctrl", "sign", "xi")}
    S = {k: [] for k in ("center", "chord", "width", "span_axis", "lift_dir",
                         "te0", "te1", "airfoil", "eta", "kind", "surf", "y")}
    strip0 = 0
    sides = [1, -1] if surf.symmetric else [1]
    camb_cache = {}
    for side in sides:
        for k in range(len(surf.sections) - 1):
            s0, s1 = surf.sections[k], surf.sections[k + 1]
            P0, P1 = pts[k], pts[k + 1]
            n = surf.nspan[k]
            t = _cosspace(n)
            if surf.is_fin:
                up = np.array([0.0, -1.0, 0.0])
            else:
                G = math.radians(surf.dihedral_deg[k])
                up = np.array([0.0, -math.sin(G), math.cos(G)])
            grid = np.zeros((n + 1, m + 1, 3))
            etas = np.zeros(n + 1)
            for j, tt in enumerate(t):
                LEf = P0 + tt * (P1 - P0)
                c = s0.chord + tt * (s1.chord - s0.chord)
                th = math.radians(s0.twist_deg + tt * (s1.twist_deg - s0.twist_deg))
                foil = s0.airfoil
                if foil not in camb_cache:
                    camb_cache[foil] = afm.camber(foil, xi)
                zc = camb_cache[foil]
                chat = math.cos(th) * xhat - math.sin(th) * up
                up2 = math.sin(th) * xhat + math.cos(th) * up
                QC = LEf + 0.25 * c * xhat
                LE = QC - 0.25 * c * chat
                grid[j] = LE[None, :] + (xi * c)[:, None] * chat[None, :] + (zc * c)[:, None] * up2[None, :]
                etas[j] = (s0.y + tt * (s1.y - s0.y)) / surf.semispan
            if side == -1:                       # mirror, keep edges ordered along +y
                grid[..., 1] *= -1.0
                grid = grid[::-1]
                etas = etas[::-1]
            grid = np.einsum("ij,abj->abi", R, grid) + O
            for j in range(n):
                q0 = grid[j, 0] + 0.25 * (grid[j, -1] - grid[j, 0])
                q1 = grid[j + 1, 0] + 0.25 * (grid[j + 1, -1] - grid[j + 1, 0])
                w = np.linalg.norm(q1 - q0)
                sa = (q1 - q0) / w
                eta_mid = 0.5 * (etas[j] + etas[j + 1])
                ch = 0.5 * (np.linalg.norm(grid[j, -1] - grid[j, 0]) + np.linalg.norm(grid[j + 1, -1] - grid[j + 1, 0]))
                S["center"].append(0.5 * (q0 + q1)); S["chord"].append(ch); S["width"].append(w)
                S["span_axis"].append(sa); S["lift_dir"].append(_unit(np.cross(xhat, sa)))
                S["te0"].append(grid[j, -1]); S["te1"].append(grid[j + 1, -1])
                S["airfoil"].append(s0.airfoil); S["eta"].append(eta_mid)
                S["kind"].append(surf.kind); S["surf"].append(surf_id); S["y"].append(0.5 * (q0 + q1)[1])
                sid = strip0 + j
                for i in range(m):
                    LE0, LE1 = grid[j, i], grid[j + 1, i]
                    TE0, TE1 = grid[j, i + 1], grid[j + 1, i + 1]
                    P["A"].append(LE0 + 0.25 * (TE0 - LE0))
                    P["B"].append(LE1 + 0.25 * (TE1 - LE1))
                    P["cp"].append(0.5 * ((LE0 + 0.75 * (TE0 - LE0)) + (LE1 + 0.75 * (TE1 - LE1))))
                    nv = np.cross(TE1 - LE0, LE1 - TE0)
                    P["n"].append(nv / np.linalg.norm(nv))
                    P["strip"].append(sid)
                    xic = 0.5 * (xi[i] + xi[i + 1])
                    P["xi"].append(xic)
                    name, sign = "", 0.0
                    for ctl in surf.controls:
                        if ctl.eta0 <= eta_mid <= ctl.eta1 and xic > 1.0 - ctl.chord_frac:
                            name = ctl.name
                            if ctl.name == "aileron":
                                sign = -1.0 if side == 1 else 1.0   # +da: right TE up -> +roll
                            elif ctl.name == "elevator":
                                sign = 1.0                         # +de: TE down -> nose down
                            elif ctl.name == "rudder":
                                sign = -1.0                        # +dr: TE left -> nose left
                    P["ctrl"].append(name); P["sign"].append(sign)
            strip0 += n
    out = {k: np.array(v) for k, v in P.items()}
    out.update({"s_" + k: np.array(v) for k, v in S.items()})
    return out


class VLM:
    def __init__(self, surfaces, S_ref, c_ref, b_ref, rho, mu, polars,
                 cd_extra=0.0, profile_drag_factor=1.0):
        self.surfaces = surfaces
        self.S_ref, self.c_ref, self.b_ref = S_ref, c_ref, b_ref
        self.rho, self.mu = rho, mu
        self.polars = polars
        self.cd_extra = cd_extra
        self.pdf = profile_drag_factor
        meshes, offset = [], 0
        for sid, s in enumerate(surfaces):
            ms = mesh_surface(s, sid)
            ms["strip"] = ms["strip"] + offset
            offset += len(ms["s_chord"])
            meshes.append(ms)
        cat = lambda key: np.concatenate([ms[key] for ms in meshes])
        for key in ("A", "B", "cp", "n", "strip", "ctrl", "sign", "xi"):
            setattr(self, key, cat(key))
        for key in ("center", "chord", "width", "span_axis", "lift_dir", "te0", "te1",
                    "airfoil", "eta", "kind", "surf", "y"):
            setattr(self, "s_" + key, cat("s_" + key))
        self.N, self.Ns = len(self.A), len(self.s_chord)
        L = 50.0 * max(s.span for s in surfaces)
        xh = np.array([1.0, 0.0, 0.0])
        Af, Bf = self.A + L * xh, self.B + L * xh
        self.mid = 0.5 * (self.A + self.B)
        self.l = self.B - self.A
        hs = lambda P: (segment_velocity(P, Af, self.A) + segment_velocity(P, self.A, self.B)
                        + segment_velocity(P, self.B, Bf))
        self.W_cp = hs(self.cp)
        self.W_mid = hs(self.mid)
        self.lu0 = lu_factor(np.einsum("ijk,ik->ij", self.W_cp, self.n))
        self._trefftz_setup()

    # ---------------------------------------------------------------- Trefftz
    def _trefftz_setup(self):
        q0, q1 = self.s_te0[:, 1:], self.s_te1[:, 1:]          # (y, z) of wake edges
        M = 0.5 * (q0 + q1)
        t = q1 - q0
        self.t_width = np.linalg.norm(t, axis=1)
        t = t / self.t_width[:, None]
        nrm = np.stack([-t[:, 1], t[:, 0]], axis=1)              # x_hat x t in (y, z)

        def vel(Q, axis_sign):   # unit 2-D vortices at Q, axis +-x, evaluated at M
            r = M[:, None, :] - Q[None, :, :]
            r2 = np.sum(r ** 2, axis=-1) + RC ** 2
            vy = -axis_sign * r[..., 1] / r2
            vz = axis_sign * r[..., 0] / r2
            return np.stack([vy, vz], axis=-1) / (2 * math.pi)
        V = vel(q0, -1.0) + vel(q1, +1.0)                         # (Ns, Ns, 2)
        self.T = np.einsum("ijk,ik->ij", V, nrm)

    def induced_drag(self, G_strip):
        w = self.T @ G_strip
        return -0.5 * self.rho * np.sum(G_strip * w * self.t_width)

    # ------------------------------------------------------------------ solve
    def normals(self, defl):
        if not defl:
            return self.n
        ang = np.zeros(self.N)
        for name, deg in defl.items():
            if deg:
                msk = self.ctrl == name
                ang[msk] = self.sign[msk] * math.radians(deg)
        if not np.any(ang):
            return self.n
        axis = _unit(self.l)
        return _rodrigues(self.n, axis, ang)

    def solve(self, V, alpha_deg, beta_deg=0.0, p=0.0, q=0.0, r=0.0, defl=None,
              ref=(0.0, 0.0, 0.0), viscous=True):
        """p, q, r are BODY-axis rates [rad/s].  ref = moment reference point."""
        a, b = math.radians(alpha_deg), math.radians(beta_deg)
        Vinf = V * np.array([math.cos(a) * math.cos(b), -math.sin(b), math.sin(a) * math.cos(b)])
        Om = np.array([-p, q, -r])                     # body -> geometry axes
        ref = np.asarray(ref, dtype=float)
        n = self.normals(defl)
        Vcp = Vinf - np.cross(Om, self.cp - ref)
        rhs = -np.sum(Vcp * n, axis=1)
        if n is self.n:
            G = lu_solve(self.lu0, rhs)
        else:
            G = np.linalg.solve(np.einsum("ijk,ik->ij", self.W_cp, n), rhs)
        Vmid = Vinf - np.cross(Om, self.mid - ref) + np.einsum("ijk,j->ik", self.W_mid, G)
        F = self.rho * G[:, None] * np.cross(Vmid, self.l)
        Fpos = self.mid

        Gs = np.bincount(self.strip, weights=G, minlength=self.Ns)
        Vs = Vinf - np.cross(Om, self.s_center - ref)
        Vsm = np.linalg.norm(Vs, axis=1)
        cl = 2.0 * Gs / (Vsm * self.s_chord)
        Re = self.rho * Vsm * self.s_chord / self.mu
        cd = np.zeros(self.Ns)
        clmax = np.full(self.Ns, np.nan)
        for i in range(self.Ns):
            pol = self.polars[self.s_airfoil[i]]
            c_eff = cl[i] if self.s_kind[i] == "wing" else abs(cl[i])
            if viscous:
                cd[i] = pol.cd(c_eff, Re[i]) * (self.pdf if self.s_kind[i] == "wing" else 1.0)
            if self.s_kind[i] == "wing":
                clmax[i] = pol.clmax(Re[i])
        Dv = 0.5 * self.rho * Vsm ** 2 * self.s_chord * self.s_width * cd
        Fv = Dv[:, None] * (Vs / Vsm[:, None])
        qinf = 0.5 * self.rho * V ** 2
        dhat = Vinf / V
        Fx = qinf * self.S_ref * self.cd_extra * dhat

        Ftot = F.sum(0) + Fv.sum(0) + Fx
        Mg = (np.cross(Fpos - ref, F).sum(0) + np.cross(self.s_center - ref, Fv).sum(0))
        Lb, Mb, Nb = -Mg[0], Mg[1], -Mg[2]
        Ls = Lb * math.cos(a) + Nb * math.sin(a)
        Ns_ = -Lb * math.sin(a) + Nb * math.cos(a)
        lhat = _unit(np.cross(dhat, np.array([0.0, 1.0, 0.0])))
        Di = self.induced_drag(Gs)
        qS = qinf * self.S_ref
        res = {
            "V": V, "alpha": alpha_deg, "beta": beta_deg,
            "CL": float(np.dot(Ftot, lhat) / qS),
            "CDi": float(Di / qS),
            "CDv": float(np.sum(Dv) / qS),
            "CDextra": float(self.cd_extra),
            "CDi_nearfield": float(np.dot(F.sum(0), dhat) / qS),
            "CY": float(Ftot[1] / qS),
            "Cl": float(Ls / (qS * self.b_ref)),
            "Cm": float(Mb / (qS * self.c_ref)),
            "Cn": float(Ns_ / (qS * self.b_ref)),
            "strip_cl": cl, "strip_cd": cd, "strip_Re": Re, "strip_clmax": clmax,
            "Gamma_strip": Gs,
        }
        res["CD"] = res["CDi"] + res["CDv"] + res["CDextra"]
        res["L_over_D"] = res["CL"] / res["CD"] if abs(res["CD"]) > 1e-12 else float("nan")
        wing = self.s_kind == "wing"
        res["stall_ratio"] = float(np.nanmax(cl[wing] / clmax[wing]))
        return res
