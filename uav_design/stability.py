"""Static and dynamic stability (evaluation focus: stability and altitude hold).

Static:   Cm_alpha < 0, neutral point aft of the CG (static margin),
          Cn_beta > 0 (weathercock), Cl_beta < 0 (dihedral effect).
Dynamic:  stability derivatives from the VLM by finite differences, then the
          classical small-perturbation state-space models (Nelson, 'Flight
          Stability and Automatic Control', ch. 4-5) -> eigenvalues ->
          phugoid, short period, roll, spiral, Dutch roll.
          XFLR5 does the same thing in its 'Stability analysis' (Type 7) polar.
"""
import math
import numpy as np


def derivatives(ac, alpha0, V, x_cg, z_cg=0.0):
    base = ac.trim(alpha0, V, x_cg, z_cg)
    de0 = base["de"]
    a0 = math.radians(alpha0)
    b, c = ac.b, ac.c

    def run(alpha=alpha0, beta=0.0, ps=0.0, q=0.0, rs=0.0, dde=0.0, da=0.0, dr=0.0):
        p_b = ps * math.cos(a0) - rs * math.sin(a0)       # stability -> body rates
        r_b = ps * math.sin(a0) + rs * math.cos(a0)
        return ac.aero(alpha, V, x_cg, z_cg, de=de0 + dde, da=da, dr=dr, beta=beta,
                       p=p_b, q=q, r=r_b)

    def d(fp, fm, h, keys):
        return {k: (fp[k] - fm[k]) / (2 * h) for k in keys}

    lon = ("CL", "CD", "Cm")
    lat = ("CY", "Cl", "Cn")
    out = {"alpha0_deg": alpha0, "V": V, "de_trim_deg": de0,
           "CL0": base["CL"], "CD0": base["CD"]}
    h = math.radians(0.5)
    for k, v in d(run(alpha=alpha0 + 0.5), run(alpha=alpha0 - 0.5), h, lon).items():
        out[k + "a"] = v
    h = math.radians(1.0)
    for k, v in d(run(beta=1.0), run(beta=-1.0), h, lat).items():
        out[k + "b"] = v
    hat = 0.01
    ps = hat * 2 * V / b
    for k, v in d(run(ps=ps), run(ps=-ps), hat, lat).items():
        out[k + "p"] = v
    qq = hat * 2 * V / c
    for k, v in d(run(q=qq), run(q=-qq), hat, lon).items():
        out[k + "q"] = v
    for k, v in d(run(rs=ps), run(rs=-ps), hat, lat).items():
        out[k + "r"] = v
    h = math.radians(2.0)
    for k, v in d(run(dde=2.0), run(dde=-2.0), h, lon).items():
        out[k + "de"] = v
    for k, v in d(run(da=2.0), run(da=-2.0), h, lat).items():
        out[k + "da"] = v
    for k, v in d(run(dr=2.0), run(dr=-2.0), h, lat).items():
        out[k + "dr"] = v
    # alpha-dot terms (tail sees the downwash change late) - textbook estimate
    eta = ac.cfg.STABILITY["tail_efficiency"]
    ARh = ac.htail.aspect_ratio
    CLa_t = 2 * math.pi * ARh / (2 + math.sqrt(ARh ** 2 + 4))
    deda = 2 * out["CLa"] / (math.pi * ac.wing.aspect_ratio)
    lt = ac.htail.x_ac - x_cg
    out["deps_dalpha"] = deda
    out["CLadot"] = 2 * eta * ac.VH * CLa_t * deda
    out["Cmadot"] = -2 * eta * ac.VH * (lt / c) * CLa_t * deda
    return out


def _modes(eigs):
    res = []
    for lam in eigs:
        wn = abs(lam)
        zeta = -lam.real / wn if wn > 0 else 0.0
        info = {"eig": lam, "real": lam.real, "imag": lam.imag, "wn": wn, "zeta": zeta}
        if abs(lam.imag) > 1e-9:
            info["period_s"] = 2 * math.pi / abs(lam.imag)
        if lam.real < 0:
            info["t_half_s"] = math.log(2) / -lam.real
        elif lam.real > 0:
            info["t_double_s"] = math.log(2) / lam.real
        res.append(info)
    return res


def longitudinal(dv, m, Iyy, V, rho, S, c, g=9.81):
    Q = 0.5 * rho * V ** 2
    u0 = V
    CL0, CD0 = dv["CL0"], dv["CD0"]
    Xu = -(2 * CD0) * Q * S / (m * u0)
    Xw = -(dv["CDa"] - CL0) * Q * S / (m * u0)
    Zu = -(2 * CL0) * Q * S / (m * u0)
    Zw = -(dv["CLa"] + CD0) * Q * S / (m * u0)
    Mw = dv["Cma"] * Q * S * c / (u0 * Iyy)
    Mwd = dv["Cmadot"] * (c / (2 * u0)) * Q * S * c / (u0 * Iyy)
    Mq = dv["Cmq"] * (c / (2 * u0)) * Q * S * c / Iyy
    A = np.array([[Xu, Xw, 0.0, -g],
                  [Zu, Zw, u0, 0.0],
                  [Mwd * Zu, Mw + Mwd * Zw, Mq + Mwd * u0, 0.0],
                  [0.0, 0.0, 1.0, 0.0]])
    eigs = np.linalg.eigvals(A)
    modes = _modes(eigs)
    cplx = sorted([m_ for m_ in modes if m_["imag"] > 1e-9], key=lambda m_: m_["wn"])
    real = sorted([m_ for m_ in modes if abs(m_["imag"]) <= 1e-9], key=lambda m_: abs(m_["real"]))
    named = {}
    if len(cplx) == 2:
        named = {"phugoid": cplx[0], "short_period": cplx[1]}
    elif len(cplx) == 1:
        named = {"phugoid": cplx[0], "short_period_real_roots": real}
    else:
        named = {"real_roots": real}
    # Lanchester assumes constant angle of attack. When pitch damping is large
    # compared with pitch stiffness (long tail, low speed, small static
    # margin), pitching through the phugoid needs w = -(Mq/Mw) q, which feeds
    # the Z equation:  0 = Zu u + (u0 - Zw Mq/Mw) q   ->   slower phugoid.
    wn_l = math.sqrt(2) * g / u0
    coupling = 1.0 - Zw * Mq / (u0 * Mw)
    approx = {"phugoid_wn_lanchester": wn_l,
              "phugoid_period_lanchester": 2 * math.pi / wn_l,
              "phugoid_zeta_lanchester": 1 / (math.sqrt(2) * (CL0 / CD0)),
              "pitch_coupling_factor": coupling,
              "phugoid_wn_improved": math.sqrt(-g * Zu / u0 / coupling),
              "phugoid_period_improved": 2 * math.pi / math.sqrt(-g * Zu / u0 / coupling)}
    return {"A": A, "eigs": eigs, "modes": named, "approx": approx,
            "dimensional": {"Xu": Xu, "Xw": Xw, "Zu": Zu, "Zw": Zw, "Mw": Mw, "Mwdot": Mwd, "Mq": Mq}}


def lateral(dv, m, Ixx, Izz, V, rho, S, b, g=9.81):
    Q = 0.5 * rho * V ** 2
    u0 = V
    Yv = dv["CYb"] * Q * S / (m * u0)
    Yp = dv["CYp"] * Q * S * b / (2 * m * u0)
    Yr = dv["CYr"] * Q * S * b / (2 * m * u0)
    Lv = dv["Clb"] * Q * S * b / (Ixx * u0)
    Lp = dv["Clp"] * Q * S * b ** 2 / (2 * Ixx * u0)
    Lr = dv["Clr"] * Q * S * b ** 2 / (2 * Ixx * u0)
    Nv = dv["Cnb"] * Q * S * b / (Izz * u0)
    Np = dv["Cnp"] * Q * S * b ** 2 / (2 * Izz * u0)
    Nr = dv["Cnr"] * Q * S * b ** 2 / (2 * Izz * u0)
    A = np.array([[Yv, Yp, -(u0 - Yr), g],
                  [Lv, Lp, Lr, 0.0],
                  [Nv, Np, Nr, 0.0],
                  [0.0, 1.0, 0.0, 0.0]])
    eigs = np.linalg.eigvals(A)
    modes = _modes(eigs)
    cplx = [m_ for m_ in modes if m_["imag"] > 1e-9]
    real = sorted([m_ for m_ in modes if abs(m_["imag"]) <= 1e-9], key=lambda m_: m_["real"])
    named = {}
    if cplx:
        named["dutch_roll"] = cplx[0]
    if real:
        named["roll"] = real[0]                                    # most negative
        named["spiral"] = min(real, key=lambda m_: abs(m_["real"]))
    return {"A": A, "eigs": eigs, "modes": named,
            "dimensional": {"Yv": Yv, "Lv": Lv, "Lp": Lp, "Lr": Lr, "Nv": Nv, "Np": Np, "Nr": Nr}}


def static_checks(dv, x_np, x_cg, c, ac, CL_op):
    G = ac.cfg.WING["dihedral_deg"]
    lv = ac.fin.x_ac - x_cg
    B = lv * G / (ac.b * CL_op)        # Blaine Rhodes spiral parameter (RC glider rule of thumb)
    return {
        "static_margin": (x_np - x_cg) / c,
        "Cma_negative": dv["Cma"] < 0,
        "Cnb_positive": dv["Cnb"] > 0,
        "Clb_negative": dv["Clb"] < 0,
        "spiral_condition_ClbCnr_minus_CnbClr": dv["Clb"] * dv["Cnr"] - dv["Cnb"] * dv["Clr"],
        "blaine_rhodes_B": B,
        "elevator_power_Cmde": dv["Cmde"],
        "aileron_power_Clda": dv["Clda"],
        "rudder_power_Cndr": dv["Cndr"],
        "adverse_yaw_Cnda": dv["Cnda"],
    }
