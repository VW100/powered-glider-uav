"""validate_vlm.py - checks the project's own VLM before trusting it.

1. Flat rectangular wing, AR = 8: lift-curve slope vs. the Helmbold/DATCOM
   formula  CL_a = 2 pi AR / (2 + sqrt(AR^2 + 4)),  and the span-efficiency
   factor e from Trefftz-plane induced drag (rectangular wing: e ~ 0.9-1.0).
2. Elliptic flat wing: e must be close to 1 (lifting-line theory).
3. A cambered wing + tail compared with AeroSandbox's independent VLM.

Run:  python validate_vlm.py
"""
import math
import numpy as np
import aerosandbox as asb

from uav_design.geometry import Surface, Section
from uav_design.vlm import VLM
from uav_design.airfoils import PolarTable

RHO, MU = 1.09, 1.86e-5


def flat(key="naca0009"):
    return key


def run():
    pol = {"naca0009": PolarTable("naca0009", [3e4, 1e5, 3e5, 1e6])}
    print("=" * 70)
    # ---------------------------------------------------------------- test 1
    AR, c = 8.0, 0.25
    b = AR * c
    wing = Surface("rect", "wing", [Section(0, c, 0, 0, "naca0009"), Section(b / 2, c, 0, 0, "naca0009")],
                   nspan=[24], nchord=8)
    v = VLM([wing], b * c, c, b, RHO, MU, pol)
    r0, r1 = v.solve(10, 0.0, viscous=False), v.solve(10, 4.0, viscous=False)
    cla = (r1["CL"] - r0["CL"]) / math.radians(4)
    ref = 2 * math.pi * AR / (2 + math.sqrt(AR ** 2 + 4))
    e = r1["CL"] ** 2 / (math.pi * AR * r1["CDi"])
    xs = [asb.WingXSec(xyz_le=[0, 0, 0], chord=c, airfoil=asb.Airfoil("naca0009")),
          asb.WingXSec(xyz_le=[0, b / 2, 0], chord=c, airfoil=asb.Airfoil("naca0009"))]
    a = asb.VortexLatticeMethod(asb.Airplane(wings=[asb.Wing(symmetric=True, xsecs=xs)], xyz_ref=[0, 0, 0]),
                                asb.OperatingPoint(velocity=10, alpha=4), spanwise_resolution=24,
                                chordwise_resolution=8).run()
    cla_asb = float(np.squeeze(a["CL"])) / math.radians(4)
    print(f"Test 1  rectangular AR=8 : CL_alpha = {cla:.3f}/rad, AeroSandbox VLM {cla_asb:.3f}/rad "
          f"(diff {100*(cla-cla_asb)/cla_asb:+.2f} %); e = {e:.3f}")
    print(f"        (Helmbold elliptic-load formula gives {ref:.3f}; a rectangular wing is lower)")
    ok1 = abs(cla - cla_asb) / cla_asb < 0.02 and 0.90 < e < 1.02
    # ---------------------------------------------------------------- test 2
    n = 12
    ys = np.linspace(0, 1, n + 1) ** 0.6 * 1.0
    cr = 0.3
    secs = [Section(float(y), max(cr * math.sqrt(1 - min(y, 0.999) ** 2), 0.02), 0.0, 0, "naca0009") for y in ys]
    for s in secs:
        s.x_le = 0.25 * (cr - s.chord)
    ell = Surface("ellip", "wing", secs, nspan=[2] * n, nchord=6)
    v2 = VLM([ell], ell.area, ell.mac, ell.span, RHO, MU, pol)
    r = v2.solve(10, 5.0, viscous=False)
    e2 = r["CL"] ** 2 / (math.pi * ell.aspect_ratio * r["CDi"])
    print(f"Test 2  elliptic AR={ell.aspect_ratio:.1f}   : e = {e2:.3f}  (theory 1.00, +-5 % discretisation)")
    ok2 = 0.95 < e2 < 1.05
    # ---------------------------------------------------------------- test 3
    pol3 = {"sd7037": PolarTable("sd7037", [3e4, 1e5, 3e5]), "naca0009": pol["naca0009"]}
    w = Surface("w", "wing", [Section(0, 0.2, 0, 0, "sd7037"), Section(0.5, 0.2, 0, 0, "sd7037"),
                              Section(1.0, 0.12, 0.02, -2, "sd7037")],
                dihedral_deg=[4, 4], nspan=[8, 12], nchord=8)
    h = Surface("h", "htail", [Section(0, 0.1, 0, 0, "naca0009"), Section(0.22, 0.07, 0.0075, 0, "naca0009")],
                origin=(0.78, 0, -0.035), incidence_deg=-2.0, nspan=[8], nchord=6)
    v3 = VLM([w, h], w.area, w.mac, w.span, RHO, MU, pol3)
    xref = (0.09, 0, 0)
    mine = v3.solve(9, 3.0, ref=xref, viscous=False)

    xsw = []
    y = z = 0.0
    for i, (yy, c, xle, tw) in enumerate([(0, 0.2, 0, 0), (0.5, 0.2, 0, 0), (1.0, 0.12, 0.02, -2)]):
        if i:
            d = yy - [0, 0.5, 1.0][i - 1]
            y += d * math.cos(math.radians(4)); z += d * math.sin(math.radians(4))
        xsw.append(asb.WingXSec(xyz_le=[xle, y, z], chord=c, twist=tw, airfoil=asb.Airfoil("sd7037")))
    # horizontal tail: apply -2 deg incidence as section twist about LE (small-angle equivalent)
    xsh = [asb.WingXSec(xyz_le=[0.78, 0, -0.035], chord=0.1, twist=-2, airfoil=asb.Airfoil("naca0009")),
           asb.WingXSec(xyz_le=[0.78 + 0.0075, 0.22, -0.035 + 0.0075 * math.sin(math.radians(2))],
                        chord=0.07, twist=-2, airfoil=asb.Airfoil("naca0009"))]
    plane = asb.Airplane(wings=[asb.Wing(symmetric=True, xsecs=xsw), asb.Wing(symmetric=True, xsecs=xsh)],
                         xyz_ref=list(xref))
    atm = asb.Atmosphere(altitude=540)
    op = asb.OperatingPoint(atmosphere=atm, velocity=9, alpha=3.0)
    aero = asb.VortexLatticeMethod(plane, op, spanwise_resolution=12, chordwise_resolution=8).run()
    print(f"Test 3  wing+tail vs AeroSandbox VLM (alpha=3 deg, inviscid):")
    for k_m, k_a in (("CL", "CL"), ("CDi", "CD"), ("Cm", "Cm")):
        print(f"        {k_m:4s} mine {mine[k_m]: .4f}   AeroSandbox {float(np.squeeze(aero[k_a])): .4f}")
    ok3 = abs(mine["CL"] - float(np.squeeze(aero["CL"]))) < 0.05
    # ---------------------------------------------------------------- test 4
    # rate derivatives (needed for the dynamic-stability modes):
    # roll damping Cl_p and pitch damping Cm_q, same wing + tail, alpha = 0
    V = 9.0
    b3, c3 = w.span, w.mac
    hat = 0.02
    p_ = hat * 2 * V / b3
    q_ = hat * 2 * V / c3

    def asb_run(p=0.0, q=0.0):
        o = asb.OperatingPoint(atmosphere=atm, velocity=V, alpha=0.0, p=p, q=q)
        return asb.VortexLatticeMethod(plane, o, spanwise_resolution=12, chordwise_resolution=8).run()
    a_p, a_m = asb_run(p=p_), asb_run(p=-p_)
    a_qp, a_qm = asb_run(q=q_), asb_run(q=-q_)
    # AeroSandbox normalises with its own reference (wing 1); rescale to ours
    S_a, b_a, c_a = plane.s_ref, plane.b_ref, plane.c_ref
    f_l = S_a * b_a / (w.area * b3)
    f_m = S_a * c_a / (w.area * c3)
    clp_asb = (float(np.squeeze(a_p["Cl"])) - float(np.squeeze(a_m["Cl"]))) / (2 * hat * b3 / b_a) * f_l
    cmq_asb = (float(np.squeeze(a_qp["Cm"])) - float(np.squeeze(a_qm["Cm"]))) / (2 * hat * c3 / c_a) * f_m
    m_p, m_m = v3.solve(V, 0.0, p=p_, ref=xref, viscous=False), v3.solve(V, 0.0, p=-p_, ref=xref, viscous=False)
    m_qp, m_qm = v3.solve(V, 0.0, q=q_, ref=xref, viscous=False), v3.solve(V, 0.0, q=-q_, ref=xref, viscous=False)
    clp = (m_p["Cl"] - m_m["Cl"]) / (2 * hat)
    cmq = (m_qp["Cm"] - m_qm["Cm"]) / (2 * hat)
    print(f"Test 4  rate derivatives vs AeroSandbox VLM:")
    print(f"        Cl_p mine {clp: .4f}   AeroSandbox {clp_asb: .4f}")
    print(f"        Cm_q mine {cmq: .4f}   AeroSandbox {cmq_asb: .4f}")
    ok4 = abs(clp - clp_asb) / abs(clp_asb) < 0.10 and abs(cmq - cmq_asb) / abs(cmq_asb) < 0.10
    print("=" * 70)
    ok = ok1 and ok2 and ok3 and ok4
    print("RESULT:", "PASS" if ok else "CHECK OUTPUT")
    return ok


if __name__ == "__main__":
    run()
