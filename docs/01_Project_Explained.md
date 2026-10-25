# 01. The project, explained end to end

EC4.402 Introduction to UAV Design, Project 18: **Powered Glider UAV**.

This document explains what the project asks, the physics behind each demand,
how the course lectures map onto it, and how the design in this repository
answers it. Numbers quoted here come from the current `uav_design/config.py`.
The authority for the numbers is always `results/Design_Report.md`, which is
regenerated every time you run `python run_design.py`.

---

## 1. What the requirement sheet really asks

| Line in the sheet | What it means in engineering terms |
|---|---|
| "Small RC powered glider with long high-aspect-ratio wings" | Span is large compared with chord. AR = b^2/S of 10 or more. A motor gets it up; it should fly efficiently once there. |
| "Efficient, stable, low-speed flight" | **Efficient**: little power to stay up, i.e. high CL^1.5/CD (endurance) and high CL/CD (glide). **Stable**: returns to trim by itself in pitch, roll and yaw. **Low speed**: low stall speed, so low wing loading W/S and a high-lift airfoil. |
| "XFLR5 must drive wing, airfoil, AR, CG and operating condition" | Every one of those five choices must be justified with an XFLR5 analysis, not guessed. This repo gives you the numbers to type into XFLR5 and a Python twin to cross-check against. |
| High-aspect-ratio design | Wing geometry with AR justified by a trade study. |
| Airfoil selection with justification | Compare candidates at the real Reynolds number and show why the winner wins. |
| Wing geometry and AR | Span, chords, taper, dihedral, twist, incidence. |
| CG estimate | A mass table with positions, and the CG placed relative to the neutral point. |
| Propulsion sizing | Motor, prop, ESC and battery sized from thrust and energy needs. |
| XFLR5 analysis of lift, drag, L/D and pitching moment | CL-alpha, drag polar, L/D, Cm-alpha (stability) from XFLR5. |
| Low-speed operating point | A chosen speed and angle of attack, with the reason. |
| Fabricated glider + propulsion + flight controller | Build it, install motor and an autopilot (ArduPlane in this guide). |
| Compare XFLR5 with flight results | Measure sink rate, speed, power in flight and compare with predictions. |
| Demonstration: take-off, low-speed flight, altitude hold for a set time, turns left and right, efficient flight, landing | The flight test card in `05_Flight_Test_Plan.md`. |

The evaluation list (aerodynamic design, high-AR configuration, XFLR5 analysis,
low-speed performance, stability and altitude hold, manoeuvrability, take-off and
landing, analysis-vs-experiment agreement, fabrication quality) is answered
point by point in section 7 below.

---

## 2. The physics you need, in one place

### 2.1 Level flight (Lecture 12/13)

Lift equals weight and thrust equals drag:

    L = W = CL * (1/2) rho V^2 S        ->   V = sqrt( 2 W / (rho S CL) )
    T = D = CD * (1/2) rho V^2 S

The slowest possible speed is the stall speed, at CLmax:

    V_stall = sqrt( 2 (W/S) / (rho CLmax) )

So **low speed needs low wing loading W/S and high CLmax**. This design has
W/S = 20.4 N/m^2 (20.8 g/dm^2), lighter than every aircraft in the market survey.

### 2.2 Power, endurance and glide

The power needed to hold altitude is drag times speed. Substituting V from the lift equation:

    P = D V = W V (CD/CL) = sqrt( 2 W^3 / (rho S) ) * CD / CL^1.5

So **minimum power (maximum endurance) happens at maximum CL^1.5/CD**.
Motor off, the aircraft sinks at P/W, so minimum power is also minimum sink.
The best glide angle (and the best range with power) happens at **maximum CL/CD**.

### 2.3 Why high aspect ratio

The drag polar of the lectures:

    CD = CD0 + CL^2 / (pi AR e)

The second term is induced drag, the price of making lift with a finite wing.
At low speed CL is high, so induced drag dominates and AR pays off directly.
It is not free: at fixed area a longer span means a smaller chord. A smaller
chord means a lower Reynolds number and more profile drag. A longer span also
means a heavier spar, because bending moment grows with span. The AR trade study
(report section 5) shows this balance. The 2 m transport limit ends it at AR 11.1.

### 2.4 Reynolds number and why the airfoil choice is delicate

    Re = rho V c / mu

At 7 m/s and a 0.18 m chord, Re is about 75 000. At the tip it is about 50 000.
This is the **low-Reynolds regime**. The boundary layer stays laminar for a long
way, separates, and reattaches as a *laminar separation bubble*. The bubble costs
drag, and the cost changes a lot with Cl and Re. Airfoils designed for this
regime (SD7037, AG35, MH32, E387) behave very differently from NACA sections. The
right comparison is the drag **over the Cl range the wing actually flies at**,
not a single best point. Section 4 of the report shows a real trap: E387 has the
highest *peak* endurance factor, but its peak is a narrow dip just below stall.
Over the usable band it ranks last.

### 2.5 Static stability: neutral point, CG and static margin (Lecture 14)

The **neutral point** (NP) is the point about which the pitching moment does not
change with angle of attack. If the CG is ahead of the NP, a nose-up gust creates
a nose-down moment and the aircraft returns to trim. That is static stability:

    Cm_alpha < 0      <=>      x_CG < x_NP
    static margin  SM = (x_NP - x_CG) / MAC          (design: 10 %)

The NP is found from the VLM (or XFLR5) as

    x_NP = x_ref - (dCm/dalpha) / (dCL/dalpha) * MAC

The tail makes this possible. The tail volume ratio V_H = S_h l_t / (S MAC) sets
how far aft the NP sits. This design uses V_H = 0.50, a sailplane value from Lecture 14.

**Trim** means Cm = 0 at the operating point. Stability gives the *slope*;
trim needs the *offset*. That offset comes from the tail incidence (decalage).
Here the tail incidence is solved so the elevator is neutral at the operating
point, which means no trim drag from a deflected elevator.

### 2.6 Dynamic stability: the five modes

Small disturbances about trim follow linear equations: the state-space models
of Nelson, chapters 4 and 5. The `stability.py` module builds them from
stability derivatives, which the VLM computes by finite differences.

| Mode | What you see | This design |
|---|---|---|
| Phugoid | slow speed/height exchange, about 7 s period | damped, zeta about 0.17. Altitude hold (TECS) damps it further. |
| Short period | fast pitch response | overdamped (two real roots): crisp, no pitch bobbing |
| Roll subsidence | roll rate settles after an aileron input | very fast |
| Dutch roll | yaw-roll wobble | damped, zeta about 0.35 |
| Spiral | slow tightening (or opening) of a turn | slightly divergent: doubles in about 13 s. Easy to fly; FBWA holds bank angle. |

The spiral is where **dihedral** comes in. A stable spiral needs
Cl_beta * Cn_r > Cn_beta * Cl_r. At low speed CL is high and Cl_r (about CL/4)
is large, so slow aircraft want to spiral. The dihedral trade in the report
shows 4 deg per side gives a doubling time of about 3 s, too quick to be
pleasant. 8 deg gives about 13 s, with almost no loss of Dutch-roll damping.
That is why the design uses 8 deg.

### 2.7 Propulsion (Lecture 2)

    Static thrust      T = 0.1606 n^2 D^3.5 sqrt(p)          (n in rev/s, D and p in m)
    Thrust in flight   T = Ct rho n^2 D^4,   Ct = k1 - k2 J,  J = V / (n D)
    Ideal static power P = sqrt( 2 T^3 / (pi rho D^2) )
    Battery power      P_batt = T V / (eta_prop eta_motor eta_ESC) + P_avionics

Sizing cases: a hand launch needs static thrust of at least 0.55 x weight. The
climb needs T = D + W * (climb rate)/V. Cruise needs T = D. The prop/KV
combination that meets all three with the least peak power wins. The battery is
the lightest pack that flies the whole demonstration with 25 % reserve and gives
15 minutes of level flight.

---

## 3. How the lectures map onto the work

| Lecture topic | Where it appears in this project |
|---|---|
| Design process, CONOPS, requirements (Lecture 1) | The design wheel in `design.py`; requirements made measurable in `config.py` MISSION; compliance table in the report |
| Market survey and initial sizing (Lecture 2) | `config.py` MARKET_SURVEY; wing loading comparison in report section 3 |
| Propulsion: thrust, power, efficiencies, energy budget (Lecture 2) | `propulsion.py`, `performance.mission_profile`; report section 9 |
| Component identification and weight build-up | `config.py` COMPONENTS, `weights.py`; report section 7 |
| Level flight, drag polar, endurance and range (Lecture 12/13) | `aircraft.level_polar`, `performance.py`; report sections 7 and 8 |
| Tail sizing, control surfaces, stability (Lecture 14) | `geometry.size_tails`, `stability.py`; report sections 6 and 7 |

---

## 4. The design wheel as implemented

`run_design.py` runs these steps. Each one has a reason.

1. **Atmosphere.** Hyderabad is about 540 m above sea level and hot. At 30 C the
   air density is 1.09 kg/m^3, 11 % below sea level. Every speed is about 6 %
   higher than a sea-level calculation would say.
2. **First estimate.** The mass comes from the component list plus a structure
   model, about 790 g. The stall speed comes from an assumed CLmax of 1.1. That
   gives the design speed, hence the Reynolds numbers for the airfoil study.
3. **Airfoil trade, driven by XFLR5.** `run_design.py` runs XFLR5's own XFoil
   batch through its command-line script mode: nine foils, 29 Reynolds numbers
   each. Eight candidates are then compared at Re 74k and 49k with a weighted
   decision matrix. Winner: SD7037. NeuralFoil, used as a cross-check, picks the
   same winner; its SD7037 drag differs from XFLR5's by under 1 %.
4. **Design loop**, repeated until nothing changes (3 to 4 passes):
   * build the geometry; size the tails from the volume ratios;
   * find the neutral point with the VLM;
   * put the CG at NP - 10 % MAC. First the whole pod slides relative to the wing
     (that is choosing where the wing sits on the fuselage). Then the battery
     fine-tunes the position. No ballast is needed;
   * compute the trimmed level-flight polar (XFLR5's Type 2 polar);
   * find the stall speed, then the minimum-power and best-L/D speeds;
   * choose the operating point: the slowest speed with a 25 % stall margin;
   * set the wing incidence so the fuselage flies level at that point;
   * set the tail incidence so the elevator is neutral there;
   * size the propulsion, compute the mission energy, choose the battery. The
     battery mass changes the weight, so go round again.
5. **Final analysis.** Polars, three-CG Cm curves, spanwise stall pattern,
   stability derivatives and modes, propulsion curves, turns, roll rate,
   endurance and range.
6. **Trade studies.** Aspect ratio at constant area; dihedral against the
   spiral and Dutch-roll modes.
7. **Outputs.** Plots, the XFLR5 input sheet and XML, prediction CSVs, the
   report, and a JSON summary.

---

## 5. The design in numbers

| Item | Value |
|---|---|
| Airfoil | SD7037 wing, NACA 0009 tail |
| Span / area / AR | 2.00 m / 0.360 m^2 / 11.1 |
| Planform | 200 mm constant chord to 500 mm, tapering to 120 mm at the tip; quarter-chord line straight |
| Dihedral, washout | 8 deg per side, -2 deg at the tip |
| Incidences | wing 5.50 deg, tail 4.25 deg relative to the boom (decalage 1.25 deg) |
| Tails | tailplane 450 x 115/80 mm; fin 210 mm high, 170/100 mm chords; 0.75 m tail arm |
| Mass | 750 g including an 8 % margin |
| CG | 89.6 mm behind the root leading edge (NP at 108.0 mm, static margin 10 %) |
| Stall / operating / best-L/D speed | 5.6 / 7.0 / 7.1 m/s |
| Best L/D, minimum sink | 17.8, 0.37 m/s |
| Propulsion | 9x6 folding prop, 900 KV 2212-class motor, 20 A ESC, 3S 1000 mAh |
| Power to hold altitude at 7 m/s | 2.9 W aerodynamic, about 10.4 W from the battery |
| Endurance | about 50 minutes level (the demonstration needs 1.5 Wh of 8.9 Wh usable) |

---

## 6. Deliverables: where each one is

| Deliverable | File |
|---|---|
| High-AR design | report sections 1 and 5, `results/plots/layout.png`, `ar_trade.png` |
| Airfoil selection with justification | report section 4, `airfoil_polars.png`, `airfoil_scores.png`, `selected_airfoil.png`; repeat in XFLR5 (`03_XFLR5_Guide.md`, step 1) |
| Wing geometry and AR | report section 5, `xflr5/XFLR5_inputs.md` |
| CG estimate | report section 7 (mass table, CG design), `mass_breakdown.png` |
| Propulsion sizing | report section 9, `propulsion.png`, `mission.png` |
| XFLR5 lift, drag, L/D, Cm | `03_XFLR5_Guide.md` steps 4 to 7; Python twin in `level_polar.png` |
| Low-speed operating point | report section 8, `power_speed.png` |
| Fabrication + propulsion + FC | `04_Fabrication_and_FC.md` |
| XFLR5 vs flight comparison | `05_Flight_Test_Plan.md`, `flight_test/analyze_flight_log.py` |

---

## 7. Evaluation criteria and how this design answers them

| Criterion | Evidence you will show |
|---|---|
| Aerodynamic design | airfoil decision matrix at the real Re; double-trapezoid planform near elliptic loading; washout so the root stalls first |
| High-AR configuration | AR 11.1 at the 2 m span limit; trade study showing the gain and the cost |
| XFLR5 analysis | Type 1 and Type 2 polars, neutral point, trim, Type 7 modes, matching the Python twin |
| Low-speed performance | stall 5.6 m/s, operating at 7.0 m/s, min sink 0.37 m/s |
| Stability and altitude hold | SM 10 %, all modes damped except a 13 s spiral; ArduPlane FBWB/CRUISE with TECS tuned from the predicted sink and climb rates |
| Manoeuvrability | 30 deg bank turns with 1.35 x CL margin, 8.7 m radius; 30 deg bank reached in about 0.4 s |
| Take-off and landing | static thrust/weight 0.98 for a hand launch; belly landing at low speed with a folding prop |
| Analysis vs experiment | glide-polar and power-curve comparison from logs, with percent errors and a corrected drag factor |
| Fabrication quality | build tolerances and checks in `04_Fabrication_and_FC.md` (incidence meter, CG check, weighed parts) |

---

## 8. What is assumed, and how to check it

Every model has limits. These are the ones that matter, and the measurement that settles each:

| Assumption | Check |
|---|---|
| Structure masses from areal densities | weigh each part as you build; update `config.py`; re-run |
| Prop/motor efficiencies (0.55 / 0.75) | measure current in level flight at 7 m/s (should be about 0.9 A at 11.4 V) |
| Laminar-flow polars (smooth surface) | the glide test; a rough foam surface shows up as higher sink. Fit `profile_drag_factor`. |
| CLmax from the critical-section method | slow-flight test at altitude; note the airspeed at the stall break |
| Pod/boom drag from Raymer's build-up | part of the same glide-test fit |
