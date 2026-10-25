# 04. Fabrication, propulsion and flight-controller integration

Dimensions are for the current design (`results/Design_Report.md`). The datum
for every x position is the **wing-root leading edge**, x positive aft.

---

## 1. Bill of materials

| Item | Choice | Design mass | Notes |
|---|---|---|---|
| Wing core | 2 halves, foam (XPS/EPS hot-wire cut, or foam-board built-up) | 261 g with spar and covering | SD7037 template, 9.2 % thick |
| Wing spar | 8 mm carbon tube | in the wing mass | 1 per half plus a joiner |
| Tailplane, fin | 3 mm Depron or 3 mm balsa, carbon strip | 14 g + 9 g | sand a rounded LE and tapered TE (approximates NACA 0009) |
| Tail boom | 12 mm carbon tube, about 650 mm | 21 g | |
| Pod | foam/balsa/printed shell, 450 x 60 x 70 mm | 97 g | carries motor, battery, avionics |
| Motor | 2212-class outrunner, 900 KV | 52 g | about 160 W peak |
| Propeller | 9x6 folding with spinner | 18 g | folds back in the glide and on landing |
| ESC | 20 A minimum (30 A in the mass table is fine) with BEC | 25 g | the design asks 1.3 x 14.8 A peak |
| Battery | 3S 1000 mAh 25C LiPo | 85 g | lightest pack meeting endurance and reserve |
| Flight controller | ArduPilot-supported wing FC | 28 g | needs I2C for the airspeed sensor |
| GPS + compass | M8/M10 module | 20 g | |
| Airspeed | MS4525DO or DLVR-L10D + pitot | 10 g | DLVR is better at the 27 Pa of 7 m/s |
| Receiver, telemetry | SBUS/CRSF receiver; 433/915 MHz telemetry | 8 g + 15 g | |
| Servos | 4 x 9 g (2 ailerons, elevator, rudder) | 36 g | metal gear for ailerons if available |
| Wiring | extensions, connectors | 30 g | |

Weigh every part. Put the real masses into `config.py` (COMPONENTS and
STRUCTURE) and re-run. The CG mark and the pod position update automatically.

---

## 2. Wing

### 2.1 Planform (each half, measured along the half-span)

| Station | Distance from root | Chord | LE set-back | Twist |
|---|---|---|---|---|
| Root | 0 mm | 200 mm | 0 | 0 deg |
| Kink | 500 mm | 200 mm | 0 | 0 deg |
| Tip | 1000 mm | 120 mm | 20 mm | -2 deg (leading edge down) |

* The 20 mm LE set-back at the tip keeps the quarter-chord line straight (no sweep).
* Washout grows linearly from 0 at the kink to -2 deg at the tip. When hot-wire
  cutting, rotate the tip template 2 deg nose-down about its quarter chord.
* SD7037 thickness: 18.4 mm at the root, 11 mm at the tip.
* Spar: 8 mm tube at about 28 % chord (the thickest point) out to about 700 mm,
  then a 6 x 1 mm carbon strip to the tip.

### 2.2 Dihedral: 8 deg per side

The dihedral trade shows 8 deg gives a slow, easy spiral mode (doubling time about 13 s instead of 3 s at 4 deg).
To keep the halves removable, epoxy two short 8 mm tube stubs into a joiner box
in the pod saddle at 8 deg each (16 deg included). The wing halves slide onto the
stubs (use 10 mm tubes in the wing as sockets), with a 3 mm anti-rotation pin near the trailing edge.

Check: each wing tip should sit 1000 x sin(8 deg) = **139 mm** above the root
chord plane.

### 2.3 Ailerons

* From 550 mm to 950 mm along each half (55 to 95 % semi-span), hinge at 75 % chord
  (48 mm deep at the inboard end, 32 mm at the outboard end).
* Throws: +15 deg up / -10 deg down (aileron differential reduces adverse yaw).
* Tape hinge on top, seal the gap. Gaps cost drag and aileron power.

### 2.4 Incidence

* **Wing: 5.50 deg** relative to the boom axis. Over the 200 mm root chord the
  trailing edge sits 200 x tan(5.5 deg) = **19.3 mm** lower than the leading edge,
  measured from a line parallel to the boom.
* **Tail: 4.25 deg**. Over the 115 mm root chord the TE is **8.5 mm** lower than the LE.
* What matters most is the **decalage** (1.25 deg). Build it to within 0.25 deg:
  0.5 deg of tail-incidence error moves the trim speed by about 0.7 m/s.
* Use an incidence meter or a digital angle gauge zeroed on the boom.

The wing incidence looks large because the operating point is slow (CL = 0.76).
With it, the fuselage flies level at 7 m/s. A level fuselage gives the least pod
drag and makes the flight controller's level calibration simple.

---

## 3. Tail

| Surface | Span / height | Root chord | Tip chord | Control | Throws |
|---|---|---|---|---|---|
| Tailplane | 450 mm | 115 mm | 80 mm (LE set back 9 mm) | elevator 35 % chord, full span | +/-12 deg |
| Fin | 210 mm | 170 mm | 100 mm (LE swept 20 deg) | rudder 40 % chord, full height | +/-25 deg |

* Tailplane quarter-chord 750 mm behind the wing's mean-chord quarter-chord.
  That puts the tailplane LE at x = 767 mm. Fin LE at x = 727 mm.
* Mount the tailplane 35 mm below the wing chord plane, on the boom: it stays
  out of the wing wake at the operating angle.
* Keep the tail light. The tail is 720 mm behind the CG and the motor only 260 mm
  ahead of it, so every gram at the tail needs about 3 g at the nose to balance.

---

## 4. Pod and component layout

The design loop slid the pod 130 mm aft from the reference layout to put the CG
on target without ballast. Equivalently, the wing sits further forward on the pod.
Final positions (x from the wing-root LE):

| Item | x (mm) | Notes |
|---|---|---|
| Prop and spinner | -190 | |
| Motor (firewall at the nose) | -170 | 2 deg down-thrust, 1 to 2 deg right-thrust |
| ESC | -100 | in the airflow for cooling |
| **Battery centre** | **-20** | tray from -130 to +110 mm: slide it to balance |
| Pod structure centre | +55 | pod runs from -170 to +280 mm |
| Airspeed sensor | +70 | put the **pitot on the wing**, 60 to 80 mm ahead of the LE at about 300 mm span, out of the prop wash |
| **CG** | **+89.6** | **mark it under both wing roots** |
| Flight controller | +150 | at the CG region, arrow forward, soft-mounted |
| Receiver | +190 | |
| Aileron servo leads | +210 | servos sit in the wings |
| GPS + compass | +250 | top of the pod, away from ESC and motor wires |
| Telemetry radio | +270 | antenna vertical |
| Elevator and rudder servos | +300 | in the pod end, pushrods along the boom |
| Tail boom | +230 to +880 | |

**About the CG position.** The mark is 89.6 mm behind the leading edge, 45 % of
the root chord. That is further aft than the usual sport-model advice of
25 to 33 %. It is right for this aircraft. The large tail (V_H = 0.5 on a 0.75 m
arm) moves the neutral point to 108 mm (59 % MAC), and 10 % static margin puts
the CG at 89.6 mm. Do not trust a rule of thumb over the analysis. Do confirm
the analysis:
1. Verify the neutral point in XFLR5 (guide step 3).
2. Fly the first flights with the CG **5 mm forward** (about 13 % static margin).
3. Do the dive test (section 7) and move the CG aft in 3 mm steps toward 89.6 mm.

---

## 5. Build-quality checklist (evaluation: fabrication quality)

| Check | Tolerance | How |
|---|---|---|
| Span, chords | +/-2 mm | tape measure, templates |
| Tip heights (dihedral) | equal within 5 mm | wing on a flat table |
| Wing twist / washout | +/-0.25 deg; left equals right | incidence meter at root, kink, tip |
| Wing and tail incidence | +/-0.25 deg | incidence meter zeroed on the boom |
| Tail square to the wing | +/-1 deg | sight from behind; measure tip-to-tail distances |
| Control throws | +/-1 deg | throw meter; check differential |
| Surface finish | no steps over 0.5 mm at the leading edge | fingertip, light reflection |
| Mass | record every part | kitchen scale, 1 g resolution |
| CG | on the mark within 2 mm | fingertip balance, both roots |
| Lateral balance | wings level when held at nose and tail | add weight to the light tip if needed |

---

## 6. Flight controller: ArduPlane set-up

Parameter names changed in ArduPlane 4.5 and 4.6. The newer name is given first
and the older in brackets. Use the one your firmware shows.

### 6.1 Wiring

| FC port | Connects to |
|---|---|
| RC in | receiver (SBUS or CRSF) |
| Telemetry UART | telemetry radio |
| GPS UART + I2C | GPS and compass |
| I2C | airspeed sensor (MS4525DO or DLVR) |
| Battery monitor | the board's voltage and current sensor, or a separate power module |
| Servo outputs | 1 left aileron, 2 right aileron, 3 elevator, 4 rudder, 5 ESC (example) |

### 6.2 Step by step in Mission Planner

1. **Install firmware**: Setup > Install Firmware > ArduPlane.
2. **Frame**: plane (default).
3. **Accelerometer calibration**, then **calibrate level** with the **boom
   horizontal**. The wing incidence was chosen so the fuselage is level in cruise,
   so "level" on the bench equals "cruise attitude" in the air.
4. **Compass** calibration (outdoors, away from metal).
5. **Radio** calibration; flight-mode switch: **MANUAL / FBWA / FBWB** (or CRUISE);
   a second switch for RTL.
6. **Servo functions**:

| Parameter | Value |
|---|---|
| SERVO1_FUNCTION, SERVO2_FUNCTION | 4 (Aileron), reverse one if needed |
| SERVO3_FUNCTION | 19 (Elevator) |
| SERVO4_FUNCTION | 21 (Rudder) |
| SERVO5_FUNCTION | 70 (Throttle) |

7. **Direction checks** (the most common cause of first-flight crashes):
   * MANUAL: right stick moves the right aileron up; back stick moves the elevator up.
   * FBWA, hands off: roll the aircraft right wing down. The **right aileron goes
     down** to level it. Pitch the nose down. The **elevator goes up**.
   * Fix wrong directions with SERVOn_REVERSED, never by swapping wires.
8. **Airspeed sensor**: ARSPD_TYPE for your sensor, ARSPD_USE = 1, ARSPD_AUTOCAL = 1
   for the first flight (it learns ARSPD_RATIO), then set it back to 0.
9. **Battery monitor**: set the monitor type, then **calibrate voltage and current
   against a wattmeter**. The power comparison with the prediction is only as
   good as this calibration.
10. **Failsafes**: radio failsafe action RTL; BATT_LOW_VOLT 10.5 V and
    BATT_CRT_VOLT 10.0 V for 3S, low-battery action RTL; set a geofence around the field.

### 6.3 Values that come from the design

ArduPilot shows and controls **equivalent airspeed (EAS)**. The design speeds
are **true airspeed (TAS)**. In thin, hot Hyderabad air TAS = 1.059 x EAS, so
every airspeed below is the design speed divided by 1.059. The stall shows on
the ground station as about 5.3 m/s, not 5.6.

| Parameter | Value | Source |
|---|---|---|
| AIRSPEED_CRUISE (TRIM_ARSPD_CM, cm/s) | 6.6 m/s EAS | the 7.0 m/s (true) operating point |
| AIRSPEED_MIN (ARSPD_FBW_MIN) | 6.1 m/s EAS | 1.15 x the stall speed (5.3 m/s EAS) |
| AIRSPEED_MAX (ARSPD_FBW_MAX) | 13 m/s EAS | well inside top speed |
| TRIM_THROTTLE | 43 % | predicted cruise rpm fraction; correct it after the first flight from the log |
| PTCH_TRIM_DEG (TRIM_PITCH_CD) | 0 deg | level fuselage at cruise |
| TECS_SINK_MIN | 0.4 m/s | predicted motor-off sink at cruise speed |
| TECS_SINK_MAX | 2.0 m/s | |
| TECS_CLMB_MAX | 3.5 m/s | 80 % of the predicted full-throttle climb |
| ROLL_LIMIT_DEG (LIM_ROLL_CD) | 35 deg | 45 deg leaves only a 1.10 x lift margin at 7 m/s |
| PTCH_LIM_MAX_DEG / PTCH_LIM_MIN_DEG | 15 / -15 deg | |
| KFF_RDDRMIX | 0.5 | rudder mixed with ailerons; the predicted adverse yaw is Cn_da = -0.02 |
| WP_LOITER_RAD | 30 m | loiter bank about 9 deg at 7 m/s |
| TKOFF_THR_MINACC / TKOFF_THR_DELAY | 15 m/s^2 / 2 | hand launch in TAKEOFF or AUTO mode |

In wind above about 3 m/s, raise AIRSPEED_CRUISE to about 7.5 m/s EAS (8 m/s true)
to keep ground speed and control margin.

### 6.4 Tuning

1. First flight in FBWA. Trim it. Check the pitot (ARSPD_AUTOCAL) with a few
   straight legs in both directions.
2. **AUTOTUNE** mode at 50 m or higher: hard roll and pitch inputs for a few
   minutes; it learns the roll and pitch gains for this airframe.
3. Check altitude hold in FBWB. If height oscillates slowly, that is the phugoid
   (period about 7 s). Raise TECS_PTCH_DAMP a little. If height drifts, check
   TRIM_THROTTLE and the airspeed calibration.

### 6.5 Logging for the comparison

Default logging is enough. The comparison script uses ARSP (airspeed), CTUN
(throttle), BAT (volts and amps), BARO (altitude and climb rate), ATT (attitude),
TECS (height and its demand) and MODE.
