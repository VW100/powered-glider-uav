# 05. Flight test plan and prediction-vs-flight comparison

The demonstration needs controlled take-off, stable low-speed flight, altitude
hold for a set time, turns both ways, efficient flight and a controlled landing.
The comparison needs measured numbers next to XFLR5's. This plan gets both with
the fewest flights, building up risk step by step.

All speeds below are **true airspeed** unless marked EAS. The ground station
shows EAS; at the field TAS = 1.059 x EAS.

---

## 0. Rules and safety

* Check the current Indian drone rules (Drone Rules 2021 and amendments) and the
  Digital Sky airspace map before flying. Fly only in a green zone, below 120 m,
  within visual line of sight, with your institute's permission.
* Field: open grass, no people under the flight path, at least 150 m clear.
* Weather: wind 4 m/s or less (the requirement in `config.py`), no rain. For
  glide-polar data, calm early morning or evening air (no thermals).
* Roles: pilot, safety observer and spotter, data recorder.
* Before every flight: battery charged and balanced, CG on the mark, prop folds
  freely, control directions checked (MANUAL and FBWA), failsafe tested with the
  transmitter switched off (the throttle must cut or RTL engage), range check.

---

## 1. Ground tests (these are also comparisons)

| Test | How | Prediction | Measured |
|---|---|---|---|
| Mass | scale | 750 g | |
| CG | fingertip balance at both roots | 89.6 mm behind the LE | |
| Static thrust | aircraft tied to a luggage scale, full throttle, fresh pack | 7.2 N (730 g) | |
| Full-throttle current | the FC's current sensor or a wattmeter | 14.8 A | |
| Full-throttle rpm | optical tachometer | about 8500 rpm | |
| Incidences, decalage | incidence meter | 5.50 / 4.25 / 1.25 deg | |

The static thrust and current check the propulsion model (Lecture 2 equations)
before anything flies.

---

## 2. Build-up flights

### Flight 0: hand-glide test (motor off)

Over long grass, throw level at a brisk walk-to-jog speed, 6 to 7 m/s.
* Glides straight and level, lands 10 to 15 m away: trim is good.
* Pitches up and stalls: nose-heavy trim or CG too far aft. Recheck the CG; add a little down trim.
* Dives: CG too far forward or too much up-incidence on the tail.

### Flight 1: first powered flight (MANUAL and FBWA)

1. Hand launch in FBWA at about 70 % throttle, wings level, slightly nose up (about 5 deg), firm throw.
2. Climb to 50 m. Trim for hands-off level flight.
3. Fly straight legs in both directions with ARSPD_AUTOCAL = 1.
4. Gentle turns, then land. Download the log; check the airspeed and the current readings make sense.

### Flight 2: tuning and CG check

1. AUTOTUNE at 50 m or higher, a few minutes of hard roll and pitch inputs.
2. **Dive test for the CG** (MANUAL, 50 m, cruise speed): push into a 30 deg dive, release the stick.
   * Pulls out gently over 20 to 40 m: correct static margin.
   * Pulls out sharply: too nose-heavy. Move the CG aft 3 mm.
   * Keeps diving or tucks under: too tail-heavy. Move the CG forward at once.
3. Stall check at 50 m or higher: idle, slowly raise the nose in FBWA. Note the EAS at the nose drop.
   Prediction: 5.3 m/s EAS (5.6 m/s true). The root should stall first: a gentle nose drop, not a wing drop.

### Flight 3: data flight (the glide polar and the power curve)

**Glide-polar points** (motor off, FBWA, wings level):

| Point | Target TAS | Target EAS | Hold steady |
|---|---|---|---|
| 1 | 6.0 m/s | 5.7 | 15 s |
| 2 | 6.5 | 6.1 | 15 s |
| 3 | 7.0 | 6.6 | 15 s |
| 4 | 7.5 | 7.1 | 15 s |
| 5 | 8.5 | 8.0 | 15 s |
| 6 | 10 | 9.4 | 15 s |
| 7 | 12 | 11.3 | 15 s |

Climb to 60 m, cut the throttle (the prop must fold), set the pitch so the
airspeed settles, hold 15 s, climb again. Fly each point **twice, in opposite
directions**, to average out rising or sinking air. Barometric climb rate is not
affected by horizontal wind, but rising air is.

**Level-power points** (FBWB, the throttle stick sets the target airspeed):
hold 7, 8, 9, 10 m/s true for 20 s each, straight and level.

---

## 3. The demonstration card (flight 4)

| # | Manoeuvre | Mode | How | Pass criterion |
|---|---|---|---|---|
| 1 | Controlled take-off | FBWA (or TAKEOFF) | hand launch, climb at about 10 m/s to 30 m | wings level, climb without stall, no pilot correction over 10 deg |
| 2 | Stable low-speed flight | FBWB | AIRSPEED_CRUISE 6.6 m/s EAS, straight legs | airspeed within 1 m/s, no wing rock |
| 3 | **Altitude hold** | FBWB (pilot steers) or LOITER (fully automatic, 30 m radius) | 120 s at 30 m | altitude within **+/-3 m** for 120 s (checked from the log) |
| 4 | Turn left | FBWA or FBWB | 360 deg at 30 deg bank | about 8 s per turn, radius about 9 m, no height loss over 3 m |
| 5 | Turn right | same | same | same |
| 6 | Efficient flight | FBWB | steady cruise, current logged | battery power within 20 % of the predicted 10.4 W |
| 7 | Controlled landing | FBWA, motor off | into wind, glide approach at about 7 m/s, flare | belly landing on the grass, no damage |

During item 3 call out the time; the logger notes the start and end times.

---

## 4. Data reduction

```powershell
python flight_test\analyze_flight_log.py --bin logs\00000012.BIN --xflr5 xflr5\Type2_polar.txt
```

The script:
1. resamples ARSP, CTUN, BAT, BARO, ATT and TECS onto one 10 Hz time base;
2. converts EAS to TAS with the field density;
3. finds **motor-off, wings-level, steady-speed** samples, bins them by airspeed
   (0.5 m/s bins), and averages the sink rate. That gives the measured glide polar;
4. finds **powered, level, steady** samples and averages V x I. That gives the measured power curve;
5. measures the altitude-hold error in FBWB/CRUISE (RMS and maximum);
6. checks the turn rate against g tan(phi)/V;
7. writes `results/flight_comparison/comparison.md` and the plots.

---

## 5. Writing up the comparison

| Quantity | Python | XFLR5 | Flight | Error vs XFLR5 |
|---|---|---|---|---|
| Stall speed (TAS) | 5.6 m/s | | | |
| Minimum sink | 0.37 m/s at 6.2 m/s | | | |
| Best glide | 17.8 at 7.1 m/s | | | |
| Sink at 7 m/s | 0.39 m/s | | | |
| Battery power at 7 m/s | 10.4 W | (from the XFLR5 drag) | | |
| Static thrust | 7.2 N | n/a | | |
| Phugoid period | 7.0 s | | (from altitude oscillations after a pitch doublet) | |
| Turn radius at 30 deg | 8.7 m | n/a | | |

How to explain the differences:
* **Measured sink higher at every speed**: more drag than modelled. Usual
  causes: rough surfaces and gaps, the pod and wiring, a prop that does not fold
  flat, transition earlier than NCrit 9 assumes. Fit a single factor: raise
  `profile_drag_factor` in `config.py` until the predicted polar passes through
  the measured points. Re-run, and report the factor. That is a measured result.
* **Minimum-sink speed shifted**: the real mass or CLmax differs. Use the
  measured mass and stall speed.
* **Power higher but sink matches**: the propulsion chain is less efficient than
  0.55 x 0.75 x 0.95. Compute the measured chain efficiency as
  (predicted aerodynamic power) / (measured battery power - avionics power).
* **Altitude-hold error large**: check TECS tuning, the airspeed calibration, and
  TRIM_THROTTLE (take it from the log's level-flight throttle).

A small, explained disagreement is a good result. The examiners look for the
loop: predict, measure, explain, correct.
