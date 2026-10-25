# Next steps: what is done, what is left

Read this first. It lists every remaining task in order, what to produce, where
to save it, and how to check it is right.

## Status

| Stage | Status |
|---|---|
| Requirements made measurable, market survey | done (`uav_design/config.py`, report sections 2-3) |
| Airfoil selection with XFLR5 (XFoil batch, 9 foils x 29 Re) | done: SD7037 (report section 4, `xflr5/PoweredGlider_foils.xfl`) |
| Wing geometry and aspect-ratio trade | done (report section 5) |
| Tails, mass build-up, CG, neutral point | done in Python; **to verify in XFLR5** (task A) |
| Level-flight polar, operating point, stability modes | done in Python; **to verify in XFLR5** (task A) |
| Propulsion and battery sizing, mission energy | done (report section 9) |
| ArduPlane parameters derived from the design | done (report section 11) |
| XFLR5 plane analyses (NP, Type 2, trim, Type 7, AR check) | **to do: task A** |
| Fabrication | **to do: task C** |
| Flight controller set-up | **to do: task D** |
| Ground tests, flights, comparison with predictions | **to do: task E** |
| Final write-up | **to do: task F** |

## Set-up (once per computer)

```powershell
git clone <this repo>
cd <repo folder>
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
python validate_vlm.py      # must end with RESULT: PASS
python run_design.py        # about 1 minute; rewrites results/ and xflr5/
```

XFLR5 6.62 is optional for `run_design.py`. The XFLR5 airfoil polars are saved in
`xflr5/xflr5_batch/` and are reused when XFLR5 is not installed. To re-run them,
set the path first: `$env:XFLR5_EXE = "C:\path\to\xflr5.exe"`.

---

## Task A. XFLR5 plane analyses

Follow `docs/03_XFLR5_Guide.md`, steps 2 to 7. Every number to type is in
`xflr5/XFLR5_inputs.md`. Save every export in `xflr5/exports/` and every
screenshot in `xflr5/exports/figures/`.

| # | Step | Produce | Pass check |
|---|---|---|---|
| A1 | File > Open `xflr5/PoweredGlider_foils.xfl` (foils and polars already inside). If it does not open, load `xflr5/airfoils/SD7037.dat` and `NACA_0009.dat` and run the batch in guide step 1. | polars visible in XFoil Direct Analysis | SD7037 polars from Re 20k to 300k |
| A2 | Define the plane: import `xflr5/PoweredGlider.xml`, or type it from the input sheet | screenshot of the plane and the wing dialog | span 2.000 m, area 0.360 m^2, MAC 0.184 m, AR 11.1 |
| A3 | Inertia: point masses + structural masses from the input sheet | screenshot of the inertia dialog | mass 0.750 kg, CoG x 0.0896 m (+/-5 mm) |
| A4 | Neutral point: Type 1 polar at 7.0 m/s, CoG x = 0; x_NP = -(dCm/dalpha)/(dCL/dalpha) x MAC | `xflr5/exports/type1_np.txt`, the calculation | x_NP 0.108 m (+/-5 mm) |
| A5 | Cm-alpha at three CoG positions: x_NP - 0.20 MAC, 0.0896 m, x_NP | one graph with three lines | slope negative at 0.0896 m, flat at x_NP |
| A6 | Type 2 polar (fixed lift), viscous, plane inertia, rho 1.0918, nu 1.704e-5, extra drag 0.00088 m^2 x 1.0 | `xflr5/exports/type2_polar.txt` | see table below |
| A7 | Trim: if Cm = 0 is not near body alpha 0 at 7 m/s, change the elevator tilt in 0.25 deg steps | the final tilt angle | elevator neutral at 7.0 +/- 0.3 m/s |
| A8 | Spanwise Cl at the operating point and near stall | two screenshots | first stall at the root, not at the ailerons |
| A9 | Type 7 stability analysis | root-locus screenshot, mode table | modes as below; spiral may be slightly unstable |
| A10 | AR check: copies with span 1.70 and 1.90 m at the same area (chords in report section 5), Type 2 each | three Type 2 exports | max L/D rises with AR, gains shrink |

Fill this table and put it in the final report (Python values from `results/Design_Report.md`):

| Quantity | Python | XFLR5 | Difference | Flag if more than |
|---|---|---|---|---|
| Neutral point x_NP | 0.108 m | | | 5 mm |
| Trim speed at the design CoG | 7.0 m/s | | | 0.5 m/s |
| CL at the operating point | 0.76 | | | 5 % |
| Max L/D, speed | 17.8 at 7.1 m/s | | | 10 % |
| Min sink, speed | 0.37 m/s at 6.2 m/s | | | 10 % |
| Phugoid period / damping | 7.0 s / 0.17 | | | 20 % |
| Dutch roll period / damping | 1.5 s / 0.35 | | | 20 % |
| Spiral eigenvalue | +0.05 1/s | | | sign change |
| Short period | overdamped, real roots near -9.6 and -16 1/s | | | becomes oscillatory |

**If XFLR5 disagrees beyond the flag:** first check the inputs (most errors are a
mistyped section or a missing mass). If the inputs are right, XFLR5 wins. Update
`config.py` (for example `TAIL["h_incidence_deg"]` after A7), re-run
`python run_design.py`, and commit the new results with a note of what changed.

## Task B. Close the loop after task A

1. Put the XFLR5 numbers in the table above (keep the Python column for comparison).
2. If the tail tilt or CG changed, re-run `run_design.py`. The CG mark, the
   parameter list and the flight-test predictions update themselves.

## Task C. Fabrication

Follow `docs/04_Fabrication_and_FC.md`.

1. Cut the wing halves, tail and fin to the tables in sections 2 and 3. Build with
   the incidences and washout given; keep the decalage within 0.25 deg.
2. Weigh every part. Put the real masses in `config.py` (`COMPONENTS`, `STRUCTURE`)
   and re-run. The pod shift and CG mark come out of the new run.
3. Complete the build-quality checklist (section 5) and keep it for the report.

## Task D. Flight controller

`docs/04_Fabrication_and_FC.md` section 6: firmware, calibrations, servo
functions, the direction checks, airspeed and battery calibration, failsafes.
Enter the parameter values from report section 11. ArduPilot works in equivalent
airspeed: cruise 6.6 m/s EAS = 7.0 m/s true at the field.

## Task E. Tests and comparison

`docs/05_Flight_Test_Plan.md`:

1. Ground tests: mass, CG, static thrust (prediction 7.2 N), full-throttle current (14.8 A).
2. Hand-glide test, first flight, AUTOTUNE, dive test for the CG.
3. Data flight: glide points and level-power points.
4. The demonstration card (take-off, low-speed flight, 120 s altitude hold within +/-3 m, turns both ways, landing).
5. Put the `.bin` logs in `flight_test/logs/` and run:

```powershell
pip install pymavlink
python flight_test\analyze_flight_log.py --bin flight_test\logs\<log>.BIN --xflr5 xflr5\exports\type2_polar.txt
```

   The output in `results/flight_comparison/` holds the glide polar and power
   curve, flight against both predictions, with percent errors.

## Task F. Final report

Use `results/Design_Report.md` as the backbone. Add:
* the XFLR5 figures and the comparison table from task A;
* build photos and the quality checklist from task C;
* the flight comparison from task E, with the explanation of the differences
  (`docs/05_Flight_Test_Plan.md` section 5 says how);
* the evaluation criteria mapping in `docs/01_Project_Explained.md` section 7.

## Working together in this repo

* One branch per task (`xflr5-plane`, `build`, `flight-tests`), merged when done.
* Commit inputs and results, not the virtual environment (`.gitignore` handles it).
* After any change to `config.py`, run `python run_design.py` and commit the
  regenerated `results/` and `xflr5/` files in the same commit.
