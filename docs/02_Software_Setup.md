# 02. Software requirements and setup

You need four groups of software. Only the first two are needed before the build.

| Group | Software | Used for | Required? |
|---|---|---|---|
| Design calculations | Python 3.10+ with numpy, scipy, matplotlib, AeroSandbox, NeuralFoil | this repository: sizing, VLM, stability, propulsion, report | yes |
| Aerodynamic analysis | **XFLR5** (version 6.x, free) | the analysis the project mandates: airfoils, wing, CG, operating point | yes |
| Flight controller | **ArduPlane** firmware + **Mission Planner** (Windows) or QGroundControl | set-up, calibration, parameters, altitude-hold modes, logging | yes, for the flying part |
| Log analysis | Mission Planner log browser, UAV Log Viewer (plot.ardupilot.org), pymavlink | flight data for the comparison | yes, for the comparison |
| Optional | OpenVSP or FreeCAD; Inkscape; a spreadsheet | 3-D model, cutting templates, bookkeeping | no |

---

## 1. Python environment (Windows, PowerShell)

From the project folder:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

If PowerShell refuses to run the activation script, run this once, then activate again:

```powershell
Set-ExecutionPolicy -Scope CurrentUser RemoteSigned
```

Check that the solver is right before trusting it:

```powershell
python validate_vlm.py
```

Expected end of the output: `RESULT: PASS`. The four tests compare the project's
vortex-lattice code with theory (lift slope, span efficiency of an elliptic wing)
and with AeroSandbox's independent VLM (forces, moments and the rate derivatives
used for the dynamic modes).

Run the whole design:

```powershell
python run_design.py          # about 45 s
python run_design.py --quick  # skips the AR and dihedral trades, about 15 s
```

Everything is written to `results/` and `xflr5/`. Open `results/Design_Report.md`
in VS Code (Ctrl+Shift+V shows the preview with plots).

### How the code is organised

| File | Job |
|---|---|
| `uav_design/config.py` | every design input; the only file you normally edit |
| `atmosphere.py` | density and viscosity at the site |
| `airfoils.py` | section polars (NeuralFoil), polar mesh over Re, airfoil decision matrix, `.dat` writer |
| `geometry.py` | wing/tail geometry in XFLR5's own format (sections, dihedral, tilt); tail sizing from volume ratios |
| `vlm.py` | vortex-lattice solver with Trefftz-plane induced drag and strip viscous drag, like XFLR5's viscous VLM |
| `aircraft.py` | the aircraft: parasite drag, neutral point, trim, level-flight (Type 2) polar, stall |
| `weights.py` | mass table, CG, inertias, pod and battery placement |
| `propulsion.py` | Lecture 2 thrust and power models, prop/KV/ESC choice, battery choice |
| `performance.py` | operating point, glide polar, turns, roll rate, top speed, mission energy |
| `stability.py` | stability derivatives, longitudinal and lateral state-space models, modes |
| `design.py` | the design wheel loop, AR trade, dihedral trade |
| `xflr5_run.py` | runs XFLR5's XFoil batch via its script mode, caches and reads the polars |
| `plots.py`, `report.py`, `xflr5_export.py` | outputs |
| `flight_test/analyze_flight_log.py` | flight log vs prediction |

### Typical edits

* Weighed a part? Change its mass in `COMPONENTS` or `STRUCTURE` and re-run.
* Want a different airfoil? Set `WING["airfoil"] = "ag35"` (any name AeroSandbox
  knows from the UIUC database) or add it to `AIRFOIL_CANDIDATES`.
* Flight test shows more drag? Raise `FUSELAGE["profile_drag_factor"]` until the
  predicted sink matches, and re-run to get corrected predictions.

---

## 2. XFLR5

* Download from the official site, **xflr5.tech** (Windows installer or zip).
  Any 6.x release works with this guide; menu names move a little between versions.
* No licence or account is needed.
* First start: set units to metres, kilograms and m/s (Options > Units) so the
  numbers in `xflr5/XFLR5_inputs.md` can be typed directly.
* Put the path to `xflr5.exe` in `uav_design/config.py` (`XFLR5["exe"]`).
  `run_design.py` then runs the airfoil batch through XFLR5's command-line script
  mode (`-s`, available in 6.62) and scores the airfoils on XFLR5's own polars.
  It starts a separate XFLR5 instance, so an XFLR5 window you have open is not
  affected. Without the path, the airfoil study falls back to NeuralFoil.
* Read `03_XFLR5_Guide.md` for the step-by-step analysis.

What XFLR5 does, in one line each:
* **XFoil Direct Analysis**: 2-D airfoil polars (panel method plus boundary layer, with transition).
* **Wing and Plane Design**: 3-D lifting-line, VLM or panel analysis. Viscous drag
  comes from interpolating the 2-D polars at each strip's local Cl and Re. That is
  why the airfoil polars must cover the full Re range of the wing.
* **Stability analysis (Type 7)**: trims the aircraft, builds the linear model, gives the eigenvalues and time responses.

---

## 3. Flight controller software: ArduPlane

* **Firmware:** ArduPlane, the fixed-wing branch of ArduPilot. It provides the
  altitude-hold modes the demonstration needs: FBWB (fly-by-wire with
  altitude hold) and CRUISE (heading and altitude hold). Its TECS controller
  manages speed and height together using the airspeed sensor.
* **Flight controller board:** any ArduPilot-supported "wing" board with enough
  PWM outputs (at least 4 servos plus the ESC) and I2C for the airspeed sensor.
  Check the board list on ardupilot.org before you buy.
* **Ground station:** Mission Planner (Windows) installs firmware, runs the
  calibrations and edits parameters. QGroundControl works too.
* **Sensors:** GPS with compass; a digital airspeed sensor (MS4525DO or the more
  sensitive DLVR-L10D) with a pitot tube. At 7 m/s the dynamic pressure is only
  about 27 Pa, so mount the pitot outside the prop wash and calibrate it in flight.

Set-up steps and parameter values are in `04_Fabrication_and_FC.md`.

---

## 4. Log tools

* ArduPilot writes a `.bin` DataFlash log to the board's SD card on every arm.
* **Mission Planner > Data > DataFlash Logs** downloads and graphs logs.
* **UAV Log Viewer** (plot.ardupilot.org) opens a `.bin` in the browser.
* For this project's comparison script:

```powershell
pip install pymavlink
python flight_test\analyze_flight_log.py --bin path\to\00000012.BIN
```

  or export CSVs (no pymavlink needed by the script itself):

```powershell
mavlogdump.py --format csv --types ARSP 00000012.BIN > logcsv\ARSP.csv
# repeat for CTUN, BAT, BARO, ATT, TECS, MODE
python flight_test\analyze_flight_log.py --csv-dir logcsv
```

* To see what the comparison looks like before you have a flight log
  (**synthetic data, clearly labelled, not a result**):

```powershell
python flight_test\analyze_flight_log.py --demo
```

---

## 5. Order of work

1. `python validate_vlm.py` should print PASS.
2. `python run_design.py`, then read `results/Design_Report.md`.
3. Repeat the airfoil study, the plane analysis, the NP/CG and the operating point in XFLR5 (`03_XFLR5_Guide.md`). Note the differences.
4. Build (`04_Fabrication_and_FC.md`). Weigh parts, update `config.py`, re-run, re-check the CG mark.
5. Set up ArduPlane. Do the bench checks.
6. Fly the test card (`05_Flight_Test_Plan.md`). Run the log analysis. Write up the comparison.
