# Powered Glider UAV (EC4.402 Project 18)

A complete, reproducible design of a small RC powered glider with a
high-aspect-ratio wing, built for efficient, stable, low-speed flight, with
XFLR5 driving the airfoil, wing, aspect ratio, CG and operating point.

```powershell
python -m venv .venv; .\.venv\Scripts\Activate.ps1; pip install -r requirements.txt
python validate_vlm.py        # solver checks -> RESULT: PASS
python run_design.py          # the whole design, about 45 s
```

Then open **`results/Design_Report.md`**. The remaining work (XFLR5 plane analyses, build,
flight tests, write-up) is listed task by task in **`NEXT_STEPS.md`**.

**Status:** the design is finished. The XFLR5 plane analysis, build and flight tests are still to come, so the figures below are predictions.

<p align="center">
  <img src="results/plots/layout.png" width="620" alt="Top and side views of the glider with the centre of gravity and neutral point marked">
</p>

## The design

| | |
|---|---|
| Wing | SD7037, 2.00 m span, 0.360 m^2, AR 11.1, double trapezoid 200/120 mm, 8 deg dihedral per side, -2 deg washout |
| Tails | tailplane 450 mm (V_H 0.50), fin 210 mm (V_V 0.03), 0.75 m tail arm, NACA 0009 |
| Mass, CG | 750 g; CG 89.6 mm behind the root LE, neutral point 108 mm, static margin 10 % |
| Speeds | stall 5.6 m/s, operating 7.0 m/s, best L/D 17.8 at 7.1 m/s, minimum sink 0.37 m/s |
| Propulsion | 2212 900 KV, 9x6 folding prop, 20 A ESC, 3S 1000 mAh; static T/W 0.98 |
| Power and endurance | 10.4 W from the battery at 7 m/s; about 50 min level |
| Stability | all modes damped except a slow spiral (doubles in about 13 s) |

All 18 measurable requirements in `config.py` pass (report section 2).

Eight airfoils were scored on six weighted criteria: endurance, lift-to-drag ratio, maximum lift, pitching moment, behaviour at low speed and ease of building. The SD7037 came out on top:

<p align="center">
  <img src="results/plots/airfoil_scores.png" width="720" alt="Weighted scores of eight airfoils, SD7037 highest at 0.759">
</p>

The whole aircraft, trimmed in level flight, from the vortex-lattice model. Best lift-to-drag is 17.8 at 7.1 m/s, and the pitch curves show the design CG is stable:

<p align="center">
  <img src="results/plots/level_polar.png" width="720" alt="Drag polar, lift-to-drag against airspeed, lift curve and pitch stability of the glider">
</p>

## Layout

```
uav_design/          the design code (config.py holds every input)
run_design.py        runs the whole design wheel and writes all outputs
validate_vlm.py      checks the vortex-lattice solver against theory and AeroSandbox
flight_test/         analyze_flight_log.py: flight log vs prediction
xflr5/               airfoil .dat files, plane XML, XFLR5_inputs.md (generated)
results/             Design_Report.md, design_summary.json, plots/, predictions/ (generated)
docs/                the guides, read in order:
  01_Project_Explained.md     requirement, physics, lecture mapping, design walk-through
  02_Software_Setup.md        software you need and how to install it
  03_XFLR5_Guide.md           the XFLR5 analyses, step by step
  04_Fabrication_and_FC.md    build, propulsion, ArduPlane set-up and parameters
  05_Flight_Test_Plan.md      ground tests, test flights, demonstration card, comparison
```

## Workflow

1. Edit `uav_design/config.py` (mission, site, components, geometry choices).
2. `python run_design.py` regenerates the report, plots, XFLR5 files and predictions.
   If `config.XFLR5["exe"]` points at XFLR5 6.62, the airfoil study runs on XFLR5's own
   XFoil polars, produced through its command-line script mode.
3. Reproduce the analysis in XFLR5 with `xflr5/XFLR5_inputs.md` and `docs/03_XFLR5_Guide.md`.
4. Build; weigh the parts; put the real masses in `config.py`; re-run.
5. Fly the test card; run `flight_test/analyze_flight_log.py --bin <log>`; write up the comparison.

## Market-survey sources

* E-flite Night Radian 2.0m: [manual](https://www.notice-facile.com/en/manual/915081/e-flite+night-radian-2-0m-bnf-basic),
  [RCTeam listing](https://rcteam.com/en/products/e-flite-glider-night-radian-2-0m-bnf-basic-efl36500),
  [RaceDayQuads listing](https://racedayquads.com/products/efl36500-e-flite-night-radian-2-0m-bind-n-fly-basic-electric-glider-airplane-2000mm-w-as3x-safe-select)
* Volantex Phoenix 2000 (759-2): [HobbyKing](https://hobbyking.com/volantex-759-02-phoenix-v2-2000-kit-5ch-aerobatic-electric-glider-2000mm-78-7.html),
  [Racer.lt](https://www.racer.lt/item/volantax-phoenix-v2-759-2-2000m-wingspan-epo-sport-aerobatic-glider-rc-airplane-pnp-14209.html)
* HobbyKing Bixler 1.1: [HobbyKing](https://hobbyking.com/es_es/h-king-bixler-1-1-epo-1400mm-glider-kit.html),
  [Paparazzi UAV wiki](https://wiki.paparazziuav.org/wiki/Bixler)
* HobbyKing Bixler 3: [HobbyKing](https://hobbyking.com/pt_pt/h-king-bixler-3-glider-1550-pnf.html)

## Team

A course project at IIIT Hyderabad by [@VW100](https://github.com/VW100), [@Manas-Inamdar](https://github.com/Manas-Inamdar), [@Kiruba-Selvakumar](https://github.com/Kiruba-Selvakumar), [@Dhimant-1001](https://github.com/Dhimant-1001), [@sidd-zeppelin](https://github.com/sidd-zeppelin) and [@swati-yelamanchili](https://github.com/swati-yelamanchili).
