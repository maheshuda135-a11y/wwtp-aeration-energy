# Saving aeration energy in a wastewater treatment plant

**Dynamic process model (ASM1) in Python, validated against the IWA benchmark BSM1, plus an analysis of 5½ years of real plant data**

Independent project, December 2026 · Venkata Mahesh Uda, M.Sc. Chemical Engineering, Universität Ulm

---

## Why

Aeration (blowing air into the biological tanks) is usually the largest single electricity consumer of a municipal wastewater treatment plant. This project asks how a plant can use less air without breaking its effluent limits, and what happens in cold winter water.

## What I did

| Part | What | Data |
|---|---|---|
| **A. Real plant data** | What drives the daily electricity use of a large plant? Seasonality, specific energy, regression on flow, nitrogen and temperature | Melbourne Eastern Treatment Plant, 1,382 days, 2014–2019 (public, CC BY 4.0) |
| **B. Plant model + validation** | 5 activated sludge tanks + 10-layer clarifier, ASM1 kinetics, 150 coupled ODEs, PI controllers. Checked against the published BSM1 results | BSM1 benchmark plant and influent (Alex et al. 2008) |
| **C. Scenarios** | 19 dynamic simulations: aeration control strategies, oxygen setpoints, ammonia-based control, 10/15/20 °C, sludge age in winter | Model from B |

## Main results

**B. The model reproduces the benchmark.** All 59 published steady-state concentrations match within 0.01 %, and the dynamic aeration energy, effluent quality index, NH₄-N and total N match within 0.3 % (open loop and default closed loop). → `results/figB1_validation.png`

![Validation against BSM1](results/figB1_validation.png)

**C. Aeration control (15 °C, dry weather, 7-day averages)**

| Strategy | Aeration energy (kWh/d) | vs. benchmark default | Effluent NH₄-N (mg/L) | Effluent TN (mg/L) | Time above NH₄ limit |
|---|---|---|---|---|---|
| S1 Benchmark default (O₂ control in tank 5 only) | 3,697 | – | 2.53 | 16.9 | 17 % |
| S2 O₂ control in all aerated tanks, 2.0 mg/L | 3,525 | **−4.6 %** | 2.44 | 16.9 | 17 % |
| O₂ control in all aerated tanks, 1.5 mg/L | 3,189 | **−13.7 %** | 3.13 | 16.3 | 26 % |
| S3 O₂ control in all aerated tanks, 1.0 mg/L | 2,835 | −23.3 % | 5.03 ✗ | 15.7 | 64 % |
| S4 Ammonia-based control (NH₄ target 1.5 mg/L) | 3,598 | −2.7 % | 2.73 | 15.9 | 18 % |

- Controlling oxygen in **all three** aerated tanks instead of only the last one saves 4.6 % aeration energy with the **same or better** effluent.
- Lowering the oxygen setpoint saves more energy, but ammonium peaks then break the 4 mg/L limit more often. The trade-off curve (`figC2_tradeoff.png`) shows where the sweet spot is. Below about 1 mg/L, nitrification breaks down.

![Energy vs. effluent trade-off](results/figC2_tradeoff.png)

![Aeration control strategies](results/figC1_strategies.png)
- **Ammonia-based control** gave the cleanest water overall (lowest effluent quality index, lowest total N), but at 15 °C it did not save energy against a well-chosen fixed setpoint. At **20 °C** it saved **19 %** aeration energy against fixed 2.0 mg/L, because warm nitrifiers have spare capacity.
- At **10 °C** the nitrifiers wash out at the benchmark sludge age (effluent NH₄-N 19 mg/L). Wasting less sludge (385 → 250 m³/d, longer sludge age) brings NH₄-N back to 3.2 mg/L but needs **38 % more aeration energy** than the washed-out case.

**A. Real plant (Melbourne ETP)**

![Monthly energy vs. temperature, Melbourne ETP](results/figA2_monthly_energy_vs_temperature.png)

- Median specific energy **0.75 kWh per m³** treated, **11.9 kWh per kg N** in the influent (plant includes tertiary treatment for Class A recycled water).
- Electricity is **12 % higher in winter** (Jun–Aug) than in summer (Dec–Feb), although the nitrogen load is **15 % lower** in winter. Monthly electricity follows air temperature (−3.1 MWh/d per °C, R² = 0.58).
- Day to day, the data is very noisy (R² ≈ 0.1 for flow + nitrogen + temperature), in line with the low predictive power reported by Bagherzadeh et al. (2021).
- The model shows that aeration biology alone does not explain the winter increase (at a fixed sludge age, cold water needs less air). The likely causes are operating choices, such as a longer sludge age and higher oxygen safety margins in winter, and other consumers; separating them would need sub-metering of the blowers.

## What is new in this project

The data sets and the benchmark definition are public and were made by others (cited below). Everything else was written and done by me for this project: the Python implementation of ASM1, the clarifier and the PI controllers; the validation against the published numbers; the 19 control and temperature scenarios with the energy/CO₂ evaluation; and the analysis of the Melbourne data.

## Run it

```bash
pip install -r requirements.txt
python -m pytest -q        # 12 tests: COD and N conservation, temperature correction, BSM1 steady state
python run_all.py          # everything (about 20 min on 4 cores, the simulations are the slow part)
```

Or one part at a time: `analyze_plant_data.py` (seconds), `run_scenarios.py` (simulations), `validate.py`, `make_figures.py`.

## Files

```
bsm1/asm1.py              ASM1 kinetics: 13 states, 8 processes, temperature correction
bsm1/plant.py             tanks + Takács clarifier + PI controllers, ODE right-hand side, solver
bsm1/kpi.py               benchmark indicators: aeration/pumping energy, EQ index, limit violations, CO₂
analyze_plant_data.py     Part A, real Melbourne data
run_scenarios.py          Parts B/C, all simulation scenarios (parallel)
validate.py               Part B, comparison with published BSM1 results
make_figures.py           Part C figures
data/                     both public data sets + data/README.md (sources, columns, units)
results/                  figures (PNG), scenarios.csv, validation.csv, summaries (JSON), time series
REPORT.md                 short technical report
```

## Simplifications

- Ideal sensors (no noise or delay), so the closed-loop numbers differ slightly from the official ones (TN violation time −4 %).
- Dry weather only (no rain or storm events), BSM1 plant layout, not the Melbourne plant itself.
- Aeration energy uses the BSM1 formula (fixed 1.8 kg O₂/kWh blower efficiency). CO₂ uses the German grid mix 2024 (363 g/kWh, Umweltbundesamt).
- The Melbourne analysis is correlational; the data has no sub-metering of the blowers.

## References

- Alex, J., Benedetti, L., Copp, J., et al. (2008). *Benchmark Simulation Model no. 1 (BSM1)*. Dept. of Industrial Electrical Engineering and Automation, Lund University, LTH-IEA-7229.
- Henze, M., Grady, C. P. L., Gujer, W., Marais, G. v. R., Matsuo, T. (1987). *Activated Sludge Model No. 1*. IAWPRC Scientific and Technical Report No. 1.
- Takács, I., Patry, G. G., Nolasco, D. (1991). A dynamic model of the clarification–thickening process. *Water Research* 25(10), 1263–1271.
- Bagherzadeh, F. (2021). *Full Scale Wastewater Treatment Plant Data*. Mendeley Data, V1, doi:10.17632/pprkvz3vbd.1 (CC BY 4.0).
- Bagherzadeh, F., Shojaei Nouri, A., Mehrani, M. J., Thennadil, S. (2021). Prediction of energy consumption and evaluation of affecting factors in a full-scale WWTP using a machine learning approach. *Process Safety and Environmental Protection* 154, 458–466.
- Umweltbundesamt (2025). CO₂-Emissionen pro Kilowattstunde Strom 2024: 363 g/kWh.
- BSM1 influent file taken from QSDsan (NCSA licence), github.com/QSD-Group/QSDsan.
