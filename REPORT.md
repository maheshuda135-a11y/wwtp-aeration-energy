# Report: aeration energy in a wastewater treatment plant

Venkata Mahesh Uda · independent project · December 2026

## 1. Aim

Quantify how aeration control and water temperature affect the electricity use and effluent quality of an activated sludge plant, using a validated dynamic model, and compare the model's picture with real operating data from a large plant.

## 2. Methods

**Plant model (Part B).** The BSM1 plant (Alex et al. 2008): two anoxic tanks (2 × 1000 m³), three aerated tanks (3 × 1333 m³), and a secondary clarifier (1500 m², 4 m, 10 layers). Internal recycle Qa = 55,338 m³/d, return sludge Qr = 18,446 m³/d, waste sludge Qw = 385 m³/d. Biology: ASM1 (13 states, 8 processes, BSM1 parameters at 15 °C, Arrhenius-type temperature correction k = k₁₅·θ^(T−15)). Clarifier: Takács double-exponential settling velocity. Each tank is a CSTR mass balance, giving 150 coupled ODEs (with the controller states), solved with SciPy's implicit BDF method and a supplied Jacobian sparsity pattern.

**Controllers.** PI controllers with back-calculation anti-windup. Oxygen loop: kLa manipulated, K = 25 d⁻¹/(g/m³), Ti = 0.002 d. Nitrate loop: Qa manipulated to keep 1 g N/m³ in tank 2, K = 10,000, Ti = 0.025 d (BSM1 defaults). Ammonia-based aeration control (ABAC): an outer PI loop (K = 0.6, Ti = 0.05 d) sets the oxygen setpoint (0.3–3.0 g/m³) from the NH₄-N at the end of tank 5.

**Protocol and indicators.** Steady state with constant influent, then 28 days of the BSM1 dry-weather influent (14-day file repeated, 15-min resolution); indicators averaged over the last 7 days: aeration energy AE = S_O,sat/(1.8·1000)·Σ V_i·kLa_i, pumping energy PE = 0.004·Qa + 0.008·Qr + 0.05·Qw, effluent quality index EQ, flow-weighted effluent concentrations, and the share of time above the limits (TN 18, NH₄-N 4 mg/L). CO₂ = (AE + PE) × 363 g/kWh.

**Real data (Part A).** Melbourne Eastern Treatment Plant, daily data Jan 2014 – Jun 2019 (1,382 days): inflow, grid electricity, influent COD/BOD/TN/NH₄, weather. Specific energy, seasonal means, and an ordinary least squares regression of daily electricity on inflow, influent TN and air temperature, tested with leave-one-year-out cross-validation.

## 3. Results

### 3.1 Validation

![validation](results/figB1_validation.png)

All 59 steady-state concentrations of the open-loop benchmark are reproduced within 0.01 % (e.g. effluent NH₄-N 1.733 vs 1.7334 g/m³, effluent TSS 12.497 vs 12.4969 g/m³). In the dynamic run, AE, EQ, NH₄-N and TN deviate by at most 0.3 % from the published results. The only larger difference is the time above the TN limit in closed loop (17.6 vs 18.3 %), explained by the ideal sensors used here.

### 3.2 Aeration control strategies

![strategies](results/figC1_strategies.png)

Moving from the benchmark default (oxygen controlled in tank 5 only, tanks 3–4 at fixed kLa = 240 d⁻¹) to oxygen control in all three aerated tanks at the same 2.0 mg/L reduces AE from 3,697 to 3,525 kWh/d (−4.6 %), with slightly better effluent (EQ 6,073 vs 6,114). Fixed aeration in tanks 3–4 over-aerates at night when the load is low, which the controllers avoid.

![tradeoff](results/figC2_tradeoff.png)

Sweeping the oxygen setpoint gives a clear trade-off: 1.5 mg/L saves 13.7 % but the share of time above the NH₄ limit rises from 17 % to 26 %, while 3.0 mg/L costs 17 % more energy for little gain. At 0.5 mg/L nitrification collapses (NH₄-N 34 mg/L). Ammonia-based control lies on a different curve: for the same ammonium it needs more air than a fixed setpoint at 15 °C, but it gives the lowest EQ and total N, because low oxygen in low-load hours improves denitrification.

![timeseries](results/figC3_control_timeseries.png)

The time series shows why the energy saving at 15 °C is small: the ammonium peaks each afternoon push the ABAC setpoint to its upper limit, so the plant aerates fully exactly when the fixed-setpoint plant also does; the plant is close to its nitrification capacity.

### 3.3 Temperature and sludge age

![temperature](results/figC4_temperature.png)

At 20 °C, ammonia-based control saves 19 % AE against a fixed 2.0 mg/L (3,189 vs 3,947 kWh/d) with NH₄-N 1.7 mg/L. At 10 °C the nitrifiers (μ_A drops to 61 % of its 15 °C value) are washed out at the benchmark sludge age: NH₄-N 19 mg/L. Reducing waste sludge from 385 to 250 m³/d (longer sludge age, mixed liquor TSS about 5,000 instead of 3,600 g/m³) restores NH₄-N to 3.2 mg/L at +38 % aeration energy compared with the washed-out case. A further reduction is limited by the clarifier: at Qw = 150 m³/d the sludge blanket rises and effluent TSS increases to about 66 g/m³ (steady-state check).

### 3.4 Real plant data

![monthly](results/figA2_monthly_energy_vs_temperature.png)

Median specific energy is 0.75 kWh/m³ (11.9 kWh per kg influent N). Mean electricity is 287 MWh/d in winter (Jun–Aug) and 257 MWh/d in summer (Dec–Feb), +12 %, while the influent nitrogen load is 15 % lower in winter. Monthly means follow air temperature (−3.1 MWh/d per °C, R² = 0.58). Daily values are noisy: inflow, influent TN and temperature together explain only R² = 0.11 in sample and 0.06 in leave-one-year-out validation; temperature has the largest standardised effect (−11.6 MWh/d per standard deviation, against +7.1 for inflow).

## 4. Discussion

- The validated model shows that **where** oxygen is controlled matters as much as the setpoint: controlling all aerated zones is a no-regret measure (−4.6 % AE, same effluent).
- Lower setpoints and ammonia-based control save more energy **only when there is spare nitrification capacity** (warm water, low load). At design temperature, the gain is mostly better nitrogen removal, not lower energy.
- In cold water, keeping nitrification requires a longer sludge age, which costs aeration energy and is limited by clarifier capacity.
- The real Melbourne data shows higher electricity in winter despite lower nitrogen load. At a fixed sludge age the model predicts the opposite for aeration alone, so the winter increase is most likely caused by operating choices (longer sludge age, higher safety margins) and other consumers. This cannot be separated without sub-metered blower data; the Melbourne plant also includes tertiary treatment not covered by the model.

## 5. Limitations and next steps

Ideal sensors; dry weather only; constant blower efficiency; no N₂O emission model (ASM1 has no N₂O pathway); the Melbourne analysis is correlational and the plant layout differs from BSM1. Next steps: rain/storm influent, sensor noise and delay, ASM-N₂O extension for direct emissions, and calibrating the model to a real plant with sub-metered data.
