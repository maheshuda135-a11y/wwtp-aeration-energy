# Data used in this project

Both data sets are public. I did not create or change any of the measured values.

## 1. `melbourne_etp_2014_2019.csv`: real plant data

- **What:** daily operating data of the Eastern Treatment Plant (ETP), Melbourne, Australia, Jan 2014 to Jun 2019 (1,382 days). The plant treats about 330 million litres of sewage a day, roughly half of Melbourne's sewage.
- **Source:** Bagherzadeh, F. (2021). *Full Scale Wastewater Treatment Plant Data*. Mendeley Data, V1. doi:[10.17632/pprkvz3vbd.1](https://doi.org/10.17632/pprkvz3vbd.1). Licence: CC BY 4.0. It combines open data from Melbourne Water with weather data from Melbourne Airport.
- **Paper that used it:** Bagherzadeh, F., Shojaei Nouri, A., Mehrani, M. J., Thennadil, S. (2021). Prediction of energy consumption and evaluation of affecting factors in a full-scale WWTP using a machine learning approach. *Process Safety and Environmental Protection* 154, 458–466. doi:[10.1016/j.psep.2021.08.040](https://doi.org/10.1016/j.psep.2021.08.040).

| Column | Meaning | Unit |
|---|---|---|
| avg_inflow, avg_outflow | average flow into / out of the plant | m³/s |
| total_grid | electricity taken from the grid that day | kWh/d |
| Am | ammonium nitrogen in raw sewage | mg/L |
| BOD, COD | biological / chemical oxygen demand of raw sewage | mg/L |
| TN | total nitrogen in raw sewage | mg/L |
| T, TM, Tm | mean / max / min air temperature | °C |
| SLP, H, PP, VV, V, VM, VG | pressure, humidity, rain, visibility, wind | various |
| year, month, day | date | – |

Cleaning: a few days have 0 for temperature or humidity, which means "missing" (a daily mean of 0 °C does not occur in Melbourne), so these are set to empty before analysis. Nothing else is changed.

## 2. `bsm1_inf_dry.tsv`: benchmark influent

- **What:** the official dry-weather influent of the IWA Benchmark Simulation Model No. 1 (BSM1): 14 days of sewage flow and composition every 15 minutes, with the typical daily and weekend pattern.
- **Source:** Alex, J. et al. (2008). *Benchmark Simulation Model no. 1 (BSM1)*. Lund University, report LTH-IEA-7229. This copy is taken from the open-source package [QSDsan](https://github.com/QSD-Group/QSDsan) (file `_inf_dry_2006.tsv`, NCSA licence). Alkalinity is stored there as 84 (= 7 mol/m³ × 12) and is converted back to mol/m³ when loaded.
