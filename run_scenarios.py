"""Part B + C: validate the BSM1 model and run aeration/energy scenarios.

Benchmark protocol (Alex et al. 2008): steady state with constant influent,
then 28 days of the dry-weather influent (14-day file repeated), evaluate days 21-28.
Results go to results/scenarios.csv and results/timeseries_<name>.csv.
Runtime: about 3-4 min per scenario; runs on all CPU cores.
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from bsm1 import plant, kpi  # noqa: E402

RES = ROOT / "results"
RES.mkdir(exist_ok=True)


def o2_saturation(T):
    """Oxygen solubility in clean water, g/m3 (Benson & Krause fit, 1 atm)."""
    Tk = T + 273.15
    ln_c = (-139.34411 + 1.575701e5 / Tk - 6.642308e7 / Tk**2
            + 1.243800e10 / Tk**3 - 8.621949e11 / Tk**4)
    return np.exp(ln_c)


def at_temperature(c, T):
    """BSM1 uses S_O_sat = 8 g/m3 at 15 degC; scale it with clean-water solubility."""
    return replace(c, T=T, S_O_sat=8.0 * o2_saturation(T) / o2_saturation(15.0))


BASE = plant.Config()
DO3 = dict(do_tanks=(2, 3, 4))       # DO controlled in all three aerated tanks
SCENARIOS = {
    "S0_open_loop":        BASE,
    "S1_bsm1_default":     replace(BASE, do_tanks=(4,), no_ctrl=True),
    "S2_DO_all_2.0":       replace(BASE, **DO3, do_sp=2.0, no_ctrl=True),
    "S3_DO_all_1.0":       replace(BASE, **DO3, do_sp=1.0, no_ctrl=True),
    "S4_ammonia_based":    replace(BASE, **DO3, nh_ctrl=True, nh_sp=1.5, do_sp=1.5, no_ctrl=True),
}
for sp in [0.5, 1.5, 2.5, 3.0]:
    SCENARIOS[f"SW_DO_all_{sp}"] = replace(BASE, **DO3, do_sp=sp, no_ctrl=True)
for T in [10.0, 20.0]:
    SCENARIOS[f"T{int(T)}_DO_all_2.0"] = at_temperature(SCENARIOS["S2_DO_all_2.0"], T)
    SCENARIOS[f"T{int(T)}_ammonia_based"] = at_temperature(SCENARIOS["S4_ammonia_based"], T)
# Ammonia-based control with different ammonium targets (to draw its trade-off curve)
for nh in [1.0, 2.0, 2.5, 3.0]:
    SCENARIOS[f"AB_nh_{nh}"] = replace(SCENARIOS["S4_ammonia_based"], nh_sp=nh)
# Winter fix: waste less sludge (longer sludge age) so the slow nitrifiers are not washed out
for qw in [300.0, 250.0]:
    SCENARIOS[f"T10_DO_all_2.0_Qw{int(qw)}"] = replace(SCENARIOS["T10_DO_all_2.0"], Qw=qw)


def run(name):
    c = SCENARIOS[name]
    t0 = time.time()
    td, Cd, Qd = kpi.load_bsm1_influent(ROOT / "data" / "bsm1_inf_dry.tsv")
    inf = kpi.interp_influent(td, Cd, Qd, period=14.0)
    y0 = plant.steady_state(c)
    sol = plant.simulate(c, inf, 28.0, y0=y0, t_eval=np.arange(21 * 96, 28 * 96 + 1) / 96)
    ts = kpi.time_series(sol, c, inf)
    out, ts = kpi.evaluate(ts, c)
    ts.to_csv(RES / f"timeseries_{name}.csv", index=False, float_format="%.5g")
    out = {k: float(v) for k, v in out.items()}
    out.update(scenario=name, T=c.T, do_sp=c.do_sp if c.do_tanks else np.nan, runtime_s=time.time() - t0)
    (RES / "runs").mkdir(exist_ok=True)
    (RES / "runs" / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(f"{name}: AE={out['AE']:.0f} kWh/d  EQ={out['EQ']:.0f}  NH4={out['eff_S_NH']:.2f}  "
          f"TN={out['eff_N_tot']:.2f}  ({out['runtime_s']:.0f} s)", flush=True)
    return out


def reevaluate(name):
    """Recompute the KPIs of a finished run from its saved time series (no new simulation)."""
    c = SCENARIOS[name]
    ts = pd.read_csv(RES / f"timeseries_{name}.csv")
    out, _ = kpi.evaluate(ts.drop(columns=["AE", "PE"], errors="ignore"), c)
    old = json.loads((RES / "runs" / f"{name}.json").read_text())
    old.update({k: float(v) for k, v in out.items()})
    (RES / "runs" / f"{name}.json").write_text(json.dumps(old, indent=1))


def collect():
    """Gather every finished run into results/scenarios.csv."""
    rows = [json.loads(f.read_text()) for f in sorted((RES / "runs").glob("*.json"))]
    df = pd.DataFrame(rows).set_index("scenario")
    df.to_csv(RES / "scenarios.csv", float_format="%.5g")
    return df


if __name__ == "__main__":
    if sys.argv[1:2] == ["--reevaluate"]:
        for n in SCENARIOS:
            reevaluate(n)
        print(collect()[["AE", "eff_S_NH", "viol_S_NH_pct", "viol_N_tot_pct"]].round(2))
        sys.exit()
    names = sys.argv[1:] or list(SCENARIOS)
    with ProcessPoolExecutor(max_workers=4) as ex:
        list(ex.map(run, names))
    df = collect()
    print(df[["AE", "PE", "EQ", "eff_S_NH", "eff_N_tot", "viol_S_NH_pct", "viol_N_tot_pct"]].round(2))
