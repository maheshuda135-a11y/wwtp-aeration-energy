"""Part A: what drives the electricity use of a real large wastewater treatment plant?

Data: Melbourne Eastern Treatment Plant (ETP), daily, Jan 2014 - Jun 2019 (1382 days).
Bagherzadeh, F. (2021). Full Scale Wastewater Treatment Plant Data. Mendeley Data, V1,
doi:10.17632/pprkvz3vbd.1 (CC BY 4.0). Units from Bagherzadeh et al. (2021), PSEP 154, 458-466.
    avg_inflow  m3/s      total_grid  kWh/d (daily grid electricity)
    Am, BOD, COD, TN  mg/L (raw influent)      T, TM, Tm  air temperature degC
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from bsm1.style import apply_style, COLORS  # noqa: E402

RES = ROOT / "results"
RES.mkdir(exist_ok=True)
apply_style()


def load():
    d = pd.read_csv(ROOT / "data" / "melbourne_etp_2014_2019.csv")
    d["date"] = pd.to_datetime(d[["year", "month", "day"]])
    # weather columns use 0 for "missing" on a few days (a 0 degC daily mean in Melbourne is not plausible)
    for col in ["T", "TM", "Tm", "H"]:
        d.loc[d[col] == 0, col] = np.nan
    d["Q"] = d["avg_inflow"] * 86400                  # m3/d
    d["E"] = d["total_grid"] / 1000                   # MWh/d
    d["SEC"] = d["total_grid"] / d["Q"]               # kWh per m3 treated
    d["N_load"] = d["TN"] * d["Q"] / 1e6              # t N/d
    d["COD_load"] = d["COD"] * d["Q"] / 1e6           # t COD/d
    d["kWh_per_kgN"] = d["total_grid"] / (d["N_load"] * 1000)
    return d


def ols(X, y):
    """Ordinary least squares with standard errors (plain numpy)."""
    X1 = np.column_stack([np.ones(len(X)), X])
    beta, *_ = np.linalg.lstsq(X1, y, rcond=None)
    resid = y - X1 @ beta
    dof = len(y) - X1.shape[1]
    s2 = resid @ resid / dof
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X1.T @ X1)))
    r2 = 1 - resid @ resid / ((y - y.mean()) @ (y - y.mean()))
    return beta, se, r2


def blocked_cv_r2(X, y, years):
    """Leave-one-year-out cross-validation: train on the other years, test on the held-out year."""
    pred = np.full(len(y), np.nan)
    for yr in np.unique(years):
        tr, te = years != yr, years == yr
        beta, *_ = ols(X[tr], y[tr])
        pred[te] = np.column_stack([np.ones(te.sum()), X[te]]) @ beta
    return 1 - np.sum((y - pred) ** 2) / np.sum((y - y.mean()) ** 2)


def main():
    d = load()
    summary = {}

    # ---------- key numbers ----------
    summary["days"] = int(len(d))
    summary["period"] = f"{d.date.min():%Y-%m-%d} to {d.date.max():%Y-%m-%d}"
    summary["mean_inflow_m3_d"] = float(d.Q.mean())
    summary["mean_energy_MWh_d"] = float(d.E.mean())
    summary["median_SEC_kWh_m3"] = float(d.SEC.median())
    summary["median_kWh_per_kgN"] = float(d.kWh_per_kgN.median())
    summary["mean_influent_mg_L"] = {k: float(d[k].mean()) for k in ["COD", "BOD", "TN", "Am"]}

    # ---------- seasonality ----------
    m = d.groupby("month").agg(E=("E", "mean"), T=("T", "mean"), SEC=("SEC", "mean"),
                               Q=("Q", "mean"), N_load=("N_load", "mean"))
    winter = d[d.month.isin([6, 7, 8])]
    summer = d[d.month.isin([12, 1, 2])]
    summary["winter_JJA_MWh_d"] = float(winter.E.mean())
    summary["summer_DJF_MWh_d"] = float(summer.E.mean())
    summary["winter_vs_summer_pct"] = float(100 * (winter.E.mean() / summer.E.mean() - 1))
    summary["winter_vs_summer_N_load_pct"] = float(100 * (winter.N_load.mean() / summer.N_load.mean() - 1))

    # ---------- regression: energy ~ flow + N load + temperature ----------
    r = d.dropna(subset=["T"]).copy()
    feats = ["Q", "TN", "T"]
    X = r[feats].to_numpy()
    Xs = (X - X.mean(0)) / X.std(0)              # standardised, so coefficients are comparable
    y = r.E.to_numpy()
    beta, se, r2 = ols(Xs, y)
    beta_raw, se_raw, _ = ols(X, y)
    summary["regression"] = dict(
        target="daily electricity, MWh/d", n=int(len(r)), R2_in_sample=float(r2),
        R2_leave_one_year_out=float(blocked_cv_r2(Xs, y, r.year.to_numpy())),
        standardised_effect_MWh_per_1SD={f: [float(beta[i + 1]), float(se[i + 1])] for i, f in enumerate(feats)},
        raw_slope={"MWh/d per 1000 m3/d": float(beta_raw[1] * 1000),
                   "MWh/d per mg/L TN": float(beta_raw[2]),
                   "MWh/d per degC": float(beta_raw[3])},
        note="Daily data are autocorrelated, so the standard errors are optimistic; read signs and sizes, not p-values.")
    # temperature-only model, monthly means (removes day-to-day noise)
    bm, sm, r2m = ols(m[["T"]].to_numpy(), m.E.to_numpy())
    summary["monthly_E_vs_T"] = dict(slope_MWh_per_degC=float(bm[1]), R2=float(r2m))

    # ---------- figures ----------
    # A1: daily energy and inflow over time
    fig, ax = plt.subplots(2, 1, figsize=(9, 5.2), sharex=True)
    ax[0].plot(d.date, d.E, ".", ms=2, color=COLORS[0], alpha=0.35, label="daily")
    ax[0].plot(d.set_index("date").E.rolling("30D").mean(), color=COLORS[0], lw=1.8, label="30-day mean")
    ax[0].set_ylabel("Electricity (MWh/d)")
    ax[0].legend(loc="lower right", ncol=2)
    ax[1].plot(d.date, d.Q / 1000, ".", ms=2, color=COLORS[1], alpha=0.35)
    ax[1].plot(d.set_index("date").Q.rolling("30D").mean() / 1000, color=COLORS[1], lw=1.8)
    ax[1].set_ylabel("Inflow (1000 m³/d)")
    ax[1].set_ylim(150, 900)
    ax[0].set_title("Melbourne Eastern Treatment Plant, 2014–2019 (real data)", loc="left")
    fig.tight_layout(); fig.savefig(RES / "figA1_plant_timeseries.png"); plt.close(fig)

    # A2: monthly electricity vs air temperature
    fig, ax1 = plt.subplots(figsize=(8, 4.2))
    months = np.arange(1, 13)
    ax1.plot(months, m.E, "o-", color=COLORS[0], lw=2.2, label="electricity")
    ax1.set_ylabel("Mean electricity (MWh/d)", color=COLORS[0])
    ax1.set_xticks(months, ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"])
    ax2 = ax1.twinx()
    ax2.plot(months, m["T"], "o-", color=COLORS[2], lw=2, label="air temperature")
    ax2.set_ylabel("Mean air temperature (°C)", color=COLORS[2])
    ax2.grid(False)
    ax1.set_title(f"Electricity is highest in the cold months: winter +{summary['winter_vs_summer_pct']:.0f} % vs summer",
                  loc="left")
    fig.tight_layout(); fig.savefig(RES / "figA2_monthly_energy_vs_temperature.png"); plt.close(fig)

    # A3: daily electricity vs temperature, coloured by N load
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.scatter(r["T"], r.E, s=8, color=COLORS[0], alpha=0.45)
    tt = np.linspace(r["T"].min(), r["T"].max(), 50)
    b1, _, r2_t = ols(r[["T"]].to_numpy(), y)
    summary["daily_E_vs_T"] = dict(slope_MWh_per_degC=float(b1[1]), R2=float(r2_t))
    ax.plot(tt, b1[0] + b1[1] * tt, color="k", lw=1.5, label=f"trend: {b1[1]:.1f} MWh/d per °C")
    ax.set_xlabel("Daily mean air temperature (°C)"); ax.set_ylabel("Electricity (MWh/d)")
    ax.legend(loc="upper right")
    ax.set_title(f"Each dot is one day: noisy, but colder days use more electricity (R² = {r2_t:.2f})", loc="left")
    fig.tight_layout(); fig.savefig(RES / "figA3_energy_vs_temperature_scatter.png"); plt.close(fig)

    (RES / "plant_data_summary.json").write_text(json.dumps(summary, indent=2))
    m.round(3).to_csv(RES / "plant_data_monthly.csv")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
