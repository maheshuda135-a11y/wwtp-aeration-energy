"""Part C figures: energy vs effluent quality for the aeration control scenarios."""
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
apply_style()

MAIN = {
    "S0_open_loop": "S0\nfixed air",
    "S1_bsm1_default": "S1\nbenchmark",
    "S2_DO_all_2.0": "S2\nO₂ 2.0",
    "S3_DO_all_1.0": "S3\nO₂ 1.0",
    "S4_ammonia_based": "S4\nNH₄-based",
}


def main():
    sc = pd.read_csv(RES / "scenarios.csv", index_col="scenario")
    ref = sc.loc["S1_bsm1_default"]
    summary = {}

    # C1: aeration energy and effluent ammonia per strategy
    m = sc.loc[list(MAIN)]
    fig, ax = plt.subplots(1, 3, figsize=(12, 4.3))
    x = np.arange(len(m))
    cols = [COLORS[5], COLORS[1], COLORS[0], COLORS[4], COLORS[3]]
    ax[0].bar(x, m.AE, color=cols)
    for i, v in enumerate(m.AE):
        ax[0].text(i, v + 40, f"{v:,.0f}", ha="center", fontsize=8)
    ax[0].set_ylabel("Aeration energy (kWh/d)"); ax[0].set_title("Electricity for air blowers", loc="left")
    ax[1].bar(x, m.eff_S_NH, color=cols); ax[1].axhline(4, color=COLORS[2], ls="--", lw=1)
    ax[1].text(len(m) - 0.5, 4.1, "limit 4", color=COLORS[2], ha="right", fontsize=8)
    ax[1].set_ylabel("Effluent NH₄-N (mg/L, 7-day mean)"); ax[1].set_title("Ammonia left in clean water", loc="left")
    ax[2].bar(x, m.EQ / 1000, color=cols)
    ax[2].set_ylabel("Effluent quality index (1000 PU/d)"); ax[2].set_title("Overall pollution (lower = better)", loc="left")
    for a in ax:
        a.set_xticks(x, list(MAIN.values()), fontsize=8.5)
    fig.text(0.01, -0.03, "S0 no control · S1 benchmark default (O₂ control in tank 5 only) · "
             "S2/S3 O₂ control in all aerated tanks at 2.0 / 1.0 mg/L · S4 ammonia-based aeration control",
             fontsize=8, color="#555")
    fig.tight_layout(); fig.savefig(RES / "figC1_strategies.png"); plt.close(fig)

    # C2: trade-off curve, DO setpoint sweep vs ammonia-based control
    sw_names = ["SW_DO_all_0.5", "S3_DO_all_1.0", "SW_DO_all_1.5", "S2_DO_all_2.0", "SW_DO_all_2.5", "SW_DO_all_3.0"]
    sw = sc.loc[sw_names].copy()
    sw["sp"] = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    ab_names = ["AB_nh_1.0", "S4_ammonia_based", "AB_nh_2.0", "AB_nh_2.5", "AB_nh_3.0"]
    ab = sc.loc[ab_names].copy()
    ab["nh"] = [1.0, 1.5, 2.0, 2.5, 3.0]
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.5))
    ok = sw[sw.sp >= 1.0]
    for a_, col_y, ylab, title in [(ax[0], "eff_S_NH", "Effluent NH₄-N (mg/L, 7-day mean)", "Energy vs ammonium"),
                                   (ax[1], "EQ", "Effluent quality index (PU/d, lower = cleaner)", "Energy vs overall pollution")]:
        a_.plot(ok.AE, ok[col_y], "o-", color=COLORS[0], lw=2, label="fixed O₂ setpoint (label = mg/L)")
        for _, r in ok.iterrows():
            a_.annotate(f"{r.sp:.1f}", (r.AE, r[col_y]), textcoords="offset points", xytext=(4, 5), fontsize=8,
                        color=COLORS[0])
        a_.plot(ab.AE, ab[col_y], "s-", color=COLORS[3], lw=2, label="ammonia-based (label = NH₄ target)")
        for _, r in ab.iterrows():
            a_.annotate(f"{r.nh:.1f}", (r.AE, r[col_y]), textcoords="offset points", xytext=(4, -11), fontsize=8,
                        color=COLORS[3])
        a_.plot(ref.AE, ref[col_y], "D", ms=8, color=COLORS[1], label="benchmark default (S1)")
        a_.set_xlabel("Aeration energy (kWh/d)"); a_.set_ylabel(ylab)
        a_.set_title(title + " (down-left is better)", loc="left")
    ax[0].axhline(4, color=COLORS[2], ls="--", lw=1)
    ax[0].legend(loc="upper right", fontsize=8)
    fig.text(0.01, -0.02, "O₂ setpoint 0.5 mg/L is not shown: nitrification collapses "
             f"(effluent NH₄-N {sc.loc['SW_DO_all_0.5'].eff_S_NH:.0f} mg/L).", fontsize=8, color="#555")
    fig.tight_layout(); fig.savefig(RES / "figC2_tradeoff.png"); plt.close(fig)

    # C3: time series, fixed DO 2.0 vs ammonia-based control (2 days)
    a = pd.read_csv(RES / "timeseries_S2_DO_all_2.0.csv")
    b = pd.read_csv(RES / "timeseries_S4_ammonia_based.csv")
    win = lambda d: d[(d.t >= 22) & (d.t <= 24)]
    a, b = win(a), win(b)
    fig, ax = plt.subplots(3, 1, figsize=(9, 7), sharex=True)
    ax[0].plot(a.t - 21, a.S_NH_in, color=COLORS[5]); ax[0].set_ylabel("Influent NH₄-N\n(mg/L)")
    ax[0].set_title("Two days of the dynamic run: the controller follows the daily load", loc="left")
    ax[1].plot(a.t - 21, a.do_sp, color=COLORS[0], label="S2 fixed 2.0")
    ax[1].plot(b.t - 21, b.do_sp, color=COLORS[3], label="S4 ammonia-based")
    ax[1].set_ylabel("Oxygen setpoint\n(mg/L)"); ax[1].legend(loc="upper right", ncol=2)
    ax[2].plot(a.t - 21, a.S_NH, color=COLORS[0]); ax[2].plot(b.t - 21, b.S_NH, color=COLORS[3])
    ax[2].axhline(4, color=COLORS[2], ls="--", lw=1)
    ax[2].set_ylabel("Effluent NH₄-N\n(mg/L)"); ax[2].set_xlabel("Day of evaluation week")
    fig.tight_layout(); fig.savefig(RES / "figC3_control_timeseries.png"); plt.close(fig)

    # C4: temperature effect
    temps = [10, 15, 20]
    rows = {"S2 oxygen control 2.0 mg/L": ["T10_DO_all_2.0", "S2_DO_all_2.0", "T20_DO_all_2.0"],
            "S4 ammonia-based control": ["T10_ammonia_based", "S4_ammonia_based", "T20_ammonia_based"]}
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
    for (lab, names), col in zip(rows.items(), [COLORS[0], COLORS[3]]):
        t = sc.loc[names]
        ax[0].plot(temps, t.AE, "o-", color=col, lw=2, label=lab)
        ax[1].plot(temps, t.eff_S_NH, "o-", color=col, lw=2, label=lab)
    w = sc.loc["T10_DO_all_2.0_Qw250"]
    ax[0].plot(10, w.AE, "^", ms=11, color=COLORS[1], label="10 °C, less sludge wasted (longer sludge age)")
    ax[1].plot(10, w.eff_S_NH, "^", ms=11, color=COLORS[1])
    ax[1].axhline(4, color=COLORS[2], ls="--", lw=1)
    ax[0].set_xlabel("Water temperature (°C)"); ax[0].set_ylabel("Aeration energy (kWh/d)")
    ax[1].set_xlabel("Water temperature (°C)"); ax[1].set_ylabel("Effluent NH₄-N (mg/L)")
    ax[0].legend(loc="lower right", fontsize=8); ax[0].set_title("Energy needed", loc="left")
    ax[1].set_title("Cold water: nitrifying bacteria slow down", loc="left")
    fig.tight_layout(); fig.savefig(RES / "figC4_temperature.png"); plt.close(fig)

    # key numbers
    for k in list(MAIN) + sw_names + ab_names + [n for v in rows.values() for n in v if n.startswith("T")] + ["T10_DO_all_2.0_Qw250", "T10_DO_all_2.0_Qw300"]:
        r = sc.loc[k]
        summary[k] = dict(AE=round(r.AE), PE=round(r.PE), EQ=round(r.EQ), eff_S_NH=round(r.eff_S_NH, 2),
                          eff_N_tot=round(r.eff_N_tot, 2), viol_S_NH_pct=round(r.viol_S_NH_pct, 1),
                          viol_N_tot_pct=round(r.viol_N_tot_pct, 1),
                          AE_vs_S1_pct=round(100 * (r.AE / ref.AE - 1), 1),
                          CO2_t_per_year=round(r.CO2_kg_d * 365 / 1000))
    (RES / "scenario_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
