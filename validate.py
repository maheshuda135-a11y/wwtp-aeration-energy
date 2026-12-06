"""Part B: check the model against the published BSM1 reference results.

Reference values: Alex et al. (2008), BSM1 report LTH-IEA-7229, Appendix 4 (open loop,
steady state and dynamic dry weather) and Appendix 5 (default closed loop, dynamic).
Run run_scenarios.py first (it provides the dynamic results S0 and S1).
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
from bsm1 import plant, asm1  # noqa: E402
from bsm1.style import apply_style, COLORS  # noqa: E402

RES = ROOT / "results"
apply_style()

# Open-loop steady state, tanks 1-5 (Alex et al. 2008, Appendix 4)
REF_SS = {
    "S_S":  [2.8082, 1.4588, 1.1495, 0.99532, 0.88949],
    "X_I":  [1149.1183, 1149.1182, 1149.1182, 1149.1182, 1149.1182],
    "X_S":  [82.1349, 76.3862, 64.8549, 55.694, 49.3056],
    "X_BH": [2551.7631, 2553.3824, 2557.1288, 2559.18, 2559.341],
    "X_BA": [148.3886, 148.3083, 148.9404, 149.5262, 149.7963],
    "X_P":  [448.8459, 449.5167, 450.4123, 451.3087, 452.2051],
    "S_O":  [0.0042984, 6.3132e-05, 1.7184, 2.4289, 0.49094],
    "S_NO": [5.3699, 3.6619, 6.5408, 9.299, 10.4152],
    "S_NH": [7.9179, 8.3445, 5.548, 2.9674, 1.7334],
    "S_ND": [1.2166, 0.88207, 0.82889, 0.76679, 0.68828],
    "X_ND": [5.2849, 5.0291, 4.3924, 3.879, 3.5272],
    "S_ALK": [4.9277, 5.0802, 4.6748, 4.2935, 4.1256],
}
REF_EFF_TSS = 12.4969
# Dynamic dry weather, evaluation days 7-14 (Appendix 4 open loop, Appendix 5 closed loop)
REF_DYN = {
    "S0_open_loop":    dict(AE=3341.3867, PE=388.17, EQ=6690.1066, eff_S_NH=4.7589, eff_N_tot=15.5686,
                            viol_S_NH_pct=62.5, viol_N_tot_pct=8.1845),
    "S1_bsm1_default": dict(AE=3698.3438, PE=241.0305, EQ=6123.0182, eff_S_NH=2.5392, eff_N_tot=16.9245,
                            viol_S_NH_pct=17.1131, viol_N_tot_pct=18.3036),
}


def main():
    c = plant.Config()
    y = plant.steady_state(c)
    C, X, S, I = plant.split(y)
    rows = []
    for name, ref in REF_SS.items():
        for k in range(5):
            rows.append(dict(kind="steady state", variable=f"{name} tank {k+1}",
                             reference=ref[k], model=C[k, asm1.IDX[name]]))
    rows.append(dict(kind="steady state", variable="effluent TSS", reference=REF_EFF_TSS, model=X[0]))
    sc = pd.read_csv(RES / "scenarios.csv", index_col="scenario")
    for scen, ref in REF_DYN.items():
        for k, v in ref.items():
            rows.append(dict(kind=f"dynamic {scen}", variable=k, reference=v, model=sc.loc[scen, k]))
    df = pd.DataFrame(rows)
    df["rel_dev_pct"] = 100 * (df.model - df.reference) / df.reference.abs()
    df.to_csv(RES / "validation.csv", index=False, float_format="%.5g")

    ss = df[df.kind == "steady state"]
    big = ss[ss.reference.abs() > 0.01]   # skip near-zero oxygen values where % is meaningless
    dyn = df[df.kind != "steady state"]
    summary = dict(
        steady_state_values=int(len(ss)),
        steady_state_max_abs_dev_pct=float(big.rel_dev_pct.abs().max()),
        dynamic_max_abs_dev_pct=float(dyn.rel_dev_pct.abs().max()),
        dynamic=dyn[["kind", "variable", "reference", "model", "rel_dev_pct"]].round(4).to_dict("records"),
    )
    (RES / "validation_summary.json").write_text(json.dumps(summary, indent=2))

    # parity plot
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.4))
    v = big
    ax[0].loglog(v.reference, v.model, "o", ms=5, color=COLORS[0], alpha=0.8)
    lim = [v.reference.min() * 0.5, v.reference.max() * 2]
    ax[0].plot(lim, lim, "k--", lw=1)
    ax[0].set_xlabel("Published BSM1 value (g/m³)"); ax[0].set_ylabel("This model (g/m³)")
    ax[0].set_title(f"Steady state: {len(v)} concentrations, max deviation < 0.01 %",
                    loc="left")
    labels = {"AE": "Aeration energy", "PE": "Pumping energy", "EQ": "Effluent quality index",
              "eff_S_NH": "Effluent NH₄-N", "eff_N_tot": "Effluent total N",
              "viol_S_NH_pct": "NH₄ limit violated (time)", "viol_N_tot_pct": "TN limit violated (time)"}
    keys = list(labels)
    xpos = np.arange(len(keys))
    for j, (scen, lab, col) in enumerate([("S0_open_loop", "open loop", COLORS[0]),
                                          ("S1_bsm1_default", "default control", COLORS[1])]):
        dev = [dyn[(dyn.kind == f"dynamic {scen}") & (dyn.variable == k)].rel_dev_pct.iloc[0] for k in keys]
        ax[1].barh(xpos + (j - 0.5) * 0.38, dev, height=0.38, color=col, label=lab)
    ax[1].set_yticks(xpos, [labels[k] for k in keys]); ax[1].invert_yaxis()
    ax[1].axvline(0, color="k", lw=0.8)
    ax[1].set_xlabel("Deviation from published result (%)")
    ax[1].set_xlim(-5, 5)
    ax[1].legend(loc="lower right")
    ax[1].set_title("Dynamic dry-weather run (7-day averages)", loc="left")
    fig.tight_layout(); fig.savefig(RES / "figB1_validation.png"); plt.close(fig)
    print(json.dumps({k: v for k, v in summary.items() if k != "dynamic"}, indent=2))
    print(dyn[["kind", "variable", "reference", "model", "rel_dev_pct"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
