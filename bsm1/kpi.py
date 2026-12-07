"""Benchmark performance indicators (Alex et al. 2008, BSM1 evaluation criteria)."""
import numpy as np
import pandas as pd

from . import asm1, plant

LIMITS = dict(N_tot=18.0, COD=100.0, S_NH=4.0, TSS=30.0, BOD5=10.0)  # g/m3, BSM1 effluent limits
EQ_WEIGHTS = dict(SS=2.0, COD=1.0, TKN=30.0, NO=10.0, BOD5=2.0)


def load_bsm1_influent(path):
    """BSM1 dry-weather influent, 14 days at 15-min resolution.

    The file stores alkalinity as 84 (= 7 mol/m3 x 12); it is converted back to mol/m3.
    Columns not in the file (X_BA, X_P, S_O, S_NO) are zero, as in the benchmark.
    """
    df = pd.read_csv(path, sep="\t")
    t = df["t"].to_numpy()
    C = np.zeros((len(df), asm1.N_STATES))
    for name in ["S_I", "S_S", "X_I", "X_S", "X_BH", "S_NH", "S_ND", "X_ND"]:
        C[:, asm1.IDX[name]] = df[name]
    C[:, asm1.IDX["S_ALK"]] = df["S_ALK"] / 12.0
    Q = df["Q"].to_numpy()
    return t, C, Q


def interp_influent(t_data, C_data, Q_data, period=None):
    """Linear interpolation of the influent; optional repetition with a given period (d)."""
    t_data = np.asarray(t_data, float)
    CQ = np.column_stack([C_data, Q_data])
    def f(t):
        tt = t % period if period else t
        k = int(np.clip(np.searchsorted(t_data, tt) - 1, 0, len(t_data) - 2))
        w = (tt - t_data[k]) / (t_data[k + 1] - t_data[k])
        row = CQ[k] + w * (CQ[k + 1] - CQ[k])
        return row[:-1], float(row[-1])
    return f


def effluent_quantities(Ce, p=asm1.PARAMS):
    S_I, S_S, X_I, X_S, X_BH, X_BA, X_P, S_O, S_NO, S_NH, S_ND, X_ND, S_ALK = Ce.T
    TSS = asm1.TSS_FACTOR * (X_I + X_S + X_BH + X_BA + X_P)
    COD = S_I + S_S + X_I + X_S + X_BH + X_BA + X_P
    BOD5 = 0.25 * (S_S + X_S + (1 - p["f_P"]) * (X_BH + X_BA))
    TKN = S_NH + S_ND + X_ND + p["i_XB"] * (X_BH + X_BA) + p["i_XP"] * (X_P + X_I)
    return dict(TSS=TSS, COD=COD, BOD5=BOD5, TKN=TKN, S_NO=S_NO, S_NH=S_NH, N_tot=TKN + S_NO)


def time_series(sol, c, influent):
    rows = []
    for k, t in enumerate(sol.t):
        o = plant.outputs(t, sol.y[:, k], c, influent)
        rows.append(o)
    Ce = np.array([r["Ce"] for r in rows])
    Cu = np.array([r["Cu"] for r in rows])
    eff = effluent_quantities(Ce)
    ts = pd.DataFrame(dict(t=sol.t, Q0=[r["Q0"] for r in rows], Qe=[r["Qe"] for r in rows],
                           Qa=[r["Qa"] for r in rows], do_sp=[r["do_sp"] for r in rows],
                           **{f"KLa{i+1}": [r["KLa"][i] for r in rows] for i in range(5)},
                           **{f"S_O{i+1}": [r["C"][i, 7] for r in rows] for i in range(5)},
                           S_NO2=[r["C"][1, 8] for r in rows], S_NH5=[r["C"][4, 9] for r in rows],
                           **{k: v for k, v in eff.items()}))
    ts["TSS_w"] = asm1.TSS_FACTOR * Cu[:, asm1.TSS_COMPONENTS].sum(axis=1)
    ts["S_NH_in"] = [r["Cin"][asm1.IDX["S_NH"]] for r in rows]
    return ts


def _mean(ts, col):
    T = ts["t"].iloc[-1] - ts["t"].iloc[0]
    return np.trapezoid(ts[col], ts["t"]) / T


def evaluate(ts, c, grid_co2_kg_per_kwh=0.363):
    """KPIs averaged over the time window in ts.

    grid_co2_kg_per_kwh: German electricity mix, UBA estimate for 2024 (363 g CO2/kWh).
    """
    V = np.asarray(c.V)
    T = ts["t"].iloc[-1] - ts["t"].iloc[0]
    kla = np.column_stack([ts[f"KLa{i+1}"] for i in range(5)])
    ae_inst = c.S_O_sat / (1.8 * 1000) * (kla * V).sum(axis=1)       # kWh/d
    pe_inst = 0.004 * ts["Qa"] + 0.008 * c.Qr + 0.05 * c.Qw          # kWh/d
    ts = ts.assign(AE=ae_inst, PE=pe_inst)
    out = dict(AE=_mean(ts, "AE"), PE=_mean(ts, "PE"))
    # effluent quality index, kg pollution units / d
    eq = (EQ_WEIGHTS["SS"] * ts["TSS"] + EQ_WEIGHTS["COD"] * ts["COD"] + EQ_WEIGHTS["TKN"] * ts["TKN"]
          + EQ_WEIGHTS["NO"] * ts["S_NO"] + EQ_WEIGHTS["BOD5"] * ts["BOD5"]) * ts["Qe"] / 1000
    out["EQ"] = np.trapezoid(eq, ts["t"]) / T
    # flow-weighted average effluent concentrations
    qe_int = np.trapezoid(ts["Qe"], ts["t"])
    for k in ["S_NH", "N_tot", "S_NO", "COD", "BOD5", "TSS"]:
        out[f"eff_{k}"] = np.trapezoid(ts[k] * ts["Qe"], ts["t"]) / qe_int
    # time the effluent limits are violated (%)
    dt = np.diff(ts["t"].to_numpy())                  # each sample stands for the interval after it
    for k, lim in LIMITS.items():
        out[f"viol_{k}_pct"] = 100 * dt[(ts[k].to_numpy() > lim)[:-1]].sum() / T
    out["energy_kWh_d"] = out["AE"] + out["PE"]
    out["CO2_kg_d"] = out["energy_kWh_d"] * grid_co2_kg_per_kwh
    return out, ts
