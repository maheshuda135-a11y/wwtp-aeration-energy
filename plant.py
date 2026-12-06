"""BSM1 plant: 5 activated sludge tanks in series + 10-layer secondary clarifier.

Layout (Alex et al. 2008, LTH-IEA-7229):
    influent -> tank1 (anoxic, 1000 m3) -> tank2 (anoxic, 1000 m3)
             -> tank3, tank4, tank5 (aerated, 1333 m3 each) -> clarifier -> effluent
    internal recycle  Qa: tank5 -> tank1  (brings nitrate back for denitrification)
    return sludge     Qr: clarifier bottom -> tank1
    waste sludge      Qw: clarifier bottom -> out
Clarifier: Takacs et al. (1991) double-exponential settling, 10 layers, 1500 m2 x 4 m.

Everything is plain mass balances: d(C)/dt = (in - out)/V + reactions.
"""
from dataclasses import dataclass, field
import numpy as np
from scipy.integrate import solve_ivp

from . import asm1

NR = 5                 # reactors
NL = 10                # clarifier layers (index 0 = top, 9 = bottom)
NSOL = len(asm1.SOLUBLE)
FEED_LAYER = 4         # feed enters layer 6 counted from the bottom (BSM1)
_ABOVE = np.arange(NL) < FEED_LAYER
_BELOW = np.arange(NL) > FEED_LAYER
N_CTRL = 5             # integral states: DO tank3, DO tank4, DO tank5, nitrate loop, ammonia loop

# Constant influent used for the steady state (BSM1 Table, g/m3; S_ALK mol/m3)
INFLUENT_SS = np.array([30, 69.5, 51.2, 202.32, 28.17, 0, 0, 0, 0, 31.56, 6.95, 10.59, 7.0])
Q0_SS = 18446.0


@dataclass
class Config:
    V: tuple = (1000.0, 1000.0, 1333.0, 1333.0, 1333.0)  # m3
    KLa: tuple = (0.0, 0.0, 240.0, 240.0, 84.0)          # 1/d, used where no DO controller acts
    Qa: float = 55338.0     # internal recycle, m3/d
    Qr: float = 18446.0     # return sludge, m3/d
    Qw: float = 385.0       # waste sludge, m3/d
    S_O_sat: float = 8.0    # g O2/m3
    T: float = 15.0         # degC, used for the biology
    # clarifier (Takacs)
    area: float = 1500.0
    height: float = 4.0
    v0_max: float = 250.0
    v0: float = 474.0
    r_h: float = 0.000576
    r_p: float = 0.00286
    f_ns: float = 0.00228
    X_t: float = 3000.0
    # control
    do_tanks: tuple = ()       # tank indices (2,3,4 = tanks 3,4,5) whose KLa is set by a DO PI loop
    do_sp: float = 2.0         # DO setpoint, g O2/m3 (if no ammonia loop)
    do_K: float = 25.0         # BSM1 default DO loop tuning
    do_Ti: float = 0.002
    do_Tt: float = 0.001
    KLa_max: float = 360.0
    no_ctrl: bool = False      # nitrate loop in tank 2 manipulating Qa (BSM1 default closed loop)
    no_sp: float = 1.0
    no_K: float = 10000.0
    no_Ti: float = 0.025
    no_Tt: float = 0.015
    Qa_max: float = 5 * 18446.0
    nh_ctrl: bool = False      # ammonia-based aeration control: tank-5 NH4 sets the DO setpoint
    nh_sp: float = 1.5         # g N/m3 in tank 5
    nh_K: float = 0.6          # (g O2/m3) per (g N/m3)
    nh_Ti: float = 0.05        # d
    nh_Tt: float = 0.03
    do_sp_min: float = 0.3
    do_sp_max: float = 3.0
    params: dict = field(default_factory=dict)

    def bio_params(self):
        p = asm1.params_at(self.T)
        p.update(self.params)
        return p


def n_states():
    return NR * asm1.N_STATES + NL + NL * NSOL + N_CTRL


def split(y):
    """Split the flat state vector into its parts."""
    a = NR * asm1.N_STATES
    C = y[:a].reshape(NR, asm1.N_STATES)
    X = y[a:a + NL]
    S = y[a + NL:a + NL + NL * NSOL].reshape(NL, NSOL)
    I = y[a + NL + NL * NSOL:]
    return C, X, S, I


def settling_velocity(X, X_min, c):
    v = c.v0 * (np.exp(-c.r_h * (X - X_min)) - np.exp(-c.r_p * (X - X_min)))
    return np.clip(v, 0.0, c.v0_max)


def tss(C):
    return asm1.TSS_FACTOR * C[..., asm1.TSS_COMPONENTS].sum(axis=-1)


def controller_outputs(C, I, c):
    """Return (KLa per tank, Qa, DO setpoint, unsaturated values for anti-windup)."""
    KLa = np.array(c.KLa, dtype=float)
    # ammonia loop -> DO setpoint
    if c.nh_ctrl:
        sp_raw = c.do_sp + c.nh_K * (C[4, 9] - c.nh_sp) + I[4]
        sp = float(np.clip(sp_raw, c.do_sp_min, c.do_sp_max))
    else:
        sp_raw = sp = c.do_sp
    KLa_raw = KLa.copy()
    for j, tank in enumerate((2, 3, 4)):
        if tank in c.do_tanks:
            KLa_raw[tank] = c.KLa[tank] + c.do_K * (sp - C[tank, 7]) + I[j]
            KLa[tank] = np.clip(KLa_raw[tank], 0.0, c.KLa_max)
    if c.no_ctrl:
        Qa_raw = c.Qa + c.no_K * (c.no_sp - C[1, 8]) + I[3]
        Qa = float(np.clip(Qa_raw, 0.0, c.Qa_max))
    else:
        Qa_raw = Qa = c.Qa
    return KLa, KLa_raw, Qa, Qa_raw, sp, sp_raw


def rhs(t, y, c, p, influent):
    C, X, S, I = split(y)
    Cin, Q0 = influent(t)
    KLa, KLa_raw, Qa, Qa_raw, sp, sp_raw = controller_outputs(C, I, c)
    V = np.asarray(c.V)
    Qr, Qw = c.Qr, c.Qw
    Qf = Q0 + Qr                 # flow to the clarifier
    Qu = Qr + Qw                 # clarifier underflow
    Qe = Qf - Qu                 # effluent

    # --- clarifier: build underflow composition (needed by tank 1) ---
    Cf = C[4]
    Xf = max(tss(Cf), 1e-6)
    frac = Cf[asm1.PARTICULATE] / Xf          # particulate composition follows the clarifier feed
    Cu = np.zeros(asm1.N_STATES)
    Cu[asm1.PARTICULATE] = frac * X[-1]
    Cu[asm1.SOLUBLE] = S[-1]

    # --- tanks ---
    Q_tank = Q0 + Qa + Qr
    inflow1 = (Q0 * Cin + Qa * C[4] + Qr * Cu) / Q_tank
    Cprev = np.vstack([inflow1, C[:-1]])
    dC = Q_tank / V[:, None] * (Cprev - C) + asm1.reaction_rates(C, p)
    dC[:, 7] += KLa * (c.S_O_sat - C[:, 7])

    # --- clarifier TSS (Takacs) ---
    h = c.height / NL
    A = c.area
    v_up, v_dn = Qe / A, Qu / A
    X_min = c.f_ns * Xf
    vs = settling_velocity(X, X_min, c)
    gs = vs * X                                   # gravity flux each layer could deliver
    below = gs[1:]
    J = np.minimum(gs[:-1], below)                # settling flux from layer i down to i+1
    clar = np.arange(NL - 1) < FEED_LAYER         # clarification zone: limited only if layer below is thick
    J = np.where(clar & (X[1:] <= c.X_t), gs[:-1], J)
    Jin = np.concatenate([[0.0], J])
    Jout = np.concatenate([J, [0.0]])
    up = np.concatenate([X[1:], [0.0]]) - X       # used above the feed layer
    dn = np.concatenate([[0.0], X[:-1]]) - X      # used below the feed layer
    dX = np.where(_ABOVE, v_up * up, np.where(_BELOW, v_dn * dn, 0.0)) + Jin - Jout
    dX[FEED_LAYER] += Qf * Xf / A - (v_up + v_dn) * X[FEED_LAYER]
    dX /= h
    # solubles: no settling, just bulk flow
    Sf = Cf[asm1.SOLUBLE]
    upS = np.vstack([S[1:], np.zeros((1, NSOL))]) - S
    dnS = np.vstack([np.zeros((1, NSOL)), S[:-1]]) - S
    dS = np.where(_ABOVE[:, None], v_up * upS, np.where(_BELOW[:, None], v_dn * dnS, 0.0))
    dS[FEED_LAYER] += Qf * Sf / A - (v_up + v_dn) * S[FEED_LAYER]
    dS /= h

    # --- PI integral terms with back-calculation anti-windup ---
    dI = np.zeros(N_CTRL)
    for j, tank in enumerate((2, 3, 4)):
        if tank in c.do_tanks:
            e = sp - C[tank, 7]
            dI[j] = c.do_K / c.do_Ti * e + (KLa[tank] - KLa_raw[tank]) / c.do_Tt
    if c.no_ctrl:
        dI[3] = c.no_K / c.no_Ti * (c.no_sp - C[1, 8]) + (Qa - Qa_raw) / c.no_Tt
    if c.nh_ctrl:
        dI[4] = c.nh_K / c.nh_Ti * (C[4, 9] - c.nh_sp) + (sp - sp_raw) / c.nh_Tt
    return np.concatenate([dC.ravel(), dX, dS.ravel(), dI])


def outputs(t, y, c, influent):
    """Effluent, waste and controller signals at one time point."""
    C, X, S, I = split(y)
    Cin, Q0 = influent(t)
    KLa, _, Qa, _, sp, _ = controller_outputs(C, I, c)
    Cf = C[4]
    Xf = max(tss(Cf), 1e-6)
    frac = Cf[asm1.PARTICULATE] / Xf
    Ce = np.zeros(asm1.N_STATES); Cu = np.zeros(asm1.N_STATES)
    Ce[asm1.PARTICULATE] = frac * X[0]; Ce[asm1.SOLUBLE] = S[0]
    Cu[asm1.PARTICULATE] = frac * X[-1]; Cu[asm1.SOLUBLE] = S[-1]
    Qe = Q0 - c.Qw
    return dict(Ce=Ce, Cu=Cu, Qe=Qe, Q0=Q0, Cin=Cin, KLa=KLa, Qa=Qa, do_sp=sp, C=C, X=X)


def initial_state():
    y = np.zeros(n_states())
    C, X, S, I = split(y)
    C[:] = [30, 2, 1150, 80, 2550, 150, 450, 1, 6, 6, 1, 5, 5]
    X[:] = np.linspace(12, 6000, NL)
    S[:] = [30, 1, 0.5, 10, 2, 0.7, 4]
    return y


def constant_influent(Cin=INFLUENT_SS, Q0=Q0_SS):
    Cin = np.asarray(Cin, float)
    return lambda t: (Cin, Q0)


def jacobian_sparsity():
    """Which states affect which derivatives (lets the stiff solver work ~10x faster)."""
    n = n_states()
    a = NR * asm1.N_STATES
    S = np.zeros((n, n), dtype=bool)
    tank = lambda k: slice(k * asm1.N_STATES, (k + 1) * asm1.N_STATES)
    clar = slice(a, a + NL + NL * NSOL)
    ctrl = slice(a + NL + NL * NSOL, n)
    for k in range(NR):
        S[tank(k), tank(k)] = True
        if k > 0:
            S[tank(k), tank(k - 1)] = True
    # tank 1 receives the internal recycle (tank 5) and the return sludge (clarifier bottom)
    S[tank(0), tank(4)] = True
    S[tank(0), clar] = True
    # clarifier is fed by tank 5 and couples its own layers
    S[clar, tank(4)] = True
    S[clar, clar] = True
    # controllers read tanks 2 and 5 (and 3, 4) and act on all tanks / flows
    S[:, ctrl] = True
    S[ctrl, :a] = True
    S[ctrl, ctrl] = True
    # controller outputs (KLa, recycle flow Qa, DO setpoint) react directly to tank 2 nitrate
    # and tank 5 ammonia/oxygen, and act on every tank and the clarifier
    S[:, tank(1)] = True
    S[:, tank(4)] = True
    S[:, slice(2 * asm1.N_STATES, 5 * asm1.N_STATES)] = True
    return S


_JAC_SPARSITY = None


def simulate(c, influent, t_end, y0=None, t_eval=None, max_step=np.inf, t_start=0.0):
    global _JAC_SPARSITY
    if _JAC_SPARSITY is None:
        _JAC_SPARSITY = jacobian_sparsity()
    p = c.bio_params()
    y0 = initial_state() if y0 is None else y0
    sol = solve_ivp(rhs, (t_start, t_end), y0, method="BDF", args=(c, p, influent),
                    t_eval=t_eval, rtol=1e-6, atol=1e-6, max_step=max_step,
                    jac_sparsity=_JAC_SPARSITY)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def steady_state(c, influent=None, t_end=200.0, y0=None):
    influent = influent or constant_influent()
    sol = simulate(c, influent, t_end, y0=y0, t_eval=[t_end])
    return sol.y[:, -1]
