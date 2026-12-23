from CoolProp.CoolProp import PropsSI as propssi
import CoolProp.CoolProp as CP
from scipy import optimize
import numpy as np
import matplotlib.pyplot as plt
import csv
import os
import re

plt.close("all")

# constants / variables
PSI = 6894.757
P_amb = 101325
Vdot_LOx = 0.001111306 # m^3/s, nominal
mdot_LOx = 1.268       # kg/s
CF = 2.0               # adjust: collapse factor
m_LOx = 10 * mdot_LOx  # kg, nominal
Vdot_IPA = 0.001086247 # m^3/s, nominal
mdot_IPA = 0.932       # kg/s
m_IPA = 9.82           # kg, max
P_t = (500 + 14.7) * PSI     # Pa, post-reg P
P_tmin = (1000 + 14.7) * PSI # Pa, min P into reg
T_amb = 315            # K adjust: ambient temperature
V_uLOx = 0.00340       # m^3 nominal
V_uIPA = 0.00307       # m^3 min
T_b0 = 342             # K adjust: initial bottle temperature
dt = 0.05              # s
depl_time = max(m_LOx / mdot_LOx, m_IPA / mdot_IPA) # s
V_max = 29             # L cap on candidate volume
T_rating = 233.15      # K
T_tol = 0              # K, come back here
P_set = (500 + 14.7) * PSI # adjust: regulator setpoint

D_orifice = 0.141 # in adjust: orifice diameter
A_orifice = ((D_orifice * 0.0254 / 2) ** 2) * np.pi
C_df = 0.8   # conservative for PRV failure
C_dnom = 0.72 # nominal flow, fill pressure calcs
A_orifice_eff = A_orifice * C_dnom
A_orifice_fail = A_orifice * C_df
LID = 0.26 * 0.0254 # upstream-reg tubing ID in m
LA = (LID / 2) ** 2 * np.pi # tubing area
P_xtol = 1.0        # Pa
P_tol = 0.1 * PSI   # Pa, 0.1 psi tolerance on expulsion end pressure
P_lo = P_tmin * 1.1
fillmargin = 1.0 # adjust: fill margin
P_b0_override = 3600.0 # psig, set None to use solver (fillmargin * P_min)

# post-burn blowdown parameters (conservative)
dP_inj = 60.0 * PSI                               # Pa, pintle design dP (400 -> 340 psig)
C_d_inj_liq = 0.80                                # high liquid Cd -> smallest physical injector area
C_d_inj_gas = 0.60                                # low gas Cd -> conservative smallest gas effective area
rho_LOx = mdot_LOx / Vdot_LOx
rho_IPA = mdot_IPA / Vdot_IPA
A_inj_geom = (mdot_LOx / np.sqrt(2 * rho_LOx * dP_inj) +
              mdot_IPA / np.sqrt(2 * rho_IPA * dP_inj)) / C_d_inj_liq
A_inj_eff = C_d_inj_gas * A_inj_geom              # m^2, combined pintle gas effective area
A_reg_eff = 1.00e-5                               # m^2, Aqua Env 873 wide-open seat area (from chart)

transient_man = "Alsafe"               # adjust: manufacturer of COPV for transient CSV
transient_part = "CRPIII-192-20.0-30-T" # adjust: part number of COPV for transient CSV

N2 = CP.AbstractState("HEOS", "Nitrogen")
def N2_PS(P, S):
    N2.update(CP.PSmass_INPUTS, P, S)
    return N2
def N2_DS(rho, S):
    N2.update(CP.DmassSmass_INPUTS, rho, S)
    return N2
def N2_HP(h, P):
    N2.update(CP.HmassP_INPUTS, h, P)
    return N2

#filename = os.path.join(os.path.dirname(os.path.abspath(__file__)), "GN2_COPV_Options.csv")
filename = os.path.join(os.path.dirname(os.path.abspath(__file__)), "GN2_COPV_Option.csv")
def readCSV(path, colname):
    #with open(path, newline="") as f:
    with open(path, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.reader(f))
    col = rows[0].index(colname)
    return [row[col] for row in rows[1:]]

def fill_mass(V_u, h_in):
    m_0 = V_u * propssi("D", "P", 101325, "T", T_amb, "nitrogen")
    u_u0 = propssi("UMASS", "T", T_amb, "P", 101325, "nitrogen")
    def f(dm):
        m_ppres = m_0 + dm
        u_f = (m_0 * u_u0 + dm * h_in) / m_ppres
        N2.update(CP.DmassUmass_INPUTS, m_ppres / V_u, u_f)
        return N2.p() - P_t
    dm_hi = 2 * propssi("D", "P", P_t, "T", T_amb, "nitrogen") * V_u
    return optimize.brentq(f, 0, dm_hi)

class ThroatCondenses(Exception):
    pass

def solve_sonic(S, P_b, h):
    def f(P):
        try:
            st = N2_PS(P, S)
            A = st.speed_sound()
            hP = st.hmass()
        except ValueError:
            return 1e6
        return max(0.0, 2 * (h - hP)) ** 0.5 - A
    hi = 0.9999 * P_b
    if f(hi) >= 0:
        raise ValueError
    for frac in (0.4, 0.2, 0.05):
        lo = frac * P_b
        if f(lo) > 0:
            P_fill = optimize.brentq(f, lo, hi, xtol=P_xtol)
            if abs(f(P_fill)) > 3:
                raise ThroatCondenses
            return P_fill
    raise ValueError

def solve_throatP(Area, h, mdot, S, sonicP, P_b):
    def f(P):
        st = N2_PS(P, S)
        return mdot / (st.rhomass() * Area) - max(0.0, 2 * (h - st.hmass())) ** 0.5
    throat_P = optimize.brentq(f, sonicP, 0.999999 * P_b, xtol=P_xtol)
    return throat_P, mdot / (N2_PS(throat_P, S).rhomass() * Area)

def choke(Area, S, h, P_b, sonicP=None):
    if sonicP is None:
        sonicP = solve_sonic(S, P_b, h)
    st = N2_PS(sonicP, S)
    return Area * st.rhomass() * st.speed_sound()

def fail_mdot(P_max, T):
    S = propssi("S", "P", P_max, "T", T, "nitrogen")
    h = propssi("H", "P", P_max, "T", T, "nitrogen")
    return choke(A_orifice_fail, S, h, P_max)

def solve_recovery(LA, mdot, P_o, v_o, h_0, P_up):
    h_o = h_0 - 0.5 * v_o ** 2
    rho_d = N2_HP(h_o, P_o).rhomass()
    v_d = mdot / (rho_d * LA)
    P_d0 = 0.0
    for _ in range(50):
        h_d = h_0 - 0.5 * v_d ** 2
        P_d = P_o + mdot / LA * (v_o - v_d)
        rho_d = N2_HP(h_d, P_d).rhomass()
        v_d = mdot / (rho_d * LA)
        if abs(P_d - P_d0) < P_xtol:
            break
        P_d0 = P_d
    return P_d

def reg_mdot_max(P_in, T_b, P_set_psig=(P_set - P_amb) / PSI):
    P_in_psig = (P_in - P_amb) / PSI
    q_out = 0.795 * P_set_psig
    q_2to1 = 0.617 * P_set_psig  # exact 873 chart scaling (or 0.664 to match prior 332@500)
    q = np.interp(P_in_psig, [2.0 * P_set_psig, 2.616 * P_set_psig], [q_2to1, q_out])
    return q * 0.548e-3 * np.sqrt(294.26 / T_b)

def solve_P_end_eff(S, P_b0):
    def f(P_b):
        h_b = N2_PS(P_b, S).hmass()
        rho_in = N2_HP(h_b, P_t).rhomass()
        mdot = (Vdot_LOx * CF + Vdot_IPA) * rho_in
        try:
            sonicP = solve_sonic(S, P_b, h_b)
            if choke(A_orifice_eff, S, h_b, P_b, sonicP) <= mdot:
                return -1e6 # orifice chokes before P_tmin
            P_th, v_th = solve_throatP(A_orifice_eff, h_b, mdot, S, sonicP, P_b)
            P_inreg = solve_recovery(LA, mdot, P_th, v_th, h_b, P_b)
            T_inreg = N2_HP(h_b, P_inreg).T()
            return min(P_inreg - P_tmin, (reg_mdot_max(P_inreg, T_inreg) - mdot) * 1e7)
        except (ValueError, ThroatCondenses):
            return -1e6
    if f(P_b0) <= 0:
        return P_b0
    return optimize.brentq(f, P_tmin, P_b0, xtol=100.0)

def use_bottle(P_b0, V_b, quiet=False, dt_step = dt):
    time = 0.0
    m_pres = 0.08
    mdots_LOx, mdots_IPA, mdots_total = [], [], []
    mdots_choke, mdots_reg, mdots_fail = [], [], []
    Ps, P_inregs, Ts, Tins, times, rho_ins, rho_bs = [], [], [], [], [], [], []
    P_line_noms, v_line_noms, P_line_fails, v_line_fails = [], [], [], []

    S = propssi("S", "T", T_b0, "P", P_b0, "nitrogen")
    rho_b0 = propssi("D", "P", P_b0, "T", T_b0, "nitrogen")
    rho_end = propssi("D", "P", P_tmin, "S", S, "nitrogen")
    m_avail = V_b * (rho_b0 - rho_end)
    if m_avail <= 0:
        return None

    u_b0 = N2_DS(rho_b0, S).umass()
    for _ in range(50):
        m_pres = min(m_pres, m_avail * 0.99999)
        rho_b1 = rho_b0 - m_pres / V_b
        u_b1 = N2_DS(rho_b1, S).umass()
        h_in = V_b * (rho_b0 * u_b0 - rho_b1 * u_b1) / m_pres
        m_new = CF * fill_mass(V_uLOx, h_in) + fill_mass(V_uIPA, h_in)
        done = abs(m_pres - m_new) < 1e-5
        m_pres = m_new
        if done:
            break
    if m_pres > m_avail:
        return None

    m_used = 0.0
    rho_b1 = rho_b0 - m_pres / V_b
    rho_b = rho_b1
    P_b1 = propssi("P", "D", rho_b1, "S", S, "nitrogen")
    T_b1 = propssi("T", "P", P_b1, "D", rho_b1, "nitrogen")

    P_b = P_b1
    P_inreg = P_b
    t_reg = t_choke = t_reg_choke = None
    min_choke_ratio = min_P_inreg = min_reg_ratio = np.inf
    aborted = False

    while (P_inreg > P_tmin):
        st = N2_DS(rho_b, S)
        h_b, T_b = st.hmass(), st.T()
        st_in = N2_HP(h_b, P_t)
        T_in, rho_in = st_in.T(), st_in.rhomass()

        mdot_LOx = Vdot_LOx * CF * rho_in
        mdot_IPA = Vdot_IPA * rho_in
        mdot_total = mdot_LOx + mdot_IPA

        try:
            sonicP = solve_sonic(S, P_b, h_b)
            mdot_choke = choke(A_orifice_eff, S, h_b, P_b, sonicP)
            choke_ratio = mdot_choke / mdot_total
            min_choke_ratio = min(choke_ratio, min_choke_ratio)
            mdot_orifice_fail = choke(A_orifice_fail, S, h_b, P_b, sonicP)
            if choke_ratio < 1:
                t_choke = time
                aborted = True
                if not quiet:
                    print(f"Orifice choked at {time:.3f}s and orifice ratio {choke_ratio}")
                break
            P_throat, v_throat = solve_throatP(A_orifice_eff, h_b, mdot_total, S, sonicP, P_b)
            if not quiet:
                P_line_nom, v_line_nom = solve_throatP(LA, h_b, mdot_total, S, sonicP, P_b) # right downstream COPV
                P_line_fail, v_line_fail = solve_throatP(LA, h_b, mdot_orifice_fail, S, sonicP, P_b)
            P_inreg = solve_recovery(LA, mdot_total, P_throat, v_throat, h_b, P_b)
            T_inreg = N2_HP(h_b, P_inreg).T()
            mdot_reg_max = reg_mdot_max(P_inreg, T_inreg)
            reg_ratio = mdot_reg_max / mdot_total
            min_reg_ratio = min(reg_ratio, min_reg_ratio)
            if reg_ratio < 1:
                t_reg_choke = time
                aborted = True
                if not quiet:
                    print(f"Reg choked at {time:.3f}s and reg ratio {reg_ratio}")
                break
        except ThroatCondenses:
            t_choke = time
            if not quiet:
                print(f"Orifice condensed at {time:.3f}s and P_b {P_b / PSI:.0f} psi")
            aborted = True
            break
        except ValueError as e:
            if not quiet:
                print(f"Orifice failed at {time:.3f}s and P_b {P_b / PSI:.0f} psi: {e}")
            aborted = True
            break

        min_P_inreg = min(P_inreg, min_P_inreg)
        if (P_inreg < P_tmin) and (t_reg is None):
            t_reg = time

        mdots_LOx.append(mdot_LOx)
        mdots_IPA.append(mdot_IPA)
        mdots_total.append(mdot_total)
        Ps.append((P_b - P_amb) / PSI)
        P_inregs.append((P_inreg - P_amb) / PSI)
        Ts.append(T_b)
        Tins.append(T_in)
        times.append(time)
        mdots_choke.append(mdot_choke)
        mdots_reg.append(mdot_reg_max)
        mdots_fail.append(mdot_orifice_fail)
        rho_ins.append(rho_in)
        rho_bs.append(rho_b)
        if not quiet:
            P_line_noms.append((P_line_nom - P_amb) / PSI)
            v_line_noms.append(v_line_nom)
            P_line_fails.append((P_line_fail - P_amb) / PSI)
            v_line_fails.append(v_line_fail)
        if P_inreg <= P_tmin:
            break
        if depl_time - time <= 1e-12:
            time = depl_time
            break

        step = min(dt_step, depl_time - time)
        m_used += mdot_total * step
        rho_b = rho_b0 - (m_used + m_pres) / V_b
        if rho_b <= 0:
            aborted = True
            break
        P_b = N2_DS(rho_b, S).p()
        time += step

    if not mdots_total:
        return None

    P_end_eff = solve_P_end_eff(S, P_b0) #adiabatic assumption for the full-flow expulsion
    rho_end_eff = propssi("D", "P", P_end_eff, "S", S, "nitrogen")
    T_bf = propssi("T", "S", S, "D", max(rho_b, rho_end_eff), "nitrogen") # end of burn
    T_f = propssi("T", "S", S, "D", rho_end_eff, "nitrogen")              # end of expulsion
    m_excess = (rho_b - rho_end_eff) * V_b

    return {
        "P_b0": P_b0, "T_b0": T_b0,
        "P_margin": -1e7 if aborted else min_P_inreg - P_tmin,
        "rho_margin": -1e7 if aborted else rho_b - rho_end_eff,
        "choke_ratio": min_choke_ratio, "t_choke": t_choke,
        "t_reg": t_reg, "t_reg_choke": t_reg_choke, "reg_ratio": min_reg_ratio,
        "P_inregs": P_inregs, "Ps": Ps, "Ts": Ts, "Tins": Tins, "times": times, "rho_ins": rho_ins,
        "mdots_LOx_max": max(mdots_LOx), "mdots_IPA_max": max(mdots_IPA), "mdots_total_max": max(mdots_total),
        "m_excess": m_excess, "fill_mass": rho_b0 * V_b, "m_pres": m_pres,
        "P_b1": P_b1, "T_b1": T_b1, "T_f": T_f, "T_bf": T_bf,
        "mdots_choke": mdots_choke, "mdots_total": mdots_total,
        "mdots_LOx": mdots_LOx, "mdots_IPA": mdots_IPA,
        "mdots_reg": mdots_reg, "mdots_fail": mdots_fail, "time": time,
        "rho_bs": rho_bs,
        "P_line_noms": P_line_noms, "v_line_noms": v_line_noms,
        "P_line_fails": P_line_fails, "v_line_fails": v_line_fails,
    }

def margin(P, V_b, key="P_margin"):
    out = use_bottle(P, V_b, quiet=True)
    return -1e7 if out is None else out[key]

def solve_fill_up(V_b, P_rating):
    hi = P_rating
    out_hi = use_bottle(hi, V_b)
    if (out_hi is None) or (out_hi["P_margin"] < 0):
        return (np.nan, hi, "cooked")
    if margin(P_lo, V_b) >= 0:
        P_min = P_lo
    else:
        P_min = optimize.brentq(lambda P: margin(P, V_b), P_lo, hi, xtol=P_xtol)

    P_fill = min(fillmargin * P_min, hi)
    out = use_bottle(P_fill, V_b)
    if out is None:
        return (P_min, P_fill, "cooked")
    flow_ok = (out["time"] >= depl_time) and (out["choke_ratio"] > 1) and (out["reg_ratio"] > 1) and (out["P_margin"] > -P_tol)
    if not flow_ok:
        return (P_min, P_fill, "not ok")
    if out["T_bf"] >= T_rating:
        return (P_min, P_fill, "good" if out["T_f"] >= T_rating else "ok at burn end")
    return (P_min, P_fill, "flow ok (adiabatic T_bf < rating)")

def nozzle_mdot(P_up, h_0, P_dn, Area_eff):
    """Real-gas isentropic flow through a single restriction (choked or subsonic)."""
    if P_dn >= P_up - 1.0:
        return 0.0, False
    S = N2_HP(h_0, P_up).smass()
    if P_dn <= 0.60 * P_up:
        P_star = solve_sonic(S, P_up, h_0)
        if P_dn <= P_star:
            st = N2_PS(P_star, S)
            return Area_eff * st.rhomass() * st.speed_sound(), True
    st = N2_PS(P_dn, S)
    return Area_eff * st.rhomass() * max(0.0, 2.0 * (h_0 - st.hmass())) ** 0.5, False

def solve_blowdown_network(P_b, h_b, A_orif=A_orifice_fail, A_reg=A_reg_eff, A_inj=A_inj_eff):
    """
    Coupled steady series flow:
      COPV (P_b, h_b) -> upstream orifice (recovery to LA) -> P_inreg
      -> wide-open Aqua 873 reg -> P_tank -> pintle injector -> P_amb.
    Returns (mdot, P_inreg, P_tank, orif_choked, reg_choked, inj_choked).
    """
    if P_b <= P_amb + 50.0:
        return 0.0, P_amb, P_amb, False, False, False

    S_b = N2_HP(h_b, P_b).smass()
    P_star_o = solve_sonic(S_b, P_b, h_b)

    def orif_state(P_o):
        st = N2_PS(P_o, S_b)
        v_o = max(0.0, 2.0 * (h_b - st.hmass())) ** 0.5
        md = A_orif * st.rhomass() * v_o
        P_1 = solve_recovery(LA, md, P_o, v_o, h_b, P_b)
        return md, P_1

    def P_tank_from_mdot(md):
        if md <= 0.0:
            return P_amb
        if nozzle_mdot(P_b, h_b, P_amb, A_inj)[0] <= md:
            return P_b
        return optimize.brentq(lambda Pt: nozzle_mdot(Pt, h_b, P_amb, A_inj)[0] - md,
                               P_amb, P_b, xtol=100.0)

    def resid_Po(P_o):
        md_o, P_1 = orif_state(P_o)
        if P_1 <= P_amb + 10.0:
            return md_o
        md_r_max, _ = nozzle_mdot(P_1, h_b, P_amb, A_reg)
        if md_o > md_r_max:
            return md_o - md_r_max
        P_t_now = P_tank_from_mdot(md_o)
        if P_t_now >= P_1:
            return md_o
        md_r, _ = nozzle_mdot(P_1, h_b, P_t_now, A_reg)
        return md_o - md_r

    # Check if upstream restriction orifice itself chokes
    md_c, P_1_crit = orif_state(P_star_o)
    P_t_c = P_tank_from_mdot(md_c)
    md_r_c, _ = nozzle_mdot(P_1_crit, h_b, P_t_c, A_reg)
    if md_c <= md_r_c:
        P_1 = optimize.brentq(lambda P1: nozzle_mdot(P1, h_b, P_t_c, A_reg)[0] - md_c,
                              max(P_t_c + 10.0, P_amb + 10.0), P_1_crit, xtol=100.0)
        _, reg_chk = nozzle_mdot(P_1, h_b, P_t_c, A_reg)
        _, inj_chk = nozzle_mdot(P_t_c, h_b, P_amb, A_inj)
        return md_c, P_1, P_t_c, True, reg_chk, inj_chk

    P_o = optimize.brentq(resid_Po, P_star_o, P_b - 1.0, xtol=100.0)
    mdot, P_1 = orif_state(P_o)
    P_t_now = P_tank_from_mdot(mdot)
    _, reg_chk = nozzle_mdot(P_1, h_b, P_t_now, A_reg)
    _, inj_chk = nozzle_mdot(P_t_now, h_b, P_amb, A_inj)
    return mdot, P_1, P_t_now, False, reg_chk, inj_chk

def simulate_postburn_blowdown(P_start, T_start, V_b, t_start=0.0, T_liner0=None, T_cf0=None,
                               dt_bd=0.25, t_max=180.0, P_stop_psig=5.0,
                               A_orif=A_orifice_fail, A_reg=A_reg_eff, A_inj=A_inj_eff):
    """Conservative transient post-burn blowdown to ambient (returns list of row tuples)."""
    A_in, A_out = 0.470, 0.546
    A_mid = 0.5 * (A_in + A_out)
    m_Al, c_Al = 5.5, 896.0          # Al 6061 liner
    m_cf, c_cf = 6.5, 1120.0         # CFRP/epoxy overwrap (Galassi 2014 / NREL H2FillS)
    k_cf, t_cf = 0.74, 0.005         # W/(m·K) transverse, m (~5 mm overwrap)
    h_in_bd, h_out_bd = 100.0, 15.0  # matches pressurantfill.py
    G_wc = k_cf * A_mid / (0.5 * t_cf)
    G_ca = 1.0 / (0.5 * t_cf / (k_cf * A_out) + 1.0 / (h_out_bd * A_out))

    N2.update(CP.PT_INPUTS, P_start, T_start)
    m = V_b * N2.rhomass()
    U = m * N2.umass()
    T_w = min(T_amb, T_b0) if T_liner0 is None else T_liner0
    T_cf = T_w if T_cf0 is None else T_cf0
    t = t_start
    P_stop = P_stop_psig * PSI + P_amb

    rows = []
    while (t - t_start) <= t_max:
        N2.update(CP.DmassUmass_INPUTS, m / V_b, U / m)
        T_g, P_g, h_g = N2.T(), N2.p(), N2.hmass()

        mdot, P_inreg, P_tank, orif_chk, reg_chk, inj_chk = solve_blowdown_network(
            P_g, h_g, A_orif=A_orif, A_reg=A_reg, A_inj=A_inj)
        T_down = N2_HP(h_g, P_tank).T()

        rows.append((
            t, t - t_start, (P_g - P_amb) / PSI, (P_inreg - P_amb) / PSI, (P_tank - P_amb) / PSI,
            T_g, T_w, T_cf, T_down, m, mdot,
            int(orif_chk), int(reg_chk), int(inj_chk),
        ))
        if P_g <= P_stop or mdot <= 1e-6:
            break

        Q_gw = h_in_bd * A_in * (T_w - T_g)
        Q_wc = G_wc * (T_w - T_cf)
        Q_ca = G_ca * (T_amb - T_cf)
        m -= mdot * dt_bd
        U += (-mdot * h_g + Q_gw) * dt_bd
        T_w += (-Q_gw - Q_wc) / (m_Al * c_Al) * dt_bd
        T_cf += (Q_wc + Q_ca) / (m_cf * c_cf) * dt_bd
        t += dt_bd

    return rows

# candidate results
results = []
V_candidates = readCSV(filename, "V (L)")
P_candidates = readCSV(filename, "Rated pressure (psi)")
partnums = readCSV(filename, "Part #")
ODs = readCSV(filename, "Diameter (in)")
mans = readCSV(filename, "Company")
weights = readCSV(filename, "Weight (kg)")

for P_str, V_L, partnum, OD, man, weight in zip(P_candidates, V_candidates, partnums, ODs, mans, weights, strict=True):
    if float(V_L) > V_max:
        continue
    V_b = float(V_L) / 1000.0
    P_rated = float(P_str.replace(",", "")) * PSI + P_amb
    P_fitting = 4500 * PSI + P_amb
    print("---------------------------------------------------------------------------------------")
    print(f"{man} {partnum} upstream\n")
    try:
        P_min, P_fill, status = solve_fill_up(V_b, min(P_fitting, P_rated))
        if P_b0_override is not None:
            P_fill = P_b0_override * PSI + P_amb
        out = use_bottle(P_fill, V_b)
        if out is None:
            print(f"{man} {partnum} skipped")
            continue
        if (status != "cooked") and (out["t_choke"] is not None):
            status = f"{status}, chokes at {out['t_choke']:.2f}s"
        flow_ok = (out["time"] >= depl_time) and (out["choke_ratio"] > 1) and (out["reg_ratio"] > 1) and (out["P_margin"] > -P_tol)
        results.append(dict(
            part_num=f"{man} {partnum}", OD=float(OD), weight=weight, status=status,
            min_fill=(P_min - P_amb) / PSI, P_fill=(P_fill-P_amb) / PSI, V_L=1000 * V_b,
            flow_ok=flow_ok, mdot_fail=fail_mdot(out["P_b0"], out["T_b0"]), out=out,
        ))
    except (ValueError, ThroatCondenses) as e:
        print(f"{man} {partnum} skipped: {e}")

results.sort(key=lambda r: r["part_num"])

def safe_name(s):
    return re.sub(r"[^A-Za-z0-9.\-]+", "_", s).strip("_")

def find_part(rows, man=transient_man, partnum=transient_part):
    target = f"{man.strip()} {partnum.strip()}".upper()
    matches = [k for k, r in enumerate(rows) if r["part_num"].strip().upper() == target]
    if not matches:
        print(f"No bottle {man} {partnum} in results, transient CSV skipped")
        return None
    if len(matches) > 1:
        print(f"{man} {partnum} matched multiple bottles, using the first")
    return matches[0]

if not results:
    print("All upstream orifice bottles were fried")
else:
    output_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(output_dir, exist_ok=True)

    # summary CSV
    csvname = os.path.join(output_dir, f"{T_amb}K_{T_b0}K_{D_orifice}in_{fillmargin}.csv")
    with open(csvname, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["Part_num", "OD_in", "min_fill_psi", "P_b0_psi", "P_b1_psi", "V_b_L",
                         "T_b1_K", "T_bf_K", "T_f_K", "fill_mass_kg", "press_mass_kg",
                         "mdot_LOx_max_kg_s", "mdot_IPA_max_kg_s", "mdot_total_max_kg_s",
                         "all_mdots_kg_s", "everything_ok", "expl_time_s", "weight_kg",
                         "Ps_psi", "choke_time_s", "regchoke_time_s", "mdot_fail_kg_s"])
        for r in results:
            o = r["out"]
            writer.writerow([r["part_num"], r["OD"], r["min_fill"], r["P_fill"], (o["P_b1"] - P_amb) / PSI, r["V_L"],
                             o["T_b1"], o["T_bf"], o["T_f"], o["fill_mass"], o["m_pres"],
                             o["mdots_LOx_max"], o["mdots_IPA_max"], o["mdots_total_max"],
                             o["mdots_total"], r["flow_ok"], o["time"], r["weight"],
                             o["Ps"], o["t_choke"], o["t_reg_choke"], r["mdot_fail"]])

    # transient CSV for selected COPV
    k_up = find_part(results)
    bd_rows = None
    if k_up is not None:
        # conservative post-burn blowdown CSV for selected COPV
        o = results[k_up]["out"]
        bd_rows = simulate_postburn_blowdown(
            o["Ps"][-1] * PSI + P_amb, o["Ts"][-1], results[k_up]["V_L"] / 1000.0,
            t_start=o["time"]
        )
        csvname_bd = os.path.join(output_dir, f"{T_amb}K_{T_b0}K_{D_orifice}in_{fillmargin}_blowdown.csv")
        with open(csvname_bd, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["time_s", "t_blowdown_s", "P_b_psi", "P_inreg_psi", "P_tank_psi",
                             "T_b_K", "T_liner_K", "T_cf_K", "T_intank_K", "m_copv_kg",
                             "mdot_kg_s", "orif_choked", "reg_choked", "inj_choked"])
            writer.writerows(bd_rows)
        print(f"Saved {csvname_bd} ({len(bd_rows)} steps, "
              f"min T_liner={min(r[6] for r in bd_rows):.1f} K, min T_cf={min(r[7] for r in bd_rows):.1f} K)")
        csvname2 = os.path.join(output_dir, f"{T_amb}K_{T_b0}K_{D_orifice}in_{fillmargin}_{safe_name(results[k_up]['part_num'])}_transient.csv")
        with open(csvname2, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["time_s", "P_b_psi", "T_b_K", "T_in_K", "rho_in_kg_m3", "rho_b_kg_m3",
                             "P_line_nom_psi", "v_line_nom_m_s", "P_line_fail_psi", "v_line_fail_m_s",
                             "mdot_total_kg_s", "mdot_orifice_kg_s", "mdot_orifice_fail_kg_s",
                             "mdot_max_reg_kg_s", "mdot_LOx_kg_s", "mdot_IPA_kg_s"])
            for row in zip(o["times"], o["Ps"], o["Ts"], o["Tins"], o["rho_ins"], o["rho_bs"],
                           o["P_line_noms"], o["v_line_noms"], o["P_line_fails"], o["v_line_fails"],
                           o["mdots_total"], o["mdots_choke"], o["mdots_fail"],
                           o["mdots_reg"], o["mdots_LOx"], o["mdots_IPA"]):
                writer.writerow(row)

    # PNG 1: Burn transient (P, T, mdots)
    if k_up is not None:
        r_up = results[k_up]
        o = r_up["out"]
        t_b = o["times"]

        fig_burn = plt.figure(figsize=(13, 6.0), layout="constrained")
        gs = fig_burn.add_gridspec(4, 2)
        ax_bp = fig_burn.add_subplot(gs[0:2, 0])
        ax_bt = fig_burn.add_subplot(gs[2:4, 0], sharex=ax_bp)
        ax_bm = fig_burn.add_subplot(gs[1:3, 1])

        fig_burn.suptitle(
            f"GN2 COPV burn transient — {r_up['part_num']} ({T_amb}K T_amb, {T_b0}K T_b0, {D_orifice} in, Cd={C_dnom})\n"
            f"P_b0={r_up['P_fill']:.0f} psig | min chokeR={o['choke_ratio']:.2f} | regR={o['reg_ratio']:.2f} | mdot_fail={r_up['mdot_fail']:.3f} kg/s",
            fontsize=11, fontweight="bold"
        )

        ax_bp.plot(t_b, o["Ps"], label="COPV")
        ax_bp.plot(t_b, o["P_inregs"], label="Reg inlet")
        ax_bp.axhline((P_tmin - P_amb) / PSI, color="red", ls="--", label=f"{(P_tmin - P_amb)/PSI:.0f} psig reg min")
        ax_bp.set_ylabel("Pressure (psig)")
        ax_bp.grid(True)
        ax_bp.legend(fontsize=8, ncol=2, framealpha=0.8)
        ax_bp.tick_params(labelbottom=False)

        ax_bt.plot(t_b, o["Ts"], color="tab:blue", label="COPV gas")
        ax_bt.plot(t_b, o["Tins"], color="tab:red", label="GN2 into tank")
        ax_bt.axhline(T_rating, color="tab:blue", ls="--", label=f"{T_rating}K liner limit")
        ax_bt.axhline(227.6, color="tab:red", ls="--", label="227.6K reg limit")
        ax_bt.set_xlabel("Burn time (s)")
        ax_bt.set_ylabel("Temperature (K)")
        ax_bt.grid(True)
        ax_bt.legend(fontsize=8, ncol=2, framealpha=0.8)

        mdot_prv = 0.3136940  # kg/s, single Generant HPRV-500SS-T-650
        ax_bm.plot(t_b, o["mdots_total"], label="mdot demand")
        ax_bm.plot(t_b, o["mdots_choke"], label="orifice choke")
        ax_bm.plot(t_b, o["mdots_reg"], label="reg max")
        ax_bm.plot(t_b, o["mdots_fail"], color="tab:red", label="orifice choke (reg fail)")
        ax_bm.axhline(2 * mdot_prv, color="purple", label=f"2 Generants ({2*mdot_prv:.3f}kg/s)")
        ax_bm.set_xlabel("Burn time (s)")
        ax_bm.set_ylabel("Mass flow (kg/s)")
        ax_bm.grid(True)
        ax_bm.legend(fontsize=8, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.02), framealpha=0.85)

        fig_burn.savefig(
            os.path.join(output_dir, f"{T_amb}K_{T_b0}K_{D_orifice}in_{fillmargin}_burn.png"),
            dpi=200, bbox_inches="tight"
        )

    # PNG 2: Post-burn 2-node HT blowdown (P & T)
    if bd_rows:
        t_bd = [r[1] for r in bd_rows]
        P_b = [r[2] for r in bd_rows]
        P_inreg = [r[3] for r in bd_rows]
        P_tank = [r[4] for r in bd_rows]
        T_b = [r[5] for r in bd_rows]
        T_liner = [r[6] for r in bd_rows]
        T_cf = [r[7] for r in bd_rows]
        T_intank = [r[8] for r in bd_rows]

        fig_bd, (ax_p, ax_t) = plt.subplots(
            2, 1, figsize=(9.5, 5.8), sharex=True, layout="constrained"
        )
        fig_bd.suptitle(
            f"Post-burn 2-node HT blowdown — {results[k_up]['part_num']} ({T_amb}K T_amb, {T_b0}K T_b0, {D_orifice} in)\n"
            f"min T_g={min(T_b):.1f}K | min T_liner={min(T_liner):.1f}K | min T_cf={min(T_cf):.1f}K | min T_intank={min(T_intank):.1f}K",
            fontsize=11, fontweight="bold"
        )

        ax_p.plot(t_bd, P_b, label="COPV")
        ax_p.plot(t_bd, P_inreg, label="Reg inlet")
        ax_p.plot(t_bd, P_tank, label="Prop tank") #assuming even flow
        ax_p.set_ylabel("Pressure (psig)")
        ax_p.grid(True)
        ax_p.legend(fontsize=8, ncol=3, framealpha=0.8)

        ax_t.plot(t_bd, T_b, color="tab:blue", label="COPV gas")
        ax_t.plot(t_bd, T_liner, color="tab:orange", label="Al liner")
        ax_t.plot(t_bd, T_cf, color="tab:green", label="CF wrap")
        ax_t.plot(t_bd, T_intank, color="tab:red", label="GN2 into tank")
        ax_t.axhline(T_rating, color="tab:orange", ls="--", label=f"{T_rating}K liner limit")
        ax_t.axhline(227.6, color="tab:red", ls="--", label="227.6K reg limit")
        ax_t.set_xlabel("Time post-burn (s)")
        ax_t.set_ylabel("Temperature (K)")
        ax_t.grid(True)
        ax_t.legend(fontsize=8, ncol=3, framealpha=0.8)

        fig_bd.savefig(
            os.path.join(output_dir, f"{T_amb}K_{T_b0}K_{D_orifice}in_{fillmargin}_blowdown.png"),
            dpi=200, bbox_inches="tight"
        )

    plt.show()