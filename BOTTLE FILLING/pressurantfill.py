import CoolProp.CoolProp as CP
from scipy import optimize
from scipy.optimize import minimize_scalar
import numpy as np
import matplotlib.pyplot as plt
import csv
import os

#constants
PSI = 6894.757
SCFM = 5.475e-4 #kg/s to SCFM @294.3K and 14.7 psia
T_amb, P_amb = 295, 101325 #adjust: T_amb
dt = 0.25
P_step = 300
P_target_eq_g = 4100 * PSI #adjust: based on T_amb. target COPV pressure at ambient temp equilibrium (psig)
P_set_max = 4300 #adjust: max set pressure
dP_eq_swap = 25 * PSI #swap tolerance btwn bottle and COPV
t_swap_s = 15.0 #adjust: pause time between bottle 1 and 2
t_step_s = 60.0 #adjust: time between setpoint increase, old
t_total_min = 15.0 # total sim time (fill + post-fill cooling/warming hold), min

D_orifice = 0.022                       # in, restriction orifice dia (0.020" if Cd=0.80)
C_d_orif = 0.72                         # sharp-edged Cd (~0.80 for precision jeweled)
A_orifice = np.pi * (D_orifice * 0.0254 / 2) ** 2
A_orifice_eff = C_d_orif * A_orifice    # m^2, effective vena contracta area
LID = 0.180 * 0.0254                    # m, downstream fill line/hose ID (0.152" for 1/4"x0.049" tube)
LA = np.pi * (LID / 2) ** 2             # m^2, downstream line area
P_xtol = 100.0                          # Pa (~0.015 psi) solver tolerance
P_set_orif_g = 3800.0                   # psig, single KHP pre-set against full Size 6K
P_stop_orif_g = 3800                    # psig, live COPV shutoff (e.g. 4200.0), or None to fill until t_fill_orif_min
t_fill_orif_min = 12.0                  # min, bulk fill end (cutoff if trickle_fill=False, else start of trickle phase)
trickle_fill = False                     # keep bottle connected after t_fill to top off as COPV cools
t_trickle_end_min = None                # min, close fill valve after trickle (None = trickle until t_total_min)

####################################################################################################
#BOTTLES AND COPV

N2 = CP.AbstractState("HEOS", "nitrogen") #bottle state
def state_mU(m, U, V):
    N2.update(CP.DmassUmass_INPUTS, m/V, U/m)
    return N2.T(), N2.p(), N2.hmass()

def P_amb_eq(m, V, T=T_amb):
    N2.update(CP.DmassT_INPUTS, m / V, T)
    return N2.p()

def N2_PS(P, S):
    N2.update(CP.PSmass_INPUTS, P, S)
    return N2

def N2_HP(h, P):
    N2.update(CP.HmassP_INPUTS, h, P)
    return N2

####################################################################################################
#KHP REG STUFF. come back here (metering valve, low temperature seal)

Cv = 0.25
CdA_max = 1.7e-5*Cv
SPE = 0.146 #supply pressure effect
droop_slope = 7.6*PSI/SCFM #come back here

def P_set_eff(P_set, P_in, P_in_ref): #P_in_ref = last bottle pressure when reg setpoint set
    return P_set + SPE*(P_in_ref - P_in)

def droop(mdot, P_in=None):
    return mdot*droop_slope

def gasmdot(P0, T0, P_back):
    #isentropic expansion from stagnation in bottle, nonisentropic flow across reg
    if P_back >= P0:
        return 0.0, False, P_back
    
    N2.update(CP.PT_INPUTS, P0, T0)
    h0, s0 = N2.hmass(), N2.smass()

    def G(P): #flux = rho*velocity
        N2.update(CP.PSmass_INPUTS, P, s0) #state downstream of reg
        return N2.rhomass() * (max(0, 2*(h0 - N2.hmass())))**(1/2)

    if P_back > (0.58 * P0):
        return G(P_back), False, P_back
    P_star = minimize_scalar(lambda P: -G(P), bounds=(0.2*P0, 0.58*P0),
                              method="bounded", options={"xatol":0.002 * P0}).x #returns P that gave max mdot

    if P_back < P_star:
        return G(P_star), True, P_star
    return G(P_back), False, P_back

def regmdot(P_in, T_in, P_out, P_set, P_in_ref, mdot_cap=np.inf):
    P_setE = P_set_eff(P_set, P_in, P_in_ref)
    if P_out >= P_setE: #or P_in < P_in_min(P_setE)
        return 0.0
    m_demand = (P_setE - P_out)/droop_slope #mdot demand to cover reg droop
    G, _, _ = gasmdot(P_in, T_in, P_out) #orifice flux
    return min(m_demand, CdA_max * G, mdot_cap)
    
def solve_sonic(S, P_up, h_0):
    def f(P):
        try:
            st = N2_PS(P, S)
            return max(0.0, 2.0 * (h_0 - st.hmass())) ** 0.5 - st.speed_sound()
        except ValueError:
            return 1e6
    hi = 0.9999 * P_up
    for frac in (0.4, 0.2, 0.05):
        lo = frac * P_up
        if f(lo) > 0:
            return optimize.brentq(f, lo, hi, xtol=P_xtol)
    raise ValueError("solve_sonic failed to bracket")

def choke(Area, S, h_0, P_up, sonicP=None):
    if sonicP is None:
        sonicP = solve_sonic(S, P_up, h_0)
    st = N2_PS(sonicP, S)
    v_star = st.speed_sound()
    return Area * st.rhomass() * v_star, sonicP, v_star

def solve_recovery(LA, mdot, P_o, v_o, h_0, rho_o=None):
    """Borda-Carnot sudden-expansion momentum balance from vena contracta to line area LA."""
    if mdot <= 0.0:
        return P_o
    rho_d = N2_HP(h_0 - 0.5 * v_o ** 2, P_o).rhomass() if rho_o is None else rho_o
    v_d = mdot / (rho_d * LA)
    P_d0 = 0.0
    for _ in range(20):
        h_d = h_0 - 0.5 * v_d ** 2
        P_d = P_o + (mdot / LA) * (v_o - v_d)
        rho_d = N2_HP(h_d, P_d).rhomass()
        v_d = mdot / (rho_d * LA)
        if abs(P_d - P_d0) < P_xtol:
            break
        P_d0 = P_d
    return P_d

def orifice_flow(P_up, h_0, P_down, Area_eff=A_orifice_eff, line_A=LA):
    """
    Returns (mdot, choked, P_o, v_o, dP_perm, dP_rec) across the restriction orifice.
    """
    if P_down >= P_up - 10.0:
        return 0.0, False, P_up, 0.0, 0.0, 0.0

    S = N2_HP(h_0, P_up).smass()
    if P_down <= 0.65 * P_up:
        mdot_star, P_star, v_star = choke(Area_eff, S, h_0, P_up)
        rho_star = mdot_star / (Area_eff * v_star)
        P_d_crit = solve_recovery(line_A, mdot_star, P_star, v_star, h_0, rho_star)
        if P_down <= P_d_crit:
            return mdot_star, True, P_star, v_star, P_up - P_down, max(0.0, P_down - P_star)
        lo_Po = P_star
    else:
        lo_Po = 0.55 * P_up

    def state_at_Po(P_o):
        st = N2_PS(P_o, S)
        rho_o = st.rhomass()
        v_o = max(0.0, 2.0 * (h_0 - st.hmass())) ** 0.5
        mdot = Area_eff * rho_o * v_o
        P_d = solve_recovery(line_A, mdot, P_o, v_o, h_0, rho_o)
        return mdot, v_o, P_d

    P_o = optimize.brentq(lambda Po: state_at_Po(Po)[2] - P_down,
                          lo_Po, P_up - 1.0, xtol=P_xtol)
    mdot, v_o, _ = state_at_Po(P_o)
    return mdot, False, P_o, v_o, P_up - P_down, max(0.0, P_down - P_o)

def reg_orifice_mdot(P_b, h_b, P_c, P_set, P_in_ref, mdot_guess=0.0,
                     Area_eff=A_orifice_eff, line_A=LA):
    """
    Couples KHP regulator (SPE + droop) in series with the downstream orifice.
    Assumes A_orifice_eff << CdA_max so KHP stays on its droop curve (true for d <= 0.08").
    Returns (mdot, choked, P_m, P_o, v_o, dP_perm, dP_rec).
    """
    P_setE = P_set_eff(P_set, P_b, P_in_ref)
    P_hi = min(P_b, P_setE)
    if P_c >= P_hi - 10.0:
        return 0.0, False, P_hi, P_hi, 0.0, 0.0, 0.0

    P_m = min(P_b, max(P_c + 10.0, P_setE - droop(mdot_guess)))
    for _ in range(12):
        mdot, choked, P_o, v_o, dP_perm, dP_rec = orifice_flow(P_m, h_b, P_c, Area_eff, line_A)
        P_m_new = min(P_b, max(P_c, P_setE - droop(mdot)))
        if abs(P_m_new - P_m) < 0.1 * PSI:
            break
        P_m = 0.5 * (P_m + P_m_new)
    else:
        mdot, choked, P_o, v_o, dP_perm, dP_rec = orifice_flow(P_m, h_b, P_c, Area_eff, line_A)
    return mdot, choked, P_m, P_o, v_o, dP_perm, dP_rec

####################################################################################################
#HEAT TRANSFER

HTC = {"copv_fill": 100, "copv_hold": 100, "copv_amb": 15, #copv_amb is the real bottle neck (low COPV biot's #)
       "bottle_flow": 100, "bottle_hold": 100, "bottle_amb": 5} #come back here (conservative cases)
C_316SS = 477.0 #J/kgK
C_Al_COPV, m_Al_COPV = 896.0, 5.5       # J/(kg·K), kg — Al 6061 liner
C_CF_COPV, m_CF_COPV = 1120.0, 6.5      # J/(kg·K), kg — CFRP/epoxy overwrap (Galassi 2014 / NREL H2FillS)
k_CF_COPV, t_CF_COPV = 0.74, 0.005      # W/(m·K) transverse, m (~5 mm overwrap)
SA_outCOPV = 0.546 #come back here: cylinder to ellipsoidal heads
SA_inCOPV = 0.470 #come back here: ASK BARRY
SA_midCOPV = 0.5 * (SA_inCOPV + SA_outCOPV)

# Linde US cylinder geometry (lindedirect.com: 6K = DOT-3AA-6000, 4K = DOT-E 9421-4500; cyl + hemi dome + flat base)
m_6K, SA_out_6K, SA_in_6K = 137.44, 1.052, 0.854   # kg, m^2 — 10.0" x 51.0" (no cap), 42.48 L, r_i~0.1071 m
m_4K, SA_out_4K, SA_in_4K = 65.77, 0.970, 0.893    # kg, m^2 — 9.25" x 51.0" (no cap), 45.59 L, r_i~0.1098 m

#take vessel dimensions and define initial state. all assumed to have C roughly = 316SS (~477 J/kgK for 4130X Cr-Mo too)
def make_vessel(V, m_wall, A_in, A_out, h_in, h_out, m_gas, T0=T_amb, c_w=C_316SS):
    N2.update(CP.DmassT_INPUTS, m_gas / V, T0)
    return dict(V=V, m=m_gas, U=m_gas * N2.umass(), T_w=T0,
                m_w=m_wall, c_w=c_w, A_in=A_in, A_out=A_out, h_in=h_in, h_out=h_out)

SV_LINDE = 0.8438  # m3/kg @ 15 C, 1 atm (matches Linde US m3 and cf @ 70 F)
#bottle gas mass fixed by Linde catalog contents; pressure set by T_amb
def bottle_from_contents(V_w, contents_m3, m_wall, A_in, A_out, h_in, h_out,
                         T_now=T_amb, c_w=C_316SS):
    return make_vessel(V_w, m_wall, A_in, A_out, h_in, h_out,
                       contents_m3 / SV_LINDE, T_now, c_w)

def gas_state(v):
    return state_mU(v["m"], v["U"], v["V"])

def Q_gas_wall(v, T_gas, h_in=None):
    h = v["h_in"] if h_in is None else h_in
    return h * v["A_in"] * (v["T_w"] - T_gas)

def Q_wall_amb(v):
    return v["h_out"] * v["A_out"] * (T_amb - v["T_w"])

def step_vessel(v, dm, dH, dt, h_in=None):
    T_gas, _, _ = gas_state(v)
    Q_gw = Q_gas_wall(v, T_gas, h_in)
    v["m"] += dm
    v["U"] += dH + Q_gw * dt
    if "T_cf" in v:  # 2-node COPV: Al liner <-> CFRP overwrap <-> ambient
        Q_wc = v["G_wc"] * (v["T_w"] - v["T_cf"])
        Q_ca = v["G_ca"] * (T_amb - v["T_cf"])
        v["T_w"] += (-Q_gw - Q_wc) / (v["m_w"] * v["c_w"]) * dt
        v["T_cf"] += (Q_wc + Q_ca) / (v["m_cf"] * v["c_cf"]) * dt
    else:            # 1-node steel Linde bottle
        Q_wa = Q_wall_amb(v)
        v["T_w"] += (-Q_gw + Q_wa) / (v["m_w"] * v["c_w"]) * dt

def make_size6K(h_in=HTC["bottle_flow"]): # Linde US 6K (CGA-677): 42.48 L, 13.53 m3 (488 cf), 137.44 kg
    return bottle_from_contents(0.04248, 13.53, m_6K, SA_in_6K, SA_out_6K, h_in, HTC["bottle_amb"])

#bottle 1 (4K)
def make_size4K(h_in=HTC["bottle_flow"]): # Linde US 4K (CGA-680): 45.59 L, 11.92 m3 (430 cf), 65.77 kg
    return bottle_from_contents(0.04559, 11.92, m_4K, SA_in_4K, SA_out_4K, h_in, HTC["bottle_amb"])

def make_copv(h_in=HTC["copv_fill"]):
    N2.update(CP.PT_INPUTS, P_amb, T_amb)
    v = make_vessel(0.020, m_Al_COPV, SA_inCOPV, SA_outCOPV, h_in, HTC["copv_amb"],
                    0.020 * N2.rhomass(), c_w=C_Al_COPV)
    v.update(T_cf=T_amb, m_cf=m_CF_COPV, c_cf=C_CF_COPV,
             G_wc=k_CF_COPV * SA_midCOPV / (0.5 * t_CF_COPV),
             G_ca=1.0 / (0.5 * t_CF_COPV / (k_CF_COPV * SA_outCOPV) + 1.0 / (HTC["copv_amb"] * SA_outCOPV)))
    return v

#target an mdot to throttle to and change setpoint at steps to hit that mdot
def run_fill_stepped(bottle_makers, P_set0_g=300 * PSI, dP_step_g=P_step * PSI, t_step=t_step_s,
                     P_target_eq_g=P_target_eq_g, P_set_max_g=P_set_max * PSI, #adjust: max setpoint
                     dP_switch=dP_eq_swap, t_swap=t_swap_s, t_total=t_total_min * 60.0, t_max=None):
    if t_max is None:
        t_max = t_total
    bottles = [fn() for fn in bottle_makers]
    copv = make_copv()
    P_target_abs = P_target_eq_g + P_amb
    bi, t, swaps, reached = 0, 0.0, [], False
    P_set_g = min(P_set_max_g, P_set0_g)
    P_set = P_set_g + P_amb
    _, P_in_ref, _ = gas_state(bottles[0])
    next_step_t = t_step
    hist = {k: [] for k in ("t", "phase", "mdot", "P_set", "bi", "T_b", "T_wb", "P_b", "P_b_eq",
                            "T_c", "T_wc", "T_cf", "P_c", "P_c_eq")}

    def log(mdot_now, phase="fill"):
        Tb, Pb, _ = gas_state(bottles[bi])
        Tc, Pc, _ = gas_state(copv)
        hist["t"].append(t / 60.0)
        hist["phase"].append(phase)
        hist["mdot"].append(mdot_now)
        hist["P_set"].append((P_set - P_amb) / PSI)
        hist["bi"].append(bi)
        hist["T_b"].append(Tb); hist["T_wb"].append(bottles[bi]["T_w"])
        hist["P_b"].append((Pb - P_amb) / PSI)
        hist["P_b_eq"].append((P_amb_eq(bottles[bi]["m"], bottles[bi]["V"]) - P_amb) / PSI)
        hist["T_c"].append(Tc); hist["T_wc"].append(copv["T_w"]); hist["T_cf"].append(copv["T_cf"])
        hist["P_c"].append((Pc - P_amb) / PSI)
        hist["P_c_eq"].append((P_amb_eq(copv["m"], copv["V"]) - P_amb) / PSI)

    while t < t_max:
        b = bottles[bi]
        Tb, Pb, hb = gas_state(b)
        Tc, Pc, _ = gas_state(copv)
        if P_amb_eq(copv["m"], copv["V"]) >= P_target_abs:
            reached = True
            log(0.0)
            break
        if t >= next_step_t:
            P_set_g = min(P_set_max_g, P_set_g + dP_step_g)
            P_set = P_set_g + P_amb
            P_in_ref = Pb
            next_step_t = t + t_step
        if Pb - Pc < dP_switch and P_set > Pc:
            if bi + 1 < len(bottles):
                swaps.append((t / 60.0, bi, (Pb - P_amb) / PSI, (Pc - P_amb) / PSI))
                for _ in range(int(round(t_swap / dt))):
                    log(0.0, "swap")
                    step_vessel(copv, 0.0, 0.0, dt, h_in=HTC["copv_hold"])
                    step_vessel(b, 0.0, 0.0, dt, h_in=HTC["bottle_hold"])
                    t += dt
                bi += 1
                _, P_in_ref, _ = gas_state(bottles[bi])
                if t_swap > 0:
                    next_step_t = t + t_step
                continue
            log(0.0)
            break

        mdot = regmdot(Pb, Tb, Pc, P_set, P_in_ref)
        flowing = mdot > 1e-5
        log(mdot)
        step_vessel(b, -mdot * dt, -mdot * hb * dt, dt,
                    h_in=b["h_in"] if flowing else HTC["bottle_hold"])
        step_vessel(copv, +mdot * dt, +mdot * hb * dt, dt,
                    h_in=copv["h_in"] if flowing else HTC["copv_hold"])
        t += dt

    t_fill = t
    while t < t_total:
        step_vessel(copv, 0.0, 0.0, dt, h_in=HTC["copv_hold"])
        step_vessel(bottles[bi], 0.0, 0.0, dt, h_in=HTC["bottle_hold"])
        t += dt
        log(0.0, "hold")

    return dict(reached=reached, t_fill=t_fill, swaps=swaps,
                T_c_max=max(hist["T_c"]), P_c_max=max(hist["P_c"]),
                T_b_min=min(hist["T_b"]), hist=hist)

def run_fill_orifice(bottle_makers, P_set_init_g=P_set_orif_g * PSI,
                     Area_eff=A_orifice_eff, line_A=LA,
                     P_stop_g=None, t_fill_max=None,
                     trickle=False, t_trickle_end=None,
                     dP_switch=50 * PSI, t_swap=t_swap_s, t_total=t_total_min * 60.0):
    if t_fill_max is None:
        t_fill_max = t_total
    P_stop_abs = None if P_stop_g is None else P_stop_g + P_amb
    bottles = [fn() for fn in bottle_makers]
    copv = make_copv()
    # KHP knob set once against full last bottle (Size 6K) before remote fill starts
    _, P_in_ref, _ = gas_state(bottles[-1])
    P_set = P_set_init_g + P_amb
    bi, t, swaps, mdot_prev = 0, 0.0, [], 0.0
    hist = {k: [] for k in ("t", "phase", "mdot", "choked", "P_set", "bi",
                            "T_b", "T_wb", "P_b", "P_b_eq", "T_c", "T_wc", "T_cf", "P_c", "P_c_eq",
                            "P_m", "P_o", "v_o", "dP_perm", "dP_rec")}

    def log(mdot_now, choked_now, P_m, P_o, v_o, dP_perm, dP_rec, phase="fill"):
        Tb, Pb, _ = gas_state(bottles[bi])
        Tc, Pc, _ = gas_state(copv)
        hist["t"].append(t / 60.0); hist["phase"].append(phase)
        hist["mdot"].append(mdot_now); hist["choked"].append(int(choked_now))
        hist["P_set"].append((P_set_eff(P_set, Pb, P_in_ref) - P_amb) / PSI)
        hist["bi"].append(bi)
        hist["T_b"].append(Tb); hist["T_wb"].append(bottles[bi]["T_w"])
        hist["P_b"].append((Pb - P_amb) / PSI)
        hist["P_b_eq"].append((P_amb_eq(bottles[bi]["m"], bottles[bi]["V"]) - P_amb) / PSI)
        hist["T_c"].append(Tc); hist["T_wc"].append(copv["T_w"]); hist["T_cf"].append(copv["T_cf"])
        hist["P_c"].append((Pc - P_amb) / PSI)
        hist["P_c_eq"].append((P_amb_eq(copv["m"], copv["V"]) - P_amb) / PSI)
        hist["P_m"].append((P_m - P_amb) / PSI)
        hist["P_o"].append((P_o - P_amb) / PSI)
        hist["v_o"].append(v_o)
        hist["dP_perm"].append(dP_perm / PSI)
        hist["dP_rec"].append(dP_rec / PSI)

    while t < t_fill_max:
        b = bottles[bi]
        Tb, Pb, hb = gas_state(b)
        Tc, Pc, _ = gas_state(copv)
        if P_stop_abs is not None and Pc >= P_stop_abs:
            log(0.0, False, Pc, Pc, 0.0, 0.0, 0.0, "fill")
            break
        if bi + 1 < len(bottles) and (Pb - Pc) < dP_switch:
            swaps.append((t / 60.0, bi, (Pb - P_amb) / PSI, (Pc - P_amb) / PSI))
            for _ in range(int(round(t_swap / dt))):
                log(0.0, False, Pc, Pc, 0.0, 0.0, 0.0, "swap")
                step_vessel(copv, 0.0, 0.0, dt, h_in=HTC["copv_hold"])
                step_vessel(b, 0.0, 0.0, dt, h_in=HTC["bottle_hold"])
                t += dt
            bi += 1
            mdot_prev = 0.0
            continue

        mdot, choked, P_m, P_o, v_o, dP_perm, dP_rec = reg_orifice_mdot(
            Pb, hb, Pc, P_set, P_in_ref, mdot_prev, Area_eff, line_A)
        mdot_prev = mdot
        flowing = mdot > 1e-5
        log(mdot, choked, P_m, P_o, v_o, dP_perm, dP_rec)
        step_vessel(b, -mdot * dt, -mdot * hb * dt, dt,
                    h_in=b["h_in"] if flowing else HTC["bottle_hold"])
        step_vessel(copv, +mdot * dt, +mdot * hb * dt, dt,
                    h_in=copv["h_in"] if flowing else HTC["copv_hold"])
        t += dt

    t_fill = t
    t_cutoff = t_fill
    if trickle:
        t_cutoff = t_total if t_trickle_end is None else min(t_total, max(t_fill, t_trickle_end))
        while t < t_cutoff:
            b = bottles[bi]
            Tb, Pb, hb = gas_state(b)
            Tc, Pc, _ = gas_state(copv)
            if bi + 1 < len(bottles) and (Pb - Pc) < dP_switch:
                swaps.append((t / 60.0, bi, (Pb - P_amb) / PSI, (Pc - P_amb) / PSI))
                for _ in range(int(round(t_swap / dt))):
                    log(0.0, False, Pc, Pc, 0.0, 0.0, 0.0, "swap")
                    step_vessel(copv, 0.0, 0.0, dt, h_in=HTC["copv_hold"])
                    step_vessel(b, 0.0, 0.0, dt, h_in=HTC["bottle_hold"])
                    t += dt
                bi += 1
                mdot_prev = 0.0
                continue
            if P_stop_abs is not None and Pc >= P_stop_abs:
                mdot, choked, P_m, P_o, v_o, dP_perm, dP_rec = 0.0, False, Pc, Pc, 0.0, 0.0, 0.0
            else:
                mdot, choked, P_m, P_o, v_o, dP_perm, dP_rec = reg_orifice_mdot(
                    Pb, hb, Pc, P_set, P_in_ref, mdot_prev, Area_eff, line_A)
            mdot_prev = mdot
            flowing = mdot > 1e-5
            log(mdot, choked, P_m, P_o, v_o, dP_perm, dP_rec, "trickle")
            step_vessel(b, -mdot * dt, -mdot * hb * dt, dt,
                        h_in=b["h_in"] if flowing else HTC["bottle_hold"])
            step_vessel(copv, +mdot * dt, +mdot * hb * dt, dt,
                        h_in=copv["h_in"] if flowing else HTC["copv_hold"])
            t += dt
        t_cutoff = t

    if not hist["t"] or t - hist["t"][-1] * 60.0 > 1e-9:
        _, Pc, _ = gas_state(copv)
        log(0.0, False, Pc, Pc, 0.0, 0.0, 0.0, "trickle" if (trickle and t >= t_total - 1e-9) else "hold")
    while t < t_total:
        step_vessel(copv, 0.0, 0.0, dt, h_in=HTC["copv_hold"])
        step_vessel(bottles[bi], 0.0, 0.0, dt, h_in=HTC["bottle_hold"])
        t += dt
        _, Pc, _ = gas_state(copv)
        log(0.0, False, Pc, Pc, 0.0, 0.0, 0.0, "hold")

    return dict(t_fill=t_fill, trickle=trickle, t_cutoff=t_cutoff, P_stop_g=P_stop_g, swaps=swaps,
                T_c_max=max(hist["T_c"]), P_c_max=max(hist["P_c"]), T_b_min=min(hist["T_b"]), hist=hist)

def save_transient_csv(res, filename):
    h = res["hist"]
    has_orif = "choked" in h
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "transient_outputs")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, filename)
    header = ["time_s", "time_min", "phase", "active_bottle", "P_set_psig", "mdot_kg_s",
              "P_b_psig", "P_b_eq_psig", "T_b_K", "T_wb_K",
              "P_c_psig", "P_c_eq_psig", "T_c_K", "T_wc_K", "T_cf_K"]
    if has_orif:
        header += ["choked", "P_m_psig", "P_o_psig", "v_o_m_s", "dP_perm_psi", "dP_rec_psi"]
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        for i in range(len(h["t"])):
            row = [h["t"][i] * 60.0, h["t"][i], h["phase"][i], h["bi"][i] + 1,
                   h["P_set"][i], h["mdot"][i],
                   h["P_b"][i], h["P_b_eq"][i], h["T_b"][i], h["T_wb"][i],
                   h["P_c"][i], h["P_c_eq"][i], h["T_c"][i], h["T_wc"][i], h["T_cf"][i]]
            if has_orif:
                row += [h["choked"][i], h["P_m"][i], h["P_o"][i],
                        h["v_o"][i], h["dP_perm"][i], h["dP_rec"][i]]
            writer.writerow(row)
    print(f"Saved {path}")

def plot_transient(res, title, png_name):
    h = res["hist"]
    has_orif = "choked" in h
    fig, ax = plt.subplots(2, 1, figsize=(9, 7), sharex=True, layout="constrained")

    ax[0].plot(h["t"], h["P_c"], label="COPV live")
    ax[0].plot(h["t"], h["P_c_eq"], label=f"COPV eq @ {T_amb}K")
    if has_orif:
        ax[0].plot(h["t"], h["P_m"], "--", lw=1.0, label="Reg outlet (P_m)")
        ax[0].plot(h["t"], h["P_o"], ":", lw=1.1, label="Orifice throat (P_o)")
        if res.get("P_stop_g") is not None:
            ax[0].axhline(res["P_stop_g"] / PSI, color="gray", ls=":", label=f"{res['P_stop_g']/PSI:.0f} psig shutoff")
    else:
        ax[0].axhline(P_target_eq_g / PSI, color="gray", ls=":", label=f"{P_target_eq_g/PSI:.0f} psig eq target")
    t_fill_lbl = "Fill --> trickle" if res.get("trickle") else "Valve cutoff"
    ax[0].axvline(res["t_fill"] / 60.0, color="black", lw=0.9, label=t_fill_lbl)
    if res.get("trickle") and res.get("t_cutoff", res["t_fill"]) < h["t"][-1] * 60.0 - 1e-6:
        ax[0].axvline(res["t_cutoff"] / 60.0, color="black", ls="--", lw=0.9, label="Trickle cutoff")
    ax[0].axhline(4350, color="red", ls=":", label="4350 psi COPV limit")
    ax[0].set_ylabel("Pressure (psig)"); ax[0].grid(True)
    ax[0].legend(fontsize=8, ncol=2, framealpha=0.8)

    ax[1].plot(h["t"], h["T_c"], label="COPV gas")
    ax[1].plot(h["t"], h["T_wc"], label="COPV liner")
    ax[1].plot(h["t"], h["T_cf"], label="COPV CF wrap")
    ax[1].plot(h["t"], h["T_b"], label="Reg GN2")
    ax[1].axhline(338.15, color="red", ls=":", label="338.15K epoxy limit")
    ax[1].axhline(233.15, color="red", ls=":", label="233.15K liner limit")
    ax[1].axhline(247.15, color="red", ls=":", label="247.15K FKM glass")
    #orifice goes to -65F/219K so it's fine
    ax[1].axvline(res["t_fill"] / 60.0, color="black", lw=0.9)
    if res.get("trickle") and res.get("t_cutoff", res["t_fill"]) < h["t"][-1] * 60.0 - 1e-6:
        ax[1].axvline(res["t_cutoff"] / 60.0, color="black", ls="--", lw=0.9)
    ax[1].set_ylabel("Temperature (K)"); ax[1].grid(True)
    ax[1].legend(fontsize=8, ncol=2, framealpha=0.8)

    # if has_orif:
    #     t_arr = np.array(h["t"])
    #     mdot_g_s = np.array(h["mdot"]) * 1e3
    #     ax[2].plot(t_arr, mdot_g_s, label="mdot (g/s)")
    #     ax[2].fill_between(t_arr, 0, mdot_g_s, where=np.array(h["choked"]) > 0,
    #                        alpha=0.2, color="tab:orange", label="Orifice choked")
    #     ax2_r = ax[2].twinx()
    #     ax2_r.plot(t_arr, h["dP_rec"], color="tab:green", ls="--", lw=1.1, label="Recovery dP_rec (psi)")
    #     ax[2].set_ylabel("mdot (g/s)"); ax2_r.set_ylabel("Recovery dP_rec (psi)")
    #     ax[2].grid(True)
    #     lines1, lbl1 = ax[2].get_legend_handles_labels()
    #     lines2, lbl2 = ax2_r.get_legend_handles_labels()
    #     ax[2].legend(lines1 + lines2, lbl1 + lbl2, fontsize=8, ncol=3, framealpha=0.8)

    ax[-1].set_xlabel("Time (min)")
    fig.suptitle(title, fontsize=11)
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "transient_outputs")
    os.makedirs(out_dir, exist_ok=True)
    fig.savefig(os.path.join(out_dir, png_name), dpi=200)

bottles_cfg = [make_size4K, make_size4K]
bottles_tag = "to".join(fn.__name__.removeprefix("make_size") for fn in bottles_cfg)

# 1) Stepped fill
# res_step = run_fill_stepped(bottles_cfg, P_set0_g=300 * PSI, dP_step_g=P_step * PSI,
#                             t_step=t_step_s, t_swap=t_swap_s, t_total=t_total_min * 60.0)
# save_transient_csv(res_step, f"{T_amb}K_4Kto6K_{P_step}psi_{t_step_s}s_{t_total_min:.0f}min.csv")
# plot_transient(
#     res_step,
#     f"GN2 fill @{T_amb}K stepped (+{P_step} psi/{t_step_s}s) | t_fill={res_step['t_fill']/60:.1f} min, "
#     f"Tc_max={res_step['T_c_max']:.1f} K, Pc_max={res_step['P_c_max']:.0f} psig",
#     f"{T_amb}K_fill_{P_step}psi_{t_step_s:.0f}s.png",
# )

# 2) Fixed-setpoint remote orifice fill
res_orif = run_fill_orifice(
    bottles_cfg, P_set_init_g=P_set_orif_g * PSI,
    P_stop_g=None if P_stop_orif_g is None else P_stop_orif_g * PSI,
    t_fill_max=None if t_fill_orif_min is None else t_fill_orif_min * 60.0,
    trickle=trickle_fill,
    t_trickle_end=None if t_trickle_end_min is None else t_trickle_end_min * 60.0,
    t_swap=t_swap_s, t_total=t_total_min * 60.0,
)
trickle_tag = "_trickle" if trickle_fill else ""
trickle_txt = f", trickle to {res_orif['t_cutoff']/60:.1f} min" if trickle_fill else ""
save_transient_csv(res_orif, f"{T_amb}K_{bottles_tag}_orif_{D_orifice:.3f}in{trickle_tag}_{t_total_min:.0f}min.csv")
plot_transient(
    res_orif,
    f"GN2 fill @{T_amb}K {bottles_tag} ({D_orifice:.3f} in orifice, P_set={P_set_orif_g:.0f} psig)\n"
    f"t_fill={res_orif['t_fill']/60:.1f} min{trickle_txt}, Tc_max={res_orif['T_c_max']:.1f} K, Pc_max={res_orif['P_c_max']:.0f} psig",
    f"{T_amb}K_{bottles_tag}_orif_{D_orifice:.3f}in{trickle_tag}.png",
)

plt.show()

