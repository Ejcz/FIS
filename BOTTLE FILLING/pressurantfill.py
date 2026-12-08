from CoolProp.CoolProp import PropsSI as propssi
import CoolProp.CoolProp as CP
from scipy import integrate, optimize, constants
from scipy.optimize import minimize_scalar
import numpy as np
import matplotlib.pyplot as plt
import csv
import os

#constants
PSI = 6894.757
SCFM = 5.475e-4 #kg/s to SCFM @294.3K and 14.7 psia
T_amb, P_amb = 300, 101325 #adjust: T_amb
P_ref = 101325
dt = 0.25
P_step = 400
P_target_eq_g = 3550 * PSI #adjust: based on T_amb. target COPV pressure at ambient temp equilibrium (psig)
P_set_max = 3550 #adjust: max set pressure
dP_eq_swap = 25 * PSI #swap tolerance btwn bottle and COPV
t_swap_s = 120.0 #adjust: pause time between bottle 1 and 2
t_step_s = 60.0 #adjust: time between setpoint increase
t_total_min = 15.0 # total sim time (fill + post-fill cooling/warming hold), min

####################################################################################################
#BOTTLES AND COPV

N2 = CP.AbstractState("HEOS", "nitrogen") #bottle state
def state_mU(m, U, V):
    N2.update(CP.DmassUmass_INPUTS, m/V, U/m)
    return N2.T(), N2.p(), N2.hmass()
def state_PT(P, T):
    N2.update(CP.PT_INPUTS, P, T)
    return N2.rhomass(), N2.umass(), N2.hmass()

def P_amb_eq(m, V, T=T_amb):
    N2.update(CP.DmassT_INPUTS, m / V, T)
    return N2.p()

####################################################################################################
#KHP REG STUFF. come back here (metering valve, low temperature seal)

Cv = 0.25
CdA_max = 1.7e-5*Cv
SPE = 0.146 #supply pressure effect
P_set = 500*PSI + P_amb #initial reg setpoint, come back here
P_tmin = 1000*PSI #placeholder
droop_slope = 7.6*PSI/SCFM #come back here
dP_in_min = 400*PSI #placeholder, needed margin from eff reg setpoint to flow

def P_set_eff(P_set, P_in, P_in_ref): #P_in_ref = last bottle pressure when reg setpoint set
    return P_set + SPE*(P_in_ref - P_in)

def P_in_min(P_set):
    return P_set + dP_in_min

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
    

####################################################################################################
#HEAT TRANSFER

HTC = {"copv_fill": 100, "copv_hold": 100, "copv_amb": 15, #copv_amb is the real bottle neck (low COPV biot's #)
       "bottle_flow": 100, "bottle_hold": 100, "bottle_amb": 5} #come back here (conservative cases)
C_316SS = 477.0 #J/kgK
m_COPV = 12
SA_outCOPV = 3.1415*2*0.104*0.852 #come back here: cylinder to ellipsoidal heads
SA_inCOPV = 3.1415*2*0.094*0.852 #come back here: ASK BARRY

m_b1 = 29 #kg, weight of empty bottle
m_b2 = 121
SA_out1 = 3.1415*2*0.115*0.66
SA_in1 = 3.1415*2*0.105*0.66
SA_out2 = 3.1415*2*0.125*1.3
SA_in2 = 3.1415*2*0.1085*1.3

#take vessel dimensions and define initial state. all assumed to have C roughly = 316SS
def make_vessel(V, m_wall, A_in, A_out, h_in, h_out, m_gas, T0=T_amb, c_w=C_316SS):
    N2.update(CP.DmassT_INPUTS, m_gas / V, T0)
    return dict(V=V, m=m_gas, U=m_gas * N2.umass(), T_w=T0,
                m_w=m_wall, c_w=c_w, A_in=A_in, A_out=A_out, h_in=h_in, h_out=h_out)

SV_LINDE = 0.8673  # m3/kg, linde catalogue.pdf | p.5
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
    Q_wa = Q_wall_amb(v)
    v["m"] += dm
    v["U"] += dH + Q_gw * dt
    v["T_w"] += (-Q_gw + Q_wa) / (v["m_w"] * v["c_w"]) * dt

def make_size500(h_in=HTC["bottle_flow"]): # Linde 500: 43 L, 13.70 m3, 121 kg
    return bottle_from_contents(0.043, 13.70, m_b2, SA_in2, SA_out2, h_in, HTC["bottle_amb"])

#smaller option, may not work
def make_size80(h_in=HTC["bottle_flow"]):  # Linde 80: 17 L, 2.25 m3, 29 kg
    return bottle_from_contents(0.017, 2.25, m_b1, SA_in1, SA_out1, h_in, HTC["bottle_amb"])

#bottle 1 (HT)
def make_sizeHT(h_in=HTC["bottle_flow"]): # Linde HT: 50 L, 11.80 m3, 83 kg
    return bottle_from_contents(0.050, 11.80, 83.0,
                              2 * np.pi * 0.112 * 1.49, 2 * np.pi * 0.125 * 1.49,
                              h_in, HTC["bottle_amb"])

def make_copv(h_in=HTC["copv_fill"]):
    N2.update(CP.PT_INPUTS, P_amb, T_amb)
    return make_vessel(0.020, m_COPV, SA_inCOPV, SA_outCOPV, h_in, HTC["copv_amb"], 0.020 * N2.rhomass())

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
                            "T_c", "T_wc", "P_c", "P_c_eq")}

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
        hist["T_c"].append(Tc); hist["T_wc"].append(copv["T_w"])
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

def save_transient_csv(res, filename):
    h = res["hist"]
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "transient_outputs")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, filename)
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["time_s", "time_min", "phase", "active_bottle", "P_set_psig", "mdot_kg_s",
                         "P_b_psig", "P_b_eq_psig", "T_b_K", "T_wb_K",
                         "P_c_psig", "P_c_eq_psig", "T_c_K", "T_wc_K"])
        for i in range(len(h["t"])):
            writer.writerow([h["t"][i] * 60.0, h["t"][i], h["phase"][i], h["bi"][i] + 1,
                             h["P_set"][i], h["mdot"][i],
                             h["P_b"][i], h["P_b_eq"][i], h["T_b"][i], h["T_wb"][i],
                             h["P_c"][i], h["P_c_eq"][i], h["T_c"][i], h["T_wc"][i]])
    print(f"Saved {path}")

#stepped sweep
bottles_cfg = [make_sizeHT, make_size500]
for dP_psi, t_s in [(300, 30), (400, 45), (500, 45), (500, 60), (1000, 120)]:
    r = run_fill_stepped(bottles_cfg, P_set0_g=300 * PSI, dP_step_g=dP_psi * PSI,
                         t_step=t_s, t_swap=t_swap_s, t_total=0.0, t_max=15.0*60.0)
    print(f"+{dP_psi:4d} psi/{t_s:3d}s | ok={r['reached']} | "
          f"t_fill={r['t_fill']/60:4.1f} min | Tc_max={r['T_c_max']:5.1f} K | "
          f"Pc_max={r['P_c_max']:4.0f} psig | Tb_min={r['T_b_min']:5.1f} K")

#transient plot for scheduled steps
res = run_fill_stepped(bottles_cfg, P_set0_g=300 * PSI, dP_step_g=P_step * PSI,
                       t_step=t_step_s, t_swap=t_swap_s, t_total=t_total_min * 60.0)
save_transient_csv(res, f"{T_amb}K_HTto500_{P_step}psi_{t_step_s}s_{t_total_min:.0f}min.csv")
h = res["hist"]
fig, ax = plt.subplots(2, 1, figsize=(9, 7), sharex=True, layout="constrained")
ax[0].plot(h["t"], h["P_c"], label="COPV live")
ax[0].plot(h["t"], h["P_c_eq"], label=f"COPV eq @ {T_amb}K")
#ax[0].plot(h["t"], h["P_b"], label="Active bottle live")
#ax[0].plot(h["t"], h["P_b_eq"], "--", label=f"Active bottle eq P @ {T_amb}K")
ax[0].axhline(P_target_eq_g / PSI, color="gray", ls=":", label=f"{P_target_eq_g/PSI:.0f} psig target")
ax[0].axvline(res["t_fill"] / 60.0, color="black", lw=0.9, label="End of fill")
ax[0].axhline(4350, color="red", ls=":", label="4350 psi COPV limit")
ax[0].set_ylabel("Pressure (psig)"); ax[0].grid(True); ax[0].legend(fontsize=8, ncol=2, framealpha=0.8)

ax[1].plot(h["t"], h["T_c"], label="COPV gas")
ax[1].plot(h["t"], h["T_wc"], label="COPV wall")
ax[1].plot(h["t"], h["T_b"], label="Active bottle gas")
ax[1].plot(h["t"], h["T_wb"], label="Active bottle wall")
ax[1].axhline(338.15, color="red", ls=":", label="338.15K COPV limit")
ax[1].axhline(233.15, color="red", ls=":", label="233.15K COPV limit")
ax[1].axhline(258, color="red", ls=":", label="258K FKM limit")
ax[1].set_xlabel("Time (min)"); ax[1].set_ylabel("Temperature (K)")
ax[1].axvline(res["t_fill"] / 60.0, color="black", lw=0.9, label="End of fill")
ax[1].grid(True); ax[1].legend(fontsize=8, ncol=2, framealpha=0.8)

fig.suptitle(f"GN2 fill @{T_amb}K stepped (+{P_step} psi/{t_step_s}s) | t_fill={res['t_fill']/60:.1f} min, "
             f"Tc_max={res['T_c_max']:.1f} K, Pc_max={res['P_c_max']:.0f} psig")
out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "transient_outputs")
os.makedirs(out_dir, exist_ok=True)
fig.savefig(os.path.join(out_dir, f"{T_amb}K_fill.png"), dpi=200)
plt.show()

