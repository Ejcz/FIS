from CoolProp.CoolProp import PropsSI as propssi
import CoolProp.CoolProp as CP
from scipy import integrate, optimize, constants
import numpy as np
import matplotlib.pyplot as plt
import mplcursors
import csv
import os
import re

#come back here: debug the end temperature or contour being weird
plt.close()
x = []
y = []
x1 = []
min_fill1 = []
y1 = []
fig, ax = plt.subplots(2, 2, figsize=(8,8), layout = "constrained")
ax[0,0].set_xlabel("Fill pressure (psi)")
ax[0,0].set_ylabel("Bottle volume (L)")
ax[0,0].grid(True)
ax[1,0].set_ylabel("End temperature (K)")
ax[1,0].set_xlabel("Bottle volume (L)")
ax[1,0].grid(True)
ax[0,1].set_xlabel("Rated pressure (psi)")
ax[0,1].set_ylabel("Bottle volume (L)")
ax[0,1].grid(True)
ax[1,1].set_xlabel("Rated pressure (psi)")
ax[1,1].set_ylabel("Bottle volume (L)")
colors = []
mdots = []
mdots1 = []
m_useds = []
fill_masses = []
fill_masses1 = []
T_b1s = []
T_b1s1 = []
P_b1s = []
P_b1s1 = []
press_masses = []
press_masses1 = []
T_fs = []
T_fs1 = []
T_bfs = []
Tcolors = []
Tcolors1 = []
all_mdots = []
all_mdots1 = []
choke_mdots1 = []
choke_mdots2 = []
LOx_mdots1 = []
LOx_mdots2 = []
IPA_mdots1 = []
IPA_mdots2 = []
excesses = []
expl_times = []
part_nums = []
COPV_ODs = []
statuses = []
bweights = []
BPs = []
BTs = []
choke_times = []
times1 = []
Tins1 = []
mdot_fails = []
mdot_orifice_fails = []
reg_choke_times = []
reg_mdots1 = []

# x2 = []
# y2 = []
# min_fill2 = []
# mdots2 = []
# BPs2 = []
# BTs2 = []
# excesses2 = []
# fill_masses2 = []
# press_masses2 = []
# P_b1s2 = []
# T_b1s2 = []
# T_fs2 = []
# T_bfs2 = []
# Tcolors2 = []
# all_mdots2 = []
# expl_times2 = []
# part_nums2 = []
# COPV_ODs2 = []
# statuses2 = []
# bweights2 = []
# choke_times2 = []
# times2 = []
# Tins2 = []
# reg_mdots2 = []
# mdot_fails2 = []
# min_fill2 = []
# reg_choke_times2 = []

#constants/variables
Vdot_LOx = 0.001111306 #m^3/s, nominal
mdot_LOx = 1.268 #kg/s
CF = 1.5 #adjust: collapse factor
m_LOx = 10*mdot_LOx #kg, nominal
Vdot_IPA = 0.001086247 #m^3/s, nominal
mdot_IPA = 0.932 #kg/s
m_IPA = 9.82 #kg, max
P_t = (500+14.7)*6894.757 #Pa, postreg P. inconsistent? come back here
P_tmin = (1000 + 14.7)*6894.757 #Pa, min P into reg
T_amb = 300 #K adjust: ambient temperature
V_uLOx = 0.00340 #m^3 nominal
V_uIPA = 0.00307 #m^3 min
V_utotal = 0.00699 #m^3 come back here: doesnt fully address Cf, unconservative. should prob use two separate fill_mass calls
T_b0 = 300 #K adjust: initial bottle temperature
dt = 0.05 #s
depl_time = max(m_LOx/mdot_LOx, m_IPA/mdot_IPA) #s
P_step = 20 #psi step
V_error = 0.0001
endPressureError = 5 #psi
m_guess_prev = 2.2 #kg
V_max = 29 #L cap on volume sweep
T_rating = 215.15 #K
T_tol = 0 #K, come back here
press = "idk"
P_set = (500+14.7)*6894.757 #adjust: regulator setpoint 
P_ullage_min = 3.4 * 10**6
P_ullage_max = 750*6894.757

D_orifice = 0.141 #in adjust: orifice diameter
A_orifice = ((D_orifice*0.0254/2)**2)*3.141592
C_df = 0.8 #conservative for PRV failure
C_dnom = 0.62 #nominal flow, fill pressure calcs
A_orifice_eff = A_orifice * C_dnom
A_orifice_fail = A_orifice * C_df
LID = 0.26*0.0254 #tubing ID in m
LA = (LID/2)**(2)*3.141592 #tubing area
P_loss = 0 #pressure loss across orifice
P_xtol = 1 #Pa
P_tol = 0.1*6894.757 #Pa, 0.1 psi tolerance on the expulsion end pressure
rho_n2_stp = propssi("D", "T", 294, "P", 101325, "nitrogen")*0.0283168 #reference T and P for reg flow curve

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


#filename = "C:/Users/Chris/Documents/Github/FIS/COPV/GN2_COPV_Options.csv" #adjust: COPV options filename
filename = os.path.join(os.path.dirname(os.path.abspath(__file__)), "GN2_COPV_Options.csv")
def readCSV(filename, colname):
    data = []
    with open(filename, newline="") as f:
        rows = list(csv.reader(f))
    col = rows[0].index(colname)
    rows = rows[1:]
    for row in rows:
        data.append(row[col])
    return data


def fill_mass(V_u, h_in):
    m_0 = V_u * propssi("D", "P", 101325, "T", T_amb, "nitrogen")
    u_u0 = propssi("UMASS", "T", T_amb, "P", 101325, "nitrogen") #will do GN2 purge
    def f(dm):
        m_ppres = m_0 + dm
        u_f = (m_0*u_u0 + dm*h_in)/m_ppres #mass energy balance for receiving tank
        N2.update(CP.DmassUmass_INPUTS, m_ppres/V_u, u_f)
        return N2.p() - P_t
    dm_hi = 2*propssi("D", "P", P_t, "T", T_amb, "nitrogen")*V_u #just a safe upper bound, can mostly ignore
    return optimize.brentq(f, 0, dm_hi)

class ThroatCondenses(Exception): #indicates two phase flow
    pass

class OrificeChokes(Exception):
    pass

def solve_sonic(S, P_b, h): #solves for P that gives Mach 1 flow (choke)
    def f(P):
        try:
            st = N2_PS(P, S)
            A = st.speed_sound() #sqrt(gamma R T) but for real gas
            hP = st.hmass()
        except ValueError:
            return 1e6
        return max(0, 2*(h-hP))**(1/2) - A #valid for steady adiabatic
    hi = 0.9999*P_b

    if f(hi) >= 0:
        raise ValueError
    for frac in (0.4, 0.2, 0.05): #slowly move the lower bound down while avoiding 2 phase flow
        lo = frac * P_b
        if f(lo) > 0: #low guess is supersonic
            P_fill = optimize.brentq(f, lo, hi, xtol = P_xtol)
            if abs(f(P_fill)) > 3:
                raise ThroatCondenses
            return P_fill
    raise ValueError

def solve_throatP(Area, h, mdot, S, sonicP, P_b): #static P in the orifice so that continuity velocity = isentropic velocity
    def f(P): #velocity
        st = N2_PS(P, S)
        v1 = mdot/(st.rhomass()*Area)
        v2 = max(0, 2*(h-st.hmass()))**(1/2)
        return v1-v2
    throat_P = optimize.brentq(lambda P: f(P), sonicP, 0.999999*P_b, xtol = P_xtol)
    return throat_P, mdot/(N2_PS(throat_P, S).rhomass() * Area) #are brackets ok?

def choke(Area, S, h, P_b, sonicP = None): #flow capacity
    if sonicP is None:
        sonicP = solve_sonic(S, P_b, h)
    st = N2_PS(sonicP, S)
    return Area*st.rhomass()*st.speed_sound()

def fail_mdot(P_max, T): #failed-reg mdot capacity of orifice at a timestep
    S = propssi("S", "P", P_max, "T", T, "nitrogen")
    h = propssi("H", "P", P_max, "T", T, "nitrogen")
    return choke(A_orifice_fail, S, h, P_max)

def solve_recovery(LA, mdot, P_o, v_o, h_0, P_up): #borda-carnot sudden expansion recovery. h is conserved
    S = N2_HP(h_0, P_up).smass() #upstream conditions
    h_o = N2_PS(P_o, S).hmass() #specific enthalpy thru orifice
    v_o = (2*(h_0-h_o))**(1/2)

    rho_d = N2_HP(h_o, P_o).rhomass() #initial guess
    v_d = mdot/(rho_d*LA) #downstream velocity
    P_d0 = 0 #initial state
    error = 1 #placeholder
    for i in range(50):
        h_d = h_0 - 0.5*(v_d)**(2) #velocity from energy
        P_d = P_o + mdot/(LA)*(v_o-v_d)
        rho_d = N2_HP(h_d, P_d).rhomass()
        v_d = mdot/(rho_d*LA)

        error = abs(P_d - P_d0)
        P_d0 = P_d
        if error < P_xtol:
            break
    return P_d


#burn start to end
def size_bottle(P_b0, m_usedguess = 2.2): #P_b0 = before prepressurization
    #constants
    m_used = 0 #kg
    m_pres = 0.2641458904 #kg, initial guess for pressurization mass
    error = 1 #placeholder

    S = propssi("S", "T", T_b0, "P", P_b0, "nitrogen") #J/kgK, flow assumed to be isentropic so specific S stays constant
    rho_b0 = propssi("D", "P", P_b0, "T", T_b0, "nitrogen") #kg/m^3, flow from bottle assumed to be adiabatic
    rho_end = propssi("D", "P", P_tmin, "S", S, "nitrogen") #kg/m^3

    while error > V_error:
        time = 0 #s
        m_used = 0 #kg
        mdots_LOx = [] #lists are for GN2 btw
        mdots_IPA = []
        mdots_total = []
        
        V_b = m_usedguess/(rho_b0-rho_end) #m^3, guess bottle volume based on m_used
        rho_b1 = rho_b0-m_pres/V_b #density after pressurization, before burn
        u_b0 = N2_DS(rho_b0, S).umass() #specfic internal energy before pressurization
        u_b1 = N2_DS(rho_b1, S).umass() #specfic internal energy after pressurization
        h_in = V_b*(rho_b0*u_b0-rho_b1*u_b1)/m_pres #enthalpy of GN2 going into reg (and out of bottle) during pressurization found by mass energy balance, J/kg

        # m_presLOx = fill_mass(V_uLOx, h_in) #no line volume, need to play around with CF. kinda sketch
        # m_presIPA = fill_mass(V_uIPA, h_in)
        # m_pres = m_presLOx * 1.5 + m_presIPA
        m_pres = CF*fill_mass(V_uLOx, h_in) + fill_mass(V_uIPA, h_in)

        rho_b = rho_b0-(m_used+m_pres)/V_b #recalculated after properly solving m_pres
        rho_b1 = rho_b0-m_pres/V_b #this is for the start of burn btw
        P_b1 = propssi("P", "D", rho_b1, "S", S, "nitrogen")
        T_b1 = propssi("T", "P", P_b1, "D", rho_b1, "nitrogen")
        
        while (time <= depl_time):
            h_b = N2_DS(rho_b, S).hmass() #isentropic flow, specific H bottle = specific H tanks
            rho_in = N2_HP(h_b, P_t).rhomass() #rho GN2 going into tanks
            
            mdot_LOx = Vdot_LOx * CF * rho_in #flow of GN2 into LOx tank, kg/s does velocity decrease when paths split (ignoring friction)? come back here
            mdot_IPA = Vdot_IPA * rho_in #flow of GN2 into IPA tank, kg/s
            mdot_total = mdot_LOx + mdot_IPA

            mdots_LOx.append(mdot_LOx)
            mdots_IPA.append(mdot_IPA)
            mdots_total.append(mdot_total)

            m_used += mdot_total * dt
            rho_b = rho_b0-(m_used+m_pres)/V_b #kg/m^3

            time += dt
        error = abs(m_usedguess-m_used-m_pres)
        m_usedguess = m_used+m_pres

    P_b = propssi("P", "S", S, "D", rho_b, "nitrogen")
    T_f = propssi("T", "S", S, "D", rho_b, "nitrogen")

    if abs(P_b-P_tmin) <= endPressureError*6894.757: #5 psi
        endreached = True
    else:
        endreached = False

    # print(f"m_used: {m_used:.3f} kg in {time:.3f}s")
    # print(f"V_b: {1000*V_b:.2f}L, fill mass: {rho_b0*V_b:.3f} kg, pressurization mass: {m_pres:.3f} kg\nP_b0: {P_b0/6894.757:.0f} psi, P_b1: {P_b1/6894.757:.0f} psi, T_b1: {T_b1:.0f} K, T_f: {T_f:.0f}\nMin pressure reached: {endreached}")
    # print(f"LOx max m dot: {max(mdots_LOx):.3f}kg/s @ {(mdots_LOx.index(max(mdots_LOx))+1)*dt:.3f}s")
    # print(f"IPA max m dot: {max(mdots_IPA):.3f}kg/s @ {(mdots_IPA.index(max(mdots_IPA))+1)*dt:.3f}s")
    # print(f"Total max m dot: {max(mdots_total):.3f}kg/s @ {(mdots_total.index(max(mdots_total))+1)*dt:.3f}s")
    # print("---------------------------------------------------------------------------------------")
    output = {
        "V_b":V_b,
        "mdots_LOx_max":max(mdots_LOx),
        "mdots_IPA_max":max(mdots_IPA),
        "mdots_total_max":max(mdots_total),
        "endreached":endreached,
        "fill_mass":rho_b0*V_b,
        "P_b1":P_b1,
        "T_b1":T_b1,
        "m_pres":m_pres,
        "T_f":T_f,
        "mdots_total":mdots_total,
        "m_used":m_used
    }
    return output

#Function that tries bottles and appends lists for plotting
def tryP_b0(P_b0):
    global m_guess_prev
    output = size_bottle(P_b0, m_guess_prev)
    m_guess_prev = output["m_used"] + output["m_pres"]
    x.append(P_b0/6894.757293) #psi
    y.append(1000*output["V_b"]) #L
    mdots.append((output["mdots_LOx_max"], output["mdots_IPA_max"], output["mdots_total_max"]))
    if output["endreached"] == True:
        colors.append("blue")
    else:
        colors.append("red")
    fill_masses.append(output["fill_mass"])
    press_masses.append(output["m_pres"])
    P_b1s.append(output["P_b1"]/6894.757293) #psi
    T_b1s.append(output["T_b1"])
    T_fs.append(output["T_f"])
    if output["T_f"] > T_rating:
        Tcolors.append("blue")
    else:
        Tcolors.append("red")
    all_mdots.append(output["mdots_total"])
    m_useds.append(output["m_used"])

def reg_mdot_max(P_in, T_b, P_set_psig = P_set/6894.757): #use interpolation/formula to find flow capacity of reg at conditions
    P_in = P_in/6894.757 - 14.696
    mdot_out = 0.795*P_set_psig
    q = np.interp(P_in, [1000, 1308], [332, mdot_out]) #interpolate assuming linear increase of SCFM from 332 to mdot_out
    return q*0.548e-3*np.sqrt(294.26/T_b)

#trying and plotting COPVs
def use_bottle(P_b0, V_b): #come back here for orifice (mdot_reg < mdot_total? check reg flow curve)
    time = 0 #s
    m_used = 0 #kg
    m_pres = 0.08 #kg, initial guess
    mdots_LOx = []
    mdots_IPA = []
    mdots_total = []
    mdots_choke = []
    mdots_reg = []
    mdots_fail = []
    Ps = []
    Ts = []
    Tins = []
    times = []
    S = propssi("S", "T", T_b0, "P", P_b0, "nitrogen") #J/kgK, flow assumed to be isentropic so specific S stays constant
    rho_b0 = propssi("D", "P", P_b0, "T", T_b0, "nitrogen") #kg/m^3, flow from bottle assumed to be adiabatic
    rho_end = propssi("D", "P", P_tmin, "S", S, "nitrogen") #kg/m^3

    # m_presLOx = fill_mass(V_uLOx, h_in) #no line volume COME BACK HERE
    # m_presIPA = fill_mass(V_uIPA, h_in)
    # m_pres = m_presLOx * 1.5 + m_presIPA #add a check on this? come back here, kinda sketch
    m_avail = V_b*(rho_b0-rho_end)
    u_b0 = N2_DS(rho_b0, S).umass()
    for i in range(50):
        m_pres = min(m_pres, m_avail*0.99999)
        rho_b1 = rho_b0-m_pres/V_b
        u_b1 = N2_DS(rho_b1, S).umass()
        h_in = V_b*(rho_b0*u_b0-rho_b1*u_b1)/m_pres
        m_new = CF*fill_mass(V_uLOx, h_in) + fill_mass(V_uIPA, h_in)
        done = abs(m_pres - m_new) < 0.00001
        m_pres = m_new
        if done:
            break

    if m_pres > m_avail: #come back here to figure out margin + m_pres
        return None 
            # "rho_margin":(m_avail-m_pres)/V_b,
            # "T_bf":propssi("T", "S", S, "D", rho_end, "nitrogen"),
            # "m_pres":m_pres
            

    m_used = 0 #kg
    rho_b = rho_b0-(m_used+m_pres)/V_b #need to recalculate these after m_pres calc
    rho_b1 = rho_b0-m_pres/V_b #these are for the start of burn btw
    P_b1 = propssi("P", "D", rho_b1, "S", S, "nitrogen")
    T_b1 = propssi("T", "P", P_b1, "D", rho_b1, "nitrogen")

    P_b = P_b1
    P_throat = 0
    t_reg = None
    t_choke = None
    t_reg_choke = None
    min_choke_ratio = np.inf
    min_P_inreg = np.inf
    min_reg_ratio = np.inf
    P_inreg = P_b
    P_inregs = []
    aborted = False
    while (time < depl_time) & (P_inreg > P_tmin ): #come back here: check outputs with check valve and also line flow
        st = N2_DS(rho_b, S)
        h_b = st.hmass() #isentropic flow, specific H bottle = specific H tanks
        T_b = st.T()
        st = N2_HP(h_b, P_t)
        T_in = st.T() #T going into prop tanks. check this at the end? come back here
        rho_in = st.rhomass() #rho GN2 going into tanks
        
        mdot_LOx = Vdot_LOx * CF * rho_in
        mdot_IPA = Vdot_IPA * rho_in
        mdot_total = mdot_LOx + mdot_IPA

        try:
            sonicP = solve_sonic(S, P_b, h_b)
            mdot_choke = choke(A_orifice_eff, S, h_b, P_b, sonicP) #flow capacity at nominal, using Cd 0.62 is conservative bc it requires higher vdot and v so closer to choking
            choke_ratio = mdot_choke/mdot_total
            min_choke_ratio = min(choke_ratio, min_choke_ratio)
            mdot_orifice_fail = choke(A_orifice_fail, S, h_b, P_b, sonicP) #flow capacity in reg failure
            if (choke_ratio < 1):
                t_choke = time
                aborted = True
                print(f"Orifice choked at {time:.3f}s and orifice ratio {choke_ratio}")
                break
            mdot_capped = mdot_total
            P_throat, v_throat = solve_throatP(A_orifice_eff, h_b, mdot_capped, S, sonicP, P_b)
            #deltaP = P_b - P_throat, come back here
            P_inreg = solve_recovery(LA, mdot_capped, P_throat, v_throat, h_b, P_b) #post recovery static P going into reg
            mdot_reg_max = reg_mdot_max(P_inreg, T_b) #maximum mdot that the reg can pass with our setpoint at each timestep. must be greater than combined mdot
            reg_ratio = mdot_reg_max/mdot_total
            min_reg_ratio = min(reg_ratio, min_reg_ratio)
            if (reg_ratio < 1): #if reg flow capacity limits flow then raise issue
                t_reg_choke = time
                aborted = True
                print(f"Reg choked at {time:.3f}s and reg ratio {reg_ratio}")
        except ThroatCondenses:
            t_choke = time
            print(f"Orifice condensed at {time:.3f}s and P_b {P_b/6894.757:.0f} psi")
            aborted = True
            break
        except ValueError as e:
            print(f"Orifice failed at {time:.3f}s and P_b {P_b/6894.757:.0f} psi: {e}")
            aborted = True
            break
        min_P_inreg = min(P_inreg, min_P_inreg)

        if (P_inreg < P_tmin) & (t_reg is None):
            t_reg = time

        mdots_LOx.append(mdot_LOx)
        mdots_IPA.append(mdot_IPA)
        mdots_total.append(mdot_total)
        Ps.append(P_b/6894.757)
        P_inregs.append(P_inreg/6894.757)
        Ts.append(T_b) #temp of gn2 in bottle
        Tins.append(T_in)
        times.append(time)
        mdots_choke.append(mdot_choke)
        mdots_reg.append(mdot_reg_max)
        mdots_fail.append(mdot_orifice_fail) #mdots thru orifice if reg fails, using Cd 0.8

        m_used += mdot_total * dt
        rho_b = rho_b0-(m_used+m_pres)/V_b #kg/m^3
        P_b = N2_DS(rho_b, S).p()
        
        time += dt
    if not mdots_total:
        return None
    rho_end_eff = propssi("D", "P", P_tmin + (Ps[-1]-P_inregs[-1])*6894.757, "S", S, "nitrogen") #propssi("D", "S", S, "P", P_tmin + P_loss, "nitrogen")
    T_bf = propssi("T", "S", S, "D", max(rho_b, rho_end_eff), "nitrogen") #end of burn
    T_f = propssi("T", "S", S, "D", rho_end_eff, "nitrogen") #end of expulsion
    T_margin = T_f - T_rating
    m_excess = rho_b * V_b - rho_end_eff * V_b

    # print(f"m_used: {m_used:.3f} kg in {time:.3f}s")
    # print(f"V_b: {1000*V_b:.2f}L, fill mass: {rho_b0*V_b:.3f} kg, pressurization mass: {m_pres:.3f} kg\nP_b0: {P_b0/6894.757:.0f} psi, P_b1: {P_b1/6894.757:.0f} psi, T_b1: {T_b1:.0f} K, T_f: {T_f:.0f} K")
    # print(f"LOx max m dot: {max(mdots_LOx):.3f}kg/s @ {(mdots_LOx.index(max(mdots_LOx))+1)*dt:.3f}s")
    # print(f"IPA max m dot: {max(mdots_IPA):.3f}kg/s @ {(mdots_IPA.index(max(mdots_IPA))+1)*dt:.3f}s")
    # print(f"Total max m dot: {max(mdots_total):.3f}kg/s @ {(mdots_total.index(max(mdots_total))+1)*dt:.3f}s")
    output = {
        "success":True,
        "P_b0":P_b0,
        "T_b0":T_b0,
        "P_margin":-1e7 if aborted else min_P_inreg-P_tmin,
        "rho_margin":-1e7 if aborted else rho_b-rho_end_eff,
        "choke_ratio":min_choke_ratio,
        "t_choke":t_choke,
        "t_reg":t_reg,
        "t_reg_choke":t_reg_choke,
        "reg_ratio":min_reg_ratio,
        "P_inregs":P_inregs,
        "T_margin":T_margin,
        "Ps":Ps,
        "mdots_LOx_max":max(mdots_LOx),
        "mdots_IPA_max":max(mdots_IPA),
        "mdots_total_max":max(mdots_total),
        "m_excess":m_excess,
        "fill_mass":rho_b0*V_b,
        "P_b1":P_b1,
        "T_b1":T_b1,
        "Tins":Tins,
        "m_pres":m_pres,
        "T_f":T_f,
        "T_bf":T_bf,
        "Ts":Ts,
        "mdots_choke":mdots_choke,
        "mdots_total":mdots_total,
        "mdots_LOx":mdots_LOx,
        "mdots_IPA":mdots_IPA,
        "time":time,
        "times":times,
        "mdots_reg":mdots_reg,
        "mdots_fail":mdots_fail
        }
    return output

def stagnation_from_static(P, h0, mdot): #come back here: have to account for droop?
    v = 0.0
    for i in range(50):
        h = h0 - 0.5*(v**(2))
        rho = N2_HP(h, P).rhomass()
        v_new = mdot/(rho*LA)
        if abs(v - v_new) < 0.001:
            v = v_new
            break
        v = v_new
    else:
        raise ValueError

    h = h0 - 0.5*(v**(2))
    st = N2_HP(h, P)
    S = st.smass()
    M = v/st.speed_sound()
    N2.update(CP.HmassSmass_INPUTS, h0, S)
    P0 = N2.p()
    return M, P0, S

# def tank_state(P_guess, h_b): #loopy solve: P_tank --> rho into tank --> mdot into tank --> pressure drop and recovery --> P_tank = P_set - loss + recovery
#     rho_in = N2_HP(h_b, P_guess).rhomass() #rho into tank
#     mdot_LOx = Vdot_LOx * rho_in * CF
#     mdot_IPA = Vdot_IPA * rho_in
#     mdot = mdot_LOx + mdot_IPA
#     M, P0, S = stagnation_from_static(P_set, h_b, mdot) #nonisentropic flow across reg
#     sonicP = solve_sonic(S, P0, h_b)
#     mdot_choke = choke(A_orifice_eff, S, h_b, P0, sonicP)
#     ratio = mdot_choke/mdot
#     if ratio <= 1:
#         raise OrificeChokes(ratio)
#     P_throat, v_throat = solve_throatP(A_orifice_eff, h_b, mdot, S, sonicP, P0)
#     #deltaP = P_b - P_throat, come back here
#     P_intank = solve_recovery(LA, mdot, P_throat, v_throat, h_b, P0)
#     return P_intank, ratio, mdot, mdot_LOx, mdot_IPA, mdot_choke


# def use_bottle1(P_b0, V_b): #come back here for orifice (mdot_reg < mdot_total? check reg flow curve)
#     time = 0 #s
#     m_used = 0 #kg
#     m_pres = 0.08 #kg, initial guess
#     mdots_LOx = []
#     mdots_IPA = []
#     mdots_total = []
#     mdots_choke = []
#     mdots_reg = []
#     Ps = []
#     Ts = []
#     Tins = []
#     times = []
#     S = propssi("S", "T", T_b0, "P", P_b0, "nitrogen") #J/kgK, flow assumed to be isentropic so specific S stays constant
#     rho_b0 = propssi("D", "P", P_b0, "T", T_b0, "nitrogen") #kg/m^3, flow from bottle assumed to be adiabatic
#     rho_end = propssi("D", "P", P_tmin, "S", S, "nitrogen") #kg/m^3

#     # m_presLOx = fill_mass(V_uLOx, h_in) #no line volume COME BACK HERE
#     # m_presIPA = fill_mass(V_uIPA, h_in)
#     # m_pres = m_presLOx * 1.5 + m_presIPA #add a check on this? come back here, kinda sketch
#     m_avail = V_b*(rho_b0-rho_end)
#     u_b0 = N2_DS(rho_b0, S).umass()
#     for i in range(50):
#         m_pres = min(m_pres, m_avail*0.99999)
#         rho_b1 = rho_b0-m_pres/V_b
#         u_b1 = N2_DS(rho_b1, S).umass()
#         h_in = V_b*(rho_b0*u_b0-rho_b1*u_b1)/m_pres
#         m_new = fill_mass(V_utotal, h_in) #can't account for CF_pp of LOx with this
#         done = abs(m_pres - m_new) < 0.00001
#         m_pres = m_new
#         if done:
#             break

#     if m_pres > m_avail: #come back here to figure out margin + m_pres
#         return None
#             # "rho_margin":(m_avail-m_pres)/V_b,
#             # "T_bf":propssi("T", "S", S, "D", rho_end, "nitrogen"),
#             # "m_pres":m_pres
            

#     m_used = 0 #kg
#     rho_b = rho_b0-(m_used+m_pres)/V_b #need to recalculate these after m_pres calc
#     rho_b1 = rho_b0-m_pres/V_b #these are for the start of burn btw
#     P_b1 = propssi("P", "D", rho_b1, "S", S, "nitrogen")
#     T_b1 = propssi("T", "P", P_b1, "D", rho_b1, "nitrogen")

#     P_b = P_b1
#     t_choke = None
#     t_choke_reg = None
#     min_reg_ratio = np.inf
#     min_choke_ratio = np.inf
#     min_P_intank = np.inf
#     P_intanks = []
#     P_guess = P_set
#     min_P_intank = np.inf
#     max_P_intank = 0
#     min_choke_ratio = np.inf
#     while (time < depl_time) & (rho_b > rho_end): #come back here: check outputs with check valve and also line flow
#         st = N2_DS(rho_b, S)
#         h_b = st.hmass() #isentropic flow, specific H bottle = specific H tanks
#         T_b = st.T()
#         T_in = N2_HP(h_b, P_t).T() #T going into prop tanks. check this at the end? come back here

#         try:
#             for i in range(20):
#                 P_intank, ratio, mdot_total, mdot_LOx, mdot_IPA, mdot_choke = tank_state(P_guess, h_b) #guess P_tank of 400 psi
#                 if abs(P_guess - P_intank) < 1000:
#                     break
#                 P_guess = P_intank

#         except OrificeChokes as e:
#             t_choke = time
#             min_choke_ratio = min(e.args[0], min_choke_ratio)
#             print(f"Orifice choked at {time:.3f}s and ratio {e.args[0]:.2f}")
#             break
#         except ThroatCondenses:
#             print(f"Throat condensed at {time:.3f}s and P_b {P_b/6894.757:.0f} psi")
#             break
#         except ValueError as e:
#             print(f"Orifice failed at {time:.3f}s and P_b {P_b/6894.757:.0f} psi: {e}")
#             break
#         min_P_intank = min(P_intank, min_P_intank)

#         mdots_LOx.append(mdot_LOx)
#         mdots_IPA.append(mdot_IPA)
#         mdots_total.append(mdot_total)
#         mdot_reg_max = reg_mdot_max(P_b, T_b)
#         reg_ratio = mdot_reg_max/mdot_total
#         min_reg_ratio = min(min_reg_ratio, reg_ratio)
#         if reg_ratio < 1:
#             t_reg_choke = time
#             break
#         min_choke_ratio = min(min_choke_ratio, ratio)
#         min_P_intank = min(min_P_intank, P_intank)
#         max_P_intank = max(max_P_intank, P_intank)
#         Ps.append(P_b/6894.757)
#         P_intanks.append(P_intank/6894.757)
#         Ts.append(T_b) #temp of gn2 in bottle
#         Tins.append(T_in)
#         times.append(time)
#         mdots_choke.append(mdot_choke)
#         mdots_reg.append(mdot_reg_max)

#         m_used += mdot_total * dt
#         rho_b = rho_b0-(m_used+m_pres)/V_b #kg/m^3
#         P_b = N2_DS(rho_b, S).p()
        
#         time += dt
#     if not mdots_total:
#         return None
#     T_bf = propssi("T", "S", S, "D", max(rho_b, rho_end), "nitrogen") #end of burn
#     T_f = propssi("T", "S", S, "D", rho_end, "nitrogen") #end of expulsion
#     T_margin = T_f - T_rating
#     m_excess = rho_b * V_b - rho_end * V_b

#     # print(f"m_used: {m_used:.3f} kg in {time:.3f}s")
#     # print(f"V_b: {1000*V_b:.2f}L, fill mass: {rho_b0*V_b:.3f} kg, pressurization mass: {m_pres:.3f} kg\nP_b0: {P_b0/6894.757:.0f} psi, P_b1: {P_b1/6894.757:.0f} psi, T_b1: {T_b1:.0f} K, T_f: {T_f:.0f} K")
#     # print(f"LOx max m dot: {max(mdots_LOx):.3f}kg/s @ {(mdots_LOx.index(max(mdots_LOx))+1)*dt:.3f}s")
#     # print(f"IPA max m dot: {max(mdots_IPA):.3f}kg/s @ {(mdots_IPA.index(max(mdots_IPA))+1)*dt:.3f}s")
#     # print(f"Total max m dot: {max(mdots_total):.3f}kg/s @ {(mdots_total.index(max(mdots_total))+1)*dt:.3f}s")
#     output = {
#         "success":True,
#         "P_margin":min(min_P_intank - P_ullage_min, P_ullage_max - max_P_intank), #so this becomes difference btwn P_intank and desired ullage pressure
#         "rho_margin":rho_b-rho_end,
#         "choke_ratio":min_choke_ratio,
#         "t_choke":t_choke,
#         "P_intanks":P_intanks,
#         "T_margin":T_margin,
#         "Ps":Ps,
#         "mdots_LOx_max":max(mdots_LOx),
#         "mdots_IPA_max":max(mdots_IPA),
#         "mdots_total_max":max(mdots_total),
#         "m_excess":m_excess,
#         "fill_mass":rho_b0*V_b,
#         "P_b1":P_b1,
#         "T_b1":T_b1,
#         "m_pres":m_pres,
#         "T_f":T_f,
#         "Tins":Tins,
#         "Ts":Ts,
#         "T_bf":T_bf,
#         "mdots_total":mdots_total,
#         "mdots_LOx":mdots_LOx,
#         "mdots_IPA":mdots_IPA,
#         "mdots_choke":mdots_choke,
#         "time":time,
#         "times":times,
#         "t_reg_choke":t_choke_reg,
#         "reg_ratio":min_reg_ratio,
#         "mdots_reg":mdots_reg
#         }
#     return output

def endT(P_fill):
    S = propssi("S", "P", P_fill, "T", T_b0, "nitrogen")
    return propssi("T", "P", P_tmin+P_loss, "S", S, "nitrogen")

P_lo = P_tmin*1.1
P_hi = 5300*6894.757

#come back here, make part of loop
if (endT(P_lo) > (T_rating + T_tol)) & (endT(P_hi) < (T_rating + T_tol)): #if lower bound meets temp req and upper bound doesnt, solve for greatest upper bound
    P_fillmax = optimize.brentq(lambda P: endT(P) - (T_rating + T_tol), P_lo, P_hi, xtol = 0.1*6894.757)
else:
    P_fillmax = P_hi #if not, P_lo always < P_hi and P_lo basically always fulfills the temperature requirement so P_hi also fulfills temperature requirement within a realistic range (we're not going above 6 ksi)

def margin(P, V_b, fn, key = "P_margin"):
    out = fn(P, V_b)
    if out is None: #pressure too low
        return -1e7
    else:
        return out[key]

def solve_fill_up(V_b, P_rating):
    hi = P_rating #pressure checks for burn time
    out_hi = use_bottle(hi, V_b)
    if (out_hi is None) or (out_hi["P_margin"] < 0): #if rated pressure doesnt work it's all cooked
        return (np.nan, hi, "cooked")
    if margin(P_lo, V_b, use_bottle) >= 0: #good even at lowest pressure
        P_min = P_lo
    else: #if not then solve for the min fill pressure
        P_min = optimize.brentq(lambda P: margin(P, V_b, use_bottle), P_lo, hi, xtol = P_xtol)

#P_min is minimum fill for depl_time burn, P_fill is with 10% margin
    P_fill = min(1.1*P_min, hi) #add margin to min fill
    out = use_bottle(P_fill, V_b) #T checks
    if out is None: #when not enough gas to pressurize or choke at first timestep
        return (P_min, P_fill, "cooked")
    if out["T_bf"] < T_rating: #need to find a higher fill pressure to meet temp rating (not exact burn time)
        if out_hi["T_bf"] < T_rating: #if rated pressure doesn't work for temperature it's cooked
            return (P_min, hi, "cooked")
        try: #get exact margin of 0 for T
            P_fill = optimize.brentq(lambda P: use_bottle(P, V_b)["T_bf"]-T_rating, P_fill, hi, xtol = P_xtol)
        except (ValueError, TypeError):
            return (P_min, hi, "ok")
    out = use_bottle(P_fill, V_b)
    if (out["T_bf"] >= T_rating) & (out["time"] >= depl_time) & (out["choke_ratio"] > 1) & (out["P_margin"] > -1*P_tol):
        if out["T_f"] >= T_rating: #nice
            return (P_min, P_fill, "good")
        return (P_min, P_fill, "ok at burn end")
    else:
        return (P_min, P_fill, "not ok")

# def solve_fill_down(V_b, P_rating):
#     hi = P_rating
#     out_hi = use_bottle1(hi, V_b)
#     if (out_hi is None) or (out_hi["rho_margin"] < 0):
#         return (np.nan, hi, "cooked")
#     if margin(P_lo, V_b, use_bottle1, "rho_margin") >= 0: #good even at lowest pressure
#         P_min = P_lo
#     else:
#         P_min = optimize.brentq(lambda P: margin(P, V_b, use_bottle1, "rho_margin"), P_lo, hi)

#     P_fill = min(1.1*P_min, hi)
#     out = use_bottle1(P_fill, V_b)
#     if out is None:
#         return (P_min, P_fill, "cooked")
#     if out["T_bf"] < T_rating: #need to find a higher fill pressure to meet temp rating (not exact burn time)
#         if out_hi["T_bf"] < T_rating: #highest fill doesnt meet temp requirement is cooked
#             return (P_min, hi, "cooked")
#         try: #try solving for fill P
#             P_fill = optimize.brentq(lambda P: use_bottle1(P, V_b)["T_bf"]-T_rating, P_fill, hi)
#         except (ValueError, TypeError):
#             return (P_min, hi, "ok")
#     out = use_bottle1(P_fill, V_b)
#     if (out["T_bf"] >= T_rating) & (out["time"] >= depl_time) & (out["choke_ratio"] > 1) & (out["P_margin"] > 0):
#         if out["T_f"] >= T_rating:
#             return (P_min, P_fill, "good")
#         return (P_min, P_fill, "ok at burn end")
#     else:
#         return (P_min, P_fill, "not ok")

def usebottle(P_min, P_fill, V_b, partnum, OD, man, status, weight):
    output = use_bottle(P_fill, V_b)
    if output is None:
        print(f"{man} {partnum} skipped")
        return
    if (status != "cooked") & (output["t_choke"] is not None):
        status = f"{status}, chokes at {output["t_choke"]:.2f}s"
    x1.append(P_fill/6894.757293)
    y1.append(1000*V_b)
    min_fill1.append(P_min/6894.757293)
    mdots1.append((output["mdots_LOx_max"], output["mdots_IPA_max"], output["mdots_total_max"]))
    BPs.append(output["Ps"])
    excesses.append(output["m_excess"])
    fill_masses1.append(output["fill_mass"])
    press_masses1.append(output["m_pres"])
    P_b1s1.append(output["P_b1"]/6894.757293)
    T_b1s1.append(output["T_b1"])
    T_fs1.append(output["T_f"])
    T_bfs.append(output["T_bf"])
    if (output["T_f"] >= (T_rating+T_tol)) & (output["time"] >= depl_time) & (output["choke_ratio"] > 1) & (output["reg_ratio"] > 1) & (output["P_margin"] > -1*P_tol) & (output["reg_ratio"] > 1):
        Tcolors1.append("lightgreen")
    else:
        Tcolors1.append("salmon")
    all_mdots1.append(output["mdots_total"])
    expl_times.append(output["time"])
    part_nums.append(f"{man} " + partnum)
    COPV_ODs.append(OD)
    statuses.append(status)
    bweights.append(weight)
    choke_times.append(output["t_choke"])
    LOx_mdots1.append(output["mdots_LOx"])
    IPA_mdots1.append(output["mdots_IPA"])
    Tins1.append(output["Tins"])
    BTs.append(output["Ts"])
    times1.append(output["times"])
    choke_mdots1.append(output["mdots_choke"])
    reg_choke_times.append(output["t_reg_choke"])
    reg_mdots1.append(output["mdots_reg"])
    mdot_fail = fail_mdot(output["P_b0"], output["T_b0"]) #orifice mdot during reg failure, Cd 0.8 instead of 0.62 for max flow to PRVs
    mdot_fails.append(mdot_fail) #max reg-failure orifice mdot
    mdot_orifice_fails.append(output["mdots_fail"]) #transient reg-failure orifice mdot

# def usebottle1(P_min, P_fill, V_b, partnum, OD, man, status, weight):
#     output = use_bottle1(P_fill, V_b)
#     if output is None:
#         print(f"{man} {partnum} skipped")
#         return
#     if (status != "cooked") & (output["t_choke"] is not None):
#         status = f"{status}, chokes at {output["t_choke"]:.2f}s"
#     x2.append(P_fill/6894.757293)
#     y2.append(1000*V_b)
#     min_fill2.append(P_min/6894.757)
#     mdots2.append((output["mdots_LOx_max"], output["mdots_IPA_max"], output["mdots_total_max"]))
#     BPs2.append(output["Ps"])
#     excesses2.append(output["m_excess"])
#     fill_masses2.append(output["fill_mass"])
#     press_masses2.append(output["m_pres"])
#     P_b1s2.append(output["P_b1"]/6894.757293) #psi
#     T_b1s2.append(output["T_b1"])
#     T_fs2.append(output["T_f"])
#     T_bfs2.append(output["T_bf"])
#     if (output["T_f"] >= (T_rating+T_tol)) & (output["time"] >= depl_time) & (output["choke_ratio"] > 1) & (output["P_margin"] > 0):
#         Tcolors2.append("lightgreen")
#     else:
#         Tcolors2.append("salmon")
#     all_mdots2.append(output["mdots_total"])
#     expl_times2.append(output["time"])
#     part_nums2.append(f"{man} " + partnum)
#     COPV_ODs2.append(OD)
#     statuses2.append(status)
#     bweights2.append(weight)
#     choke_times2.append(output["t_choke"])
#     LOx_mdots2.append(output["mdots_LOx"])
#     IPA_mdots2.append(output["mdots_IPA"])
#     Tins2.append(output["Tins"])
#     BTs2.append(output["Ts"])
#     times2.append(output["times"])
#     choke_mdots2.append(output["mdots_choke"])
#     reg_choke_times2.append(output["t_reg_choke"])
#     reg_mdots2.append(output["mdots_reg"])
#     mdot_fail = fail_mdot(output["P_b1"], output["T_b1"]) #failure case, Cd 0.8 instead of 0.62 for max flow to PRVs
#     mdot_fails2.append(mdot_fail)

P_bsweep = 2000*6894.757293 #Pa, full fill pressure
while P_bsweep <= 4700*6894.757293: #4700 psi, sweep end
    tryP_b0(P_bsweep)
    P_bsweep += P_step*6894.757293

V_candidates = readCSV(filename, "V (L)")
P_candidates = readCSV(filename, "Rated pressure (psi)")
partnums = readCSV(filename, "Part #")
ODs = readCSV(filename, "Diameter (in)")
mans = readCSV(filename, "Company")
weights = readCSV(filename, "Weight (kg)")


for P_psi, V_L, partnum, OD, man, weight in zip(P_candidates, V_candidates, partnums, ODs, mans, weights, strict=True):
    if float(V_L) > V_max:
        continue
    V_b = float(V_L)/1000
    P_psi = P_psi.replace(",", "")
    P_psi = float(P_psi)*6894.757
    print("---------------------------------------------------------------------------------------")
    print(f"{man} {partnum} upstream\n")
    try:
        P_min, P_fill, status = solve_fill_up(V_b, P_psi)# come back here for solver
        usebottle(P_min, P_fill, V_b, partnum, float(OD), man, status, weight)
    except (ValueError, ThroatCondenses) as e:
        print(f"{man} {partnum} skipped: {e}")

# for P_psi, V_L, partnum, OD, man, weight in zip(P_candidates, V_candidates, partnums, ODs, mans, weights, strict=True):
#     if float(V_L) > V_max:
#         continue
#     V_b = float(V_L)/1000
#     P_psi = P_psi.replace(",", "")
#     P_psi = float(P_psi)*6894.757
#     print("---------------------------------------------------------------------------------------")
#     print(f"{man} {partnum} downstream\n")
#     try:
#         P_min_down, P_fill_down, status_down = solve_fill_down(V_b, P_psi)
#         usebottle1(P_min_down, P_fill_down, V_b, partnum, float(OD), man, status_down, weight)
#     except (ValueError, ThroatCondenses) as e:
#         print(f"{man} {partnum} skipped: {e}")

transient_man = "Alsafe" #adjust: manufacturer of COPV to output transient for
transient_part = "CRPIII-192-20.0-30-T" #adjust: part number of COPV to output transient for
def safe_name(s):
    return re.sub(r"[^A-Za-z0-9.\-]+", "_", s).strip("_")

def find_part(names, man = transient_man, partnum = transient_part):
    target = f"{man.strip()} {partnum.strip()}".upper()
    matches = [k for k, name in enumerate(names) if name.strip().upper() == target]
    if not matches:
        print(f"No bottle {man} {partnum} in results, transient CSV skipped")
        return None
    if len(matches) > 1:
        print(f"{man} {partnum} matched multiple bottles, using the first")
    return matches[0]

points = sorted(zip(x, y, colors, mdots, fill_masses, P_b1s, T_b1s, press_masses, T_fs, Tcolors, all_mdots, m_useds), key = lambda p: p[0])
sorted_x, sorted_y, sorted_colors, sorted_mdots, sorted_fill_masses, sorted_Pb1s, sorted_Tb1s, sorted_press_masses, sorted_Tfs, sorted_Tcolors, sorted_all_mdots, sorted_m_useds = zip(*points)
ax[0,0].plot(sorted_x, sorted_y, color = "gray", linestyle = "-")
ax[1,0].plot(sorted_y, sorted_Tfs, color = "gray", linestyle = "-")
P_grid = np.linspace(min(sorted_x)*0.95, max(sorted_x)*1.25, 40)
V_grid = np.linspace(min(sorted_y)*0.95, V_max, 40)
T_grid = np.full((len(V_grid), len(P_grid)), np.nan)
sc = ax[0,0].scatter(sorted_x, sorted_y, c = sorted_colors, zorder = 3)
sc1 = ax[1,0].scatter(sorted_y, sorted_Tfs, c= sorted_Tcolors, zorder = 3)

cursor1 = mplcursors.cursor(sc, hover=mplcursors.HoverMode.Transient)
@cursor1.connect("add")
def on_add(sel):
    LOx, IPA, total = sorted_mdots[sel.index]
    P = sorted_x[sel.index]
    P1 = sorted_Pb1s[sel.index]
    V = sorted_y[sel.index]
    T1 = sorted_Tb1s[sel.index]
    TF = sorted_Tfs[sel.index]
    FM = sorted_fill_masses[sel.index]
    PM = sorted_press_masses[sel.index]
    sel.annotation.set_text(f"{V:.2f} L tank\n{FM:.3f} kg fill mass\n{PM:.3f} kg press mass\n{P:.0f} psi full\n{P1:.0f} psi burn start\n{T1:.0f}K burn start\n{TF:.0f}K burn end\n{LOx:.3f} kg/s LOx\n{IPA:.3f} kg/s IPA\n{total:.3f} kg/s total")
    sel.annotation.get_bbox_patch().set(fc="lightgreen", alpha=1)

cursor2 = mplcursors.cursor(sc1, hover=mplcursors.HoverMode.Transient)
@cursor2.connect("add")
def on_add(sel):
    V = sorted_y[sel.index]
    TF = sorted_Tfs[sel.index]
    sel.annotation.set_text(f"{V:.2f} L tank\n{TF:.3f}K final temp")
    sel.annotation.get_bbox_patch().set(fc="lightgreen", alpha=1)

fig.suptitle(f"GN2 COPV blowdown sizing {T_amb}K T_amb", fontsize = 13, fontweight = "bold")

m_total = [mu + mp for mu, mp in zip(sorted_m_useds, sorted_press_masses)]
for i, P in enumerate(P_grid):
    S = propssi("S", "T", T_b0, "P", 6894.757*P, "nitrogen")
    rho_0 = propssi("D", "T", T_b0, "P", 6894.757*P, "nitrogen")
    rho_min = propssi("D", "S", S, "P", P_tmin, "nitrogen")
    m_tot = np.interp(P, sorted_x, m_total)
    for j, V in enumerate(V_grid):
        rho_end = max(rho_0 - m_tot/(V/1000), rho_min)
        T_grid[j,i] = N2_DS(rho_end, S).T()

vmin, vmax = np.nanmin(T_grid), np.nanmax(T_grid)
levels = np.linspace(vmin, vmax, 20)



if not x1:
    print("All upstream orifice bottles were fried")
else:
    points1 = sorted(zip(x1, y1, mdots1, fill_masses1, P_b1s1, T_b1s1, press_masses1, T_fs1, Tcolors1, all_mdots1, excesses, expl_times, part_nums, COPV_ODs, statuses, bweights, BPs, T_bfs, choke_times, mdot_fails, reg_choke_times, min_fill1), key = lambda p: p[12])
    sorted_x1, sorted_y1, sorted_mdots1, sorted_fill_masses1, sorted_P_b1s1, sorted_Tb1s1, sorted_press_masses1, sorted_T_fs1, sorted_Tcolors1, sorted_all_mdots1, sorted_excesses, sorted_expl_times, sorted_part_nums, sorted_COPV_ODs, sorted_statuses, sorted_weights, sorted_BPs, sorted_T_bfs, sorted_choke_times, sorted_mdot_fails, sorted_reg_choke_times, sorted_min_fill1 = zip(*points1, strict = True)
    csvname = f"{T_amb}K_upstream{D_orifice}in.csv"
    output_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(output_dir, exist_ok=True)
    csvname = os.path.join(output_dir, csvname)
    with open(csvname, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["Part_num", "OD_in", "min_fill_psi", "P_b0_psi", "P_b1_psi", "V_b_L", "T_b1_K", "T_bf_K", "T_f_K", "fill_mass_kg", "press_mass_kg", "mdot_LOx_max_kg_s", "mdot_IPA_max_kg_s",
                        "mdot_total_max_kg_s", "all_mdots_kg_s", "everything_ok", "expl_time_s", "weight_kg", "Ps_psi", "choke_time_s", "regchoke_time_s", "mdot_fail_kg_s"]) #T_sk?
        for px, vy, col, (lox, ipa, tot), fm, P1, T1, pm, T_f, amd, ext, pn, od, kg, bps, T_bf, CT, mdf, RCT, mf in zip(sorted_x1, sorted_y1, sorted_Tcolors1, sorted_mdots1, sorted_fill_masses1, sorted_P_b1s1, sorted_Tb1s1, sorted_press_masses1, sorted_T_fs1, sorted_all_mdots1, sorted_expl_times, sorted_part_nums, sorted_COPV_ODs, sorted_weights, sorted_BPs, sorted_T_bfs, sorted_choke_times, sorted_mdot_fails, sorted_reg_choke_times, sorted_min_fill1):
            writer.writerow([pn, od, mf, px, P1, vy, T1, T_bf, T_f, fm, pm, lox, ipa, tot, amd, col == "lightgreen", ext, kg, bps, CT, RCT, mdf])
    
    k_up = find_part(part_nums)
    if k_up is not None:
        csvname2 = f"{T_amb}K_{safe_name(part_nums[k_up])}_upstream{D_orifice}in_transient.csv"
        output_dir2 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "transient_outputs")
        os.makedirs(output_dir2, exist_ok=True)
        csvname2 = os.path.join(output_dir2, csvname2)
        with open(csvname2, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["time_s", "P_b_psi", "T_b_K", "T_in_K",
                            "mdot_total_kg_s", "mdot_orifice_kg_s", "mdot_orifice_fail_kg_s", "mdot_max_reg_kg_s",
                            "mdot_LOx_kg_s", "mdot_IPA_kg_s"])
            for t, Pb, Tb, Tin, tot, lox, ipa, choke_md, reg_md, fail_md in zip(times1[k_up], BPs[k_up], BTs[k_up], Tins1[k_up], all_mdots1[k_up], LOx_mdots1[k_up], IPA_mdots1[k_up], choke_mdots1[k_up], reg_mdots1[k_up], mdot_orifice_fails[k_up]):
                writer.writerow([t, Pb, Tb, Tin, tot, choke_md, fail_md, reg_md, lox, ipa])

    cf = ax[0,1].contourf(P_grid, V_grid, T_grid, levels=levels, cmap="viridis", zorder=0)
    ax[0,1].contour(P_grid, V_grid, T_grid, levels=[T_rating], colors="red", linewidths=1.5, zorder=2)
    fig.colorbar(cf, ax=ax[0,1], label = "T_f (K)")
    ax[0,1].plot(sorted_x, sorted_y, color = "gray", linestyle = "-", zorder = 3)
    sc2 = ax[0,1].scatter(sorted_x1, sorted_y1, c=sorted_Tcolors1, edgecolor = "white", linewidth = 1, s = 60, zorder = 4)
    ax[0,1].set_ylim(V_grid[0], V_max)

    ax[0,0].set_title(f"Bottle volume vs fill pressure for 10 second burn\nblue = P_tmin reached, red = P_tmin not reached", fontsize = 10)
    ax[1,0].set_title(f"Burn end temperature vs bottle volume\nblue = above COPV rated temp, red = below COPV rated temp", fontsize = 10)
    ax[0,1].set_title(f"COPV options on temperature map orifice upstream\nred line = {T_rating}K, gray line = 10s burn, green = ok, salmon = not ok", fontsize = 10)

    cursor3 = mplcursors.cursor(sc2, hover=mplcursors.HoverMode.Transient)
    @cursor3.connect("add")
    def on_add(sel):
        name = sorted_part_nums[sel.index]
        OD = sorted_COPV_ODs[sel.index]
        LOx, IPA, total = sorted_mdots1[sel.index]
        P = sorted_x1[sel.index]
        V = sorted_y1[sel.index]
        TF = sorted_T_fs1[sel.index]
        EX = sorted_excesses[sel.index]
        T = sorted_expl_times[sel.index]
        stat = sorted_statuses[sel.index]
        Tbf = sorted_T_bfs[sel.index]
        sel.annotation.set_text(f"{name}\n{OD:.3f} in OD\n{V:.2f} L tank\nstatus: {stat}\n{P:.0f} psi full\n{Tbf:.0f}K burn end\n{TF:.0f}K expulsion end\n{LOx:.3f} kg/s LOx\n{IPA:.3f} kg/s IPA\n{total:.3f} kg/s total\n{T:.3f}s expulsion time\n{EX:.3f}kg excess mass")
        sel.annotation.get_bbox_patch().set(fc="lightgreen", alpha=1)


# if not x2:
#     print("All downstream orifice bottles were fried")
# else:
#     points2 = sorted(zip(x2, y2, mdots2, fill_masses2, P_b1s2, T_b1s2, press_masses2, T_fs2, Tcolors2, all_mdots2, excesses2, expl_times2, part_nums2, COPV_ODs2, statuses2, bweights2, BPs2, T_bfs2, choke_times2, mdot_fails2, reg_choke_times2, min_fill2), key = lambda p: p[12])
#     sorted_x2, sorted_y2, sorted_mdots2, sorted_fill_masses2, sorted_P_b1s2, sorted_Tb1s2, sorted_press_masses2, sorted_T_fs2, sorted_Tcolors2, sorted_all_mdots2, sorted_excesses2, sorted_expl_times2, sorted_part_nums2, sorted_COPV_ODs2, sorted_statuses2, sorted_weights2, sorted_BPs2, sorted_T_bfs2, sorted_choke_times2, sorted_mdot_fails2, sorted_reg_choke_times2, sorted_min_fill2 = zip(*points2, strict = True)
#     csvname1 = f"{T_amb}K_downstream{D_orifice}in.csv"
#     output_dir1 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
#     os.makedirs(output_dir1, exist_ok=True)
#     csvname1 = os.path.join(output_dir1, csvname1)
#     with open(csvname1, "w", newline="") as f:
#         writer = csv.writer(f)
#         writer.writerow(["Part_num", "OD_in", "min_fill_psi", "P_b0_psi", "P_b1_psi", "V_b_L", "T_b1_K", "T_bf_K", "T_f_K", "fill_mass_kg", "press_mass_kg", "mdot_LOx_max_kg_s", "mdot_IPA_max_kg_s",
#                         "mdot_total_max_kg_s", "all_mdots_kg_s", "everything_ok", "expl_time_s", "weight_kg", "Ps_psi", "choke_time_s", "regchoke_time_s", "mdot_fail_kg_s"])
#         for px, vy, col, (lox, ipa, tot), fm, P1, T1, pm, T_f, amd, ext, pn, od, kg, bps, T_bf, CT, mdf, RCT, mf in zip(sorted_x2, sorted_y2, sorted_Tcolors2, sorted_mdots2, sorted_fill_masses2, sorted_P_b1s2, sorted_Tb1s2, sorted_press_masses2, sorted_T_fs2, sorted_all_mdots2, sorted_expl_times2, sorted_part_nums2, sorted_COPV_ODs2, sorted_weights2, sorted_BPs2, sorted_T_bfs2, sorted_choke_times2, sorted_mdot_fails2, sorted_reg_choke_times2, sorted_min_fill2):
#             writer.writerow([pn, od, mf, px, P1, vy, T1, T_bf, T_f, fm, pm, lox, ipa, tot, amd, col == "lightgreen", ext, kg, bps, CT, RCT, mdf])

    # k_down = find_part(part_nums2)
    # if k_down is not None:
    #     csvname3 = f"{T_amb}K_{safe_name(part_nums2[k_down])}_downstream{D_orifice}in_transient.csv"
    #     output_dir3 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "transient_outputs")
    #     os.makedirs(output_dir3, exist_ok=True)
    #     csvname3 = os.path.join(output_dir3, csvname3)
    #     with open(csvname3, "w", newline="") as f:
    #         writer = csv.writer(f)
    #         writer.writerow(["time_s", "P_b_psi", "T_b_K", "T_in_K",
    #                         "mdot_total_kg_s", "mdot_orifice_kg_s", "mdot_max_reg_kg_s",
    #                         "mdot_LOx_kg_s", "mdot_IPA_kg_s"])
    #         for t, Pb, Tb, Tin, tot, lox, ipa, choke_md, reg_md in zip(times2[k_down], BPs2[k_down], BTs2[k_down], Tins2[k_down], all_mdots2[k_down], LOx_mdots2[k_down], IPA_mdots2[k_down], choke_mdots2[k_down], reg_mdots2[k_down]):
    #             writer.writerow([t, Pb, Tb, Tin, tot, choke_md, reg_md, lox, ipa])


    # cf1 = ax[1,1].contourf(P_grid, V_grid, T_grid, levels=levels, cmap="viridis", zorder=0)
    # ax[1,1].contour(P_grid, V_grid, T_grid, levels=[T_rating], colors="red", linewidths=1.5, zorder=2)
    # fig.colorbar(cf, ax=ax[1,1], label = "T_f (K)")
    # ax[1,1].plot(sorted_x, sorted_y, color = "gray", linestyle = "-", zorder = 3)
    # sc3 = ax[1,1].scatter(sorted_x2, sorted_y2, c=sorted_Tcolors2, edgecolor = "white", linewidth = 1, s = 60, zorder = 4)
    # ax[1,1].set_ylim(V_grid[0], V_max)

    # ax[1,1].set_title(f"COPV options on temperature map orifice downstream")

    # cursor4 = mplcursors.cursor(sc3, hover=mplcursors.HoverMode.Transient)
    # @cursor4.connect("add")
    # def on_add(sel):
    #     name = sorted_part_nums2[sel.index]
    #     OD = sorted_COPV_ODs2[sel.index]
    #     LOx, IPA, total = sorted_mdots2[sel.index]
    #     P = sorted_x2[sel.index]
    #     V = sorted_y2[sel.index]
    #     TF = sorted_T_fs2[sel.index]
    #     EX = sorted_excesses2[sel.index]
    #     T = sorted_expl_times2[sel.index]
    #     stat = sorted_statuses2[sel.index]
    #     Tbf = sorted_T_bfs2[sel.index]
    #     sel.annotation.set_text(f"{name}\n{OD:.3f} in OD\n{V:.2f} L tank\nstatus: {stat}\n{P:.0f} psi full\n{Tbf:.0f}K burn end\n{TF:.0f}K expulsion end\n{LOx:.3f} kg/s LOx\n{IPA:.3f} kg/s IPA\n{total:.3f} kg/s total\n{T:.3f}s expulsion time\n{EX:.3f}kg excess mass")
    #     sel.annotation.get_bbox_patch().set(fc="lightgreen", alpha=1)

plt.show()
