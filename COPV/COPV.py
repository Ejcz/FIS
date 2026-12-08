from CoolProp.CoolProp import PropsSI as propssi
import CoolProp.CoolProp as CP
from scipy import optimize
import numpy as np
import matplotlib.pyplot as plt
import mplcursors
import csv
import os
import re

plt.close("all")

# constants / variables
PSI = 6894.757
P_amb = 101325
Vdot_LOx = 0.001111306 # m^3/s, nominal
mdot_LOx = 1.268       # kg/s
CF = 1.5               # adjust: collapse factor
m_LOx = 10 * mdot_LOx  # kg, nominal
Vdot_IPA = 0.001086247 # m^3/s, nominal
mdot_IPA = 0.932       # kg/s
m_IPA = 9.82           # kg, max
P_t = (500 + 14.7) * PSI     # Pa, post-reg P
P_tmin = (1000 + 14.7) * PSI # Pa, min P into reg
T_amb = 300            # K adjust: ambient temperature
V_uLOx = 0.00340       # m^3 nominal
V_uIPA = 0.00307       # m^3 min
T_b0 = 300             # K adjust: initial bottle temperature
dt = 0.05              # s
depl_time = max(m_LOx / mdot_LOx, m_IPA / mdot_IPA) # s
V_max = 29             # L cap on candidate volume
T_rating = 233.15      # K
T_tol = 0              # K, come back here
P_set = (500 + 14.7) * PSI # adjust: regulator setpoint

D_orifice = 0.141 # in adjust: orifice diameter
A_orifice = ((D_orifice * 0.0254 / 2) ** 2) * np.pi
C_df = 0.8   # conservative for PRV failure
C_dnom = 0.62 # nominal flow, fill pressure calcs
A_orifice_eff = A_orifice * C_dnom
A_orifice_fail = A_orifice * C_df
LID = 0.26 * 0.0254 # downstream-reg tubing ID in m
LA = (LID / 2) ** 2 * np.pi # tubing area
P_xtol = 1.0        # Pa
P_tol = 0.1 * PSI   # Pa, 0.1 psi tolerance on expulsion end pressure
P_lo = P_tmin * 1.1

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

filename = os.path.join(os.path.dirname(os.path.abspath(__file__)), "GN2_COPV_Options.csv")
def readCSV(path, colname):
    with open(path, newline="") as f:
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
    S = N2_HP(h_0, P_up).smass()
    h_o = N2_PS(P_o, S).hmass()
    v_o = (2 * (h_0 - h_o)) ** 0.5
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

def reg_mdot_max(P_in, T_b, P_set_psig=(P_set-P_amb) / PSI):
    P_in_psig = (P_in - P_amb) / PSI
    mdot_out = 0.795 * P_set_psig
    q = np.interp(P_in_psig, [1000, 1308], [332, mdot_out])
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
            return solve_recovery(LA, mdot, P_th, v_th, h_b, P_b) - P_tmin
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

    while (time < depl_time) and (P_inreg > P_tmin):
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
            mdot_reg_max = reg_mdot_max(P_inreg, T_b)
            reg_ratio = mdot_reg_max / mdot_total
            min_reg_ratio = min(reg_ratio, min_reg_ratio)
            if reg_ratio < 1:
                t_reg_choke = time
                aborted = True
                if not quiet:
                    print(f"Reg choked at {time:.3f}s and reg ratio {reg_ratio}")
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
        P_inregs.append(P_inreg / PSI)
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
        "P_inregs": P_inregs, "Ps": Ps, "Ts": Ts, "Tins": Tins, "times": times,
        "rho_ins": rho_ins, "rho_bs": rho_bs,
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

    P_fill = min(1.1 * P_min, hi)
    out = use_bottle(P_fill, V_b)
    if out is None:
        return (P_min, P_fill, "cooked")
    if out["T_bf"] < T_rating:
        if out_hi["T_bf"] < T_rating:
            return (P_min, hi, "cooked")
        try:
            P_fill = optimize.brentq(lambda P: use_bottle(P, V_b, quiet=True)["T_bf"] - T_rating, P_fill, hi, xtol=P_xtol)
        except (ValueError, TypeError):
            return (P_min, hi, "ok")
    out = use_bottle(P_fill, V_b)
    if (out["T_bf"] >= T_rating) and (out["time"] >= depl_time) and (out["choke_ratio"] > 1) and (out["P_margin"] > -P_tol):
        return (P_min, P_fill, "good" if out["T_f"] >= T_rating else "ok at burn end")
    return (P_min, P_fill, "not ok")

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
    print("---------------------------------------------------------------------------------------")
    print(f"{man} {partnum} upstream\n")
    try:
        P_min, P_fill, status = solve_fill_up(V_b, P_rated)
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
            color_bf="lightgreen" if (flow_ok and out["T_bf"] >= T_rating + T_tol) else "salmon",
            color_f="lightgreen" if (flow_ok and out["T_f"] >= T_rating + T_tol) else "salmon",
            mdot_fail=fail_mdot(out["P_b0"], out["T_b0"]),
            out=out,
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
    csvname = os.path.join(output_dir, f"{T_amb}K_{T_b0}K_{D_orifice}in.csv")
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
                             o["mdots_total"], r["color_f"] == "lightgreen", o["time"], r["weight"],
                             o["Ps"], o["t_choke"], o["t_reg_choke"], r["mdot_fail"]])

    # transient CSV for selected COPV
    k_up = find_part(results)
    if k_up is not None:
        o = results[k_up]["out"]
        csvname2 = os.path.join(output_dir, f"{T_amb}K_{T_b0}K_{D_orifice}in_{safe_name(results[k_up]['part_num'])}_transient.csv")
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

    # temperature & feasibility grid from actual use_bottle() transient
    xs = [r["P_fill"] for r in results]
    ys = [r["V_L"] for r in results]
    print("Building contour grid...")
    P_grid = np.linspace(min(xs) * 0.95, max(xs) * 1.05, 30)
    V_grid = np.linspace(min(ys) * 0.90, V_max, 30)
    T_bf_grid = np.full((len(V_grid), len(P_grid)), np.nan)
    T_f_grid = np.full((len(V_grid), len(P_grid)), np.nan)
    margin_grid = np.full((len(V_grid), len(P_grid)), -1.0)

    for i, P_psi in enumerate(P_grid):
        for j, V_L in enumerate(V_grid):
            out = use_bottle(P_psi * PSI + P_amb, V_L / 1000.0, quiet=True, dt_step=0.5)
            if out is None:
                continue
            T_bf_grid[j, i] = out["T_bf"]
            T_f_grid[j, i] = out["T_f"]
            ok_flow = (out["time"] >= depl_time) and (out["choke_ratio"] > 1) and (out["reg_ratio"] > 1)
            margin_grid[j, i] = out["P_margin"] / PSI if ok_flow else -abs(out["P_margin"] / PSI) - 1.0

    # side-by-side consistent maps: Burn-end (T_bf) vs. Expulsion-end (T_f)
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5), sharey=True, layout="constrained")
    fig.suptitle(f"GN2 COPV blowdown sizing ({T_amb}K T_amb {T_b0}K T_b0, {D_orifice} in upstream orifice)",
                 fontsize=13, fontweight="bold")

    for ax, T_map, cbar_lbl, color_key, title in [
        (axes[0], T_bf_grid, "T_bf (K)", "color_bf", f"Burn-end temp (T_bf)\nred={T_rating}K, gray={depl_time:.1f}s burn boundary"),
        (axes[1], T_f_grid,  "T_f (K)",  "color_f",  f"Expulsion-end temp (T_f)\nred={T_rating}K, gray={depl_time:.1f}s burn boundary"),
    ]:
        feasible_T = np.where(margin_grid >= 0, T_map, np.nan)
        if np.any(~np.isnan(T_map)):
            levels = np.linspace(np.nanmin(T_map), np.nanmax(T_map), 20)
            cf = ax.contourf(P_grid, V_grid, T_map, levels=levels, cmap="viridis", zorder=0)
            fig.colorbar(cf, ax=ax, label=cbar_lbl)
            ax.contour(P_grid, V_grid, np.where(margin_grid >= 0, T_map, np.nan),
                       levels=[T_rating], colors="red", linewidths=1.5, zorder=2)
        ax.contourf(P_grid, V_grid, margin_grid, levels=[-1e9, 0.0], colors=["white"], alpha=0.55, zorder=1)
        ax.contour(P_grid, V_grid, margin_grid, levels=[0.0], colors="gray", linewidths=1.5, zorder=3)
        sc = ax.scatter(xs, ys, c=[r[color_key] for r in results], edgecolor="white", linewidth=1, s=60, zorder=4)
        ax.set_xlabel("Fill pressure (psi)")
        ax.set_title(title, fontsize=10)
        ax.set_ylim(V_grid[0], V_max)
        ax.grid(True)

        cursor = mplcursors.cursor(sc, hover=mplcursors.HoverMode.Transient)
        @cursor.connect("add")
        def on_add(sel, rows=results):
            r = rows[sel.index]
            o = r["out"]
            sel.annotation.set_text(
                f"{r['part_num']}\n{r['OD']:.3f} in OD | {r['V_L']:.2f} L\nstatus: {r['status']}\n"
                f"{r['P_fill']:.0f} psi full\n{o['T_bf']:.1f} K burn end | {o['T_f']:.1f} K expulsion end\n"
                f"{o['mdots_LOx_max']:.3f} LOx / {o['mdots_IPA_max']:.3f} IPA / {o['mdots_total_max']:.3f} total kg/s\n"
                f"{o['time']:.2f} s burn | {o['m_excess']:.3f} kg excess"
            )
            sel.annotation.get_bbox_patch().set(fc="lightgreen", alpha=1)

    axes[0].set_ylabel("Bottle volume (L)")
    fig.savefig(os.path.join(output_dir, f"{T_amb}K_{T_b0}K_{D_orifice}in.png"), dpi=200)
    plt.show()