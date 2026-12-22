from CoolProp.CoolProp import PropsSI as propssi
from scipy import constants
from scipy.optimize import brentq
import csv
import ast
import os

PSI = 6894.757
P_amb = 101325
P_set = 500*PSI+P_amb #reg setpoint
P_f = 1.1*650*PSI #overpressure, less conservative than P_set tho
dt = 0.05 #s

S_y = 25000*PSI #yield strength
UTS = 70000*PSI #UTS

#adjust: dimensions in inches
OD_up = 0.5
t_up = 0.12
ID_up = OD_up-2*t_up
OD_down = 0.5
t_down = 0.028
ID_down = OD_down-2*t_down

rho_oks = []
COPVs = []
machs = []
fail_machs = []
up_SF_ys = []
up_SF_bs = []
down_SF_ys = []
down_SF_bs = []

def readCSV(filename, colname):
    data = []
    with open(filename, newline="") as f:
        rows = list(csv.reader(f))
    col = rows[0].index(colname)
    rows = rows[1:]
    for row in rows:
        data.append(row[col])
    return data

def size(OD, ID):
    OD *= 0.0254
    ID *= 0.0254
    area = constants.pi*((ID/2)**2)

    P_y = S_y*((OD**2)-(ID**2))/(2*(OD**2)) #tresca yield pressure
    P_b = UTS*((OD**2)-(ID**2))/(2*(OD**2)) #tresca burst pressure

    return area, P_y, P_b

def calcMach(P0, h0, S0, mdot, area):
    def residual(P):
        h = propssi("HMASS", "S", S0, "P", P, "nitrogen")
        rho = propssi("D", "S", S0, "P", P, "nitrogen")
        return rho*max(2*(h0-h), 0)**(1/2)*area-mdot
    P = brentq(residual, 0.5*P0, P0*(0.999999)) #upper bound of sweep is this to avoid negative sqrt for velocity during rounding
    h = propssi("HMASS", "S", S0, "P", P, "nitrogen")
    A = propssi("A", "P", P, "S", S0, "nitrogen")
    v = (2*(h0-h))**(1/2)
    M = v/A
    return M

filedir = "C:/Users/Chris/Documents/Github/FIS/COPV/outputs/" #adjust: CSV file directory
filename = input("Filename: ")
if not filename.endswith(".csv"):
    filename += ".csv"
filepath = filedir + filename

mdots_raw = readCSV(filepath, "all_mdots_kg_s")
Ps_raw = readCSV(filepath, "Ps_psi")
T_b1s = readCSV(filepath, "T_b1_K")
P_b0s = readCSV(filepath, "P_b0_psi")
P_b1s = readCSV(filepath, "P_b1_psi")
V_bs = readCSV(filepath, "V_b_L")
m_fills = readCSV(filepath, "fill_mass_kg")
m_presses = readCSV(filepath, "press_mass_kg")
mdots_fail = readCSV(filepath, "mdot_fail_kg_s")
COPVs = readCSV(filepath, "Part_num")

up_area, up_P_y, up_P_b = size(OD_up, ID_up)
down_area, down_P_y, down_P_b = size(OD_down, ID_down)

for i in range(len(COPVs)):
    up_machs = []
    down_machs = []

    COPV = COPVs[i]
    mdots = ast.literal_eval(mdots_raw[i])
    Ps = ast.literal_eval(Ps_raw[i])
    T_b1 = float(T_b1s[i])
    P_b0 = float(P_b0s[i]) * PSI          # Pa gauge (for hoop SF)
    P_b1 = float(P_b1s[i]) * PSI + P_amb  # Pa abs (for CoolProp)
    S_b0 = propssi("S", "P", P_b1, "T", T_b1, "nitrogen") #come back here

    for P_bot_g, mdot in zip(Ps, mdots):
        #upstream
        P_bot = P_bot_g * PSI + P_amb
        h_0 = propssi("HMASS", "S", S_b0, "P", P_bot, "nitrogen") #flow across reg is nonisentropic but is isenthalpic
        up_machs.append(calcMach(P_bot, h_0, S_b0, mdot, up_area))

        #downstream
        S_down = propssi("S", "HMASS", h_0, "P", P_set, "nitrogen") #no fanno flow btw. come back here
        down_machs.append(calcMach(P_set, h_0, S_down, mdot, down_area))
        #rho_d = propssi("D", "P", P_set, "T", , "nitrogen")

    machs.append([max(up_machs),max(down_machs)])
    # reg failure (worst-case choked orifice at P_b0)
    mdot_fail = float(mdots_fail[i])
    P_b0_abs = P_b0 + P_amb
    h_b0 = propssi("HMASS", "S", S_b0, "P", P_b0_abs, "nitrogen")
    up_fail_mach = calcMach(P_b0_abs, h_b0, S_b0, mdot_fail, up_area)
    S_down_fail = propssi("S", "HMASS", h_b0, "P", P_set, "nitrogen") # conservative at P_set; use P_f + P_amb for steady PRV relief
    down_fail_mach = calcMach(P_set, h_b0, S_down_fail, mdot_fail, down_area)
    fail_machs.append([up_fail_mach, down_fail_mach])

    up_SF_ys.append(up_P_y/P_b0)
    up_SF_bs.append(up_P_b/P_b0)
    down_SF_ys.append(down_P_y/P_f)
    down_SF_bs.append(down_P_b/P_f)

stem = os.path.splitext(filename)[0]
output_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
os.makedirs(output_dir, exist_ok=True)
csvname = os.path.join(output_dir, f"{stem}_{OD_up}in_{t_up}in_{OD_down}in_{t_down}in.csv")
with open(csvname, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["Part_num", "up_mach", "down_mach", "up_fail_mach", "down_fail_mach", "up_SF_y", "up_SF_b", "down_SF_y", "down_SF_b"])
    for i in range(len(COPVs)): #come back here
        writer.writerow([COPVs[i], machs[i][0], machs[i][1], fail_machs[i][0], fail_machs[i][1], up_SF_ys[i], up_SF_bs[i], down_SF_ys[i], down_SF_bs[i]])

