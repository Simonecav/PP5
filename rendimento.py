from numpy import sqrt, pi
from converti import convert

cp = 29.1
R = 8.314 # J/(mol*K)
g = 9.81

m = 0 # g
sm = 0.1 # g
h_0 = 20 #mm

N = 1

var_strum_T = (0.05**2)/12 # K
var_strum_h = (0.022**2)/12 # mm
var_strum_P = (0.005**2)/12 # kPa

P_a = 0
P = convert("./dati/1/press.txt") + P_a
sP = sqrt(var_strum_P + 0.5**2)
h = convert("./dati/1/pos.txt") + h_0
sh = sqrt(var_strum_h + 1)

T_f_data = convert("./dati/1/temp_f.txt")[-10:]
T_a = T_f_data.mean()
sT_a = sqrt((T_f_data.std(ddof=1)**2)/10 + var_strum_T)
T_c_data = convert("./dati/1/temp_c.txt")[-10:]
T_c = T_c_data.mean()
sT_c = sqrt((T_c_data.std(ddof=1)**2)/10 + var_strum_T)

S = (pi/4)*((32.5)**2)
V = h*S
sV = S*sh

n = (P[0]*V[0])/(R*(T_a+273.15))
sn = n*sqrt((sP/P)**2 + (sV/V)**2 + (sT_a/T_a)**2)
Qass = n*cp*(T_c - T_a) # J
sQass = Qass((sn/n)**2 + ((sT_a**2 + sT_c**2)/(T_c - T_a))**2)

h_max = h[h >= 30 & h <= 40]
h_d = h_max.mean()
h_b = h.min()
L = (m*1000)*g*((h_d - h_b)*1000) # J


efficiency = L/Qass
d_efficiency = "mastronero"