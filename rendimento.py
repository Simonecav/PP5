from numpy import sqrt, pi
from converti import convert

cp = 1.005
R = 8.314 # J/(mol*K)
g = 9.81

m = 0 # g
h_0 = 20 #mm

N = 1

P = convert("./dati/1/press.txt")
h = convert("./dati/1/pos.txt") + h_0
T = convert("./dati/1/temp.txt")
T_a = convert("./dati/1/temp_eq.txt")[-10:].mean()

T_c = T["Temperatura(C)"].max()

V = h*((pi/4)*((32.5)**2))

n = (P[0]*V[0])/(R*(T_a+273.15))

Qass = n*cp*(T_c - T_a) # J
L = (m*1000)*g*((h.max - h.min())*1000) # J

efficiency = L/Qass