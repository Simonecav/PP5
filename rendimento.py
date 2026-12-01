from numpy import sqrt, pi
from pandas import DataFrame
from converti import convert
import matplotlib.pyplot as plt
plt.style.use("classic")

cp = 29.1
R = 8.314 # J/(mol*K)
g = 9.81

m = 0 # g
sm = 0.1 # g
h_0 = 20 #mm

span_di_tempo = ((), (), ())
N = len(span_di_tempo)

var_strum_T = (0.05**2)/12 # K
var_strum_h = (0.022**2)/12 # m
var_strum_P = ((0.005)**2)/12 # Pa
P_a = 0

efficiency = DataFrame({
    "e": [],
    "se": [],
    "carnot": [],
    "scarnot": [],
})

for i in range(N):
    P_rel = convert(f"./dati/{i+1}/press.txt") # kPa
    P = (P_rel["Pressione(kPa)"] + P_a)*1000 # Pa
    sP = sqrt(var_strum_P + 0.5**2)*1000 # Pa
    df_h = convert(f"./dati/{i+1}/pos.txt")
    h = (df_h["Posizione(mm)"] + h_0)/1000 # m
    sh = sqrt(var_strum_h + 1)/1000

    T_f_data = convert(f"./dati/{i+1}/temp_f.txt")["Temperatura(C)"][-10:] + 273.15
    T_a = T_f_data.mean()
    sT_a = sqrt((T_f_data.std(ddof=1)**2)/10 + var_strum_T)
    T_c_data = convert(f"./dati/{i+1}/temp_c.txt")["Temperatura(C)"][-10:] + 273.15
    T_c = T_c_data.mean()
    sT_c = sqrt((T_c_data.std(ddof=1)**2)/10 + var_strum_T)

    S = (pi/4)*((32.5/1000)**2)
    V_0 = 93.5 * 1.e-6 # cm^3 -> m^3
    sV_0 = 0.7 * 1.e-6
    V = h*S + V_0
    sV = sqrt((S*sh)**2 + sV_0**2)  

    n = (P[0]*V[0])/(R*(T_a))
    sn = n*sqrt((sP/P[0])**2 + (sV/V[0])**2 + (sT_a/(T_a))**2)
    Qass = n*cp*(T_c - T_a) # J
    sQass = Qass*sqrt((sn/n)**2 + (sT_a**2 + sT_c**2)/((T_c - T_a)**2))

    h_max = h[h[(df_h["Tempo(s)"] >= span_di_tempo[i][0]) & (df_h["Tempo(s)"] <= span_di_tempo[i][1])].index]
    h_d = h_max.mean()
    sh_d = sqrt((h_max.std(ddof=1)**2)/len(h_max) + (var_strum_h/(1000**2))) # varianza in m
    h_b = h.min()
    sh_b = sqrt(var_strum_h/(1000**2)) # varianza in m

    L = (m/1000)*g*((h_d - h_b)) # J
    sL = L*sqrt((sm/m)**2 + (sh_d**2 + sh_b**2)/((h_d - h_b)**2)) # per la massa si semplifica il "*1000"

    efficiency.loc[i] = [L/Qass, (L/Qass)*sqrt((sL/L)**2 + (sQass/Qass)**2), 
                         1 - T_a/T_c, (T_a/T_c)*sqrt((sT_c/T_c)**2 + (sT_a/T_a)**2)]
    
    
    fig, ax = plt.subplots()
    ax.grid()
    ax.plot(P_rel["Tempo(s)"], P_rel["Pressione(kPa)"], 'o', c='C0')
    ax.set_xlabel("$t$ [s]")
    ax.set_ylabel("$P$ [kPa]")
    ax.set_title("Pressione relativa vs tempo")
    fig.savefig(f"./immagini/P(t)_{i+1}.png")
    
    fig, ax = plt.subplots()
    ax.grid()
    ax.plot(df_h["Tempo(s)"], df_h["Posizione(mm)"], 'o', c='C1')
    ax.set_xlabel("$t$ [s]")
    ax.set_ylabel("$h$ [mm]")
    ax.set_title("Posizione relativa vs tempo")
    fig.savefig(f"./immagini/h(t)_{i+1}.png")
    
    fig, ax = plt.subplots()
    ax.grid()
    ax.plot(df_h["Posizione(mm)"],  P_rel["Pressione(kPa)"], 'o', c='C2')
    ax.set_xlabel("$h$ [mm]")
    ax.set_ylabel("$P$ [kPa]")
    ax.set_title("Pressione relativa vs posizione relativa")
    fig.savefig(f"./immagini/P(h)_{i+1}.png")


plt.show()
print(efficiency)
