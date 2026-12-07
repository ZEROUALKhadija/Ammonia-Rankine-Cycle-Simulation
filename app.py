
"""
SIMULATION DU CYCLE DE RANKINE A L'AMMONIAC
Comparaison avec les resultats de DWSIM
Modele thermodynamique : Peng-Robinson

Bibliotheques :
CoolProp, NumPy, Pandas, Matplotlib

Execution :
python simulation_rankine_ammoniac_PR.py
"""

import pandas as pd
import matplotlib.pyplot as plt
import CoolProp.CoolProp as CP

# ============================================================
# 1. DONNEES DU PROCEDE
# ============================================================

ATM = 101325.0

# Fluide de travail
FLUID = "Ammonia"
M_NH3 = 1.0                  # kg/s

# Pressions
P_HIGH_ATM = 8.43441
P_LOW_ATM = 6.05127

P_HIGH = P_HIGH_ATM * ATM
P_LOW = P_LOW_ATM * ATM

# Temperature entree turbine
T1_C = 20.0
T1 = T1_C + 273.15

# Rendements
ETA_TURBINE = 0.75
ETA_PUMP = 0.75

# Eau de surface
M_SURFACE = 180.7714591       # kg/s
T_SURFACE_IN = 25.0           # degC

# Eau profonde
M_DEPTH = 35.3563789201       # kg/s
T_DEPTH_IN = 5.0              # degC


# ============================================================
# 2. INITIALISATION DES MODELES THERMODYNAMIQUES
# ============================================================

# Ammoniac : Peng-Robinson
nh3 = CP.AbstractState("PR", "Ammonia")

# Eau : modele HEOS
water = CP.AbstractState("HEOS", "Water")


# ============================================================
# 3. FONCTIONS DE CALCUL
# ============================================================

def calculate_PT(state, pressure, temperature):

    state.update(
        CP.PT_INPUTS,
        pressure,
        temperature
    )

    h = state.hmass()
    s = state.smass()
    T = state.T()

    return h, s, T


def calculate_PS(state, pressure, entropy):

    state.update(
        CP.PSmass_INPUTS,
        pressure,
        entropy
    )

    h = state.hmass()
    T = state.T()

    return h, T


def calculate_PH(state, pressure, enthalpy):

    state.update(
        CP.HmassP_INPUTS,
        enthalpy,
        pressure
    )

    T = state.T()
    s = state.smass()

    return T, s


def calculate_quality(state, pressure, enthalpy):

    try:

        state.update(
            CP.PQ_INPUTS,
            pressure,
            0.0
        )

        hf = state.hmass()

        state.update(
            CP.PQ_INPUTS,
            pressure,
            1.0
        )

        hg = state.hmass()

        if enthalpy <= hf:
            return 0.0

        elif enthalpy >= hg:
            return 1.0

        else:
            return (enthalpy - hf) / (hg - hf)

    except Exception:

        return float("nan")


def water_temperature_outlet(mass_flow, T_in, Q_kW, mode):

    pressure = ATM

    water.update(
        CP.PT_INPUTS,
        pressure,
        T_in + 273.15
    )

    h_in = water.hmass()

    if mode == "cool":

        h_out = h_in - Q_kW * 1000 / mass_flow

    elif mode == "heat":

        h_out = h_in + Q_kW * 1000 / mass_flow

    else:

        raise ValueError("Mode incorrect")

    water.update(
        CP.HmassP_INPUTS,
        h_out,
        pressure
    )

    return water.T() - 273.15


# ============================================================
# 4. ETAT 1 : ENTREE DE LA TURBINE
# ============================================================

h1, s1, T1_calc = calculate_PT(
    nh3,
    P_HIGH,
    T1
)

x1 = 1.0

print("\nETAT 1 : ENTREE TURBINE")
print("Temperature :", T1_calc - 273.15, "°C")
print("Pression :", P_HIGH_ATM, "atm")
print("Enthalpie :", h1 / 1000, "kJ/kg")


# ============================================================
# 5. TURBINE : DETENTE DE L'AMMONIAC
# ============================================================

# Detente isentropique

h2s, T2s = calculate_PS(
    nh3,
    P_LOW,
    s1
)

# Rendement isentropique de la turbine

h2 = h1 - ETA_TURBINE * (h1 - h2s)

# Etat reel de sortie

T2, s2 = calculate_PH(
    nh3,
    P_LOW,
    h2
)

x2 = calculate_quality(
    nh3,
    P_LOW,
    h2
)

# Puissance turbine

W_TURBINE = M_NH3 * (h1 - h2) / 1000


print("\nETAT 2 : SORTIE TURBINE")
print("Temperature :", T2 - 273.15, "°C")
print("Pression :", P_LOW_ATM, "atm")
print("Fraction vapeur :", x2)
print("Puissance turbine :", W_TURBINE, "kW")


# ============================================================
# 6. CONDENSEUR : REFROIDISSEMENT
# ============================================================

# Sortie liquide sature a basse pression

nh3.update(
    CP.PQ_INPUTS,
    P_LOW,
    0.0
)

h3 = nh3.hmass()
T3 = nh3.T()
s3 = nh3.smass()

x3 = 0.0

# Chaleur rejetee

Q_CONDENSER = M_NH3 * (h2 - h3) / 1000


print("\nETAT 3 : SORTIE CONDENSEUR")
print("Temperature :", T3 - 273.15, "°C")
print("Pression :", P_LOW_ATM, "atm")
print("Enthalpie :", h3 / 1000, "kJ/kg")
print("Chaleur rejetee :", Q_CONDENSER, "kW")


# ============================================================
# 7. POMPE : AUGMENTATION DE PRESSION
# ============================================================

# Entropie a la sortie du condenseur

s3 = nh3.smass()

# Compression isentropique

h4s, T4s = calculate_PS(
    nh3,
    P_HIGH,
    s3
)

# Correction avec rendement de pompe

h4 = h3 + (h4s - h3) / ETA_PUMP

# Etat reel a la sortie

T4, s4 = calculate_PH(
    nh3,
    P_HIGH,
    h4
)

x4 = calculate_quality(
    nh3,
    P_HIGH,
    h4
)

# Puissance absorbee par la pompe

W_PUMP = M_NH3 * (h4 - h3) / 1000


print("\nETAT 4 : SORTIE POMPE")
print("Temperature :", T4 - 273.15, "°C")
print("Pression :", P_HIGH_ATM, "atm")
print("Puissance pompe :", W_PUMP, "kW")


# ============================================================
# 8. EVAPORATEUR : CHAUFFAGE DE L'AMMONIAC
# ============================================================

Q_EVAPORATOR = M_NH3 * (h1 - h4) / 1000


print("\nCHALEUR RECUE PAR L'AMMONIAC")
print("Q evaporateur :", Q_EVAPORATOR, "kW")


# ============================================================
# 9. BILAN ENERGETIQUE GLOBAL
# ============================================================

W_NET = W_TURBINE - W_PUMP

ETA_THERMAL = (
    W_NET / Q_EVAPORATOR * 100
    if Q_EVAPORATOR != 0 else float("nan")
)

print("\nBILAN ENERGETIQUE")
print("----------------------------")
print("Puissance turbine :", W_TURBINE, "kW")
print("Puissance pompe :", W_PUMP, "kW")
print("Puissance nette :", W_NET, "kW")
print("Chaleur recue :", Q_EVAPORATOR, "kW")
print("Chaleur rejetee :", Q_CONDENSER, "kW")
print("Rendement thermique :", ETA_THERMAL, "%")


# ============================================================
# 10. CALCUL DES TEMPERATURES DE L'EAU
# ============================================================

T_SURFACE_OUT = water_temperature_outlet(
    M_SURFACE,
    T_SURFACE_IN,
    Q_EVAPORATOR,
    "cool"
)

T_DEPTH_OUT = water_temperature_outlet(
    M_DEPTH,
    T_DEPTH_IN,
    Q_CONDENSER,
    "heat"
)

print("\nEAU DE SURFACE")
print("Temperature entree :", T_SURFACE_IN)
print("Temperature sortie :", T_SURFACE_OUT)

print("\nEAU PROFONDE")
print("Temperature entree :", T_DEPTH_IN)
print("Temperature sortie :", T_DEPTH_OUT)


# ============================================================
# 11. TABLEAU DES COURANTS
# ============================================================

data = [

    ["1 - Entree turbine",
     T1_calc - 273.15,
     P_HIGH_ATM,
     M_NH3 * 1000,
     x1,
     h1 / 1000],

    ["2 - Sortie turbine",
     T2 - 273.15,
     P_LOW_ATM,
     M_NH3 * 1000,
     x2,
     h2 / 1000],

    ["3 - Sortie condenseur",
     T3 - 273.15,
     P_LOW_ATM,
     M_NH3 * 1000,
     x3,
     h3 / 1000],

    ["4 - Sortie pompe",
     T4 - 273.15,
     P_HIGH_ATM,
     M_NH3 * 1000,
     x4,
     h4 / 1000],

    ["Eau surface entree",
     T_SURFACE_IN,
     1.0,
     M_SURFACE * 1000,
     0.0,
     float("nan")],

    ["Eau surface sortie",
     T_SURFACE_OUT,
     1.0,
     M_SURFACE * 1000,
     0.0,
     float("nan")],

    ["Eau profonde entree",
     T_DEPTH_IN,
     1.0,
     M_DEPTH * 1000,
     0.0,
     float("nan")],

    ["Eau profonde sortie",
     T_DEPTH_OUT,
     1.0,
     M_DEPTH * 1000,
     0.0,
     float("nan")]
]


df = pd.DataFrame(
    data,
    columns=[
        "Courant",
        "Temperature_C",
        "Pression_atm",
        "Debit_g_s",
        "Fraction_vapeur",
        "Enthalpie_kJ_kg"
    ]
)

print("\nTABLEAU DES COURANTS")
print(df.to_string(index=False))

df.to_csv(
    "resultats_python.csv",
    index=False,
    encoding="utf-8-sig"
)


# ============================================================
# 12. COMPARAISON AVEC DWSIM
# ============================================================

references = {

    "1 - Entree turbine": (20.00000, 8.43441, 1.0000),

    "2 - Sortie turbine": (10.00000, 6.05127, 0.9847),

    "3 - Sortie condenseur": (9.99996, 6.05127, 0.0000),

    "4 - Sortie pompe": (10.07700, 8.43441, 0.0000)
}

comparison_rows = []

for i in range(4):

    row = data[i]

    name = row[0]

    T_python = row[1]
    P_python = row[2]
    x_python = row[4]

    T_dwsim, P_dwsim, x_dwsim = references[name]

    comparison_rows.append([

        name,

        T_python,
        T_dwsim,
        T_python - T_dwsim,

        P_python,
        P_dwsim,
        P_python - P_dwsim,

        x_python,
        x_dwsim,
        x_python - x_dwsim
    ])


comparison = pd.DataFrame(
    comparison_rows,

    columns=[
        "Courant",
        "T_Python",
        "T_DWSIM",
        "Ecart_T",
        "P_Python",
        "P_DWSIM",
        "Ecart_P",
        "x_Python",
        "x_DWSIM",
        "Ecart_x"
    ]
)

print("\nCOMPARAISON PYTHON / DWSIM")
print(comparison.to_string(index=False))

comparison.to_csv(
    "comparaison_Python_DWSIM.csv",
    index=False,
    encoding="utf-8-sig"
)


# ============================================================
# 13. TABLEAU ENERGETIQUE
# ============================================================

energy = pd.DataFrame({

    "Grandeur": [

        "Puissance turbine",

        "Puissance pompe",

        "Puissance nette",

        "Chaleur evaporateur",

        "Chaleur condenseur",

        "Rendement thermique"
    ],

    "Valeur": [

        W_TURBINE,

        W_PUMP,

        W_NET,

        Q_EVAPORATOR,

        Q_CONDENSER,

        ETA_THERMAL
    ],

    "Unite": [

        "kW",

        "kW",

        "kW",

        "kW",

        "kW",

        "%"
    ]
})

energy.to_csv(
    "bilan_energetique_python.csv",
    index=False,
    encoding="utf-8-sig"
)


# ============================================================
# 14. DIAGRAMME TEMPERATURE - ENTROPIE
# ============================================================

temperatures = [

    T1_calc - 273.15,

    T2 - 273.15,

    T3 - 273.15,

    T4 - 273.15,

    T1_calc - 273.15
]

entropies = [

    s1,

    s2,

    s3,

    s4,

    s1
]

plt.figure(figsize=(9, 6))

plt.plot(
    entropies,
    temperatures,
    marker="o",
    linewidth=2
)

labels = ["1", "2", "3", "4", "1"]

for i, label in enumerate(labels):

    plt.annotate(
        label,
        (entropies[i], temperatures[i])
    )

plt.xlabel("Entropie massique (J/kg.K)")

plt.ylabel("Temperature (°C)")

plt.title(
    "Cycle de Rankine a l'ammoniac - Modele Peng-Robinson"
)

plt.grid(True)

plt.tight_layout()

plt.savefig(
    "cycle_rankine_Ts.png",
    dpi=300
)

plt.show()


# ============================================================
# 15. FIN DU PROGRAMME
# ============================================================

print("\n====================================")
print("SIMULATION TERMINEE")
print("====================================")

print("Fichiers generes :")

print("1. resultats_python.csv")

print("2. comparaison_Python_DWSIM.csv")

print("3. bilan_energetique_python.csv")

print("4. cycle_rankine_Ts.png")
