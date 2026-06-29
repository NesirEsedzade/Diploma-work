import math

# Constants
F0_NH3 = 1212  # Initial molar flow rate of NH₃, kmol/hr
F0_Ar = 618    # Initial molar flow rate of Ar, kmol/hr
F0_H2 = 17286  # Initial molar flow rate of H₂, kmol/hr
F0_CH4 = 1492  # Initial molar flow rate of CH₄, kmol/hr
F0_N2 = 5762   # Initial molar flow rate of N₂, kmol/hr
F0 = F0_NH3 + F0_Ar + F0_H2 + F0_CH4 + F0_N2  # Total initial molar flow rate, kmol/hr

Tin = 653      # Inlet temperature, K
P_bar = 155    # Pressure, bar
P_atm = P_bar * 0.986923  # Convert pressure to atm (1 bar ≈ 0.986923 atm)
alpha = 0.57    # Kinetic parameter from Temkin-Pyzhev equation
H = 8.849e14  # Pre-exponential factor from Dyson and Simon (1968)
E = 170560 # Activation energy 
R=8.314
# Fugacity coefficient functions (from Dyson and Simon, 1968)
def gamma_N2(T, P):
    """Fugacity coefficient for N₂ as a function of temperature (K) and pressure (atm)."""
    return (0.93431737 + 0.3101804e-3 * T + 0.295896e-3 * P_atm -
            0.270727e-6 * T**2 + 0.4775207e-6 * P_atm**2)

def gamma_H2(T, P):
    """Fugacity coefficient for H₂ as a function of temperature (K) and pressure (atm)."""
    term1 = math.exp(-3.8402 * T**0.125 + 0.541)
    term2 = math.exp(-0.12637 * T**0.5 - 15.98)
    term3 = math.exp(-0.0119017 * T - 5.941)
    term4 = math.exp(-P / 300)-1
    return math.exp(term1 * P_atm - term2 * P_atm**2 + 300 * term3 * term4)

def gamma_NH3(T, P):
    """Fugacity coefficient for NH₃ as a function of temperature (K) and pressure (atm)."""
    return (0.1438996 + 0.2028538e-2 * T - 0.4487672e-3 * P_atm -
            0.1142945e-5 * T**2 + 0.2761216e-6 * P_atm**2)

# Equilibrium constant K_a (from Dyson and Simon, 1968)
def Ka(T):
    """Equilibrium constant as a function of temperature (K)."""
    log10_Ka = (-2.691122 * math.log10(T) - 5.519255e-5 * T +
                1.848863e-7 * T**2 + 2001.6 / T + 2.6899)
    return 10**log10_Ka

# Rate constant k
def k(T):
    """Rate constant as a function of temperature (K)."""
    return H * math.exp(-E /(R * T))

# Mole fractions as functions of conversion (eta)
def mole_fractions(eta):
    """Calculate mole fractions of N₂, H₂, and NH₃ based on conversion."""
    F_N2 = F0_N2 * (1 - eta)            # Molar flow rate of N₂
    F_H2 = F0_H2 - 3 * F0_N2 * eta     # Molar flow rate of H₂ (stoichiometry: 3H₂ + N₂ → 2NH₃)
    F_NH3 = F0_NH3 + 2 * F0_N2 * eta   # Molar flow rate of NH₃
    F_total = F0 - 2 * F0_N2 * eta     # Total molar flow rate (2 moles produced per N₂ reacted)
    X_N2 = F_N2 / F_total               # Mole fraction of N₂
    X_H2 = F_H2 / F_total               # Mole fraction of H₂
    X_NH3 = F_NH3 / F_total             # Mole fraction of NH₃
    return X_N2, X_H2, X_NH3

# Rate of ammonia formation V2 (Temkin-Pyzhev equation)
def V2(eta):
    """Rate of NH₃ formation (kmol/m³·hr) as a function of conversion."""
    T = Tin + 701.538 * eta  # Linear temperature increase with conversion (assumed from paper)
    X_N2, X_H2, X_NH3 = mole_fractions(eta)
    if X_NH3 <= 0 or X_N2 <= 0 or X_H2 <= 0:
        return 0  # Prevent division by zero or negative values
    gamma1 = gamma_N2(T, P_atm)   # Fugacity coefficient for N₂
    gamma2 = gamma_H2(T, P_atm)   # Fugacity coefficient for H₂
    gamma3 = gamma_NH3(T, P_atm)  # Fugacity coefficient for NH₃
    a1 = X_N2 * gamma1 * P_atm    # Activity of N₂
    a2 = X_H2 * gamma2 * P_atm    # Activity of H₂
    a3 = X_NH3 * gamma3 * P_atm   # Activity of NH₃
    K = Ka(T)                     # Equilibrium constant
    k_val = k(T)                  # Rate constant
    term1 = (K**2 * a1 * ((a2**3 / a3**2)**alpha))  # Forward reaction term
    term2 = (a3**2 /( a2**3))**(1-alpha)  # Reverse reaction term
    rate = 2 * k_val * (term1 - term2)            # Net rate (factor of 2 for 2NH₃ produced)
    return rate

# Effectiveness factor xi (polynomial for P = 150 atm from Table I)
def xi(eta):
    """Effectiveness factor as a function of conversion and temperature."""
    T = Tin + 701.538 * eta
    b0 = -17.539096
    b1 = 0.07697849
    b2 = 6.900548
    b3 = -1.082790e-4
    b4 = -26.42469
    b5 = 4.927648e-8
    b6 = 38.93727
    return (b0 + b1 * T + b2 * eta + b3 * T**2 + b4 * eta**2 + b5 * T**3 + b6 * eta**3)

import numpy as np
from scipy.integrate import solve_ivp

# ... [Keep all your existing constants and functions here] ...

# Define the ODE: dV/dη = (2 * F0_N2) / (xi(η) * V2(η))
def dVdeta(eta, V):
    rate = V2(eta)
    effectiveness = xi(eta)
    if rate <= 0 or effectiveness <= 0:
        return 0.0  # Prevents division by zero or negative values
    return (2 * F0_N2) / (rate * effectiveness)

# Solve the ODE from η=0 to η=0.185
sol = solve_ivp(dVdeta, [0, 0.1625], [0], method='RK45', t_eval=np.linspace(0, 0.1625, 1000))

# Extract the final reactor volume
V = sol.y[0][-1]
print(f"Volume of first bed (solve_ivp): {V:.2f} m³")
