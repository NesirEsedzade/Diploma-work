import numpy as np
import math

# -------------------------------
# 1. Fixed Data and Constants
# -------------------------------
F_total    = 26370.0   # kmol/hr, total cooling gas (at 258°C)
F_bed1_out = 24497.35   # kmol/hr, 1st bed outlet (hot side for HE1)
F_bed2_out = 23811.2753   # kmol/hr, 2nd bed outlet (hot side for HE2)

# Temperatures (°C)
T_bed1_out = 494.00   # Hot stream HE1 inlet
T_bed2_in  = 424.0     # Hot stream HE1 outlet (inlet to 2nd bed)
T_bed2_out = 466.0  # Hot stream HE2 inlet
T_bed3_in  = 413.0    # Hot stream HE2 outlet (inlet to 3rd bed)
T_bed1_in  = 380.0    # Target mixing temperature (feed to 1st bed)
T_cool_in  = 258.0    # Cooling gas inlet temperature

# Specific heat capacities (kJ/kmol·K)
Cp_cool  = 33      # Cooling gas at 258°C
Cp_hot1  = 35.29        # For HE1 (cooling from 494 to 424°C)
Cp_hot2  = 35.95        # For HE2 (cooling from 466 to 413°C)

# Overall heat transfer coefficient (U)
U = 500.0               # W/(m²·K)
U_kJ_hr_m2_K = U * 3600 / 1000  # 50*3.6 = 180 kJ/(hr·m²·K)

# Hot side duties (kJ/hr)
Q_hot1 = F_bed1_out * Cp_hot1 * (T_bed1_out - T_bed2_in)
Q_hot2 = F_bed2_out * Cp_hot2 * (T_bed2_out - T_bed3_in)

# -------------------------------
# 2. Functions for Calculations
# -------------------------------
def calc_T_out(Q_hot, F_frac):
    """
    Calculate the outlet temperature (T_out) for the cooling gas
    given the duty Q_hot and fraction of the total cooling gas.
    """
    return Q_hot / (F_frac * F_total * Cp_cool) + T_cool_in

def lmtd(Th_in, Th_out, Tc_in, Tc_out):
    """
    Compute the log-mean temperature difference for countercurrent flow.
    """
    delta1 = Th_in - Tc_out
    delta2 = Th_out - Tc_in
    if delta1 <= 0 or delta2 <= 0:
        return 1e6  # Large value to penalize non-physical cases
    if np.isclose(delta1, delta2):
        return delta1
    return (delta1 - delta2) / np.log(delta1/delta2)

def area_HE(Q_hot, Th_in, Th_out, F_frac):
    """
    Calculate required heat exchanger area.
    """
    T_out = calc_T_out(Q_hot, F_frac)
    LMTD_val = lmtd(Th_in, Th_out, T_cool_in, T_out)
    return Q_hot / (U_kJ_hr_m2_K * LMTD_val)

# -------------------------------
# 3. Grid Search over F1 and F2 with Additional Area Balance Penalty
# -------------------------------
# We search over F1 and F2 such that:
#   - F1 > F2 > F3 = 1 - F1 - F2 > 0.
# The mixing condition is:
#   F1*T1 + F2*T2 + (1-F1-F2)*T_cool_in = T_bed1_in.
# We define an objective = (A1+A2) + penalty*(mixing error)^2 + gamma*(relative area difference)^2.

penalty_factor = 1e6  # heavy penalty to enforce the mixing constraint
gamma = 1e3           # penalty for relative area difference

best_obj = np.inf
best_vals = None

# Define grid resolution for F1 and F2
F1_vals = np.linspace(0.5, 0.8, 200)  # F1 from 0.1 to 0.8

for F1 in F1_vals:
    # F2 must be less than F1.
    F2_min = 0.03
    F2_max = F1 - 0.01
    if F2_max <= F2_min:
        continue
    F2_vals = np.linspace(F2_min, F2_max, 200)
    for F2 in F2_vals:
        F3 = 1 - F1 - F2
        if F3 <= 0.01 or not (F1 > F2 > F3):
            continue
        # Calculate outlet temperatures for each HE.
        T1 = calc_T_out(Q_hot1, F1)
        T2 = calc_T_out(Q_hot2, F2)
        # Calculate the mixed temperature.
        T_mix = F1 * T1 + F2 * T2 + F3 * T_cool_in
        mixing_error = T_mix - T_bed1_in
       
        # Compute areas.
        A1 = area_HE(Q_hot1, T_bed1_out, T_bed2_in, F1)
        A2 = area_HE(Q_hot2, T_bed2_out, T_bed3_in, F2)
        total_area = A1 + A2
        
        # Relative area difference penalty: we want A1 ~ A2.
        rel_area_diff = abs(A1 - A2) / ((A1 + A2) / 2)
        
        # Overall objective function.
        obj = total_area + penalty_factor * mixing_error**2 + gamma * (rel_area_diff**2)
        
        if obj < best_obj:
            best_obj = obj
            best_vals = (F1, F2, F3, T1, T2, T_mix, A1, A2)

if best_vals is not None:
    F1_opt, F2_opt, F3_opt, T1_opt, T2_opt, T_mix_opt, A1_opt, A2_opt = best_vals
    print("Optimized Flow Splitting and HE Design:")
    print(f"  F1 (to HE1): {F1_opt:.4f}")
    print(f"  F2 (to HE2): {F2_opt:.4f}")
    print(f"  F3 (bypass): {F3_opt:.4f}")
    print("")
    print("Cooling Gas Outlet Temperatures:")
    print(f"  T1 (HE1 exit): {T1_opt:.2f} °C")
    print(f"  T2 (HE2 exit): {T2_opt:.2f} °C")
    print("")
    print(f"Mixed Temperature = {T_mix_opt:.2f} °C  (Target: {T_bed1_in:.2f} °C)")
    print("")
    print("Heat Exchanger Areas:")
    print(f"  A1 = {A1_opt:.2f} m²")
    print(f"  A2 = {A2_opt:.2f} m²")
    print(f"  Total Area = {A1_opt + A2_opt:.2f} m²")
    rel_diff = abs(A1_opt - A2_opt) / ((A1_opt + A2_opt)/2)
    print(f"  Relative Area Difference = {rel_diff*100:.2f}%")
else:
    print("No valid solution found in the grid search.")
