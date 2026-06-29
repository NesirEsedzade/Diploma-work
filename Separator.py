import math

# Inputs
u_terminal = 2.145  # m/s
u_vapor = 1.609  # m/s
Q_vapor = 2.917  # m^3/s
Q_liquid = 0.019  # m^3/s
rho_L = 981.9  # kg/m^3
rho_V = 17.38  # kg/m^3
P_design = 6.63  # MPa
sigma_all = 93.079  # MPa
eta = 1
C = 0.002  # m
K = 0.288
C_vessel = 1.08

# Vessel Diameter
D_calculated = math.sqrt(4 * Q_vapor / (math.pi * u_vapor))
D_vessel = D_calculated + 0.3048  # +12 inches
print(f"Vessel Diameter: {D_vessel:.4f} m")

# Cross-Sectional Area
A = math.pi * D_vessel**2 / 4
print(f"Cross-Sectional Area: {A:.4f} m^2")

# Minimum Area
u_max = K * math.sqrt((rho_L - rho_V) / rho_V)
A_min = Q_vapor / u_max
print(f"Maximum Velocity: {u_max:.4f} m/s")
print(f"Minimum Area: {A_min:.4f} m^2")

# Holdup and Surge Volumes
Q_liquid_min = Q_liquid * 60
V_holdup = 5 * Q_liquid_min
V_surge = 3 * Q_liquid_min
print(f"Holdup Volume: {V_holdup:.4f} m^3")
print(f"Surge Volume: {V_surge:.4f} m^3")

# Liquid Level Heights
H_LLL = 0.1524
H_LLL_NLL = V_holdup / A
H_NLL_HLL = V_surge / A
print(f"H_LLL-NLL: {H_LLL_NLL:.4f} m")
print(f"H_NLL-HLL: {H_NLL_HLL:.4f} m")

# Inlet Nozzle
Q_mixture = Q_liquid + Q_vapor
lambda_frac = Q_liquid / Q_mixture
rho_mixture = lambda_frac * rho_L + (1 - lambda_frac) * rho_V
d_N = math.sqrt(0.02122 * Q_mixture / math.sqrt(rho_mixture))
d_N_in = d_N * 39.3701  # Convert to inches
d_N_standard = 6  # inches
H_L_inlet = 12 + 0.5 * d_N_standard  # inches
H_L_inlet_m = H_L_inlet * 0.0254
print(f"Inlet Nozzle Diameter: {d_N:.4f} m ({d_N_in:.2f} in)")
print(f"H_L-inlet nozzle: {H_L_inlet_m:.4f} m")

# Disengagement Height
H_disengagement = (24** 0.0254 + 0.5 * d_N_standard) 
H_ME = 0.1524 + 0.305
print(f"H_disengagement: {H_disengagement:.4f} m")
print(f"H_ME: {H_ME:.4f} m")

# Total Height
H_Total = H_LLL + H_LLL_NLL + H_NLL_HLL + H_L_inlet_m + H_disengagement + H_ME
print(f"Total Height: {H_Total:.4f} m")

# Wall Thickness
t = (P_design * D_vessel) / (2 * eta * sigma_all - P_design) + C
  
print(f"Wall Thickness: {t:.4f} m )")

# Head Thickness
t_head = (P_design * D_vessel) / (2 * eta * sigma_all - 0.2 * P_design) + C

print(f"Head Thickness: {t_head:.4f} m  )")

# Vessel Weight
D_mean = D_vessel + t
W_vessel = 240 * C_vessel * D_mean * (H_Total + 0.8 * D_mean) * t
print(f"Vessel Weight: {W_vessel:.2f} kN")

# Pipe Sizing
Q_mix_safety = 1.1 * Q_mixture
u_mix = 8
d_inner_inlet = math.sqrt(4 * Q_mix_safety / (math.pi * u_mix))
print(f"Inlet Pipe Inner Diameter: {d_inner_inlet:.4f} m")

u_vapor_out = 19
d_inner_vapor = math.sqrt(4 * Q_vapor / (math.pi * u_vapor_out))
print(f"Vapor Outlet Inner Diameter: {d_inner_vapor:.4f} m")

u_liquid_out = 3
d_inner_liquid = math.sqrt(4 * Q_liquid / (math.pi * u_liquid_out))
print(f"Liquid Outlet Inner Diameter: {d_inner_liquid:.4f} m")
