import math

# Assumed tube properties
d_o = 0.0127  # Outer diameter of tubes in meters (25 mm)
L_tube = 5 # Tube length in meters
L2 = 4.5
# Given heat exchanger surface areas in m²
A1 = 237.44  # Area for heat exchanger 1
A2 = 228.84 # Area for heat exchanger 2
do = 1.25 * d_o
# Calculate the number of tubes required:
N1 = A1 / (math.pi * d_o * L_tube)
N2 = A2 / (math.pi * d_o * L2)

# Using the relation for triangular (or square) tube bundle:
# N ≈ (π/4) * (D_bundle/d_o)^2  =>  D_bundle = d_o * sqrt(4*N/π)
D_bundle1 = d_o * ((N1/0.156)**(1/2.207))
D_bundle2 = d_o * ((N2/0.156)**(1/2.207))

print("Heat Exchanger 1:")
print(f"  Required Area: {A1:.0f} m²")
print(f"  Number of tubes: {N1:.0f}")
print(f"  Estimated bundle diameter: {D_bundle1:.2f} m")

print("\nHeat Exchanger 2:")
print(f"  Required Area: {A2:.0f} m²")
print(f"  Number of tubes: {N2:.0f}")
print(f"  Estimated bundle diameter: {D_bundle2:.2f} m")
