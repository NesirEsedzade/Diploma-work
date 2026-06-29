import math

def calculate_dimensions():
    min_Rout = 0.35  # Minimum Rout due to Rin2 >= 1.055 m
    max_Rout = 1.5
    step = 0.001  # Small step for precision
    best_Rout = None
    best_metrics = {}

    # Iterate Rout from min to max in small steps
    Rout = min_Rout
    while Rout <= max_Rout:
        # Bed 3 constraints
        Rin3_min = 0.1 * Rout
        Rin3_max = 0.25 * Rout
        # Using Rin3_min to maximize (Rout^2 - Rin3^2), thus minimize L3
        
        

        # Bed 2 constraints
        Rin2 = 0.5  # Minimum Rin2
        if Rin2 >= Rout:
            Rout += step
            continue
        V2 = 44.54
        area2 = math.pi * (Rout**2 - Rin2**2)
        if area2 <= 0:
            Rout += step
            continue
        L2 = V2 / area2

        # Bed 1 constraints
        Rin1 = 0.45  # Minimum Rin1
        if Rin1 >= Rout:
            Rout += step
            continue
        V1 = 29.97
        area1 = math.pi * (Rout**2 - Rin1**2)
        if area1 <= 0:
            Rout += step
            continue
        L1 = V1 / area1

        # Calculate L3
        V3 = 66.75
        Rin3 = 0.35
        area3 = math.pi * (Rout**2 - Rin3**2)
        if area3 <= 0:
            Rout += step
            continue
        L3 = V3 / area3
        # Check L3 > 
        if L3 <= L2:
            Rout += step
            continue

        # Check Rin3 < Rin1 < Rin2
        if not (Rin3 < Rin1 and Rin1 < Rin2):
            Rout += step
            continue

        # Check L3 > L2 > L1
        if not (L3 > L2 and L2 > L1):
            Rout += step
            continue

        # Check L1 + L2 >= 9.5 m (HE1 + HE2 lengths)
        if (L1 + L2) < 9.5:
            Rout += step
            continue

        # Check total length <=24 m
        total_length = (L1 + L2 + L3) * 1.1
        if total_length > 24:
            Rout += step
            continue


        # Check basket volume (optional, but here for completeness)
        # Assuming basket is a cylinder
        # However, user mentioned overall basket volume is 193.85, but this is accounted via catalyst and void
        
        # Update best solution
        if best_Rout is None or Rout < best_Rout:
            best_Rout = Rout
            best_metrics = {
                'Rout': Rout,
                'Rin1': Rin1,
                'Rin2': Rin2,
                'Rin3': Rin3,
                'L1': L1,
                'L2': L2,
                'L3': L3,
                'Total Length': total_length,
                'Basket Diameter': 2* Rout 
            }

        Rout += step
        

    if best_Rout is None:
        print("No valid solution found within constraints.")
    else:
        print("Optimal dimensions found:")
        print(f"Basket Outer Radius (Rout): {best_metrics['Rout']:.3f} m")
        print(f"Basket Diameter: {best_metrics['Basket Diameter']:.3f} m")
        print(f"Bed 1: Rin={best_metrics['Rin1']:.3f} m, L={best_metrics['L1']:.3f} m")
        print(f"Bed 2: Rin={best_metrics['Rin2']:.3f} m, L={best_metrics['L2']:.3f} m")
        print(f"Bed 3: Rin={best_metrics['Rin3']:.3f} m, L={best_metrics['L3']:.3f} m")
        print(f"Total Reactor Length: {best_metrics['Total Length']:.3f} m")


calculate_dimensions()
