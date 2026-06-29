
import numpy as np

def ergun_pressure_drop_radial(
    Q,             # volumetric flow rate [m^3/s] at local conditions
    mu,            # gas viscosity [Pa·s]
    rho,           # gas density [kg/m^3]
    D_p,           # catalyst pellet diameter [m]
    eps,           # bed void fraction (porosity)
    r_in,          # inner radius of the bed [m]
    r_out,         # outer radius of the bed [m]
    bed_height,    # axial height of the annular bed [m]
    n_steps=100
):
    """
    Returns the total pressure drop [Pa] from r_in to r_out in a radial-flow bed
    using a simple discrete Ergun integration.
    """
    # Sign convention: if flow is outward (r_in < r_out), we integrate outward.
    # If r_in > r_out, we integrate inward.
    # We'll assume outward flow for clarity; if inward, just swap r_in and r_out or handle sign.
    
    dr = (r_out - r_in) / n_steps  # step size
    P_drop_total = 0.0            # accumulate pressure drop
    
    # Precompute constants in Ergun:
    #   DeltaP/L = 150*(mu*(1-eps)^2/eps^3/Dp^2)*u_s + 1.75*(rho*(1-eps)/eps^3/Dp)*u_s^2
    # but we'll do it radially in small increments
    
    r = r_in
    for _ in range(n_steps):
        # Local cross-sectional area
        A = 2.0 * np.pi * r * bed_height
        
        # Superficial velocity at this radius
        u_s = Q / A
        
        # Ergun terms
        visc_term = (150.0 * mu * (1.0 - eps)**2) / (eps**3 * D_p**2) * u_s
        inert_term = (1.75 * rho * (1.0 - eps)) / (eps**3 * D_p) * (u_s**2)
        
        # dP/dr = sum of these terms
        dP_dr = visc_term + inert_term
        
        # Approximate pressure drop over the small radial step dr
        dP = dP_dr * dr
        
        P_drop_total += dP
        
        # move to next radial increment
        r += dr
    
    return P_drop_total


if __name__ == "__main__":
    # Example input data (YOU must adapt these to real process conditions):
    Q_example    = 2.755       # [m^3/s] ( m^3/hr) just an example
    mu_example   = 2.5e-5    # [Pa·s] approximate for a light gas
    rho_example  = 26.77       # [kg/m^3]
    D_p_example  = 0.0003     # [m] pellet diameter
    eps_example  = 0.4      # [-] void fraction
    r_in_example = 0.45       # [m]
    r_out_example= 1.498       # [m]
    bed_h_example= 4.673       # [m] bed height
    
    dP = ergun_pressure_drop_radial(Q_example, mu_example, rho_example,
                                    D_p_example, eps_example,
                                    r_in_example, r_out_example,
                                    bed_h_example, n_steps=200)
    
    print(f"Estimated radial-flow bed pressure drop: {dP:,.2f} Pa")

     
