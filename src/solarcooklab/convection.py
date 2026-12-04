"""Horizontal enclosed dry-air gap: Hollands correlation and gas properties."""
from math import isfinite

G=9.80665
R_AIR=287.05
CP_AIR=1006.
PR_AIR=.71


def standard_pressure_pa(altitude_m):
    """Standard-atmosphere troposphere pressure, not measured weather."""
    if not isfinite(altitude_m) or not -500<=altitude_m<=11000:
        raise ValueError("Altitude outside standard-atmosphere range")
    return 101325.*(1-2.25577e-5*altitude_m)**5.25588


def air_properties(T_K, pressure_pa):
    """Ideal dry-air density, Sutherland viscosity, constant cp and Pr."""
    if not isfinite(T_K) or T_K<=0 or not isfinite(pressure_pa) or pressure_pa<=0:
        raise ValueError("Positive absolute temperature and pressure required")
    mu=1.716e-5*(T_K/273.15)**1.5*(273.15+110.4)/(T_K+110.4)
    rho=pressure_pa/(R_AIR*T_K)
    k=mu*CP_AIR/PR_AIR
    return rho,mu/rho,k/(rho*CP_AIR),k


def hollands_nusselt(ra):
    """Signed Ra: stable horizontal heating from above and subcritical Ra use Nu=1."""
    if not isfinite(ra):
        raise ValueError("Rayleigh number must be finite")
    if ra<=1708.:
        return 1.
    return 1.+1.44*max(0.,1.-1708./ra)+max(0.,(ra/5830.)**(1./3.)-1.)


def gap_state(T_inner_K,T_outer_K,gap_m,area_m2,pressure_pa=101325.,
              model="hollands",constant_nu=2.,constant_k=.026):
    """Gas-only gap conductance; radiation is separate."""
    if not all(isfinite(x) for x in (T_inner_K,T_outer_K,gap_m,area_m2,pressure_pa,constant_nu,constant_k)):
        raise ValueError("Gap inputs must be finite")
    if min(T_inner_K,T_outer_K,gap_m,area_m2,pressure_pa,constant_k)<=0 or constant_nu<1:
        raise ValueError("Invalid gap inputs")
    film=(T_inner_K+T_outer_K)/2
    _,nu_kin,alpha,k=air_properties(film,pressure_pa)
    ra=G*(T_inner_K-T_outer_K)*gap_m**3/(film*nu_kin*alpha)
    if model=="hollands":
        nu=hollands_nusselt(ra)
    elif model=="constant":
        nu=constant_nu
        k=constant_k
    else:
        raise ValueError("Unknown gap model")
    h=nu*k/gap_m
    return {"rayleigh":ra,"nusselt":nu,"conductivity_W_mK":k,"h_W_m2K":h,
            "conductance_W_K":h*area_m2,"film_temperature_K":film}
