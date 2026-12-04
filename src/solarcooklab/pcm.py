"""Continuous, invertible equilibrium enthalpy relation (J/kg, degrees C)."""
import numpy as np

def _bounds(spec):
    a,b=spec.solidus_C,spec.liquidus_C
    cs,cl=spec.cp_J_kgK,spec.liquid_cp_J_kgK
    hm=(cs+cl)/2+spec.latent_heat_J_kg/(b-a)
    ha=cs*a
    hb=ha+hm*(b-a)
    return a,b,cs,cl,hm,ha,hb

def enthalpy(spec,temp_C):
    T=np.asarray(temp_C,dtype=float)
    a,b,cs,cl,hm,ha,hb=_bounds(spec)
    return np.where(T<=a,cs*T,np.where(T<b,ha+hm*(T-a),hb+cl*(T-b)))

def temperature(spec,H):
    H=np.asarray(H,dtype=float)
    a,b,cs,cl,hm,ha,hb=_bounds(spec)
    return np.where(H<=ha,H/cs,np.where(H<hb,a+(H-ha)/hm,b+(H-hb)/cl))

def liquid_fraction(spec,temp_C):
    return np.clip((np.asarray(temp_C)-spec.solidus_C)/(spec.liquidus_C-spec.solidus_C),0,1)

def conductivity(spec,temp_C):
    frac=liquid_fraction(spec,temp_C)
    return (1-frac)*spec.conductivity_W_mK+frac*spec.liquid_k_W_mK
