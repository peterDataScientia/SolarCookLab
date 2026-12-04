"""Sensible storage material inputs and through-thickness finite-volume slab."""
from dataclasses import dataclass,asdict
from math import isfinite
from types import MappingProxyType

PAPER="https://doi.org/10.1021/acsomega.3c00314"
# 20 C densities and conductivities, shared rock-type cp from text.
# Constant-property approximations to specific measured samples, not generic rocks.
PRESETS=MappingProxyType({
    "Dodoma soapstone (CS)":(2796.,1074.,2.58,"Kakoko et al. 2023, CS; room-temperature density, 20 C rock-type cp and conductivity",PAPER),
    "Iringa soapstone (US)":(2635.,1074.,2.19,"Kakoko et al. 2023, US; room-temperature density, 20 C rock-type cp and conductivity",PAPER),
    "Dodoma granite (CG)":(2228.,1070.,1.69,"Kakoko et al. 2023, CG; room-temperature density, 20 C rock-type cp and conductivity",PAPER),
    "Iringa granite (UG)":(2426.,1070.,1.91,"Kakoko et al. 2023, UG; room-temperature density, 20 C rock-type cp and conductivity",PAPER),
})

@dataclass(frozen=True)
class StorageSpec:
    label:str
    density_kg_m3:float
    cp_J_kgK:float
    conductivity_W_mK:float
    thickness_mm:float
    source:str
    basis:str
    cells:int=4
    upper_contact_m2K_W:float=.005
    lower_contact_m2K_W:float=.005
    def __post_init__(self):
        if not all(isinstance(x,str) and x.strip() for x in (self.label,self.source,self.basis)):
            raise ValueError("Storage material label, source and basis required")
        for x in (self.density_kg_m3,self.cp_J_kgK,self.conductivity_W_mK,self.thickness_mm):
            if isinstance(x,bool) or not isfinite(x) or x<=0:
                raise ValueError("Storage properties and thickness must be positive and finite")
        if not 1<=self.thickness_mm<=500 or not 1<=self.density_kg_m3<=25000 or not 1<=self.cp_J_kgK<=10000 or not .001<=self.conductivity_W_mK<=500:
            raise ValueError("Storage properties outside supported engineering scenario bounds")
        if type(self.cells) is not int or not 1<=self.cells<=20:
            raise ValueError("Storage mesh requires 1–20 cells")
        for x in (self.upper_contact_m2K_W,self.lower_contact_m2K_W):
            if not isfinite(x) or x<0: raise ValueError("Invalid contact resistance")
    @property
    def names(self):
        return tuple(f"storage_{j+1}" for j in range(self.cells))
    def validate_design(self,d):
        if self.thickness_mm+d.absorber>=d.height:
            raise ValueError("Storage and absorber exceed available cavity height")
    def mass(self,d):
        self.validate_design(d)
        return d.aperture_area_m2*self.thickness_mm/1000*self.density_kg_m3
    def record(self,d):
        mass=self.mass(d)
        return {**asdict(self),"mass_kg":mass,"volume_m3":mass/self.density_kg_m3,
                "heat_capacity_J_K":mass*self.cp_J_kgK,"validated":False}
def preset(label,thickness_mm=20.,**kwargs):
    rho,cp,k,basis,source=PRESETS[label]
    return StorageSpec(label,rho,cp,k,thickness_mm,source,basis,**kwargs)
