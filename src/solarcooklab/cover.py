"""Removable opaque, full-glazing insulation cover for dark operating stages."""
from dataclasses import dataclass,asdict
from math import isfinite
from scipy.optimize import brentq
from .materials import resolve_material

SIGMA=5.670374419e-8

@dataclass(frozen=True)
class CoverSpec:
    label:str
    density_kg_m3:float
    cp_J_kgK:float
    conductivity_W_mK:float
    thickness_mm:float
    source:str
    basis:str
    emissivity:float=.9
    contact_m2K_W:float=.005
    bypass_W_K:float=0.
    def __post_init__(self):
        if not all(isinstance(x,str) and x.strip() for x in (self.label,self.source,self.basis)):
            raise ValueError("Cover material label, source and basis required")
        for x,lo,hi in ((self.density_kg_m3,1,25000),(self.cp_J_kgK,1,10000),
                        (self.conductivity_W_mK,.001,500),(self.thickness_mm,1,500),
                        (self.emissivity,.01,1),(self.contact_m2K_W,0,10),(self.bypass_W_K,0,100)):
            if isinstance(x,bool) or not isfinite(x) or not lo<=x<=hi:
                raise ValueError("Invalid cover property")
    def area(self,d):
        l,w,_=d.outer_dimensions_mm
        return l*w/1e6
    def record(self,d):
        area=self.area(d)
        volume=area*self.thickness_mm/1000
        mass=volume*self.density_kg_m3
        return {**asdict(self),"area_m2":area,"volume_m3":volume,"mass_kg":mass,
                "heat_capacity_J_K":mass*self.cp_J_kgK,"validated":False}
    def half_conductance(self,d):
        return 2*self.conductivity_W_mK*self.area(d)/(self.thickness_mm/1000)

def preset(label,thickness_mm=50.,**kwargs):
    m=resolve_material("insulation",label)
    rec=m.record()["properties"]
    source="; ".join(str(rec[k]["source_url"] or rec[k]["source"]) for k in ("density","specific_heat","conductivity"))
    basis="SolarCookLab insulation catalogue reference/proxy properties; emissivity, contact and bypass are scenario assumptions; temperature/fire suitability not established"
    return CoverSpec(label,m.density.value,m.specific_heat.value,m.conductivity.value,thickness_mm,source,basis,**kwargs)

def exterior_state(Tcenter,ambient,sky,ho,area,half_G,emissivity):
    """Solve massless exterior surface energy balance, K and W."""
    def flux(surface):
        return ho*area*(surface-ambient)+SIGMA*area*emissivity*(surface**4-sky**4)
    lo=min(Tcenter,ambient,sky)
    hi=max(Tcenter,ambient,sky)
    if hi-lo<1e-10: return Tcenter,flux(Tcenter)
    surface=brentq(lambda x:half_G*(Tcenter-x)-flux(x),lo,hi,xtol=1e-9)
    return surface,flux(surface)
