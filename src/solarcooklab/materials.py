"""Traceable engineering reference inputs, not validated product properties.

All dimensional properties use SI units. Optical fractions are dimensionless.
Missing data are None, never zero. Solar and thermal spectral bands differ.
"""
from dataclasses import dataclass, asdict
from math import isfinite
from types import MappingProxyType

DATABASE_VERSION = "0.1.0"
SOURCES = MappingProxyType({
    "ashrae_bulk": "https://handbook.ashrae.org/handbooks/F25/SI/f25_Ch26/f25_Ch26_si.aspx",
    "ashrae_glass": "https://handbook.ashrae.org/Handbooks/F25/SI/F25_Ch15/F25_Ch15_si.aspx",
    "insulation_review": "https://www.mdpi.com/2071-1050/18/11/5293",
    "al6061": "https://asm.matweb.com/search/SpecificMaterial.asp?bassnum=MA6061T6",
    "steel1018": "https://asia.matweb.com/search/SpecificMaterialPrint.asp?bassnum=m1018a&n=1",
    "borofloat": "https://www.schott.com/en-us/products/borofloat/technical-details",
    "cooker_optics": "https://dspace.mit.edu/entities/publication/3e256c53-373f-4396-9cb7-3e67e6323448",
    "float_optics": "https://www.pjbglassgroup.co.uk/wp-content/uploads/2023/06/Pilkington_Optifloat_-_float_glass_technical_performance.pdf",
    "miro_sun": "https://alanod.com/_Resources/Persistent/8/c/9/6/8c966eb1b633e421d87ef8cc9d8e7771e4131c61/MIRO-SUN%20reflective%2090%20weatherproof_EN.pdf",
    "mirror": "https://doi.org/10.1016/j.egyr.2019.01.006",
})
UNITS = MappingProxyType({
    "density": "kg/m³", "conductivity": "W/(m·K)", "specific_heat": "J/(kg·K)",
    "emissivity": "1", "solar_absorptance": "1",
    "solar_transmittance": "1", "solar_reflectance": "1",
    "diffuse_solar_reflectance": "1",
})


@dataclass(frozen=True)
class Property:
    value: float
    source: str
    basis: str
    status: str = "reference"

    def __post_init__(self):
        if not isfinite(self.value) or self.value < 0:
            raise ValueError("Property must be finite and nonnegative")
        if not isinstance(self.source,str) or not self.source.strip() or not isinstance(self.basis,str) or not self.basis.strip():
            raise ValueError("Property requires source and basis")
        if self.status not in {"reference", "representative", "proxy", "user_supplied"}:
            raise ValueError("Unknown data status")


def p(value, source, basis, status="reference"):
    return Property(value, source, basis, status)


@dataclass(frozen=True)
class Material:
    component: str
    label: str
    description: str
    density: Property
    conductivity: Property
    specific_heat: Property
    emissivity: Property | None = None
    solar_absorptance: Property | None = None
    solar_transmittance: Property | None = None
    solar_reflectance: Property | None = None
    diffuse_solar_reflectance: Property | None = None

    def __post_init__(self):
        for key in UNITS:
            prop = getattr(self, key)
            if prop is None:
                continue
            if key in ("density", "conductivity", "specific_heat"):
                if prop.value <= 0:
                    raise ValueError(f"{key} must be positive")
            elif prop.value > 1:
                raise ValueError(f"{key} must be in [0, 1]")
        optical = [self.solar_absorptance, self.solar_transmittance, self.solar_reflectance]
        if all(x is not None for x in optical):
            if abs(sum(x.value for x in optical)-1) > 0.011:
                raise ValueError("Solar optical fractions must sum to one")
        if self.diffuse_solar_reflectance and self.solar_reflectance:
            if self.diffuse_solar_reflectance.value > self.solar_reflectance.value:
                raise ValueError("Diffuse reflectance exceeds total reflectance")

    @property
    def diffusivity_m2_s(self):
        return self.conductivity.value / (self.density.value*self.specific_heat.value)

    def record(self):
        properties = {}
        for key, unit in UNITS.items():
            prop = getattr(self, key)
            properties[key] = None if prop is None else {
                **asdict(prop), "unit": unit, "source_url": SOURCES.get(prop.source, prop.source if prop.source.startswith(("https://","http://")) else None)
            }
        return {"label": self.label, "component": self.component,
                "description": self.description, "properties": properties,
                "thermal_diffusivity_m2_s": self.diffusivity_m2_s}


def al_bulk():
    return (p(2700,"al6061","6061-T6 nominal density"),
            p(167,"al6061","6061-T6 typical at 25 °C"),
            p(896,"al6061","6061-T6 typical specific heat"))


def float_bulk():
    return (p(2500,"ashrae_bulk","Architectural soda-lime float glass"),
            p(1.0,"ashrae_bulk","Architectural soda-lime float glass"),
            p(840,"ashrae_bulk","Architectural soda-lime float glass"))


def paint():
    return dict(emissivity=p(.88,"cooker_optics","Flat black paint reference, not the selected coating","proxy"),
                solar_absorptance=p(.96,"cooker_optics","Flat black paint reference, not the selected coating","proxy"))


records = (
    Material("insulation","Mineral wool","Dry stone wool batt reference; density and k midpoint; cp from rock/slag wool. High-temperature and binder suitability not established.",
             p(41,"ashrae_bulk","Midpoint of 38–44 kg/m³ stone wool batts","representative"),
             p(.037,"ashrae_bulk","Midpoint of 0.036–0.038 stone wool batts","representative"),
             p(800,"ashrae_bulk","Rock and slag wool batts","proxy")),
    Material("insulation","Cork","Expanded cork board; moisture and fire suitability not established.",
             p(140,"insulation_review","Midpoint of 110–170 kg/m³","representative"),
             p(.041,"insulation_review","Midpoint of 0.037–0.045 W/(m·K)","representative"),
             p(1800,"insulation_review","Expanded cork board reference")),
    Material("insulation","Wood fibre","Dry wood fibre board proxy; check density, moisture and maximum service temperature.",
             p(160,"insulation_review","Representative midpoint of 50–270 kg/m³","representative"),
             p(.043,"insulation_review","Midpoint of 0.036–0.050 W/(m·K)","representative"),
             p(2100,"insulation_review","Wood fibre reference")),
    Material("absorber","Black-coated aluminium","6061-T6 substrate plus independent flat-black paint proxy. Coating thickness and resistance omitted.",
             *al_bulk(), **paint()),
    Material("absorber","Black-coated steel","AISI 1018 substrate plus independent flat-black paint proxy. Coating thickness and resistance omitted.",
             p(7870,"steel1018","AISI 1018 density"),
             p(51.9,"steel1018","Estimated from similar steels","proxy"),
             p(486,"steel1018","Annealed, 50–100 °C"), **paint()),
    Material("glass","Soda-lime glass","Architectural float bulk properties; optics refer to clear 4 mm Optifloat, not arbitrary thickness.",
             *float_bulk(),
             emissivity=p(.84,"ashrae_glass","Ordinary uncoated glass"),
             solar_absorptance=p(.06,"float_optics","Optifloat Clear 4 mm, reference incidence","proxy"),
             solar_transmittance=p(.86,"float_optics","Optifloat Clear 4 mm, reference incidence","proxy"),
             solar_reflectance=p(.08,"float_optics","Optifloat Clear 4 mm, reference incidence","proxy")),
    Material("glass","Borosilicate glass","BOROFLOAT 33 bulk properties; separate cooker thesis optical proxy, thickness dependence not resolved.",
             p(2230,"borofloat","Density at 25 °C"),
             p(1.2,"borofloat","Conductivity at 90 °C"),
             p(830,"borofloat","Mean specific heat 20–100 °C"),
             emissivity=p(.84,"ashrae_glass","Ordinary uncoated glass proxy","proxy"),
             solar_transmittance=p(.91,"cooker_optics","Separate borosilicate solar cooker reference","proxy")),
    Material("reflector","Polished aluminium","6061-T6 bulk proxy; MIRO-SUN 90 coated reflector optical proxy (not bare polished aluminium). Total reflectance is not specular intercept.",
             *tuple(p(x.value,x.source,x.basis+"; reflector alloy unspecified","proxy") for x in al_bulk()),
             solar_reflectance=p(.91,"miro_sun","Hemispheric solar reflectance 0.91 ± 0.02","proxy"),
             diffuse_solar_reflectance=p(.10,"miro_sun","Diffuse solar reflection 0.10 ± 0.04","proxy")),
    Material("reflector","Mirror glass","Float-glass substrate proxy; low-iron silvered mirror reference. Backing mass omitted.",
             *tuple(p(x.value,x.source,x.basis+"; mirror substrate unspecified","proxy") for x in float_bulk()),
             solar_reflectance=p(.896,"mirror","Low-iron silvered glass example; not generic mirror rating","proxy")),
)
MATERIALS = MappingProxyType({m.label: m for m in records})
MATERIAL_CHOICES = MappingProxyType({
    component: tuple(m.label for m in records if m.component == component)
    for component in ("insulation","absorber","glass","reflector")
})


def resolve_material(component, value):
    if isinstance(value,Material):
        material=value
    elif isinstance(value,str) and value in MATERIALS:
        material=MATERIALS[value]
    else:
        raise ValueError(f"Unknown material for {component}")
    if material.component!=component:
        raise ValueError(f"Invalid material component: {component}")
    required={"glass":("emissivity","solar_transmittance"),
              "absorber":("emissivity","solar_absorptance"),
              "reflector":("solar_reflectance",),"insulation":()}
    if component not in required:
        raise ValueError("Unknown component")
    for field in required[component]:
        prop=getattr(material,field)
        if prop is None or (field=="emissivity" and prop.value<=0):
            raise ValueError(f"{component} requires {field}")
    return material


def custom_material(component,data):
    if not isinstance(data,dict) or set(data)!={"label","description","properties"}:
        raise ValueError("Custom material requires label, description, properties")
    if not isinstance(data["label"],str) or not data["label"].strip() or not isinstance(data["description"],str):
        raise ValueError("Invalid custom material label or description")
    props=data["properties"]
    if not isinstance(props,dict) or set(props)-set(UNITS):
        raise ValueError("Unknown custom material property")
    result={}
    for field in UNITS:
        value=props.get(field)
        if value is None:
            if field in ("density","conductivity","specific_heat"):
                raise ValueError(f"Missing {field}")
            result[field]=None
        else:
            if not isinstance(value,dict) or set(value)!={"value","source","basis"}:
                raise ValueError(f"{field} requires value, source, basis")
            if isinstance(value["value"],bool) or not isinstance(value["value"],(int,float)):
                raise ValueError(f"{field} must be numeric")
            result[field]=Property(**value,status="user_supplied")
    return resolve_material(component,Material(component,data["label"],data["description"],**result))


def selected_records(selection):
    if set(selection) != set(MATERIAL_CHOICES):
        raise ValueError("Select a material for every component")
    result = {}
    for component, label in selection.items():
        result[component] = resolve_material(component,label).record()
    return result


def component_estimates(selection, volumes_mm3):
    """Mass and lumped heat capacity from actual CAD volume, not thermal validation."""
    selected_records(selection)
    if set(volumes_mm3) != set(selection):
        raise ValueError("CAD component volumes must match material selection")
    result = {}
    for component, label in selection.items():
        volume = volumes_mm3[component]
        if not isfinite(volume) or volume <= 0:
            raise ValueError("Volume must be finite and positive")
        m = resolve_material(component,label)
        mass = volume*1e-9*m.density.value
        result[component] = {"mass_kg": mass, "heat_capacity_J_K": mass*m.specific_heat.value}
    return result
