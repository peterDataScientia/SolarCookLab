"""Single-bounce geometric optics for the horizontal solar box aperture.

Local axes match the CAD model; +y is the rear reflector direction.
All internal coordinates are metres. No thermal predictions are made.
"""
from dataclasses import dataclass, asdict
from math import sin, cos, radians, isfinite
import numpy as np

from .geometry import BoxDesign
from .materials import MATERIALS, selected_records, resolve_material


@dataclass(frozen=True)
class SolarConditions:
    elevation_deg: float
    azimuth_deg: float
    dni_W_m2: float
    dhi_W_m2: float
    rear_azimuth_deg: float = 0.0

    def __post_init__(self):
        if not all(isfinite(v) for v in asdict(self).values()):
            raise ValueError("Solar inputs must be finite")
        if not -90 <= self.elevation_deg <= 90:
            raise ValueError("Elevation outside [-90, 90]")
        if not 0 <= self.azimuth_deg <= 360 or not 0 <= self.rear_azimuth_deg <= 360:
            raise ValueError("Azimuth outside [0, 360]")
        if min(self.dni_W_m2, self.dhi_W_m2) < 0:
            raise ValueError("Irradiance cannot be negative")


def site_conditions(latitude, longitude, altitude_m, timestamp,
                    rear_azimuth_deg=0.0, dni=None, dhi=None):
    """Timezone-aware pvlib position; clear sky or paired user irradiance."""
    import pandas as pd
    from pvlib.location import Location
    if not all(isfinite(x) for x in (latitude, longitude, altitude_m)):
        raise ValueError("Site coordinates must be finite")
    if not -90 <= latitude <= 90 or not -180 <= longitude <= 180:
        raise ValueError("Invalid latitude/longitude")
    stamp = pd.Timestamp(timestamp)
    if stamp.tzinfo is None:
        raise ValueError("Timestamp must include a timezone")
    times = pd.DatetimeIndex([stamp])
    site = Location(latitude, longitude, tz="UTC", altitude=altitude_m)
    position = site.get_solarposition(times)
    if (dni is None) != (dhi is None):
        raise ValueError("Supply both DNI and DHI or neither")
    if dni is None:
        sky = site.get_clearsky(times, model="ineichen", solar_position=position)
        dni, dhi = float(sky.dni.iloc[0]), float(sky.dhi.iloc[0])
    return SolarConditions(float(position.apparent_elevation.iloc[0]),
                           float(position.azimuth.iloc[0]), dni, dhi, rear_azimuth_deg)


def _grid(lo, hi, n):
    return lo + (np.arange(n)+0.5)*(hi-lo)/n


def optical_power(design: BoxDesign, sun: SolarConditions, materials,
                  samples=96, specular_fraction=None):
    """Trace midpoint samples; return aperture power, not temperature.

    The optical reflector is the lower broad CAD face at local thickness=0.
    Ignore its finite thickness and edge shading. Diffuse sky radiation is
    unshaded, horizontal DHI; reflected diffuse radiation is omitted.
    """
    selected_records(materials)
    if not isinstance(samples, int) or not 8 <= samples <= 512:
        raise ValueError("samples must be an integer in [8, 512]")
    glass = resolve_material("glass",materials["glass"])
    mirror = resolve_material("reflector",materials["reflector"])
    absorber = resolve_material("absorber",materials["absorber"])
    tau = glass.solar_transmittance.value ** design.glazing_layers
    rho = mirror.solar_reflectance.value
    alpha = absorber.solar_absorptance.value
    if specular_fraction is None:
        # No unknown diffuse contribution is silently interpreted as zero.
        if mirror.diffuse_solar_reflectance is None:
            raise ValueError("Provide specular reflectance for this mirror")
        specular_fraction = rho-mirror.diffuse_solar_reflectance.value
    if not isfinite(specular_fraction) or not 0 <= specular_fraction <= rho+1e-12:
        raise ValueError("Specular reflectance must be within [0, total reflectance]")
    l,w,t,rt = (design.length/1000, design.width/1000,
                 design.insulation/1000, design.reflector_thickness/1000)
    theta = radians(design.reflector_angle)
    u = np.array([0., cos(theta), sin(theta)])
    n = np.array([0., -sin(theta), cos(theta)])
    hinge = np.array([0., w/2+t+rt, 0.])
    aperture = l*w
    reflector_area = (l+2*t)*w
    elev = radians(sun.elevation_deg)
    delta = radians(sun.azimuth_deg-sun.rear_azimuth_deg)
    s = np.array([cos(elev)*sin(delta), cos(elev)*cos(delta), sin(elev)])
    direct = diffuse = incident_mirror = reflected = 0.
    shade_fraction = intercept = 0.
    if sun.elevation_deg > 0:
        # Direct shading: trace rays from aperture toward sun.
        x,y = np.meshgrid(_grid(-l/2,l/2,samples), _grid(-w/2,w/2,samples))
        ap = np.column_stack((x.ravel(),y.ravel(),np.zeros(x.size)))
        dot = float(s@n)
        if abs(dot) > 1e-10:
            distance = ((hinge-ap)@n)/dot
            hits = ap + distance[:,None]*s - hinge
            v = hits@u
            shade_fraction = float(np.mean((distance>1e-9)&
                (np.abs(hits[:,0])<=(l+2*t)/2)&(v>=0)&(v<=w)))
        direct = sun.dni_W_m2*s[2]*aperture*(1-shade_fraction)
        diffuse = sun.dhi_W_m2*aperture
        # Front-face illumination and ideal specular reflection.
        if dot > 0:
            incident_mirror = sun.dni_W_m2*dot*reflector_area
            ray = -s+2*dot*n
            if ray[2] < -1e-10:
                xx,vv = np.meshgrid(_grid(-(l+2*t)/2,(l+2*t)/2,samples), _grid(0,w,samples))
                pts = hinge + vv.ravel()[:,None]*u
                pts[:,0] = xx.ravel()
                distance = -pts[:,2]/ray[2]
                target = pts + distance[:,None]*ray
                intercept = float(np.mean((distance>=0)&(np.abs(target[:,0])<=l/2)&
                                          (np.abs(target[:,1])<=w/2)))
                reflected = incident_mirror*specular_fraction*intercept
    total = direct+diffuse+reflected
    return {
        "aperture_area_m2": aperture, "reflector_area_m2": reflector_area,
        "direct_shaded_fraction": shade_fraction,
        "reflector_intercept_fraction": intercept,
        "direct_aperture_W": float(direct), "diffuse_aperture_W": float(diffuse),
        "reflector_incident_W": float(incident_mirror),
        "reflected_aperture_W": float(reflected),
        "total_aperture_W": float(total),
        "transmitted_W": float(total*tau),
        "absorber_potential_W": float(total*tau*alpha),
        "glass_transmittance": tau,
        "glazing_layers": design.glazing_layers,
        "glazing_optical_model": "sequential identical panes; no interreflection", "absorber_absorptance": alpha,
        "specular_reflectance_assumed": specular_fraction,
        "samples_per_axis": samples,
        "absorber_potential_is_upper_bound_within_model": True,
    }
