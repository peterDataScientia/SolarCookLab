"""Preliminary lumped thermal network. SI units, temperatures internally K."""
from dataclasses import dataclass, asdict
from math import isfinite
import numpy as np
from scipy.integrate import solve_ivp
from .materials import MATERIALS, selected_records, resolve_material
from .radiation import SolarConditions, optical_power
from .convection import gap_state
from .cover import exterior_state
from .pcm import enthalpy,temperature as pcm_temperature,liquid_fraction,conductivity as pcm_conductivity

SIGMA = 5.670374419e-8
MODEL_VERSION = "0.7.0"


@dataclass(frozen=True)
class ThermalInputs:
    ambient_C: float = 25.
    initial_C: float = 25.
    wind_m_s: float = 1.
    sky_depression_K: float = 10.
    water_kg: float = 1.
    boiling_C: float = 95.
    pot_kg: float = .4
    pot_cp_J_kgK: float = 900.
    pot_area_m2: float = .08
    h_inside_W_m2K: float = 4.
    h_outside_base_W_m2K: float = 5.
    wind_coefficient: float = 4.
    pot_contact_W_K: float = 1.
    pot_water_W_K: float = 5.
    plate_glass_view_factor: float = .5
    absorber_delivery_fraction: float = .8
    glass_absorptance_override: float | None = None
    gap_nusselt_assumed: float = 2.0
    gap_air_k_W_mK: float = 0.026
    gap_model: str = "hollands"
    air_pressure_pa: float = 101325.
    glazing_area_m2: float | None = None
    absorber_extra_capacity_J_K: float = 0.
    air_leak_W_K: float = 0.
    pot_solar_share: float = 0.
    evaporation_enabled: bool = False

    def __post_init__(self):
        if not all(isfinite(v) for k,v in asdict(self).items() if v is not None and k!="gap_model"):
            raise ValueError("Inputs must be finite")
        if not -50 <= self.ambient_C <= 80 or not -50 <= self.initial_C <= 150:
            raise ValueError("Temperature outside model input range")
        if min(self.wind_m_s,self.sky_depression_K,self.water_kg,self.h_inside_W_m2K,
               self.h_outside_base_W_m2K,self.wind_coefficient,self.pot_contact_W_K,
               self.pot_water_W_K) < 0:
            raise ValueError("Negative thermal coefficient or mass")
        if self.gap_model not in ("hollands","constant") or not 20000 <= self.air_pressure_pa <= 120000:
            raise ValueError("Invalid gap model or air pressure")
        if self.gap_nusselt_assumed < 1 or self.gap_air_k_W_mK <= 0:
            raise ValueError("Gap Nusselt number must be >=1 and conductivity positive")
        if self.glazing_area_m2 is not None and self.glazing_area_m2<=0:
            raise ValueError("Glazing area must be positive")
        if type(self.evaporation_enabled) is not bool: raise ValueError("evaporation_enabled must be Boolean")
        if self.air_leak_W_K<0 or not 0<=self.pot_solar_share<=1: raise ValueError("Invalid leakage or pot solar share")
        if self.absorber_extra_capacity_J_K<0: raise ValueError("Negative extra absorber capacity")
        if min(self.pot_kg,self.pot_cp_J_kgK,self.pot_area_m2) <= 0:
            raise ValueError("Pot properties must be positive")
        if not 50 <= self.boiling_C <= 110:
            raise ValueError("Boiling threshold outside 50–110 °C")
        if self.water_kg and self.initial_C >= self.boiling_C:
            raise ValueError("Initial water must be below boiling threshold")
        for v in (self.plate_glass_view_factor,self.absorber_delivery_fraction,self.glass_absorptance_override):
            if v is not None and not 0 <= v <= 1:
                raise ValueError("Fractions must be in [0,1]")
        if self.sky_depression_K >= self.ambient_C+273.15:
            raise ValueError("Sky temperature must exceed absolute zero")


def solar_profile(design, materials, latitude, longitude, altitude_m, start,
                  duration_s, rear_azimuth_deg=0., dni=None, dhi=None,
                  specular_fraction=None, step_s=300., samples=48):
    """Vectorized solar positions; sample aperture power then interpolate in time."""
    import pandas as pd
    from pvlib.location import Location
    if not all(isfinite(x) for x in (latitude,longitude,altitude_m,duration_s,step_s)):
        raise ValueError("Site and time inputs must be finite")
    if not -90<=latitude<=90 or not -180<=longitude<=180:
        raise ValueError("Invalid coordinates")
    if not 0 < duration_s <= 86400 or not 0 < step_s <= 3600 or duration_s/step_s>1440:
        raise ValueError("Invalid duration or radiation step")
    stamp = pd.Timestamp(start)
    if stamp.tzinfo is None:
        raise ValueError("Timezone-aware start required")
    seconds = np.linspace(0,duration_s,int(np.ceil(duration_s/step_s))+1)
    times = pd.DatetimeIndex(stamp+pd.to_timedelta(seconds,unit="s"))
    site = Location(latitude,longitude,tz="UTC",altitude=altitude_m)
    pos = site.get_solarposition(times)
    if (dni is None)!=(dhi is None):
        raise ValueError("Supply both DNI and DHI or neither")
    if dni is None:
        sky = site.get_clearsky(times,model="ineichen",solar_position=pos)
        dn,dh = sky.dni.to_numpy(),sky.dhi.to_numpy()
    else:
        dn,dh = np.full(len(times),dni),np.full(len(times),dhi)
    power = [optical_power(design,SolarConditions(float(e),float(az),float(d),float(f),rear_azimuth_deg),
                           materials,samples=samples,specular_fraction=specular_fraction)["total_aperture_W"]
             for e,az,d,f in zip(pos.apparent_elevation,pos.azimuth,dn,dh)]
    return seconds,np.asarray(power)


def simulate(design, materials, inputs, times_s, aperture_W, output_step_s=60.,
             rtol=1e-7, atol=1e-8, max_step_s=120., *, ambient_profile_C=None,
             wind_profile_m_s=None, initial_temperatures_C=None, storage=None, cover=None):
    """Integrate sensible heating until user-specified boiling threshold.

    The input profile is aperture incident power, not absorbed or transmitted power.
    Returns a time series and signed cumulative energy balance.
    """
    selected_records(materials)
    t = np.asarray(times_s,dtype=float)
    q = np.asarray(aperture_W,dtype=float)
    if t.ndim!=1 or len(t)<2 or q.shape!=t.shape or not np.isfinite(t).all() or not np.isfinite(q).all():
        raise ValueError("Time and power must be finite paired 1D arrays")
    if t[0]!=0 or np.any(np.diff(t)<=0) or t[-1]>86400 or np.any(q<0):
        raise ValueError("Time starts at zero, increases to <=24h; power is nonnegative")
    if not all(isfinite(v) and v>0 for v in (output_step_s,rtol,atol,max_step_s)) or t[-1]/output_step_s>10000:
        raise ValueError("Invalid integration or output resolution")
    d=design; u=inputs
    if cover is not None and np.any(q>0):
        raise ValueError("Opaque cover requires zero aperture power throughout the stage")
    def boundary(values,default,low,high,name):
        arr=np.full(t.shape,default) if values is None else np.asarray(values,dtype=float)
        if arr.shape!=t.shape or not np.isfinite(arr).all() or np.any(arr<low) or np.any(arr>high):
            raise ValueError(f"Invalid {name} profile")
        return arr
    ambient_arr=boundary(ambient_profile_C,u.ambient_C,-50,80,"ambient")
    wind_arr=boundary(wind_profile_m_s,u.wind_m_s,0,100,"wind")
    l,w,h,ins,g,b = (x/1000 for x in (d.length,d.width,d.height,d.insulation,d.glass,d.absorber))
    depth=0. if storage is None else storage.thickness_mm/1000
    if storage is not None: storage.validate_design(d)
    A=l*w; Ao=(l+2*ins)*(w+2*ins); sides=2*(l+w)*(h-depth)
    Ag=Ao if u.glazing_area_m2 is None else u.glazing_area_m2
    if not A<=Ag<=Ao+1e-12: raise ValueError("Glazing area must lie between cavity and outer footprint")
    if cover is not None and abs(Ag-Ao)>1e-12: raise ValueError("Cover model requires full-footprint glazing")
    outer_sides=2*(l+w+4*ins)*(h+ins)
    m={k:resolve_material(k,v) for k,v in materials.items()}
    def capacity(k,vol):
        return vol*m[k].density.value*m[k].specific_heat.value
    glass_alpha=u.glass_absorptance_override
    if glass_alpha is None:
        prop=m["glass"].solar_absorptance
        if prop is None:
            raise ValueError("Glass solar absorptance missing; supply explicit override")
        glass_alpha=prop.value
    tau=m["glass"].solar_transmittance.value
    if glass_alpha+tau>1+1e-12:
        raise ValueError("Glass absorptance plus transmittance exceeds one")
    double=d.glazing_layers==2
    tau_system=tau**d.glazing_layers
    glass_inner_fraction=glass_alpha*tau if double else glass_alpha
    glass_outer_fraction=glass_alpha if double else 0.
    glass_total_fraction=glass_inner_fraction+glass_outer_fraction
    plate_fraction=tau_system*m["absorber"].solar_absorptance.value*u.absorber_delivery_fraction
    names=["glass","absorber","air","insulation"]
    air_volume=A*(h-b-depth)-u.water_kg/1000.
    if air_volume<=0:
        raise ValueError("Water load exceeds cavity air volume")
    # Air heat capacity uses fixed nominal density, not a pressure-dependent fluid model.
    C=[capacity("glass",Ag*g),capacity("absorber",A*b)+u.absorber_extra_capacity_J_K,air_volume*1.2*1005.,
       capacity("insulation",Ao*(h+ins)-A*h)]
    loaded=u.water_kg>0
    evap=loaded and u.evaporation_enabled
    vapor_L=2257000. # approximate latent heat near 100 C, J/kg
    vapor_limit=.2*u.water_kg
    if loaded:
        names+=["pot","water"]
        C += [u.pot_kg*u.pot_cp_J_kgK,u.water_kg*4186.]
    if double:
        names+=["outer_glass"]
        C += [capacity("glass",Ag*g)]
    outer_index=len(C)-1 if double else 0
    storage_start=len(C)
    pcm=storage is not None and storage.is_pcm
    if storage is not None:
        names.extend(storage.names)
        C.extend([storage.mass(d)*storage.cp_J_kgK/storage.cells]*storage.cells)
    cover_index=None
    if cover is not None:
        cover_index=len(C)
        names.append("cover")
        C.append(cover.record(d)["heat_capacity_J_K"])
        cover_half_G=cover.half_conductance(d)
        cover_contact_G=Ao/(cover.contact_m2K_W+cover.thickness_mm/1000/(2*cover.conductivity_W_mK))
    C=np.asarray(C)
    hi=u.h_inside_W_m2K
    ho=u.h_outside_base_W_m2K+u.wind_coefficient*u.wind_m_s
    k=m["insulation"].conductivity.value
    edges=[(0,2,hi*A),(1,2,hi*A),
           (1,3,k*A/(ins/2)),
           (2,3,sides/(1/hi+ins/(2*k)) if hi else 0.)]
    if storage is not None:
        # Replace the direct absorber-floor edge by a 1D slab resistance network.
        edges=[edge for edge in edges if edge[:2]!=(1,3)]
        dx=depth/storage.cells
        ks=storage.conductivity_W_mK
        Gtop=A/(storage.upper_contact_m2K_W+dx/(2*ks))
        Gbottom=A/(storage.lower_contact_m2K_W+dx/(2*ks)+ins/(2*k))
        if not pcm:
            edges.append((1,storage_start,Gtop))
            edges.extend((j,j+1,A*ks/dx) for j in range(storage_start,storage_start+storage.cells-1))
            edges.append((storage_start+storage.cells-1,3,Gbottom))
    def phase_edges(T):
        kk=pcm_conductivity(storage,T[storage_start:storage_start+storage.cells]-273.15)
        gt=A/(storage.upper_contact_m2K_W+dx/(2*kk[0]))
        gb=A/(storage.lower_contact_m2K_W+dx/(2*kk[-1])+ins/(2*k))
        ee=[(1,storage_start,gt)]
        ee.extend((storage_start+j,storage_start+j+1,A/(dx/(2*kk[j])+dx/(2*kk[j+1]))) for j in range(storage.cells-1))
        ee.append((storage_start+storage.cells-1,3,gb))
        return ee,gt,gb
    if cover is not None:
        edges.append((outer_index,cover_index,cover_contact_G))
    if loaded:
        edges += [(1,4,u.pot_contact_W_K),(2,4,hi*u.pot_area_m2),(4,5,u.pot_water_W_K)]
    wall_external=(Ao+outer_sides)/(ins/(2*k)+1/ho) if ho else 0.
    eg=m["glass"].emissivity.value; eb=m["absorber"].emissivity.value
    effective_eps=1/(1/eg+1/eb-1)
    rad_factor=SIGMA*A*u.plate_glass_view_factor*effective_eps
    sky_factor=SIGMA*Ag*eg
    gap_m=d.glazing_gap_mm/1000.
    def gas_gap(Ti,To):
        return gap_state(Ti,To,gap_m,Ag,u.air_pressure_pa,u.gap_model,
                         u.gap_nusselt_assumed,u.gap_air_k_W_mK)
    gap_rad=SIGMA*Ag/(2/eg-1) if double else 0.
    n=len(C); initial=np.full(n,u.initial_C+273.15)
    if initial_temperatures_C is not None:
        if not isinstance(initial_temperatures_C,dict) or set(initial_temperatures_C)-set(names):
            raise ValueError("Unknown initial-temperature node")
        for name,value in initial_temperatures_C.items():
            if not isfinite(value) or not -50<=value<=300:
                raise ValueError("Initial node temperature outside -50 to 300 C")
            initial[names.index(name)]=value+273.15
    if loaded and initial[5]>=u.boiling_C+273.15:
        raise ValueError("Initial water must be strictly below boiling threshold")
    # PCM state = H / solid cp + 273.15. Reference capacity times state change
    # gives actual sensible plus latent energy, preserving the energy ledger.
    if pcm:
        sl_pcm=slice(storage_start,storage_start+storage.cells)
        initial[sl_pcm]=enthalpy(storage,initial[sl_pcm]-273.15)/storage.cp_J_kgK+273.15
    def decode(states):
        if not pcm: return states
        T=states.copy()
        T[sl_pcm]=pcm_temperature(storage,(states[sl_pcm]-273.15)*storage.cp_J_kgK)+273.15
        return T
    # Last states integrate aperture input, model absorbed input, signed external losses.
    # Optional trailing states: leakage energy, evaporated mass, vapor enthalpy.
    def rhs(sec,y):
        T=decode(y[:n])
        incident=float(np.interp(sec,t,q))
        ambient=float(np.interp(sec,t,ambient_arr))+273.15
        sky=ambient-u.sky_depression_K
        if sky<=0: raise ValueError("Sky temperature must exceed absolute zero")
        ho=u.h_outside_base_W_m2K+u.wind_coefficient*float(np.interp(sec,t,wind_arr))
        wall_external=(Ao+outer_sides)/(ins/(2*k)+1/ho) if ho else 0.
        heat=np.zeros(n)
        heat[0]=incident*glass_inner_fraction; heat[1]=incident*plate_fraction
        if loaded:
            direct=incident*plate_fraction*u.pot_solar_share
            heat[1]-=direct; heat[4]+=direct
        if double:
            heat[outer_index]=incident*glass_outer_fraction
            gap_G=gas_gap(T[0],T[outer_index])["conductance_W_K"]
            gap_flow=gap_G*(T[0]-T[outer_index])+gap_rad*(T[0]**4-T[outer_index]**4)
            heat[0]-=gap_flow; heat[outer_index]+=gap_flow
        active_edges=edges
        gt,gb=(Gtop,Gbottom) if storage is not None else (0.,0.)
        if pcm:
            dynamic,gt,gb=phase_edges(T)
            active_edges=edges+dynamic
        for i,j,G in active_edges:
            flow=G*(T[i]-T[j])
            heat[i]-=flow; heat[j]+=flow
        flow=rad_factor*(T[1]**4-T[0]**4)
        heat[1]-=flow; heat[0]+=flow
        if cover is None:
            top_loss=ho*Ag*(T[outer_index]-ambient)+sky_factor*(T[outer_index]**4-sky**4)
            heat[outer_index]-=top_loss
        else:
            _,cover_loss=exterior_state(T[cover_index],ambient,sky,ho,Ao,cover_half_G,cover.emissivity)
            bypass=cover.bypass_W_K*(T[outer_index]-ambient)
            heat[cover_index]-=cover_loss
            heat[outer_index]-=bypass
            top_loss=cover_loss+bypass
        wall_loss=wall_external*(T[3]-ambient)
        heat[3]-=wall_loss
        leak=u.air_leak_W_K*(T[2]-ambient)
        heat[2]-=leak
        mdot=0.; vapor_loss=0.
        if evap:
            # Smooth activation over final 0.1 K; no sub-boiling evaporation model.
            activation=np.clip((T[5]-(u.boiling_C+273.15-.1))/.1,0.,1.)
            mdot=max(heat[5],0.)*activation/vapor_L
            heat[5]-=mdot*vapor_L
            vapor_loss=mdot*(vapor_L+4186.*(T[5]-273.15))
        ledger=[incident,incident*(glass_total_fraction+plate_fraction),top_loss+wall_loss+leak+vapor_loss]
        if storage is not None:
            top=gt*(T[1]-T[storage_start])
            bottom=gb*(T[storage_start+storage.cells-1]-T[3])
            ledger.extend([max(top,0.),max(-top,0.),bottom])
        ledger.extend([top_loss,wall_loss])
        if cover is not None:
            ledger.extend([cover_contact_G*(T[outer_index]-T[cover_index]),cover_loss,bypass])
        deriv=heat/C
        if evap:
            deriv[5]=heat[5]/(4186.*max(u.water_kg-y[-2],.5*u.water_kg))
        return np.r_[deriv,ledger,leak,mdot,vapor_loss]

    def boil(sec,y):
        return y[5]-(u.boiling_C+273.15)
    boil.terminal=True
    boil.direction=1
    def mass_limit(sec,y):
        return y[-2]-vapor_limit
    mass_limit.terminal=True
    mass_limit.direction=1
    sol=solve_ivp(rhs,(0,float(t[-1])),np.r_[initial,np.zeros(8+(3 if storage is not None else 0)+(3 if cover is not None else 0))],method="Radau",
                  dense_output=True,events=mass_limit if evap else boil if loaded else None,
                  rtol=rtol,atol=atol,max_step=min(max_step_s,float(np.min(np.diff(t)))))
    if not sol.success:
        raise RuntimeError(sol.message)
    end=float(sol.t[-1])
    out=np.unique(np.r_[np.arange(0,end,output_step_s),end])
    Y=sol.sol(out)
    temperature=decode(Y[:n]).T-273.15
    stored=C@(Y[:n]-initial[:,None])
    if evap:
        # Reference water enthalpy at 0 C, accounting for mass leaving system.
        stored-=Y[-2]*4186.*temperature[:,5]
    residual=Y[n+1]-Y[n+2]-stored
    reached=bool(loaded and not evap and len(sol.t_events[0]))
    mass_limited=bool(evap and len(sol.t_events[0]))
    series={"time_s":out,"aperture_W":np.interp(out,t,q),
            "ambient_C":np.interp(out,t,ambient_arr),"wind_m_s":np.interp(out,t,wind_arr)}
    series.update({name+"_C":temperature[:,i] for i,name in enumerate(names)})
    series.update({"incident_energy_J":Y[n],"absorbed_energy_J":Y[n+1],
                   "signed_external_loss_J":Y[n+2],"stored_energy_J":stored,
                   "energy_residual_J":residual})
    series["signed_air_leak_loss_J"]=Y[-3]
    if evap:
        series["evaporated_water_kg"]=Y[-2]
        series["remaining_water_kg"]=u.water_kg-Y[-2]
        series["vapor_enthalpy_loss_J"]=Y[-1]
    loss_idx=n+3+(3 if storage is not None else 0)
    series["signed_top_loss_J"]=Y[loss_idx]
    series["signed_wall_loss_J"]=Y[loss_idx+1]
    cover_diagnostics=None
    if cover is not None:
        idx=loss_idx+2
        delta=C[cover_index]*(Y[cover_index]-initial[cover_index])
        series["cover_energy_change_J"]=delta
        series["glass_to_cover_J"]=Y[idx]
        series["cover_exterior_loss_J"]=Y[idx+1]
        series["cover_bypass_loss_J"]=Y[idx+2]
        series["cover_energy_residual_J"]=Y[idx]-Y[idx+1]-delta
        surface=[]
        for time,Tc in zip(out,Y[cover_index]):
            Ta=float(np.interp(time,t,ambient_arr))+273.15
            h_ext=u.h_outside_base_W_m2K+u.wind_coefficient*float(np.interp(time,t,wind_arr))
            surface.append(exterior_state(Tc,Ta,Ta-u.sky_depression_K,h_ext,Ao,cover_half_G,cover.emissivity)[0]-273.15)
        series["cover_surface_C"]=np.array(surface)
        cover_diagnostics={**cover.record(d),"initial_C":float(initial[cover_index]-273.15),
            "final_C":float(temperature[-1,cover_index]),"final_surface_C":surface[-1],
            "net_energy_change_J":float(delta[-1]),"net_glass_to_cover_J":float(Y[idx,-1]),
            "signed_exterior_loss_J":float(Y[idx+1,-1]),"signed_bypass_loss_J":float(Y[idx+2,-1]),
            "max_abs_cover_residual_J":float(np.max(np.abs(series["cover_energy_residual_J"])))}
    storage_diagnostics=None
    if storage is not None:
        sl=slice(storage_start,storage_start+storage.cells)
        avg=temperature[:,sl].mean(axis=1)
        change=C[sl]@(Y[sl]-initial[sl,None])
        series["storage_C"]=avg
        series["storage_energy_change_J"]=change
        series["storage_charge_J"]=Y[n+3]
        series["storage_return_to_absorber_J"]=Y[n+4]
        series["storage_net_to_insulation_J"]=Y[n+5]
        series["storage_energy_residual_J"]=Y[n+3]-Y[n+4]-Y[n+5]-change
        storage_diagnostics={**storage.record(d),"initial_mean_C":float(avg[0]),"final_mean_C":float(avg[-1]),
          "peak_sampled_mean_C":float(np.max(avg)),"net_energy_change_J":float(change[-1]),
          "gross_charge_from_absorber_J":float(Y[n+3,-1]),"gross_return_to_absorber_J":float(Y[n+4,-1]),
          "net_heat_to_insulation_J":float(Y[n+5,-1]),
          "max_abs_storage_residual_J":float(np.max(np.abs(series["storage_energy_residual_J"]))),
          "max_sampled_gradient_K":float(np.max(np.ptp(temperature[:,sl],axis=1)))}
    if pcm:
        fraction=liquid_fraction(storage,temperature[:,sl_pcm])
        frac=fraction.mean(axis=1)
        latent=storage.mass(d)*storage.latent_heat_J_kg*frac
        series["pcm_liquid_fraction"]=frac
        series["pcm_latent_energy_J"]=latent
        series["pcm_latent_energy_change_J"]=latent-latent[0]
        for j,name in enumerate(storage.names):
            series[name+"_liquid_fraction"]=fraction[:,j]
        storage_diagnostics.update(initial_liquid_fraction=float(frac[0]),final_liquid_fraction=float(frac[-1]),
            peak_sampled_liquid_fraction=float(np.max(frac)),latent_energy_change_J=float(latent[-1]-latent[0]),
            sensible_energy_change_J=float(change[-1]-(latent[-1]-latent[0])))
    gap_diagnostics=None
    gap_G=0.
    if double:
        states=[gas_gap(Ti,To) for Ti,To in zip(Y[0],Y[outer_index])]
        for field in ("rayleigh","nusselt","conductivity_W_mK","h_W_m2K","conductance_W_K","film_temperature_K"):
            series["gap_"+field]=np.array([s[field] for s in states])
        gap_G=states[-1]["conductance_W_K"]
        aspect=(min(l+2*ins,w+2*ins) if u.glazing_area_m2 is None else min(l,w)*np.sqrt(Ag/A))/gap_m
        max_ra=float(np.max(series["gap_rayleigh"]))
        flags=[]
        if u.gap_model=="hollands":
            if aspect<=20: flags.append("Aspect ratio <=20: finite-enclosure extrapolation")
            if max_ra>1e5: flags.append("Sampled positive Ra >100000: correlation extrapolation")
        else:
            flags.append("Constant Nusselt scenario, not a convection correlation")
        gap_diagnostics={"model":u.gap_model,"pressure_pa":u.air_pressure_pa,"aspect_ratio":aspect,
                         "max_signed_rayleigh":max_ra,"max_nusselt":float(np.max(series["gap_nusselt"])),
                         "final_nusselt":states[-1]["nusselt"],"final_h_W_m2K":states[-1]["h_W_m2K"],
                         "screening_flags":flags,"within_screening_envelope":not flags,
                         "screening_basis":"sampled output states; aspect >20 and positive Ra <=1e5; not validation"}
    water_gain=float(C[5]*(Y[5,-1]-initial[5])) if loaded else None
    if evap: water_gain-=float(Y[-2,-1]*4186.*temperature[-1,5])
    summary={"model_version":MODEL_VERSION,"validated":False,"duration_s":end,
             "boiling_reached":reached,"boiling_time_s":end if reached else None,
             "termination_reason":"evaporation_mass_limit" if mass_limited else "boiling_threshold" if reached else "schedule_end",
             "evaporation_enabled":evap,"evaporated_water_kg":float(Y[-2,-1]) if evap else None,
             "vapor_enthalpy_loss_J":float(Y[-1,-1]) if evap else None,
             "signed_air_leak_loss_J":float(Y[-3,-1]),"pot_solar_share":u.pot_solar_share if loaded else 0.,
             "initial_temperature_C":dict(zip(names,map(float,decode(initial)-273.15))),
             "final_temperature_C":dict(zip(names,map(float,temperature[-1]))),
             "boundary_profiles_used":ambient_profile_C is not None or wind_profile_m_s is not None,
             "incident_energy_J":float(Y[n,-1]),"absorbed_energy_J":float(Y[n+1,-1]),
             "signed_external_loss_J":float(Y[n+2,-1]),"stored_energy_J":float(stored[-1]),
             "max_abs_energy_residual_J":float(np.max(np.abs(residual))),
             "water_sensible_gain_J":water_gain,
             "water_gain_over_aperture_energy":water_gain/float(Y[n,-1]) if loaded and Y[n,-1]>0 else None,
             "capacities_J_K":dict(zip(names,map(float,C))),
             "capacity_basis":"reference sensible capacity (solid cp for PCM); latent heat integrated in enthalpy",
             "glazing_area_m2":Ag,"absorber_extra_capacity_J_K":u.absorber_extra_capacity_J_K,
             "cover_diagnostics":cover_diagnostics,"signed_top_loss_J":float(Y[loss_idx,-1]),
             "signed_wall_loss_J":float(Y[loss_idx+1,-1]),"storage_diagnostics":storage_diagnostics,"gap_diagnostics":gap_diagnostics,"glass_absorptance_used":glass_alpha,"glazing_layers":d.glazing_layers,
             "glazing_system_transmittance":tau_system,"glass_inner_absorbed_fraction":glass_inner_fraction,
             "glass_outer_absorbed_fraction":glass_outer_fraction,"absorber_fraction_of_aperture":plate_fraction,
             "unallocated_optical_fraction":1-glass_total_fraction-plate_fraction,
             "coefficients":{"inside_h_W_m2K":hi,"outside_h_W_m2K":ho,"wall_external_W_K":wall_external,
                             "outside_coefficients_basis":"nominal inputs; actual boundary profiles may vary",
                             "linear_edges_W_K":[[names[i],names[j],G] for i,j,G in (edges+phase_edges(decode(Y[:n,-1]))[0] if pcm else edges)],
                             "pcm_conductance_basis":"final phase-dependent state" if pcm else None,
                             "gap_conductance_W_K":gap_G,"gap_conductance_value_at":"final time","gap_radiation_W_K4":gap_rad,
                             "plate_glass_radiation_W_K4":rad_factor,"glass_sky_radiation_W_K4":sky_factor}}
    return series,summary
