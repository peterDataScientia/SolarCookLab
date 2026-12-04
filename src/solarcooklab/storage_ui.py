"""Sensible storage workbench, using the existing solver and project format."""
from dataclasses import asdict,replace
import json
from .cover import CoverSpec,preset as cover_preset
from .materials import MATERIAL_CHOICES
from .storage import PRESETS,StorageSpec,preset
from .project import run_project,dumps_project
from .thermal import ThermalInputs,solar_profile
from .studio import mesh_data,make_figure,export_zip,CAD_EXPORT_CONFIG

def render_storage(design,materials,site,inputs,show_figure):
    import streamlit as st
    import pandas as pd
    from .figures import temperatures,evening_comparison,pcm_phase_plot
    st.subheader("Thermal energy storage")
    st.caption("Sensible or latent storage slab beneath absorber • charge and discharge • finite-volume temperature gradient")
    with st.expander("Configure storage and evening use"):
        label=st.selectbox("Storage material",list(PRESETS)+["Custom","Custom PCM"],key="tes_material")
        if label in ("Custom","Custom PCM"):
            name=st.text_input("Material name","Local material",key="tes_name")
            rho=st.number_input("Density [kg/m³]",1.,25000.,1800.,key="tes_rho")
            cp=st.number_input("Specific heat [J/kg K]",1.,10000.,850.,key="tes_cp")
            k=st.number_input("Conductivity [W/m K]",.001,500.,.8,key="tes_k")
            source=st.text_input("Source / measurement reference",key="tes_source")
            basis=st.text_input("Property basis / temperature range",key="tes_basis")
        phase={}
        if label=="Custom PCM":
            st.caption("Enter effective encapsulated-module properties. Latent heat is per kg of complete module. Do not use combined sensible + latent heat capacity as latent heat. Default numbers are illustrative, not verified material specifications.")
            phase=dict(solidus_C=st.number_input("Solidus [°C]",-40.,249.,59.,key="pcm_solidus"),
                       liquidus_C=st.number_input("Liquidus [°C]",-39.,250.,61.,key="pcm_liquidus"),
                       latent_heat_J_kg=1000*st.number_input("Latent heat [kJ/kg module]",.001,1000.,150.,key="pcm_latent"),
                       liquid_cp_J_kgK=st.number_input("Liquid-state effective cp [J/kg K]",1.,10000.,2200.,key="pcm_cp"),
                       liquid_k_W_mK=st.number_input("Liquid-state effective k [W/m K]",.001,500.,.25,format="%.3f",key="pcm_k"))
        thickness=st.number_input("Storage thickness [mm]",1.,float(min(500,design.height-design.absorber-.1)),20. if design.height-design.absorber>20.1 else 1.,1.,key="tes_thickness")
        cells=st.number_input("Through-thickness cells",1,20,4,key="tes_cells")
        contact=st.number_input("Contact resistance [m² K/W] (each interface)",0.,1.,.005,.001,format="%.4f",key="tes_contact")
        charge=st.number_input("Daytime charge [h]",.25,12.,4.,.25,key="tes_charge")
        discharge=st.number_input("Evening discharge [h]",.25,12.,3.,.25,key="tes_discharge")
        evening=st.number_input("Evening ambient [°C]",-20.,60.,20.,key="tes_ambient")
        load=st.number_input("Evening water load [kg]",0.,10.,1.,.25,key="tes_water")
        water_init=st.number_input("New pot/water temperature [°C]",0.,90.,25.,key="tes_initial")
        st.caption("Charge with empty cooker. Evening stage forces zero aperture power, retaining all solid temperatures. Pot/water are added only at evening stage; boiling ends that stage.")
        spec=None
        try:
            kw=dict(cells=cells,upper_contact_m2K_W=contact,lower_contact_m2K_W=contact)
            spec=StorageSpec(name,rho,cp,k,thickness,source,basis,**kw,**phase) if label in ("Custom","Custom PCM") else preset(label,thickness,**kw)
            spec.validate_design(design)
        except ValueError as exc:
            st.warning(str(exc))
        if spec is None: return
        cover=None
        use_cover=st.checkbox("Compare removable nighttime cover",value=False,key="tes_cover_on")
        if use_cover:
            cover_label=st.selectbox("Cover material",list(MATERIAL_CHOICES["insulation"])+["Custom"],key="tes_cover_material")
            ct=st.number_input("Cover thickness [mm]",1.,500.,50.,5.,key="tes_cover_thickness")
            ce=st.number_input("Cover exterior emissivity",.01,1.,.90,.01,key="tes_cover_emissivity")
            cr=st.number_input("Cover contact resistance [m² K/W]",0.,10.,.005,.001,format="%.4f",key="tes_cover_contact")
            cb=st.number_input("Edge bypass conductance [W/K]",0.,100.,0.,.05,key="tes_cover_bypass")
            cover_temp=st.number_input("Cover temperature at installation [°C]",-20.,150.,20.,key="tes_cover_initial")
            kw=dict(emissivity=ce,contact_m2K_W=cr,bypass_W_K=cb)
            try:
                if cover_label=="Custom":
                    cn=st.text_input("Custom cover name","Local insulation",key="tes_cover_name")
                    cd=st.number_input("Cover density [kg/m³]",1.,25000.,140.,key="tes_cover_density")
                    cc=st.number_input("Cover specific heat [J/kg K]",1.,10000.,1800.,key="tes_cover_cp")
                    ck=st.number_input("Cover conductivity [W/m K]",.001,500.,.041,format="%.3f",key="tes_cover_k")
                    cs=st.text_input("Cover property source",key="tes_cover_source")
                    cbase=st.text_input("Cover property basis",key="tes_cover_basis")
                    cover=CoverSpec(cn,cd,cc,ck,ct,cs,cbase,**kw)
                else:
                    cover=cover_preset(cover_label,ct,**kw)
                st.write(cover.record(design))
            except ValueError as exc:
                st.warning(str(exc)); return
            st.caption("Ideal full-glazing opaque cover, installed at evening stage. Edge bypass is an assumed conductance. Material fire and temperature suitability are not certified.")
        else:
            cover_temp=None
        st.write(spec.record(design))
        if st.checkbox("Show storage CAD",key="tes_cad"):
            m=mesh_data(design,spec,cover)
            st.plotly_chart(make_figure(m,list(m),.15),theme=None,config=CAD_EXPORT_CONFIG,use_container_width=True)
        signature=(design,tuple(materials.items()),spec,tuple(site.items()),inputs,charge,discharge,evening,load,water_init,cover,cover_temp)
        if st.button("Run storage comparison",key="tes_run"):
            st.session_state.pop("tes_result",None)
            try:
                seconds,watts=solar_profile(design,materials,**site,duration_s=charge*3600)
                base=replace(inputs,water_kg=0)
                profile={"time_s":seconds.tolist(),"aperture_W":watts.tolist(),"ambient_C":[base.ambient_C]*len(seconds),"wind_m_s":[base.wind_m_s]*len(seconds)}
                end=discharge*3600
                stage2={"name":"Evening discharge","profile":{"time_s":[0,end],"aperture_W":[0,0],"ambient_C":[evening,evening],"wind_m_s":[base.wind_m_s]*2},
                        "profile_source":"User-defined dark evening scenario",
                        "thermal_overrides":{"water_kg":load,"initial_C":water_init}}
                if load>0: stage2["initial_temperatures_C"]={"pot":water_init,"water":water_init}
                p={"schema_version":1,"name":"Storage comparison","design":asdict(design),"materials":materials,
                   "thermal_inputs":asdict(base),"storage":asdict(spec),
                   "stages":[{"name":"Daytime charge","profile":profile,"profile_source":"Existing optical model; clear-sky or constant manual DNI/DHI"},stage2]}
                baseline={k:v for k,v in p.items() if k!="storage"}
                results={"with_storage":run_project(p),"without_storage":run_project(baseline)}
                if cover is not None:
                    import copy
                    covered=copy.deepcopy(p)
                    covered["cover"]=asdict(cover)
                    covered["stages"][1]["cover_on"]=True
                    covered["stages"][1].setdefault("initial_temperatures_C",{})["cover"]=cover_temp
                    cover_only={k:v for k,v in covered.items() if k!="storage"}
                    results["cover_only"]=run_project(cover_only)
                    results["storage_and_cover"]=run_project(covered)
                st.session_state["tes_result"]=(signature,results)
            except (ValueError,RuntimeError,TypeError,KeyError) as exc: st.error(str(exc))
        result=st.session_state.get("tes_result")
        if result and result[0]==signature:
            results=result[1]
            rows=[]
            show_figure("evening_comparison",evening_comparison(results))
            for name,res in results.items():
                for stg in res["stages"]:
                    frame=pd.DataFrame(stg["series"])
                    frame["absolute_time_s"]=frame.time_s+stg["start_s"]
                    show_figure(f"tes_{name}_{stg['stage']}",temperatures(frame,time="absolute_time_s",hours=True))
                    if "pcm_liquid_fraction" in frame:
                        show_figure(f"pcm_{name}_{stg['stage']}",pcm_phase_plot(frame))
                    summ=stg["summary"]; sd=summ["storage_diagnostics"]
                    from .performance import water_delivery
                    delivery=water_delivery(frame.time_s,frame.water_C,load) if "water_C" in frame and len(frame)>1 else None
                    rows.append({"configuration":name,"stage":stg["name"],"duration_min":summ["duration_s"]/60,
                                 "water_final_C":summ["final_temperature_C"].get("water"),
                                 "mean_signed_water_power_W":None if delivery is None else delivery["mean_signed_power_W"],
                                 "water_gain_kJ":None if summ["water_sensible_gain_J"] is None else summ["water_sensible_gain_J"]/1000,
                                 "storage_net_change_kJ":None if sd is None else sd["net_energy_change_J"]/1000,
                                 "storage_return_to_absorber_kJ":None if sd is None else sd["gross_return_to_absorber_J"]/1000,
                                 "top_loss_kJ":summ["signed_top_loss_J"]/1000,
                                 "wall_loss_kJ":summ["signed_wall_loss_J"]/1000,
                                 "liquid_fraction":None if sd is None else sd.get("final_liquid_fraction"),
                                 "latent_change_kJ":None if sd is None or "latent_energy_change_J" not in sd else sd["latent_energy_change_J"]/1000,
                                 "threshold_reached":summ["boiling_reached"]})
            st.dataframe(rows,hide_index=True)
            st.caption("Compare actual simulated duration and threshold status. Storage return to absorber is not useful cooking energy; water gain measures water sensible heating.")
            st.download_button("Download storage results JSON",json.dumps(results,indent=2,allow_nan=False),"SolarCookLab-TES.json","application/json")
            st.download_button("Save storage project",dumps_project(results.get("storage_and_cover",results["with_storage"])["project"]),"SolarCookLab-TES-project.json","application/json")
            if load>0:
                from .design_opt_ui import render_optimizer
                render_optimizer(results["without_storage"]["project"],spec,cover,show_figure)
                if spec.is_pcm:
                    from .pcm_enhancement_ui import render_pcm_enhancement
                    render_pcm_enhancement(results.get("storage_and_cover",results["with_storage"])["project"],show_figure)
        if st.checkbox("Prepare storage CAD ZIP",key="tes_export"):
            st.download_button("Download storage CAD ZIP",export_zip(design,materials,spec,cover),"SolarCookLab-TES-CAD.zip","application/zip")
