"""Sensible storage workbench, using the existing solver and project format."""
from dataclasses import asdict,replace
import json
from .storage import PRESETS,StorageSpec,preset
from .project import run_project,dumps_project
from .thermal import ThermalInputs,solar_profile
from .studio import mesh_data,make_figure,export_zip,CAD_EXPORT_CONFIG

def render_storage(design,materials,site,inputs,show_figure):
    import streamlit as st
    import pandas as pd
    from .figures import temperatures
    st.subheader("Thermal energy storage")
    st.caption("Sensible solid slab beneath absorber • charge and discharge • finite-volume temperature gradient")
    with st.expander("Configure storage and evening use"):
        label=st.selectbox("Storage material",list(PRESETS)+["Custom"],key="tes_material")
        if label=="Custom":
            name=st.text_input("Material name","Local material",key="tes_name")
            rho=st.number_input("Density [kg/m³]",1.,25000.,1800.,key="tes_rho")
            cp=st.number_input("Specific heat [J/kg K]",1.,10000.,850.,key="tes_cp")
            k=st.number_input("Conductivity [W/m K]",.001,500.,.8,key="tes_k")
            source=st.text_input("Source / measurement reference",key="tes_source")
            basis=st.text_input("Property basis / temperature range",key="tes_basis")
        thickness=st.number_input("Storage thickness [mm]",1.,float(min(500,design.height-design.absorber-.1)),20. if design.height-design.absorber>20.1 else 1.,1.,key="tes_thickness")
        cells=st.number_input("Through-thickness cells",1,20,4,key="tes_cells")
        contact=st.number_input("Contact resistance [m² K/W] (each interface)",0.,1.,.005,.001,format="%.4f",key="tes_contact")
        charge=st.number_input("Daytime charge [h]",.25,12.,4.,.25,key="tes_charge")
        discharge=st.number_input("Evening discharge [h]",.25,12.,3.,.25,key="tes_discharge")
        evening=st.number_input("Evening ambient [°C]",-20.,60.,20.,key="tes_ambient")
        load=st.number_input("Evening water load [kg]",0.,10.,1.,.25,key="tes_water")
        water_init=st.number_input("New pot/water temperature [°C]",0.,90.,25.,key="tes_initial")
        st.caption("Charge with empty cooker. Evening stage forces zero aperture power, retaining all solid temperatures. No lid yet. Pot/water are added only at evening stage; boiling ends that stage.")
        spec=None
        try:
            kw=dict(cells=cells,upper_contact_m2K_W=contact,lower_contact_m2K_W=contact)
            spec=StorageSpec(name,rho,cp,k,thickness,source,basis,**kw) if label=="Custom" else preset(label,thickness,**kw)
            spec.validate_design(design)
        except ValueError as exc:
            st.warning(str(exc))
        if spec is None: return
        st.write(spec.record(design))
        if st.checkbox("Show storage CAD",key="tes_cad"):
            m=mesh_data(design,spec)
            st.plotly_chart(make_figure(m,list(m),.15),theme=None,config=CAD_EXPORT_CONFIG,use_container_width=True)
        signature=(design,tuple(materials.items()),spec,tuple(site.items()),inputs,charge,discharge,evening,load,water_init)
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
                st.session_state["tes_result"]=(signature,results)
            except (ValueError,RuntimeError,TypeError,KeyError) as exc: st.error(str(exc))
        result=st.session_state.get("tes_result")
        if result and result[0]==signature:
            results=result[1]
            rows=[]
            for name,res in results.items():
                for stg in res["stages"]:
                    frame=pd.DataFrame(stg["series"])
                    frame["absolute_time_s"]=frame.time_s+stg["start_s"]
                    show_figure(f"tes_{name}_{stg['stage']}",temperatures(frame,time="absolute_time_s",hours=True))
                    summ=stg["summary"]; sd=summ["storage_diagnostics"]
                    rows.append({"configuration":name,"stage":stg["name"],"duration_min":summ["duration_s"]/60,
                                 "water_final_C":summ["final_temperature_C"].get("water"),
                                 "water_gain_kJ":None if summ["water_sensible_gain_J"] is None else summ["water_sensible_gain_J"]/1000,
                                 "storage_net_change_kJ":None if sd is None else sd["net_energy_change_J"]/1000,
                                 "storage_return_to_absorber_kJ":None if sd is None else sd["gross_return_to_absorber_J"]/1000,
                                 "threshold_reached":summ["boiling_reached"]})
            st.dataframe(rows,hide_index=True)
            st.caption("Compare actual simulated duration and threshold status. Storage return to absorber is not useful cooking energy; water gain measures water sensible heating.")
            st.download_button("Download storage results JSON",json.dumps(results,indent=2,allow_nan=False),"SolarCookLab-TES.json","application/json")
            st.download_button("Save storage project",dumps_project(results["with_storage"]["project"]),"SolarCookLab-TES-project.json","application/json")
        if st.checkbox("Prepare storage CAD ZIP",key="tes_export"):
            st.download_button("Download storage CAD ZIP",export_zip(design,materials,spec),"SolarCookLab-TES-CAD.zip","application/zip")
