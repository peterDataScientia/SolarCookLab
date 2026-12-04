"""Integrated optimization controls, using the current TES comparison schedule."""
from dataclasses import replace
import json
from .storage import PRESETS,preset as storage_preset
from .cover import preset as cover_preset
from .materials import MATERIAL_CHOICES
from .design_opt import optimize_project,MAX_CANDIDATES
from .project import run_project,dumps_project
from .geometry import BoxDesign
from .studio import export_zip
from .storage import StorageSpec
from .cover import CoverSpec

def _numbers(raw,lo,hi):
    values=sorted(set(float(x.strip()) for x in raw.split(",") if x.strip()))
    if not values or any(not lo<=x<=hi for x in values): raise ValueError(f"Enter values within {lo}–{hi}")
    return values

def render_optimizer(base,storage,cover,show_figure):
    import streamlit as st
    import pandas as pd
    from .figures import pareto_plot,temperatures
    st.markdown("**Integrated thermal design optimization**")
    st.caption("Fixed incident aperture power • factorial grid • same charge/discharge schedule • no global optimum claim")
    with st.expander("Search storage, wall and cover together"):
        sl=st.multiselect("Storage materials",list(PRESETS)+(["Current custom storage"] if storage.label not in PRESETS else []),default=[storage.label if storage.label in PRESETS else "Current custom storage"],key="joint_storage_material")
        cl=st.multiselect("Cover materials",list(MATERIAL_CHOICES["insulation"])+(["Current custom cover"] if cover and cover.label not in MATERIAL_CHOICES["insulation"] else []),default=[cover.label if cover and cover.label in MATERIAL_CHOICES["insulation"] else "Mineral wool"],key="joint_cover_material")
        wl=st.multiselect("Wall materials",list(MATERIAL_CHOICES["insulation"]),default=[base["materials"]["insulation"]],key="joint_wall_material")
        stxt=st.text_input("Storage thicknesses [mm], comma separated","10, 20, 40",key="joint_storage_mm")
        ctxt=st.text_input("Cover thicknesses [mm], comma separated","25, 50",key="joint_cover_mm")
        wtxt=st.text_input("Wall thicknesses [mm], comma separated","50, 100",key="joint_wall_mm")
        no_storage=st.checkbox("Include no-storage candidates",True,key="joint_no_storage")
        no_cover=st.checkbox("Include no-cover candidates",True,key="joint_no_cover")
        maxmass=st.number_input("Maximum modeled dry mass [kg]",1.,10000.,50.,key="joint_mass")
        cover_temp=st.number_input("Cover installation temperature [°C]",-50.,150.,20.,key="joint_cover_temp")
        use_prices=st.checkbox("Use my raw-material prices and budget",key="joint_prices_on")
        price_text="";budget=None;currency=""
        if use_prices:
            currency=st.text_input("Currency or cost unit","TZS",key="joint_currency")
            price_text=st.text_area("Prices per kg (JSON, role:material)",'{"wall:Mineral wool": 0, "storage:Dodoma soapstone (CS)": 0, "cover:Mineral wool": 0}',key="joint_prices")
            st.caption("Replace zeros with your quoted prices; no prices are provided by SolarCookLab. Include every selected role/material. Raw wall, storage and cover only; excludes labour, casing, hardware, other materials and transport.")
            budget=st.number_input("Maximum raw-material budget (0 = no limit)",0.,1e12,0.,key="joint_budget") or None
        signature=json.dumps([base,storage.__dict__,None if cover is None else cover.__dict__,sl,cl,wl,stxt,ctxt,wtxt,no_storage,no_cover,maxmass,cover_temp,use_prices,price_text,budget,currency],sort_keys=True)
        if st.button("Run integrated optimization",key="joint_run"):
            st.session_state.pop("joint_result",None)
            try:
                sd=_numbers(stxt,1,500);cd=_numbers(ctxt,1,500);wd=_numbers(wtxt,5,200)
                ss=[None] if no_storage else []
                cc=[None] if no_cover else []
                for label in sl:
                    for thickness in sd:
                        ss.append(replace(storage,thickness_mm=thickness) if label in (storage.label,"Current custom storage") else storage_preset(label,thickness,cells=storage.cells,upper_contact_m2K_W=storage.upper_contact_m2K_W,lower_contact_m2K_W=storage.lower_contact_m2K_W))
                for label in cl:
                    for thickness in cd:
                        kw={} if cover is None else dict(emissivity=cover.emissivity,contact_m2K_W=cover.contact_m2K_W,bypass_W_K=cover.bypass_W_K)
                        cc.append(replace(cover,thickness_mm=thickness) if cover and label in (cover.label,"Current custom cover") else cover_preset(label,thickness,**kw))
                prices=json.loads(price_text) if use_prices else None
                bar=st.progress(0.)
                result=optimize_project(base,ss,cc,wd,wl,max_mass_kg=maxmass,prices=prices,max_cost=budget,cover_initial_C=cover_temp,progress=lambda j,n:bar.progress(j/n))
                result["currency"]=currency if use_prices else None
                st.session_state["joint_result"]=(signature,result)
            except (ValueError,TypeError,KeyError,RuntimeError) as exc: st.error(str(exc))
        saved=st.session_state.get("joint_result")
        if not saved or saved[0]!=signature: return
        result=saved[1]
        st.write(f"{result['evaluated']} evaluated / {result['grid_size']} requested; {len(result['excluded'])} excluded")
        if result["excluded"]: st.dataframe(result["excluded"],hide_index=True)
        if not result["ranking"]:
            st.warning("No feasible evaluated design. Review constraints and exclusions.");return
        df=pd.DataFrame(result["ranking"])
        st.dataframe(df,hide_index=True)
        show_figure("integrated_pareto",pareto_plot(df))
        if result["best_thermal_id"] is None:
            st.warning("No candidate passed gap screening. Results are exploratory only.")
        else:
            st.write("Best screened peak temperature:",result["best_thermal_id"])
        st.caption("Pareto uses sampled peak water temperature, total modeled dry mass and optional raw-material cost. Threshold stops are not extrapolated; check duration and final temperature. Gap-screening flags exclude candidates from the Pareto set.")
        choice=st.selectbox("Inspect candidate",list(df.id),key="joint_candidate")
        project=result["projects"][choice]
        if st.checkbox("Replay selected candidate",key="joint_replay"):
            run=run_project(project)
            for stage in run["stages"]:
                frame=pd.DataFrame(stage["series"])
                frame["absolute_time_s"]=frame.time_s+stage["start_s"]
                show_figure(f"optimized_{choice}_{stage['stage']}",temperatures(frame,time="absolute_time_s",hours=True))
        st.download_button("Download optimization CSV",df.to_csv(index=False),"SolarCookLab-integrated-ranking.csv","text/csv")
        st.download_button("Download optimization JSON",json.dumps(result,indent=2,allow_nan=False),"SolarCookLab-integrated-optimization.json","application/json")
        st.download_button("Save candidate project",dumps_project(project),"SolarCookLab-optimized-project.json","application/json")
        if st.checkbox("Prepare candidate CAD ZIP",key="joint_cad"):
            d=BoxDesign(**project["design"])
            ss=StorageSpec(**project["storage"]) if project.get("storage") else None
            cc=CoverSpec(**project["cover"]) if project.get("cover") else None
            st.download_button("Download candidate CAD ZIP",export_zip(d,project["materials"],ss,cc),"SolarCookLab-optimized-CAD.zip","application/zip")
