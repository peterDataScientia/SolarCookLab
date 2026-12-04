"""Separate portable-project workbench."""
import json
from .project import template,load_project,dumps_project,run_project,profile_from_csv

def render_project_workbench(show_figure):
    from .figures import temperatures
    import streamlit as st
    import pandas as pd
    st.subheader("Scientific project workspace")
    st.caption("Portable projects • custom materials • boundary profiles • sequential stages")
    with st.expander("Open or create project"):
        uploaded=st.file_uploader("Import project JSON",type=["json"],key="project_upload")
        if st.button("Load project file",key="project_load"):
            try:
                if uploaded is None: raise ValueError("Choose a JSON file")
                st.session_state["project_editor"]=dumps_project(load_project(uploaded.getvalue()))
            except (ValueError,TypeError,KeyError) as exc: st.error(str(exc))
        if st.button("Load day–night example",key="project_example"):
            st.session_state["project_editor"]=dumps_project(template())
        if "project_editor" not in st.session_state:
            st.session_state["project_editor"]=dumps_project(template())
        weather=st.file_uploader("Optional boundary CSV (aperture W, ambient, wind)",type=["csv"],key="project_weather")
        stage_num=st.number_input("Replace profile of stage number",1,24,1,key="project_stage_number")
        source=st.text_input("CSV provenance (required to import)",key="project_weather_source")
        if st.button("Import boundary CSV into project",key="project_weather_import"):
            try:
                if weather is None or not source.strip(): raise ValueError("Choose CSV and describe source")
                data=load_project(st.session_state["project_editor"])
                stage=data["stages"][stage_num-1]
                stage["profile"]=profile_from_csv(weather.getvalue()); stage["profile_source"]=source
                st.session_state["project_editor"]=dumps_project(data)
            except (ValueError,IndexError,TypeError,KeyError) as exc: st.error(str(exc))
        raw=st.text_area("Project JSON (editable)",key="project_editor",height=280)
        st.caption("Custom materials: replace component label with a record containing label, description and SI properties; each property requires value, source and basis. Stages use aperture incident W, not GHI. Independent of the CAD controls above.")
        valid=None
        try:
            valid=load_project(raw)
        except (ValueError,TypeError,KeyError) as exc:
            st.warning(f"Project not yet valid: {exc}")
        if valid is not None:
            if st.button("Run project schedule",key="run_project_schedule"):
                st.session_state.pop("project_result",None)
                try:
                    with st.spinner("Solving sequential stages"):
                        result=run_project(valid)
                    st.session_state["project_result"]=(raw,result)
                except (ValueError,RuntimeError,TypeError,KeyError) as exc: st.error(str(exc))
            result=st.session_state.get("project_result")
            if result and result[0]==raw:
                result=result[1]
                st.write("Termination:",result["termination"])
                for stage in result["stages"]:
                    st.write(stage["name"])
                    df=pd.DataFrame(stage["series"])
                    df["hours"]=(df.time_s+stage["start_s"])/3600
                    df["absolute_time_s"]=df.time_s+stage["start_s"]
                    show_figure(f"project_stage_{stage['stage']:02d}",temperatures(df,time="absolute_time_s",hours=True))
                    st.write(stage["summary"]["final_temperature_C"])
                st.download_button("Download project results JSON",json.dumps(result,indent=2,allow_nan=False),"SolarCookLab-project-results.json","application/json")
            if st.checkbox("Enable project JSON download",key="project_save"):
                st.download_button("Save project JSON",dumps_project(valid),"SolarCookLab-project.json","application/json")
