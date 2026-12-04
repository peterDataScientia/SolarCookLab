"""PCM sensitivity controls within the storage workbench."""
import json
from .pcm_enhancement import search_pcm
from .storage import PRESETS
from .project import dumps_project,run_project

def _values(text):
    return [float(x.strip()) for x in text.split(",") if x.strip()]

def render_pcm_enhancement(project,show_figure):
    import streamlit as st
    import pandas as pd
    from .figures import pcm_enhancement_plot,evening_comparison,pcm_phase_plot
    from .storage import StorageSpec
    spec=StorageSpec(**project["storage"])
    with st.expander("PCM thermal enhancement"):
        st.caption("Hypothetical effective-property search. Does not represent a fabricated fin, additive or hybrid composite. Both phase conductivities scale together; density, cp and latent heat remain fixed.")
        factors=st.text_input("Conductivity multipliers","1, 3, 10",key="enhance_k")
        mids=st.text_input("Melting midpoints [°C]",f"{(spec.solidus_C+spec.liquidus_C)/2:g}",key="enhance_melt")
        depths=st.text_input("PCM thicknesses [mm]",f"{spec.thickness_mm:g}",key="enhance_depth")
        reference=st.selectbox("Equal-mass sensible reference",list(PRESETS),index=list(PRESETS).index("Iringa granite (UG)"),key="enhance_ref")
        limit=st.number_input("Maximum storage module mass [kg] (0 = unlimited)",0.,10000.,0.,key="enhance_mass")
        sig=json.dumps([project,factors,mids,depths,reference,limit],sort_keys=True)
        if st.button("Run PCM enhancement search",key="enhance_run"):
            st.session_state.pop("enhance_result",None)
            try:
                bar=st.progress(0.)
                result=search_pcm(project,_values(factors),_values(mids),_values(depths),reference_label=reference,
                                  max_storage_mass_kg=limit or None,progress=lambda j,n:bar.progress(j/n))
                st.session_state["enhance_result"]=(sig,result)
            except (ValueError,RuntimeError,TypeError,KeyError) as exc: st.error(str(exc))
        saved=st.session_state.get("enhance_result")
        if not saved or saved[0]!=sig: return
        result=saved[1]
        st.write(f"{result['evaluated']} / {result['grid_size']} PCM cases evaluated")
        if result["excluded"]: st.dataframe(result["excluded"],hide_index=True)
        if not result["ranking"]: return
        df=pd.DataFrame(result["ranking"])
        st.dataframe(df,hide_index=True)
        show_figure("pcm_enhancement",pcm_enhancement_plot(df))
        st.caption("Ranked by screened peak water temperature, not guaranteed cooking performance. Equal-mass reference has different thickness. Final temperature deltas shown only at matching simulated duration.")
        choice=st.selectbox("Inspect PCM scenario",list(df.id),key="enhance_choice")
        p=result["projects"][choice]
        if st.checkbox("Replay PCM and equal-mass reference",key="enhance_replay"):
            selected=next(x for x in result["ranking"] if x["id"]==choice)
            ref=min(result["references"],key=lambda x:abs(x["mass_kg"]-selected["storage_mass_kg"]))
            run=run_project(p)
            show_figure("pcm_enhancement_comparison",evening_comparison({"PCM scenario":run,"Equal-mass reference":run_project(ref["project"])}))
            for stage in run["stages"]:
                show_figure(f"pcm_enhancement_phase_{stage['stage']}",pcm_phase_plot(pd.DataFrame(stage["series"])))
        st.download_button("Download PCM sensitivity CSV",df.to_csv(index=False),"SolarCookLab-PCM-enhancement.csv","text/csv")
        st.download_button("Download PCM sensitivity JSON",json.dumps(result,indent=2,allow_nan=False),"SolarCookLab-PCM-enhancement.json","application/json")
        st.download_button("Save PCM scenario",dumps_project(p),"SolarCookLab-PCM-scenario.json","application/json")
