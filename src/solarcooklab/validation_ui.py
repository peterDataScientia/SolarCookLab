"""Independent validation and cooking-power workbench."""
import json
from .performance import compare_curves,cooking_power,read_csv,SAMPLE_FIELDS
from .reference_data import DATA,reference_case

def render_validation(show_figure):
    import streamlit as st
    import pandas as pd
    from .figures import validation_plot,cooking_power_plot
    st.subheader("Validation and cooking performance")
    with st.expander("Compare a prediction with measurements"):
        choice=st.selectbox("Measured reference",list(DATA)+["Upload measurements"],key="val_case")
        if choice in DATA:
            case=reference_case(choice);obs=case["rows"];source=case["source"]+"; Table "+str(case["table"])
            st.caption(case["limitations"])
            st.dataframe(obs,hide_index=True)
            st.download_button("Download literature observations",pd.DataFrame(obs).to_csv(index=False),f"Folaranmi-{choice}.csv","text/csv")
        else:
            m=st.file_uploader("Measured CSV: time_s,water_C",type="csv",key="val_measured")
            source=st.text_input("Measurement source and run ID",key="val_source")
            obs=None
            if m:
                try: obs=read_csv(m.getvalue(),("time_s","water_C"))
                except ValueError as exc: st.error(str(exc))
        pred=st.file_uploader("Predicted CSV: time_s,water_C (same time origin)",type="csv",key="val_pred")
        role=st.selectbox("Case role",["unclassified","calibration","held_out"],key="val_role")
        st.caption("Prediction must correspond to this exact experiment. No automatic conversion of literature irradiance to aperture watts. Crop or export the two named columns from the simulation. No extrapolation.")
        if pred is not None and obs and source.strip():
            try:
                p=read_csv(pred.getvalue(),("time_s","water_C"))
                result=compare_curves([x["time_s"] for x in obs],[x["water_C"] for x in obs],[x["time_s"] for x in p],[x["water_C"] for x in p],source=source,case_role=role)
                c=st.columns(3);c[0].metric("RMSE [°C]",f"{result['rmse_C']:.2f}");c[1].metric("MAE [°C]",f"{result['mae_C']:.2f}");c[2].metric("Bias [°C]",f"{result['bias_C']:.2f}")
                st.write(f"Matched {result['matched']} / {result['observations']} observations")
                show_figure("validation_temperature",validation_plot(pd.DataFrame(result["rows"])))
                st.download_button("Download validation report",json.dumps(result,indent=2,allow_nan=False),"SolarCookLab-validation.json","application/json")
            except (ValueError,TypeError,KeyError) as exc: st.error(str(exc))
    with st.expander("ASAE S580.1 cooking power screening"):
        st.caption("Upload sampled data (at most 600 s between samples). Use local solar time, beam-normal-plane insolation and water mass/actual intercept area. This is numerical screening, not certification.")
        st.code(",".join(SAMPLE_FIELDS))
        raw=st.file_uploader("Cooking power samples CSV",type="csv",key="power_samples")
        src=st.text_input("Sample provenance",key="power_source")
        kind=st.selectbox("Data type",["measured","simulated","synthetic"],key="power_kind")
        mass=st.number_input("Water mass [kg]",.001,1000.,2.,key="power_mass")
        area=st.number_input("Intercept area [m²]",.001,1000.,.36,key="power_area")
        boil=st.number_input("Local boiling temperature [°C]",50.,110.,100.,key="power_boil")
        plane=st.checkbox("Confirm beam-normal-plane insolation (not GHI or aperture W)",key="power_plane")
        if raw is not None and src.strip() and plane:
            try:
                report=cooking_power(read_csv(raw.getvalue(),SAMPLE_FIELDS),mass,area,boil,source=src,insolation_plane_confirmed=plane,data_kind=kind)
                st.write(f"{report['screened_count']} / {report['interval_count']} screened intervals across {report['screened_days']} days")
                for flag in report["flags"]: st.warning(flag)
                if report["fit"]:
                    st.metric("Screened fit P50 [W]",f"{report['fit']['power_at_50_W']:.2f}")
                    show_figure("standardized_power",cooking_power_plot(report))
                st.dataframe(report["intervals"],hide_index=True)
                st.download_button("Download cooking power report",json.dumps(report,indent=2,allow_nan=False),"SolarCookLab-cooking-power.json","application/json")
            except (ValueError,TypeError,KeyError) as exc: st.error(str(exc))
