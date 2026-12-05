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
    with st.expander("Folaranmi 2013 reconstruction benchmark"):
        st.caption("Approximate thermal reconstruction, one effective aperture multiplier calibrated on March 6 heating; March 7 and March 3 no-load checked without refitting. Not experimental validation or exact optical reconstruction.")
        if st.button("Run literature reconstruction",key="folaranmi_run"):
            try:
                from .folaranmi import calibrate_and_check
                st.session_state["folaranmi_result"]=calibrate_and_check()
            except (ValueError,RuntimeError,TypeError,KeyError) as exc: st.error(str(exc))
        result=st.session_state.get("folaranmi_result")
        if result:
            st.write("Fitted aperture multiplier:",result["factor"])
            st.write("Heating-window RMSE [°C]:",result["fit_rmse_C"])
            st.caption(result["limitations"])
            rows=[]
            from .figures import reconstruction_plot
            for key in ("uncalibrated_train","uncalibrated_test","calibrated_train","held_out_test","no_load_transfer"):
                case=result[key];report=case["report"]
                rows.append({"case":key,"day":case["day"],"noninitial_RMSE_C":report["noninitial_rmse_C"],"noninitial_MAE_C":report["noninitial_mae_C"],"matched":report["noninitial_matched"],"total":report["noninitial_total"],"gap_flags":report["gap_screening_flags"]})
                if key in ("calibrated_train","held_out_test","no_load_transfer"):
                    show_figure("reconstruction_"+key,reconstruction_plot(case))
            st.dataframe(rows,hide_index=True)
            st.download_button("Download reconstruction report",json.dumps(result,indent=2,allow_nan=False),"SolarCookLab-Folaranmi.json","application/json")
    with st.expander("Multi-condition discrepancy assessment"):
        st.caption("Exploratory fit to loaded and unloaded experiments. March 7 is a retrospective check, not blind validation.")
        if st.button("Run multi-condition assessment",key="multicondition_run"):
            st.session_state.pop("multicondition_result",None)
            try:
                from .model_assessment import assess
                st.session_state["multicondition_result"]=assess()
            except (ValueError,RuntimeError,TypeError,KeyError) as exc: st.error(str(exc))
        multi=st.session_state.get("multicondition_result")
        if multi:
            st.write(multi["parameters"])
            st.write("Scaled Jacobian singular values:",multi["scaled_jacobian_singular_values"])
            st.write("Active bounds:",multi["active_bounds"])
            st.caption(multi["limitations"])
            from .figures import reconstruction_plot
            rows=[]
            for key in ("loaded_fit","unloaded_fit","retrospective_test"):
                case=multi[key];rep=case["report"]
                rows.append({"case":key,"RMSE_C":rep["noninitial_rmse_C"],"MAE_C":rep["noninitial_mae_C"],"bias_C":rep["noninitial_bias_C"],"matched":rep["noninitial_matched"],"total":rep["noninitial_total"],"termination":case["summary"]["termination_reason"]})
                show_figure("multi_"+key,reconstruction_plot(case))
            st.dataframe(rows,hide_index=True)
            st.download_button("Download multi-condition report",json.dumps(multi,indent=2,allow_nan=False),"SolarCookLab-model-assessment.json","application/json")
    with st.expander("External experimental reference benchmarks"):
        st.caption("Published numerical observations; reference calculation checks, not forward thermal validation.")
        if st.checkbox("Show external benchmarks",key="external_reference_show"):
            from .external_reference import epa_audit,salt_audit
            from .figures import epa_reference_plot,salt_reference_plot
            epa=epa_audit();salt=salt_audit()
            st.caption(epa["source"])
            st.dataframe([{k:v for k,v in c.items() if k!="rows"}|{"type":name} for name,c in epa["cases"].items()],hide_index=True)
            show_figure("epa_reference",epa_reference_plot(epa))
            st.caption(salt["source"])
            st.dataframe([{k:v for k,v in c.items() if k not in ("charge","cook")}|{"test":name} for name,c in salt["cases"].items()],hide_index=True)
            st.warning(salt["limitations"])
            name=st.selectbox("Solar salt experiment",list(salt["cases"]),key="salt_reference_case")
            for phase in ("charge","cook"):
                show_figure("salt_"+name+"_"+phase,salt_reference_plot(salt["cases"][name],phase))
            st.download_button("Download external reference audit",json.dumps({"epa":epa,"salt":salt},indent=2,allow_nan=False),"SolarCookLab-external-reference.json","application/json")
    with st.expander("Finned Solar Salt receiver — charging simulation"):
        st.caption("Separate concentrated receiver, not the box cooker. Uncalibrated x-z finite-volume model; no cooking or fabrication validation.")
        from .finned_receiver import ReceiverInputs,experiment
        name=st.selectbox("Charging experiment",["potatoes","rice"],key="finned_exp")
        mm=st.selectbox("Target mesh size [mm]",[10.,5.,2.5],index=1,key="finned_mesh")
        optical=st.number_input("Effective optical fraction",0.,1.,.86*.9*.92,key="finned_opt")
        fins=st.checkbox("Include five aluminium fins",True,key="finned_on")
        thick=st.number_input("Fin thickness [mm]",1.,5.,3.,key="finned_thick",disabled=not fins)
        spacing=st.number_input("Fin centre spacing [mm]",14.,24.,20.,key="finned_spacing",disabled=not fins)
        gap=st.number_input("Absorber clearance [mm]",.5,10.,2.,key="finned_gap",disabled=not fins)
        sig=(name,mm,optical,fins,thick,spacing,gap)
        if st.button("Run finned receiver charging",key="finned_run"):
            st.session_state.pop("finned_result",None)
            try: st.session_state["finned_result"]=(sig,experiment(name,ReceiverInputs(mesh_mm=mm,optical_fraction=optical,fins=fins,fin_thickness_mm=thick,fin_spacing_mm=spacing,fin_gap_mm=gap)))
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        saved=st.session_state.get("finned_result")
        if saved and saved[0]==sig:
            case=saved[1]
            from .figures import finned_receiver_plot,finned_receiver_field
            st.write(case["summary"])
            st.dataframe([{"sensor":k,**v} for k,v in case["metrics"].items()],hide_index=True)
            show_figure("finned_receiver_curves",finned_receiver_plot(case))
            show_figure("finned_receiver_field",finned_receiver_field(case))
            st.download_button("Download finned receiver report",json.dumps(case,indent=2,allow_nan=False),"SolarCookLab-finned-receiver.json","application/json")
    with st.expander("Finned receiver inverse assessment"):
        st.caption("Fit potatoes only; unchanged parameters transferred to rice. Exploratory retrospective assessment, not validation.")
        if st.button("Run bounded receiver calibration",key="receiver_fit_run"):
            st.session_state.pop("receiver_fit",None)
            try:
                from .receiver_assessment import assess
                with st.spinner("Solving bounded inverse problem"):
                    st.session_state["receiver_fit"]=assess(include_resolution=False)
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        fit=st.session_state.get("receiver_fit")
        if fit:
            st.write(fit["parameters"])
            st.write("Active bounds:",fit["active_bounds"])
            st.write("Optimizer:",fit["optimizer_message"])
            st.caption(fit["limitations"])
            from .figures import finned_receiver_plot
            rows=[]
            for name,c in fit["cases"].items():
                rows.extend({"case":name,"sensor":k,**v} for k,v in c["metrics"].items())
                show_figure("receiver_fit_"+name,finned_receiver_plot(c))
            st.dataframe(rows,hide_index=True)
            st.download_button("Download receiver assessment",json.dumps(fit,indent=2,allow_nan=False),"SolarCookLab-receiver-assessment.json","application/json")
    with st.expander("Receiver liquid-transfer and optical sensitivity"):
        st.caption("Frozen v0.8.1 parameters; hypothetical melt-gated transport and optical scenarios, not CFD or measured tracking.")
        scenario_exp=st.selectbox("Sensitivity experiment",["potatoes","rice"],key="receiver_sens_exp")
        if st.button("Run receiver mechanism sensitivity",key="receiver_sens_run"):
            st.session_state.pop("receiver_sens",None)
            try:
                from .receiver_sensitivity import sensitivity
                with st.spinner("Running fixed-parameter scenarios"):
                    st.session_state["receiver_sens"]=(scenario_exp,sensitivity(names=(scenario_exp,)))
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        ss=st.session_state.get("receiver_sens")
        if ss and ss[0]==scenario_exp:
            report=ss[1]
            from .figures import receiver_sensitivity_plot
            st.caption(report["limitations"])
            st.dataframe(report["rows"],hide_index=True)
            show_figure("receiver_sensitivity_"+scenario_exp,receiver_sensitivity_plot(report,scenario_exp))
            st.download_button("Download mechanism sensitivity",json.dumps(report,indent=2,allow_nan=False),"SolarCookLab-receiver-sensitivity.json","application/json")
    with st.expander("Prescribed absorber thermal diagnostic"):
        st.caption("Measured absorber temperature drives the internal domain; only PCM temperatures are predicted. Optical performance is not assessed.")
        diag_exp=st.selectbox("Diagnostic experiment",["potatoes","rice"],key="receiver_diag_exp")
        if st.button("Run internal thermal diagnostic",key="receiver_diag_run"):
            st.session_state.pop("receiver_diag",None)
            try:
                from .receiver_diagnostic import diagnostic
                with st.spinner("Running prescribed-boundary scenarios"):
                    st.session_state["receiver_diag"]=(diag_exp,diagnostic(names=(diag_exp,)))
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        dd=st.session_state.get("receiver_diag")
        if dd and dd[0]==diag_exp:
            report=dd[1]
            from .figures import receiver_diagnostic_plot
            st.caption(report["limitations"])
            st.dataframe(report["rows"],hide_index=True)
            for field in ("lower_pcm_C","upper_pcm_C"):
                show_figure("receiver_diagnostic_"+diag_exp+"_"+field,receiver_diagnostic_plot(report,diag_exp,field))
            st.download_button("Download thermal diagnostic",json.dumps(report,indent=2,allow_nan=False),"SolarCookLab-receiver-diagnostic.json","application/json")
    with st.expander("Internal parameter identifiability"):
        st.caption("Conditional local sensitivity; no new fit. Separate fin contact, absorber contact, conductivity and assumed probe x.")
        if st.button("Run joint identifiability assessment",key="receiver_ident_run"):
            st.session_state.pop("receiver_ident",None)
            try:
                from .receiver_identifiability import characterize
                with st.spinner("Computing two finite-difference sensitivity scales"):
                    st.session_state["receiver_ident"]=characterize()
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        report=st.session_state.get("receiver_ident")
        if report:
            from .figures import receiver_identifiability_plot
            st.caption(report["limitations"])
            st.write(report["joint"])
            st.dataframe(report["rows"],hide_index=True)
            show_figure("receiver_identifiability",receiver_identifiability_plot(report))
            st.download_button("Download identifiability report",json.dumps(report,indent=2,allow_nan=False),"SolarCookLab-receiver-identifiability.json","application/json")
    with st.expander("Receiver phase residual and resolution audit"):
        st.caption("Frozen parameters, measured absorber boundary; contact scenarios and independent mesh/max-step axes.")
        audit_exp=st.selectbox("Audit experiment",["potatoes","rice"],key="receiver_audit_exp")
        if st.button("Run phase and resolution audit",key="receiver_audit_run"):
            st.session_state.pop("receiver_audit",None)
            try:
                from .receiver_resolution import audit
                with st.spinner("Evaluating contact and numerical resolution scenarios"):
                    st.session_state["receiver_audit"]=(audit_exp,audit(names=(audit_exp,)))
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        audit_result=st.session_state.get("receiver_audit")
        if audit_result and audit_result[0]==audit_exp:
            report=audit_result[1]
            from .figures import receiver_phase_residual_plot
            st.caption(report["limitations"])
            for key in ("phase_rows","resolution_rows","contact_rows","contact_interactions"):
                st.write(key.replace("_"," ").title())
                st.dataframe(report[key],hide_index=True)
            show_figure("receiver_audit_"+audit_exp,receiver_phase_residual_plot(report,audit_exp))
            st.download_button("Download receiver audit",json.dumps(report,indent=2,allow_nan=False),"SolarCookLab-receiver-audit.json","application/json")
    with st.expander("Receiver spatial heat pathway audit"):
        st.caption("Passive signed heat-flow ledger; no changes to the thermal equations or fitted parameters.")
        path_exp=st.selectbox("Pathway experiment",["potatoes","rice"],key="receiver_path_exp")
        if st.button("Run heat pathway audit",key="receiver_path_run"):
            st.session_state.pop("receiver_path",None)
            try:
                from .receiver_pathways import audit
                with st.spinner("Accounting for inter-region heat transfer"):
                    st.session_state["receiver_path"]=(path_exp,audit(names=(path_exp,)))
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        path_result=st.session_state.get("receiver_path")
        if path_result and path_result[0]==path_exp:
            report=path_result[1]
            from .figures import receiver_pathway_plot
            st.caption(report["limitations"])
            for key in ("rows","path_rows","group_rows"):
                st.write(key.replace("_"," ").title())
                st.dataframe(report[key],hide_index=True)
            show_figure("receiver_path_"+path_exp,receiver_pathway_plot(report,path_exp))
            st.download_button("Download pathway audit",json.dumps(report,indent=2,allow_nan=False),"SolarCookLab-receiver-pathways.json","application/json")
    with st.expander("Receiver fin geometry sensitivity"):
        st.caption("One-factor geometry variations crossed with two unchanged contact assumptions. Fixed PCM mass; not a design validation.")
        geom_exp=st.selectbox("Geometry experiment",["potatoes","rice"],key="receiver_geom_exp")
        if st.button("Run fin geometry audit",key="receiver_geom_run"):
            st.session_state.pop("receiver_geom",None)
            try:
                from .receiver_geometry import audit
                with st.spinner("Evaluating geometry and contact interactions"):
                    st.session_state["receiver_geom"]=(geom_exp,audit(names=(geom_exp,)))
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        geom_result=st.session_state.get("receiver_geom")
        if geom_result and geom_result[0]==geom_exp:
            report=geom_result[1]
            from .figures import receiver_geometry_plot
            st.caption(report["limitations"])
            for key in ("rows","interactions","refinement"):
                st.write(key.replace("_"," ").title())
                st.dataframe(report[key],hide_index=True)
            show_figure("receiver_geometry_"+geom_exp,receiver_geometry_plot(report,geom_exp))
            st.download_button("Download geometry audit",json.dumps(report,indent=2,allow_nan=False),"SolarCookLab-receiver-geometry.json","application/json")
    with st.expander("Receiver robust multi-objective design screen"):
        st.caption("15 discrete geometries; both absorber profiles and two contact assumptions. No fitting or scalar design weights.")
        if st.button("Run robust Pareto screen",key="receiver_design_run"):
            st.session_state.pop("receiver_design",None)
            try:
                from .receiver_design import screen
                old=st.session_state.get("receiver_geom")
                with st.spinner("Screening candidate geometries across four conditions"):
                    st.session_state["receiver_design"]=screen(previous=old[1]["cases"] if old else None)
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        report=st.session_state.get("receiver_design")
        if report:
            from .figures import receiver_design_plot
            st.caption(report["limitations"])
            st.dataframe([r for r in report["candidate_rows"] if r["pareto"]],hide_index=True)
            show_figure("receiver_design_pareto",receiver_design_plot(report))
            st.download_button("Download design screen",json.dumps(report,indent=2,allow_nan=False),"SolarCookLab-receiver-design.json","application/json")
    with st.expander("Receiver shortlisted designs – forward solar verification"):
        st.caption("Compare baseline and designs A/B/C on 5 and 2.5 mm meshes. Forward absorber is predicted; no refitting.")
        forward_exp=st.selectbox("Reference profile",["potatoes","rice"],key="receiver_forward_exp")
        if st.button("Run shortlist forward audit",key="receiver_forward_run"):
            st.session_state.pop("receiver_forward",None)
            try:
                from .receiver_forward import audit
                with st.spinner("Evaluating shortlisted geometries under both boundary modes"):
                    st.session_state["receiver_forward"]=(forward_exp,audit(names=(forward_exp,)))
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        forward_result=st.session_state.get("receiver_forward")
        if forward_result and forward_result[0]==forward_exp:
            report=forward_result[1]
            from .figures import receiver_forward_plot
            st.caption(report["limitations"])
            st.dataframe(report["summary_rows"],hide_index=True)
            st.dataframe(report["mesh_rows"],hide_index=True)
            show_figure("receiver_forward_storage",receiver_forward_plot(report))
            st.download_button("Download forward verification",json.dumps(report,indent=2,allow_nan=False),"SolarCookLab-receiver-forward.json","application/json")
    with st.expander("Receiver thermal discharge and cooking diagnostic"):
        st.caption("Separate load enthalpy, zero solar, rice batch replacement and an incomplete potato-addition protocol. No prediction of doneness.")
        cook_exp=st.selectbox("Cooking experiment",["potatoes","rice"],key="receiver_discharge_exp")
        if st.button("Run cooking diagnostic",key="receiver_discharge_run"):
            st.session_state.pop("receiver_discharge",None)
            try:
                from .receiver_discharge import audit
                with st.spinner("Simulating probe-initialized and charge-restart discharge"):
                    st.session_state["receiver_discharge"]=(cook_exp,audit(names=(cook_exp,)))
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        cook_result=st.session_state.get("receiver_discharge")
        if cook_result and cook_result[0]==cook_exp:
            report=cook_result[1]
            from .figures import receiver_discharge_plot
            st.caption(report["limitations"])
            st.dataframe(report["summary_rows"],hide_index=True)
            st.dataframe(report["paired_rows"],hide_index=True)
            show_figure("receiver_discharge_"+cook_exp,receiver_discharge_plot(report,cook_exp))
            st.download_button("Download discharge diagnostic",json.dumps(report,indent=2,allow_nan=False),"SolarCookLab-receiver-discharge.json","application/json")
    with st.expander("Receiver discharge sensitivity and phase residual assessment"):
        st.caption("Frozen charging model; one-factor discharge scenarios, two initializations, common observed time points. No fitting.")
        assessment_exp=st.selectbox("Assessment experiment",["potatoes","rice"],key="discharge_assessment_exp")
        assessment_mode=st.selectbox("Plot initialization",["probe_initialized","charge_restart"],key="discharge_assessment_mode")
        if st.button("Run discharge sensitivity assessment",key="discharge_assessment_run"):
            st.session_state.pop("discharge_assessment",None)
            try:
                from .receiver_discharge_assessment import audit
                with st.spinner("Evaluating discharge heat-transfer scenarios and mesh checks"):
                    st.session_state["discharge_assessment"]=(assessment_exp,audit(names=(assessment_exp,)))
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        result=st.session_state.get("discharge_assessment")
        if result and result[0]==assessment_exp:
            report=result[1]
            from .figures import receiver_discharge_assessment_plot
            st.caption(report["limitations"])
            for key in ("summary_rows","phase_rows","sensitivity_rows","initialization_rows","mesh_rows"):
                st.write(key.replace("_"," ").title())
                st.dataframe(report[key],hide_index=True)
            show_figure("discharge_assessment_"+assessment_exp+assessment_mode,receiver_discharge_assessment_plot(report,assessment_exp,assessment_mode))
            st.download_button("Download discharge assessment",json.dumps(report,indent=2,allow_nan=False),"SolarCookLab-discharge-assessment.json","application/json")
    with st.expander("Discharge parameter identifiability and cross-experiment assessment"):
        st.caption("Finite-grid conditional calibration, local sensitivity SVD, and retrospective cross-experiment transfer. Defaults remain unchanged.")
        if st.button("Run discharge parameter assessment",key="discharge_id_run"):
            st.session_state.pop("discharge_id",None)
            try:
                from .receiver_discharge_identifiability import characterize
                with st.spinner("Evaluating candidate parameters, sensitivity and no-refit transfer"):
                    st.session_state["discharge_id"]=characterize()
            except (ValueError,RuntimeError) as exc: st.error(str(exc))
        report=st.session_state.get("discharge_id")
        if report:
            from .figures import discharge_calibration_plot,discharge_identifiability_plot
            st.caption(report["limitations"])
            st.json(report["selections"])
            st.json(report["identifiability"])
            st.dataframe(report["grid_rows"],hide_index=True)
            st.dataframe(report["transfer_rows"],hide_index=True)
            show_figure("discharge_calibration",discharge_calibration_plot(report))
            show_figure("discharge_identifiability",discharge_identifiability_plot(report))
            st.download_button("Download discharge parameter assessment",json.dumps(report,indent=2,allow_nan=False),"SolarCookLab-discharge-identifiability.json","application/json")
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
