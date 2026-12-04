"""SolarCookLab browser-based CAD studio."""
from pathlib import Path
import sys

# Streamlit updates the checkout without necessarily reinstalling the wheel.
# Use the checked-out source, not a potentially stale site-packages copy.
_SOURCE_ROOT = Path(__file__).resolve().parent / "src"
if (_SOURCE_ROOT / "solarcooklab" / "__init__.py").is_file():
    sys.path.insert(0, str(_SOURCE_ROOT))

import streamlit as st
from solarcooklab import __version__
from solarcooklab.geometry import BoxDesign
from solarcooklab.studio import MATERIAL_CHOICES, mesh_data, make_figure, export_zip
from solarcooklab.materials import selected_records, DATABASE_VERSION, MATERIALS
from solarcooklab.radiation import site_conditions, optical_power
from datetime import datetime, date, time, timezone, timedelta
import json

st.set_page_config(page_title="SolarCookLab | Design Studio", page_icon="☀️", layout="wide")


@st.cache_data(max_entries=12, show_spinner=False)
def cached_mesh(design):
    return mesh_data(design)


@st.cache_data(max_entries=8, show_spinner=False)
def cached_export(design, materials):
    return export_zip(design, materials)


st.title("SolarCookLab")
st.caption(f"DESIGN STUDIO  /  Parametric solar thermal CAD  /  v{__version__}")
st.info("Geometry, optics and preliminary lumped thermal simulation. Experimental validation is not available yet.")
with st.sidebar:
    st.header("Geometry")
    st.caption("Clear cavity dimensions • millimetres")
    length = st.number_input("Length (mm)", 150, 2000, 500, 25, key="cavity_length_mm")
    width = st.number_input("Width (mm)", 150, 2000, 500, 25)
    height = st.number_input("Height (mm)", 80, 1000, 250, 10)
    insulation = st.number_input("Insulation (mm)", 5, 200, 50, 5)
    glazing = st.radio("Glazing configuration", ["Single glazing", "Double glazing"], key="glazing_configuration")
    layers = 2 if glazing == "Double glazing" else 1
    glass = st.number_input("Glass thickness per pane (mm)", 1.0, 20.0, 4.0, 0.5)
    gap = st.number_input("Air gap between panes (mm)", 3.0, 60.0, 12.0, 1.0, key="glazing_gap") if layers == 2 else 12.0
    st.caption("Both panes use the selected glass material. Spacer and seals are not included in CAD.")
    absorber = st.number_input("Absorber (mm)", 0.5, 10.0, 2.0, 0.5)
    reflector_thickness = st.number_input("Reflector thickness (mm)", 0.5, 10.0, 2.0, 0.5)
    angle = st.slider("Reflector angle (degrees above horizontal)", 5, 90, 60)
    st.header("Materials")
    materials = {name: st.selectbox(name.title(), choices)
                 for name, choices in MATERIAL_CHOICES.items()}
    st.caption("Reference properties, not validated product specifications.")

design = BoxDesign(length=length, width=width, height=height,
                   insulation=insulation, glass=glass, absorber=absorber,
                   reflector_thickness=reflector_thickness, reflector_angle=angle, glazing_layers=layers, glazing_gap_mm=gap)
a,b,c = st.columns(3)
a.metric("Aperture area", f"{design.aperture_area_m2:.3f} m²")
b.metric("Nominal cavity volume", f"{design.cavity_volume_m3*1000:.1f} L")
c.metric("Outer box dimensions", " × ".join(f"{v:g}" for v in design.outer_dimensions_mm)+" mm")
view, options = st.columns([3,1])
with options:
    st.subheader("Display")
    visible = [name for name in MATERIAL_CHOICES
               if st.checkbox(name.title(), value=True, key=f"show_{name}")]
    opacity = st.slider("Glass opacity", 0.05, 1.0, 0.25, 0.05)
    st.caption("Drag to orbit; scroll to zoom. Hide components to inspect the cavity.")
with view:
    with st.spinner("Building CAD geometry"):
        meshes = cached_mesh(design)
    st.plotly_chart(make_figure(meshes, visible, opacity), use_container_width=True)
st.subheader("Thermophysical materials")
st.caption(f"Reference database v{DATABASE_VERSION} • SI units • not a validated thermal model")
selected = selected_records(materials)
rows = []
for component, record in selected.items():
    for prop, datum in record["properties"].items():
        if datum is not None:
            rows.append({"Component": component.title(), "Material": record["label"],
                         "Property": prop.replace("_", " "), "Value": datum["value"],
                         "Unit": datum["unit"], "Status": datum["status"]})
        else:
            rows.append({"Component": component.title(), "Material": record["label"],
                         "Property": prop.replace("_", " "), "Value": None,
                         "Unit": "", "Status": "Not supplied"})
st.dataframe(rows, hide_index=True, use_container_width=True)
if materials["glass"] == "Soda-lime glass" and glass != 4:
    st.warning("Soda-lime optical data refer to 4 mm glass. Your selected thickness differs.")
with st.expander("Property provenance and limitations"):
    for component, record in selected.items():
        st.markdown(f"**{component.title()} — {record['label']}**")
        st.write(record["description"])
        for prop, datum in record["properties"].items():
            if datum is not None:
                st.markdown(f"- {prop.replace('_',' ')}: {datum['basis']} ([source]({datum['source_url']}))")
st.caption("Missing values are not zero. Solar reflectance is not mirror interception efficiency. Material suitability, thermal shock and fire safety are not certified.")
st.subheader("Solar radiation")
st.caption(f"{layers} glazing pane(s); optical transmission uses sequential identical-pane attenuation without interreflection.")
st.caption("Single-time optical estimate • ideal single-bounce reflector • not a weather forecast or temperature simulation")
with st.expander("Site, time and optical inputs", expanded=True):
    sitecols = st.columns(3)
    lat = sitecols[0].number_input("Latitude (°)", -90.0, 90.0, -7.77, 0.01)
    lon = sitecols[1].number_input("Longitude (°)", -180.0, 180.0, 35.69, 0.01)
    alt = sitecols[2].number_input("Site altitude (m)", -400, 6000, 1600, 50)
    timecols = st.columns(3)
    day = timecols[0].date_input("Date", date(2026,12,4))
    clock = timecols[1].time_input("Local time", time(12,0))
    offset = timecols[2].number_input("UTC offset (hours)", -12.0, 14.0, 3.0, 0.25)
    rear = st.slider("Rear reflector azimuth (° clockwise from north)", 0, 360, 0)
    sky = st.radio("Irradiance source", ["Clear-sky estimate", "Manual DNI / DHI"], horizontal=True)
    dni = dhi = None
    if sky == "Manual DNI / DHI":
        dni = st.number_input("DNI (W/m²)", 0.0, 1500.0, 800.0, 10.0)
        dhi = st.number_input("DHI (W/m²)", 0.0, 1000.0, 120.0, 10.0)
    mirror = MATERIALS[materials["reflector"]]
    rho = mirror.solar_reflectance.value
    default_specular = rho-mirror.diffuse_solar_reflectance.value if mirror.diffuse_solar_reflectance else 0.0
    specular = st.slider("Assumed specular solar reflectance", 0.0, float(rho), float(default_specular), 0.001, key=f"specular_{mirror.label}")
    if mirror.diffuse_solar_reflectance is None:
        st.warning("No specular reflectance in the material catalogue. Zero is a conservative starting scenario; enter measured or explicitly assumed value.")
    st.caption("Initial site is an illustrative Iringa-area scenario, not a measured weather dataset. Rear azimuth identifies the reflector side, not the aperture normal.")
try:
    timestamp = datetime.combine(day, clock, tzinfo=timezone(timedelta(hours=offset)))
    sun = site_conditions(lat,lon,alt,timestamp,rear,dni,dhi)
    power = optical_power(design,sun,materials,specular_fraction=specular)
    from dataclasses import asdict
    sc = st.columns(3)
    sc[0].metric("Solar elevation", f"{sun.elevation_deg:.1f}°")
    sc[1].metric("Solar azimuth", f"{sun.azimuth_deg:.1f}°")
    sc[2].metric("Transmitted solar power", f"{power['transmitted_W']:.1f} W")
    st.bar_chart({"Direct": [power["direct_aperture_W"]], "Diffuse": [power["diffuse_aperture_W"]], "Reflected": [power["reflected_aperture_W"]]}, horizontal=True)
    st.write(f"Reflector interception: {100*power['reflector_intercept_fraction']:.1f}% • Direct shading: {100*power['direct_shaded_fraction']:.1f}%")
    st.write(f"DNI: {sun.dni_W_m2:.1f} W/m² • DHI: {sun.dhi_W_m2:.1f} W/m² • Potential absorber power: {power['absorber_potential_W']:.1f} W (upper-bound allocation)")
    report = {"design":asdict(design),"materials":materials,"site":{"latitude":lat,"longitude":lon,"altitude_m":alt,"timestamp":timestamp.isoformat(),"irradiance_source":sky},"conditions":asdict(sun),"optical_power":power,"validated":False}
    st.download_button("Download radiation JSON", json.dumps(report,indent=2), "SolarCookLab-radiation.json", "application/json")
except (ValueError, RuntimeError) as exc:
    st.error(str(exc))
st.caption("Diffuse sky is unshaded; no diffuse reflector contribution, internal ray tracing, angular glazing correction, cloud forecast or experimental validation.")
st.subheader("Transient thermal simulation")
st.caption("Lumped energy-balance model • uncalibrated coefficients • sensible heating only")
with st.expander("Thermal boundary conditions and load", expanded=True):
    tc=st.columns(3)
    hours=tc[0].number_input("Simulation duration (hours)",0.25,12.0,3.0,0.25,key="thermal_hours")
    ambient=tc[1].number_input("Ambient temperature (°C)",-20.0,60.0,25.0,key="thermal_ambient")
    initial=tc[2].number_input("Initial temperature (°C)",-20.0,90.0,25.0,key="thermal_initial")
    tc=st.columns(3)
    wind=tc[0].number_input("Wind speed (m/s)",0.0,20.0,1.0,0.5,key="thermal_wind")
    load=tc[1].number_input("Water mass (kg; 0 = empty cooker)",0.0,10.0,1.0,0.25,key="thermal_load")
    boil=tc[2].number_input("Water boiling threshold (°C)",50.0,110.0,95.0,0.5,key="thermal_boil")
    st.caption("95 °C is an illustrative high-altitude threshold; adjust to actual pressure. A zero-water run excludes the pot and water.")
    tc=st.columns(3)
    hi=tc[0].number_input("Internal convection h (W/m² K)",0.0,30.0,4.0,0.5,key="thermal_hi")
    delivery=tc[1].slider("Fraction delivered to absorber",0.0,1.0,0.8,0.05,key="thermal_delivery")
    sky_delta=tc[2].number_input("Sky below ambient (K)",0.0,50.0,10.0,1.0,key="thermal_sky")
    gm=MATERIALS[materials["glass"]]
    glass_ref=gm.solar_absorptance
    glass_a=st.slider("Glass solar absorptance (assumed if not measured)",0.0,float(1-gm.solar_transmittance.value),float(glass_ref.value if glass_ref else .04),0.001,key=f"thermal_glass_{gm.label}")
    nu=st.number_input("Assumed air-gap Nusselt number",1.0,15.0,2.0,0.1,key="gap_nusselt") if layers==2 else 2.0
    if layers==2:
        st.caption("Gap conductance = Nu × 0.026 / gap (W/m² K), plus longwave exchange. Nu is an uncalibrated scenario input, not an airflow correlation.")
    st.caption("Pot mass 0.4 kg, cp 900 J/kg K, exposed area 0.08 m²; contact 1 W/K; pot-water coupling 5 W/K; plate-glass view-factor proxy 0.5; exterior h = 5 + 4 wind. These are illustrative assumptions, not fitted correlations.")
thermal_signature=(design,tuple(materials.items()),lat,lon,alt,day,clock,offset,rear,sky,dni,dhi,specular,hours,ambient,initial,wind,load,boil,hi,delivery,sky_delta,glass_a,nu)
if st.button("Run thermal simulation",key="run_thermal"):
    st.session_state.pop("thermal_result",None)
    try:
        with st.spinner("Integrating coupled heat balances"):
            from solarcooklab.thermal import ThermalInputs, solar_profile, simulate
            from dataclasses import asdict
            import pandas as pd
            inp=ThermalInputs(ambient_C=ambient,initial_C=initial,wind_m_s=wind,
                water_kg=load,boiling_C=boil,h_inside_W_m2K=hi,
                absorber_delivery_fraction=delivery,sky_depression_K=sky_delta,
                glass_absorptance_override=glass_a,gap_nusselt_assumed=nu)
            start=datetime.combine(day,clock,tzinfo=timezone(timedelta(hours=offset)))
            seconds,watts=solar_profile(design,materials,lat,lon,alt,start,hours*3600,rear,dni,dhi,specular)
            series,summary=simulate(design,materials,inp,seconds,watts)
            frame=pd.DataFrame(series)
            metadata={"design":asdict(design),"materials":materials,"thermal_inputs":asdict(inp),
                "site":{"latitude":lat,"longitude":lon,"altitude_m":alt,"start":start.isoformat(),
                        "rear_azimuth_deg":rear,"irradiance_source":sky,"dni":dni,"dhi":dhi,"specular_reflectance":specular},
                "radiation_profile":{"time_s":seconds.tolist(),"aperture_W":watts.tolist(),"samples_per_axis":48},
                "summary":summary}
            st.session_state["thermal_result"]=(thermal_signature,frame,metadata)
    except (ValueError,RuntimeError) as exc:
        st.error(str(exc))
result=st.session_state.get("thermal_result")
if result is not None and result[0]==thermal_signature:
    _,frame,metadata=result
    summary=metadata["summary"]
    chart=frame.assign(minutes=frame.time_s/60).set_index("minutes")
    st.line_chart(chart[[c for c in chart if c.endswith("_C")]])
    st.dataframe(frame,hide_index=True,use_container_width=True)
    st.write("Final temperatures (°C):",summary["final_temperature_C"])
    if summary["boiling_reached"]:
        st.success(f"Boiling threshold reached after {summary['boiling_time_s']/60:.1f} min; integration stopped.")
    else:
        st.write("Boiling threshold not reached during this run." if load else "Empty-cooker run; final temperature is not necessarily stagnation equilibrium.")
    st.write(f"Maximum numerical energy residual: {summary['max_abs_energy_residual_J']:.3e} J")
    st.download_button("Download thermal CSV",frame.to_csv(index=False),"SolarCookLab-thermal.csv","text/csv")
    st.download_button("Download thermal metadata",json.dumps(metadata,indent=2),"SolarCookLab-thermal.json","application/json")
st.caption("No evaporation, food cooking kinetics, spatial temperature fields, CFD or experimental validation. Water gain/aperture energy is a model diagnostic, not standardized cooking efficiency.")
st.subheader("Export design")
st.caption("Assembly STEP, four component STL files (glazing contains both panes if selected) and design.json. Exports include every component regardless of viewer visibility.")
signature = (design, tuple(materials.items()))
if st.button("Prepare CAD download", type="primary"):
    with st.spinner("Exporting CAD"):
        st.session_state["export_data"] = cached_export(design, materials)
        st.session_state["export_signature"] = signature
if st.session_state.get("export_signature") == signature:
    st.download_button("Download CAD ZIP", st.session_state["export_data"],
                       file_name="SolarCookLab-design.zip", mime="application/zip")
st.caption("The model omits the cooking vessel, hinges, seals and structural cladding. Not a manufacturing-ready design or CFD mesh.")
