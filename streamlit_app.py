"""SolarCookLab browser-based CAD studio."""
import streamlit as st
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
st.caption("DESIGN STUDIO  /  Parametric solar thermal CAD  /  v0.1.0.dev0")
st.info("Geometry and optical modelling preview. Thermal simulation and experimental validation are not available yet.")
with st.sidebar:
    st.header("Geometry")
    st.caption("Clear cavity dimensions • millimetres")
    length = st.number_input("Length (mm)", 150, 2000, 500, 25, key="cavity_length_mm")
    width = st.number_input("Width (mm)", 150, 2000, 500, 25)
    height = st.number_input("Height (mm)", 80, 1000, 250, 10)
    insulation = st.number_input("Insulation (mm)", 5, 200, 50, 5)
    glass = st.number_input("Glass (mm)", 1.0, 20.0, 4.0, 0.5)
    absorber = st.number_input("Absorber (mm)", 0.5, 10.0, 2.0, 0.5)
    reflector_thickness = st.number_input("Reflector thickness (mm)", 0.5, 10.0, 2.0, 0.5)
    angle = st.slider("Reflector angle (degrees above horizontal)", 5, 90, 60)
    st.header("Materials")
    materials = {name: st.selectbox(name.title(), choices)
                 for name, choices in MATERIAL_CHOICES.items()}
    st.caption("Reference properties, not validated product specifications.")

design = BoxDesign(length=length, width=width, height=height,
                   insulation=insulation, glass=glass, absorber=absorber,
                   reflector_thickness=reflector_thickness, reflector_angle=angle)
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
st.subheader("Export design")
st.caption("Assembly STEP, four component STL files and design.json. Exports include every component regardless of viewer visibility.")
signature = (design, tuple(materials.items()))
if st.button("Prepare CAD download", type="primary"):
    with st.spinner("Exporting CAD"):
        st.session_state["export_data"] = cached_export(design, materials)
        st.session_state["export_signature"] = signature
if st.session_state.get("export_signature") == signature:
    st.download_button("Download CAD ZIP", st.session_state["export_data"],
                       file_name="SolarCookLab-design.zip", mime="application/zip")
st.caption("The model omits the cooking vessel, hinges, seals and structural cladding. Not a manufacturing-ready design or CFD mesh.")
