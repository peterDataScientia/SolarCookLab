import io
import json
from pathlib import Path
from zipfile import ZipFile
import pytest
from solarcooklab.geometry import BoxDesign

pytest.importorskip("cadquery")
pytest.importorskip("streamlit")
pytest.importorskip("plotly")

from solarcooklab.studio import mesh_data, make_figure, export_zip, MATERIAL_CHOICES


@pytest.mark.parametrize("design", [BoxDesign(), BoxDesign(length=650,width=420,height=200,reflector_angle=90)])
def test_mesh_matches_cad(design):
    meshes = mesh_data(design)
    assert set(meshes) == set(MATERIAL_CHOICES)
    for mesh in meshes.values():
        assert mesh["vertices"] and mesh["triangles"]
        assert all(0 <= i < len(mesh["vertices"]) for t in mesh["triangles"] for i in t)
    fig = make_figure(meshes, ["absorber","glass"], 0.4, edges=False)
    assert len(fig.data) == 2
    assert fig.data[1].opacity == 0.4


def test_zip():
    materials = {name: choices[0] for name, choices in MATERIAL_CHOICES.items()}
    with ZipFile(io.BytesIO(export_zip(BoxDesign(), materials))) as z:
        assert set(z.namelist()) == {"design.json", "solar_box_cooker.step",
            "glass.stl", "insulation.stl", "absorber.stl", "reflector.stl"}
        assert z.testzip() is None
        manifest = json.loads(z.read("design.json"))
        assert manifest["selected_material_labels"] == materials
        assert manifest["material_properties_validated"] is False
        assert manifest["material_database_version"] == "0.1.0"
        assert manifest["selected_material_properties"]["absorber"]["properties"]["density"]["value"] == 2700
        assert manifest["component_estimates"]["absorber"]["mass_kg"] == pytest.approx(1.35)


def test_streamlit_app():
    from streamlit.testing.v1 import AppTest
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1]/"streamlit_app.py"), default_timeout=90)
    app.run()
    assert not app.exception
    assert app.metric[0].value == "0.250 m²"
    app.number_input(key="cavity_length_mm").set_value(600).run()
    assert not app.exception
    assert app.metric[0].value == "0.300 m²"
    next(button for button in app.button if button.label == "Prepare CAD download").click().run()
    assert not app.exception
    assert len(app.get("download_button")) == 2


def test_thermal_ui():
    from streamlit.testing.v1 import AppTest
    app=AppTest.from_file(str(Path(__file__).resolve().parents[1]/"streamlit_app.py"),default_timeout=90)
    app.run()
    app.number_input(key="thermal_hours").set_value(.25).run()
    app.button(key="run_thermal").click().run()
    assert not app.exception
    assert not app.error
    assert len(app.get("download_button"))==3


def test_double_glazing_ui():
    from streamlit.testing.v1 import AppTest
    app=AppTest.from_file(str(Path(__file__).resolve().parents[1]/"streamlit_app.py"),default_timeout=90)
    app.run()
    app.radio(key="glazing_configuration").set_value("Double glazing").run()
    app.number_input(key="glazing_gap").set_value(40.).run()
    assert not app.exception
    assert app.metric[2].value == "600 × 600 × 348 mm"
    app.number_input(key="thermal_hours").set_value(.25).run()
    app.button(key="run_thermal").click().run()
    assert not app.exception
    assert not app.error


def test_optimization_ui():
    from streamlit.testing.v1 import AppTest
    app=AppTest.from_file(str(Path(__file__).resolve().parents[1]/"streamlit_app.py"),default_timeout=90).run()
    app.number_input(key="thermal_hours").set_value(.25).run()
    app.radio(key="opt_mode").set_value("Power at selected time").run()
    app.selectbox(key="opt_angle_step").set_value(15).run()
    app.selectbox(key="opt_az_step").set_value(45).run()
    app.button(key="run_optimization").click().run()
    assert not app.exception
    assert not app.error
    assert len(app.get("download_button"))==3
    app.button(key="apply_optimum").click().run()
    assert not app.exception
    assert not app.error


def test_gap_model_ui():
    from streamlit.testing.v1 import AppTest
    app=AppTest.from_file(str(Path(__file__).resolve().parents[1]/"streamlit_app.py"),default_timeout=90).run()
    app.radio(key="glazing_configuration").set_value("Double glazing").run()
    app.radio(key="gap_method").set_value("Constant Nusselt (legacy)").run()
    app.number_input(key="gap_nusselt").set_value(3.).run()
    app.number_input(key="thermal_hours").set_value(.25).run()
    app.button(key="run_thermal").click().run()
    assert not app.exception
    assert not app.error


def test_professional_viewer():
    d=BoxDesign(glazing_layers=2)
    m=mesh_data(d)
    fig=make_figure(m,list(m),design=d,dimensions=True)
    assert fig.layout.paper_bgcolor=="#FFFFFF"
    assert fig.layout.scene.bgcolor=="#FFFFFF"
    assert fig.layout.scene.camera.projection.type=="orthographic"
    assert not fig.layout.scene.xaxis.visible
    assert any(t.type=="scatter3d" for t in fig.data)
    assert len(m["glass"]["panes"])==2
    assert any(t.mode=="text" for t in fig.data if t.type=="scatter3d")
    ex=make_figure(m,list(m),exploded=True,camera="Top")
    panes=[t for t in ex.data if t.type=="mesh3d" and t.legendgroup=="glass"]
    assert len(panes)==2
    assert max(panes[0].z)<min(panes[1].z)
    assert ex.layout.scene.camera.up.y==1
    assert make_figure(m,list(m),style="Dark").layout.paper_bgcolor=="#15202C"

def test_section_geometry():
    d=BoxDesign(glazing_layers=2)
    m=mesh_data(d,section=True)
    assert all(v[0]>=-1e-6 for part in m.values() for v in part["vertices"])
    assert len(m["glass"]["panes"])==2
    assert all(part["triangles"] for part in m.values())

def test_viewer_controls():
    from streamlit.testing.v1 import AppTest
    app=AppTest.from_file(str(Path(__file__).resolve().parents[1]/"streamlit_app.py"),default_timeout=90).run()
    app.radio(key="glazing_configuration").set_value("Double glazing").run()
    app.radio(key="cad_mode").set_value("Exploded").run()
    app.selectbox(key="cad_camera").set_value("Top").run()
    app.radio(key="cad_mode").set_value("Section (X = 0)").run()
    assert not app.exception
    assert not app.error
