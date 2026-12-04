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
    fig = make_figure(meshes, ["absorber","glass"], 0.4)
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
    assert {"Download CAD ZIP", "Download literature observations"} <= {x.label for x in app.get("download_button")}


def test_thermal_ui():
    from streamlit.testing.v1 import AppTest
    app=AppTest.from_file(str(Path(__file__).resolve().parents[1]/"streamlit_app.py"),default_timeout=90)
    app.run()
    app.number_input(key="thermal_hours").set_value(.25).run()
    app.button(key="run_thermal").click().run()
    assert not app.exception
    assert not app.error
    assert {"Download thermal CSV", "Download thermal metadata"} <= {x.label for x in app.get("download_button")}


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
    assert {"Download optimization JSON", "Download reflector ranking CSV"} <= {x.label for x in app.get("download_button")}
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


def test_original_viewer_light_palette():
    m=mesh_data(BoxDesign(glazing_layers=2))
    fig=make_figure(m,list(m))
    assert len(fig.data)==4
    assert all(t.type=="mesh3d" for t in fig.data)
    assert fig.layout.paper_bgcolor=="#FFFFFF"
    assert fig.layout.scene.bgcolor=="#FFFFFF"
    assert fig.layout.scene.camera.eye.x==1.5
    assert fig.layout.scene.camera.eye.y==-1.7
    assert fig.layout.scene.camera.eye.z==1.2
    assert fig.layout.scene.camera.projection.type is None
    assert fig.layout.scene.xaxis.title.text=="X [mm]"
    assert fig.layout.scene.xaxis.title.font.size==21
    assert fig.layout.scene.xaxis.title.font.weight=="bold"
    assert fig.layout.scene.xaxis.tickfont.size==17
    assert fig.layout.scene.xaxis.tickfont.weight=="bold"
    assert fig.layout.legend.font.size==16
    assert fig.layout.legend.font.weight=="bold"
    assert fig.layout.legend.x==.5
    from solarcooklab.studio import CAD_EXPORT_CONFIG
    opts=CAD_EXPORT_CONFIG["toImageButtonOptions"]
    assert opts["width"]/opts["height"]==1.3
    assert opts["width"]*opts["scale"]==3120
    assert fig.data[2].opacity==.25
    assert len({t.color for t in fig.data})==4


def test_validation_reference_ui():
    from streamlit.testing.v1 import AppTest
    app=AppTest.from_file(str(Path(__file__).resolve().parents[1]/"streamlit_app.py"),default_timeout=90).run()
    assert not app.exception and not app.error
    assert any(x.label=="Download literature observations" for x in app.get("download_button"))
    app.selectbox(key="val_case").set_value("2013-03-07").run()
    assert not app.exception and not app.error
    assert any(x.label=="Download literature observations" for x in app.get("download_button"))
    app.selectbox(key="val_case").set_value("Upload measurements").run()
    assert not app.exception and not app.error
    assert not any(x.label=="Download literature observations" for x in app.get("download_button"))
