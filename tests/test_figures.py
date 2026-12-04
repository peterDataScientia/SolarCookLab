import io
from zipfile import ZipFile
import pytest
import pandas as pd
pytest.importorskip("figentra")
from solarcooklab.geometry import BoxDesign
from solarcooklab.figures import temperatures,radiation_bars,gap_plot,optimization_map,glazing_plot,engineering_sheet,figure_zip

def test_figentra_temperature_style():
    f=temperatures(pd.DataFrame({"time_s":[0,60],"water_C":[25,30],"ambient_C":[20,21]}))
    a=f.axes[0]
    assert a.get_ylabel()=="Temperature [°C]"
    assert a.yaxis.label.get_fontweight()=="bold"
    assert a.spines["left"].get_linewidth()==2
    assert not a.spines["right"].get_visible()
    assert list(a.lines[0].get_ydata())==[30,25] or list(a.lines[0].get_ydata())==[25,30]
    assert len(a.lines)==2

def test_sheet_and_export():
    d=BoxDesign(length=650,width=410,glazing_layers=2,glazing_gap_mm=17)
    f=engineering_sheet(d)
    assert len(f.axes)==3
    alltext=" ".join(t.get_text() for a in f.axes for t in a.texts)
    assert "750 mm" in alltext and "17 mm" in alltext
    with ZipFile(io.BytesIO(figure_zip({"engineering":f}))) as z:
        assert set(z.namelist())=={"engineering.png","engineering.pdf","engineering.svg"}
        assert z.read("engineering.pdf").startswith(b"%PDF")
        assert b"<svg" in z.read("engineering.svg")
        assert z.read("engineering.png").startswith(b"\x89PNG")

def test_other_publication_plots():
    f=radiation_bars(dict(direct_aperture_W=200,diffuse_aperture_W=40,reflected_aperture_W=80))
    assert [p.get_width() for p in f.axes[0].patches]==[200,40,80]
    frame=pd.DataFrame({"time_s":[0,60],"gap_nusselt":[1,1.5]})
    assert gap_plot(frame,"gap_nusselt","Nusselt number").axes[0].get_ylabel()=="Nusselt number"
    f=optimization_map(pd.DataFrame({"rear_azimuth_deg":[0,30],"angle_deg":[30,60],"score":[1000,2000]}),"incident_aperture_energy_J")
    assert len(f.axes)==2
    rows=[dict(glazing_layers=1,air_gap_mm=0,water_final_C=80,absorber_final_C=100,boiling_reached=False,boiling_time_s=None,within_gap_screening=True)]
    assert glazing_plot(rows).axes[0].get_xlabel()=="Final water temperature [°C]"
