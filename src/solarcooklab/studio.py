"""CAD-backed visualization and export helpers for the Web Studio."""
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory
from io import BytesIO
from zipfile import ZipFile, ZIP_DEFLATED
import json

from .geometry import BoxDesign, build_components, export_design

COMPONENT_STYLE = {
    "insulation": ("#E6AF64", 1.0),
    "absorber": ("#233C52", 1.0),
    "glass": ("#55C5ED", 0.25),
    "reflector": ("#BFCFDF", 1.0),
    "storage": ("#915F40", 1.0),
    "cover": ("#65A58A", 1.0),
}
from .materials import MATERIAL_CHOICES, selected_records, component_estimates, DATABASE_VERSION


def mesh_data(design: BoxDesign, storage=None, cover=None):
    """Tessellate actual CAD solids; coordinates are millimetres."""
    result = {}
    for name, part in build_components(design,storage,cover).items():
        vertices, triangles = part.val().tessellate(0.1)
        result[name] = {
            "vertices": [list(v.toTuple()) for v in vertices],
            "triangles": [list(t) for t in triangles],
        }
    return result


# Figentra 130 x 100 mm canvas. Logical pixels at 101.6 pixels/inch:
# 15 pt labels ~21 px, 12 pt ticks ~17 px, 11 pt legend ~16 px.
# Browser export 520 x 400 at 6x gives 3120 x 2400 pixels.
# Pixel count is near 600 dpi at 130 x 100 mm, not a PNG DPI metadata guarantee.
CAD_EXPORT_CONFIG = {
    "displaylogo": False,
    "toImageButtonOptions": {
        "format": "png", "filename": "SolarCookLab-CAD",
        "width": 520, "height": 400, "scale": 6,
    },
}


def make_figure(meshes, visible, glass_opacity=0.25):
    import plotly.graph_objects as go
    fig = go.Figure()
    for name, mesh in meshes.items():
        if name not in visible:
            continue
        x, y, z = zip(*mesh["vertices"])
        i, j, k = zip(*mesh["triangles"])
        color, opacity = COMPONENT_STYLE[name]
        fig.add_trace(go.Mesh3d(
            x=x, y=y, z=z, i=i, j=j, k=k,
            name=name.title(), color=color,
            opacity=glass_opacity if name == "glass" else opacity,
            flatshading=True, showlegend=True,
            lighting=dict(ambient=0.65, diffuse=0.75, specular=0.25),
            hovertemplate=name.title()+"<br>x: %{x:.1f} mm<br>y: %{y:.1f} mm<br>z: %{z:.1f} mm<extra></extra>",
        ))
    ink="#182636"
    font=dict(family="DejaVu Sans, Arial, sans-serif",color=ink,weight="bold")
    def axis(label):
        return dict(backgroundcolor="#FFFFFF",gridcolor="#DCE4EC",zerolinecolor="#B9C6D3",
                    color=ink,tickfont=dict(**font,size=17),
                    title=dict(text=label+" [mm]",font=dict(**font,size=21)),
                    ticks="outside",ticklen=6,tickwidth=2,
                    showline=True,linewidth=2,linecolor=ink,nticks=5)
    fig.update_layout(
        template="plotly_white",paper_bgcolor="#FFFFFF",plot_bgcolor="#FFFFFF",font=dict(**font,size=17),
        height=620,margin=dict(l=0,r=0,t=2,b=2),
        scene=dict(bgcolor="#FFFFFF",aspectmode="data",domain=dict(x=[0,1],y=[.09,1]),
                   xaxis=axis("X"),yaxis=axis("Y"),zaxis=axis("Z"),
                   camera=dict(eye=dict(x=1.5,y=-1.7,z=1.2))),
        uirevision="solarcooklab",
        legend=dict(orientation="h",x=.5,xanchor="center",y=0,yanchor="bottom",
                    font=dict(**font,size=16),bgcolor="rgba(255,255,255,0)",borderwidth=0,
                    itemsizing="constant",traceorder="normal"),
    )
    return fig


def export_zip(design: BoxDesign, materials, storage=None, cover=None):
    """Export exact CAD solids and traceable reference material properties."""
    if set(materials) != set(MATERIAL_CHOICES):
        raise ValueError("Select a material for every component")
    records=selected_records(materials)
    buffer = BytesIO()
    with TemporaryDirectory() as tmp:
        root = export_design(design, tmp, storage, cover)
        path = Path(root) / "design.json"
        manifest = json.loads(path.read_text(encoding="utf-8"))
        manifest["selected_material_labels"] = {k:v["label"] for k,v in records.items()}
        manifest["material_properties_validated"] = False
        manifest["material_database_version"] = DATABASE_VERSION
        manifest["selected_material_properties"] = selected_records(materials)
        manifest["component_estimates"] = component_estimates(materials, {k:v for k,v in manifest["component_volumes_mm3"].items() if k in materials})
        manifest["material_notes"] = "Constant reference/proxy properties only. Confirm grade, temperature, coating, moisture and glass thickness before predictive use."
        path.write_text(json.dumps(manifest, indent=2)+"\n", encoding="utf-8")
        with ZipFile(buffer, "w", ZIP_DEFLATED) as archive:
            for file in sorted(Path(root).iterdir()):
                if file.is_file():
                    archive.write(file, file.name)
    return buffer.getvalue()
