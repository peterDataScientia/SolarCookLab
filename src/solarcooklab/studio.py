"""CAD-backed visualization and export helpers for the Web Studio."""
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory
from io import BytesIO
from zipfile import ZipFile, ZIP_DEFLATED
import json

from .geometry import BoxDesign, build_components, export_design

COMPONENT_STYLE = {
    "insulation": ("#C9A574", 1.0),
    "absorber": ("#263746", 1.0),
    "glass": ("#59B9D5", 0.25),
    "reflector": ("#C4D0DF", 1.0),
}
from .materials import MATERIAL_CHOICES, selected_records, component_estimates, DATABASE_VERSION

CAMERAS = {
    "Isometric": (1.05,-1.35,1.05),
    "Front": (0,-2.6,0),
    "Rear": (0,2.6,0),
    "Right": (2.6,0,0),
    "Left": (-2.6,0,0),
    "Top": (0,0,2.6),
}


def _shape_mesh(shape):
    vertices, triangles=shape.tessellate(0.1)
    edges=[]
    # Current parametric parts have only straight B-rep edges.
    # Use actual CAD edges rather than triangulation diagonals.
    for edge in shape.Edges():
        pts=[list(v.toTuple()) for v in edge.Vertices()]
        if len(pts)==2:
            edges.append(pts)
    return {"vertices":[list(v.toTuple()) for v in vertices],
            "triangles":[list(t) for t in triangles],"edges":edges}


def mesh_data(design: BoxDesign, section=False):
    """Tessellate CAD solids; optional x=0 cutaway is display-only."""
    parts=build_components(design)
    if section:
        import cadquery as cq
        span=10*max(design.outer_dimensions_mm)
        clip=cq.Workplane("XY").box(span,2*span,2*span).translate((span/2,0,0)).val()
    result={}
    for name,part in parts.items():
        shape=part.val()
        if section:
            shape=shape.intersect(clip)
        result[name]=_shape_mesh(shape)
        if name=="glass":
            result[name]["panes"]=[_shape_mesh(solid) for solid in sorted(shape.Solids(),key=lambda x:x.BoundingBox().zmin)]
    return result


def make_figure(meshes, visible, glass_opacity=0.25, *, camera="Isometric",
                style="Light", edges=True, axes=False, grid=False,
                exploded=False, design=None, dimensions=False, section=False, zoom=1.0):
    """Deterministic theme, actual CAD outlines and optional assembly separation."""
    import plotly.graph_objects as go
    if camera not in CAMERAS or style not in ("Light","Dark"):
        raise ValueError("Unknown camera or viewer theme")
    bg,ink,grid_color=("#FFFFFF","#243447","#DCE4EB") if style=="Light" else ("#15202C","#E6EDF5","#384B5C")
    outline={"insulation":"#886B46","absorber":"#172530","glass":"#197F9C","reflector":"#657C94"}
    fig=go.Figure()
    vertices=[v for m in meshes.values() for v in m["vertices"]]
    scale=max(max(v[k] for v in vertices)-min(v[k] for v in vertices) for k in range(3)) if vertices else 500
    step=.19*scale
    def draw(name,mesh,offset,label,legend):
        if not mesh["vertices"] or not mesh["triangles"]: return
        xyz=[[v[k]+offset[k] for k in range(3)] for v in mesh["vertices"]]
        x,y,z=zip(*xyz); ii,jj,kk=zip(*mesh["triangles"])
        color,opacity=COMPONENT_STYLE[name]
        fig.add_trace(go.Mesh3d(x=x,y=y,z=z,i=ii,j=jj,k=kk,
             name=label,legendgroup=name,showlegend=legend,color=color,
             opacity=glass_opacity if name=="glass" else opacity,
             flatshading=True,lighting=dict(ambient=.70,diffuse=.75,specular=.24,roughness=.62,fresnel=.10),
             lightposition=dict(x=1200,y=-1800,z=2200),
             hovertemplate=label+"<extra></extra>"))
        if edges and mesh.get("edges"):
            points=[]
            for segment in mesh["edges"]:
                points.extend([[v[k]+offset[k] for k in range(3)] for v in segment]+[[None,None,None]])
            xx,yy,zz=zip(*points)
            fig.add_trace(go.Scatter3d(x=xx,y=yy,z=zz,mode="lines",line=dict(color=outline[name],width=3.5),
                      name=label+" edges",legendgroup=name,showlegend=False,hoverinfo="skip"))
    for name,mesh in meshes.items():
        if name not in visible: continue
        if exploded and name=="glass":
            for k,pane in enumerate(mesh.get("panes") or [mesh]):
                draw(name,pane,(0,0,step*(2+k)),f"Glass pane {k+1}",True)
        else:
            offset=(0,0,0)
            if exploded:
                offset={"insulation":(0,0,0),"absorber":(0,0,step),
                        "reflector":(0,step,step*3.5)}.get(name,offset)
            draw(name,mesh,offset,name.title(),True)
    if dimensions and design is not None and not exploded and not section:
        l,w,h=design.outer_dimensions_mm
        t=design.insulation; z0=-t; z1=z0+h
        pad=.10*max(l,w,h)
        def dim(points,label):
            xx,yy,zz=zip(*points)
            fig.add_trace(go.Scatter3d(x=xx,y=yy,z=zz,mode="lines+markers",marker=dict(size=3,color=ink),
                line=dict(color=ink,width=2),showlegend=False,hoverinfo="skip"))
            mid=[(points[0][k]+points[-1][k])/2 for k in range(3)]
            fig.add_trace(go.Scatter3d(x=[mid[0]],y=[mid[1]],z=[mid[2]],mode="text",
                 text=[label],textfont=dict(size=15,color=ink),showlegend=False,hoverinfo="skip"))
        dim([(-l/2,-w/2-pad,z0),(l/2,-w/2-pad,z0)],f"{l:g} mm")
        dim([(l/2+pad,-w/2,z0),(l/2+pad,w/2,z0)],f"{w:g} mm")
        dim([(-l/2-pad,-w/2,z0),(-l/2-pad,-w/2,z1)],f"{h:g} mm")
    if not .7<=zoom<=1.6: raise ValueError("Invalid viewer zoom")
    x,y,z=(v/zoom for v in CAMERAS[camera])
    axis=dict(visible=axes or grid,showgrid=grid,showbackground=False,zeroline=False,
              showticklabels=axes,ticks="outside" if axes else "",gridcolor=grid_color,
              color=ink,showspikes=False,showline=axes)
    def axis_config(name):
        return {**axis,"title":name+" (mm)" if axes else ""}
    fig.update_layout(template="none",paper_bgcolor=bg,plot_bgcolor=bg,font=dict(color=ink,family="Arial, sans-serif"),
        height=620,margin=dict(l=0,r=0,t=6,b=40),
        scene=dict(bgcolor=bg,aspectmode="data",xaxis=axis_config("X"),yaxis=axis_config("Y"),zaxis=axis_config("Z"),
                   camera=dict(eye=dict(x=x,y=y,z=z),up=dict(x=0,y=1 if camera=="Top" else 0,z=0 if camera=="Top" else 1),
                               projection=dict(type="orthographic"))),
        uirevision=f"{camera}:{exploded}:{section}:{scale:g}:{zoom}",
        legend=dict(orientation="h",x=.5,xanchor="center",y=-.035,yanchor="top",font=dict(size=12,color=ink),
                    bgcolor=bg,groupclick="togglegroup"))
    return fig


def export_zip(design: BoxDesign, materials):
    """Export exact CAD solids and traceable reference material properties."""
    if set(materials) != set(MATERIAL_CHOICES):
        raise ValueError("Select a material for every component")
    records=selected_records(materials)
    buffer = BytesIO()
    with TemporaryDirectory() as tmp:
        root = export_design(design, tmp)
        path = Path(root) / "design.json"
        manifest = json.loads(path.read_text(encoding="utf-8"))
        manifest["selected_material_labels"] = {k:v["label"] for k,v in records.items()}
        manifest["material_properties_validated"] = False
        manifest["material_database_version"] = DATABASE_VERSION
        manifest["selected_material_properties"] = selected_records(materials)
        manifest["component_estimates"] = component_estimates(materials, manifest["component_volumes_mm3"])
        manifest["material_notes"] = "Constant reference/proxy properties only. Confirm grade, temperature, coating, moisture and glass thickness before predictive use."
        path.write_text(json.dumps(manifest, indent=2)+"\n", encoding="utf-8")
        with ZipFile(buffer, "w", ZIP_DEFLATED) as archive:
            for file in sorted(Path(root).iterdir()):
                if file.is_file():
                    archive.write(file, file.name)
    return buffer.getvalue()
