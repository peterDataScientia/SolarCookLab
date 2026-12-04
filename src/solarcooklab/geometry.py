"""Validated design parameters and optional CadQuery geometry."""
from dataclasses import dataclass, asdict
from math import isfinite
from pathlib import Path
import json


@dataclass(frozen=True)
class BoxDesign:
    """Clear cavity dimensions and component thicknesses, in mm."""

    length: float = 500.0
    width: float = 500.0
    height: float = 250.0
    insulation: float = 50.0
    glass: float = 4.0
    absorber: float = 2.0
    reflector_thickness: float = 2.0
    reflector_angle: float = 60.0

    def __post_init__(self):
        for name, value in asdict(self).items():
            if not isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive")
        if self.absorber >= self.height:
            raise ValueError("Absorber must fit within the cavity")
        if not 0 < self.reflector_angle <= 90:
            raise ValueError("Reflector angle must be in (0, 90] degrees")

    @property
    def aperture_area_m2(self):
        return self.length * self.width / 1e6

    @property
    def cavity_volume_m3(self):
        return self.length * self.width * self.height / 1e9

    @property
    def outer_dimensions_mm(self):
        return (self.length + 2*self.insulation,
                self.width + 2*self.insulation,
                self.height + self.insulation + self.glass)


def build_components(design: BoxDesign):
    """Return named, non-overlapping solids (except shared interfaces)."""
    try:
        import cadquery as cq
    except ImportError as exc:
        raise RuntimeError("Install SolarCookLab with the [cad] extra") from exc

    d = design
    l, w, h, t = d.length, d.width, d.height, d.insulation

    def block(x, y, z, position):
        return (cq.Workplane("XY").box(x, y, z, centered=(True, True, False))
                .translate(position))

    # Cavity floor z=0; walls end at z=h.
    outer = block(l+2*t, w+2*t, h+t, (0, 0, -t))
    cavity = block(l, w, h+1, (0, 0, 0))
    insulation = outer.cut(cavity)
    absorber = block(l, w, d.absorber, (0, 0, 0))
    glass = block(l+2*t, w+2*t, d.glass, (0, 0, h))

    # Rear hinge along x; reflector extends toward positive y.
    reflector = (block(l+2*t, w, d.reflector_thickness, (0, w/2, 0))
                 .rotate((0, 0, 0), (1, 0, 0), d.reflector_angle)
                 .translate((0, w/2+t+d.reflector_thickness, h+d.glass)))

    return {"insulation": insulation, "absorber": absorber,
            "glass": glass, "reflector": reflector}


def export_design(design: BoxDesign, output_dir):
    """Write assembly STEP, per-component STL and parameter manifest."""
    import cadquery as cq

    parts = build_components(design)
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=True)
    assembly = cq.Assembly(name="solar_box_cooker")
    colors = {"insulation": (0.65, 0.45, 0.25),
              "absorber": (0.12, 0.12, 0.12),
              "glass": (0.55, 0.80, 0.95),
              "reflector": (0.80, 0.82, 0.85)}
    for name, part in parts.items():
        assembly.add(part, name=name, color=cq.Color(*colors[name]))
        cq.exporters.export(part, str(root / f"{name}.stl"))
    assembly.save(str(root / "solar_box_cooker.step"))
    manifest = {"parameters_mm_except_angle_deg": asdict(design),
                "aperture_area_m2": design.aperture_area_m2,
                "cavity_volume_m3": design.cavity_volume_m3,
                "outer_box_dimensions_mm": design.outer_dimensions_mm,
                "component_volumes_mm3": {
                    name: part.val().Volume() for name, part in parts.items()
                }}
    (root / "design.json").write_text(json.dumps(manifest, indent=2)+"\n",
                                     encoding="utf-8")
    return root
