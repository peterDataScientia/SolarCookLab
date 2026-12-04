"""Command-line interface."""
import argparse
from . import __version__
from .geometry import BoxDesign, export_design


def main(argv=None):
    parser = argparse.ArgumentParser(prog="solarcooklab")
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    design = commands.add_parser("design", help="Generate parametric CAD files")
    defaults = BoxDesign()
    for name in ("length", "width", "height", "insulation", "glass",
                 "absorber", "reflector_thickness", "reflector_angle"):
        design.add_argument("--"+name.replace("_", "-"), type=float,
                            default=getattr(defaults, name))
    design.add_argument("--glazing-layers", type=int, choices=[1,2], default=1)
    design.add_argument("--glazing-gap-mm", type=float, default=12.)
    design.add_argument("--output", default="results")
    args = vars(parser.parse_args(argv))
    args.pop("command")
    output = args.pop("output")
    try:
        root = export_design(BoxDesign(**args), output)
    except (ValueError, ImportError, RuntimeError) as exc:
        parser.error(str(exc))
    print(f"CAD files exported to {root.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
