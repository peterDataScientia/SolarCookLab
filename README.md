# SolarCookLab

Python toolkit for parametric solar box cooker design and thermal simulation.

**Status:** early development (0.1.0.dev0). CAD geometry only; not validated for engineering predictions.

## Quick start

Python 3.12 is the initial recommended environment.

```bash
python -m pip install -e ".[cad,test]"
solarcooklab design --output results
python -m pytest
```

The CLI writes STEP, individual STL files and a JSON design manifest. All dimensions are in millimetres. Box length, width and height refer to the clear cavity; insulation is added outside the cavity and below its floor. The reflector angle is measured above horizontal, opening outwards from the rear rim.

```bash
solarcooklab design --length 600 --width 500 --height 300 --insulation 50 --reflector-angle 60 --output results
```

## Roadmap

1. Parametric CAD geometry and export.
2. Material properties and solar radiation.
3. Transient thermal model with energy conservation tests.
4. Published experimental benchmark validation.
5. Mesh generation and CFD.
6. Desktop visualization and optimization.

The present model omits structural outer cladding, seals, hinges, glazing frame and cooking vessel. It is not a manufacturing drawing. STL files represent separate material regions, not a CFD-ready mesh. The license for SolarCookLab itself remains to be selected by the repository owner; third-party dependencies retain their own licenses.
