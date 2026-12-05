# SolarCookLab

Python toolkit for parametric solar box cooker design and thermal simulation.

**Status:** early development (0.7.2.dev0). CAD, material reference data, preliminary optical and lumped thermal modelling; not validated for engineering predictions.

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

## Web Studio

The interactive browser UI uses the same CadQuery geometry engine as the CLI. It supports parametric dimensions, component visibility, 3D rotation and zoom, and a STEP/STL/JSON ZIP export. The materials panel shows sourced reference/proxy properties in SI units. ZIP exports include property-level provenance and CAD-based mass and heat-capacity estimates. These are not validated product properties or thermal predictions. See [materials methodology](docs/materials.md).

Run in a hosted environment with:

```bash
python -m pip install -e ".[web]"
streamlit run streamlit_app.py
```

For Streamlit Community Cloud, choose this repository, branch main, entry point streamlit_app.py, and Python 3.12. The root requirements.txt installs third-party dependencies; the Streamlit entry point imports directly from the current checkout's src directory to avoid stale installed wheels after source updates. If an existing Cloud process has already imported an old package, reboot the app from Manage app. Python 3.12 is the tested version; other versions are not verified. Hosted runtime itself has not been independently verified.

The solar radiation panel estimates position, clear-sky or manual DNI/DHI, direct shading, reflector interception and transmitted aperture power. See [optical model and limitations](docs/radiation.md).

The thermal simulation panel integrates a lumped heat-transfer model using the optical time profile, with CSV and metadata export, sensible heating and a boiling stop event. See [thermal model assumptions](docs/thermal.md).

Single or double glazing can be selected in the UI or with `solarcooklab design --glazing-layers 2 --glazing-gap-mm 40`. See [glazing assumptions](docs/glazing.md).

The design optimization panel searches fixed reflector tilt and rear azimuth, compares single/double glazing and user-selected gaps, and visualizes representative specular rays. See [optimization methodology](docs/optimization.md).

Double glazing now defaults to temperature-dependent [horizontal natural convection](docs/convection.md), with legacy constant-Nu comparison and screening flags.

Portable scientific projects support time-dependent aperture power, ambient temperature and wind, project-local custom materials, and sequential stages. See [project workspace](docs/projects.md).

The CAD viewer retains the original perspective camera, interactive rotation, coordinate axes, component visibility and glass opacity, with a white background and distinct material colors. Browser PNG export uses the Figentra 130:100 aspect ratio (3120 × 2400 pixels), bold DejaVu Sans typography, bracketed units and centered legend. WebGL PNG pixel dimensions do not guarantee DPI metadata or automatic content cropping. CAD geometry and physics are unchanged.

Scientific plots and engineering sheets use the released Figentra 0.1.2 package. The publication ZIP exports PNG at 600 dpi and PDF/SVG vector files. Interactive CAD and ray paths remain WebGL browser PNG exports. Engineering sheets derive from the current parametric rectangular geometry; no fabricated hardware or temperature contours.

Optional sensible storage slabs support project schedules, actual CAD volume, finite-volume conduction and day/evening comparisons. See [storage documentation](docs/storage.md).

Removable nighttime cover adds a stage-specific thermal mass and heat-loss pathway, CAD export, and four-case TES/cover comparison. See [cover methodology](docs/cover.md).

Integrated bounded thermal design grid supports mass constraints, optional user-priced raw material budgets and screened Pareto tradeoffs. See [methodology](docs/integrated_optimization.md).

Optional PCM enthalpy storage supports custom effective module properties, phase-dependent conduction, liquid-fraction diagnostics and equal-mass synthetic benchmarks. See [PCM methodology](docs/pcm.md).

PCM enhancement sensitivity supports conductivity, transition midpoint and thickness search against equal-mass sensible references. See [methodology](docs/pcm_enhancement.md).

Validation workspace includes published observations, time-aligned error metrics and ASAE-inspired numerical cooking-power screening. See [methodology](docs/validation.md).

Folaranmi 2013 approximate thermal reconstruction and frozen-factor day-held-out benchmark: [methodology](docs/folaranmi.md).

Multi-condition model assessment: [methodology](docs/model_assessment.md).

Separate concentrated finned PCM receiver: [methodology](docs/finned_receiver.md), including prescribed-boundary phase residuals, contact scenarios, numerical resolution, spatial heat-flow, fin geometry sensitivity and robust multi-objective design screen and solar forward shortlist verification (v0.8.9), and [thermal discharge and cooking diagnostic](docs/finned_receiver.md#thermal-discharge-and-cooking-diagnostic-v090) (v0.9.0), followed by [discharge model assessment](docs/finned_receiver.md#thermal-discharge-model-assessment-v091) (v0.9.1) and [discharge parameter identifiability and transfer](docs/finned_receiver.md#discharge-parameter-identifiability-and-transfer-v092) (v0.9.2).

## Roadmap

1. Parametric CAD geometry and export.
2. Material properties and solar radiation.
3. Transient thermal model with energy conservation tests.
4. Published experimental benchmark validation.
5. Mesh generation and CFD.
6. Desktop visualization and optimization.

The present model omits structural outer cladding, seals, hinges, glazing frame and cooking vessel. It is not a manufacturing drawing. STL files represent separate material regions, not a CFD-ready mesh. The license for SolarCookLab itself remains to be selected by the repository owner; third-party dependencies retain their own licenses.
