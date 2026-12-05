# Reference case

Run `python benchmarks/reference_case.py` after installing `.[web]`. Generates CSV, JSON and a PNG in results/benchmark. The 600 × 600 × 250 mm geometry is the selected illustrative case. Three-hour clear-sky Iringa-area scenario, starting at 11:00 EAT on 4 December 2026. Loaded and empty cases, same thermal assumptions otherwise. Compare baseline and finer optical/time resolution; compare final temperatures at the reported end times (which can differ if boiling stops a run). These are synthetic numerical benchmarks, not measured data or experimental validation.

Receiver phase and resolution audit: `python benchmarks/receiver_resolution_case.py` runs both experiments with the frozen parameter center and prescribed absorber; exports signed probe/gradient errors, temperature-regime metrics, contact factorial and independent numerical resolution comparisons to `results/receiver_resolution`. Not independent validation.

Spatial heat pathway audit: `python benchmarks/receiver_pathways_case.py` compares signed control-volume heat flows, enthalpy closure and probe metrics on two meshes for baseline and the previously inspected contact scenario. Outputs JSON, CSV tables and Figentra figures in `results/receiver_pathways`.

Fin geometry sensitivity: `python benchmarks/receiver_geometry_case.py` evaluates seven geometry scenarios crossed with two fixed contact assumptions and a prespecified mesh-refinement subset. JSON, CSV and Figentra plots are exported to `results/receiver_geometry`.

Robust design screen: `python benchmarks/receiver_design_case.py` runs 15 discrete candidates across both absorber profiles and both contact conditions. Reuses matching `results/receiver_geometry/report.json` cases if available; outputs scenario/candidate/refinement CSV, JSON and Figentra Pareto projection under `results/receiver_design`.

Shortlist verification: `python benchmarks/receiver_forward_case.py` evaluates baseline and A/B/C in both boundary modes, two source profiles, two contact assumptions and two meshes; exports objective summaries, paired scenario comparisons, mesh differences, full trajectories and Figentra figure under `results/receiver_forward`.

Discharge diagnostic: `python benchmarks/receiver_discharge_case.py` evaluates 20 probe-initialized/charge-restart scenarios, two source cooking protocols, two contact assumptions, baseline and candidate B, and load heat-transfer sensitivity. Exports full event and energy ledgers, temperature comparison, threshold times, summary CSV and figures in `results/receiver_discharge`.

Discharge sensitivity: `python benchmarks/receiver_discharge_assessment_case.py` runs 44 baseline receiver scenarios and fine-mesh checks, exporting paired common-support RMSE, phase residuals, initialization differences, energy and figures under `results/receiver_discharge_assessment`.

Discharge parameter assessment: `python benchmarks/receiver_discharge_identifiability_case.py` evaluates the 15-point grid, range-scaled local SVD, separate and joint grid selections, and 24 no-refit comparison rows across two meshes and two initialization modes. Exports JSON/CSV and figures under `results/receiver_discharge_identifiability`.
