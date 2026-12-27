# Saxena 2026 — source-level forensic re-audit

Date: 2026-12-27. Supplements SAXENA_FINAL_AUDIT.md; does not invalidate its descriptive error metrics, but clarifies their interpretation. Source: published PDF DOI 10.1016/j.seta.2026.105168 and supplementary document.

## 1. Direct source verification

Independently reopened the original PDF with PyMuPDF. Fig. 3a page 6 has 36 data markers (nine per day, 0–120 min). Recomputed temperatures from hollow-circle centers and the major y-axis ticks. Maximum absolute deviation from the repository CSV = 0.000761 °C (coordinate arithmetic only; not instrument measurement accuracy). Data marker sequence numbers: 75–91, 97–113, 117–133, 137–153, step 2. Calibration uses tick sequence numbers 207/223, 372/388, 549/565 (20/100 °C), and 713/727 (30/100 °C). Fig. 3a time grid is visually confirmed. No raw instrument data supplied. Supplement describes food cooking trials, not raw benchmark time series. The paper states that data are available on request.

## 2. Exact published load normalization, not assumed area

Table 1 specifies water specific thermal load S = 10,470 J/(K m²); Appendix A defines useful heat using water. Use S directly with Table 2 printed COR values, rather than estimating aperture from water mass. Equations:
- Tinf = Ta + G COR
- tau = S COR / a / 60 (minutes)
- heating time = tau ln[(Tinf-50)/(Tinf-95)]
- retention time (conditional on GD=0) = tau ln[(95-Ta)/(85-Ta)]

| Day | Tmax reproduced (°C) | Table 2 Tmax | Heating at S=10470 (min) | Published theoretical (min) | Implied S from published heating |
|---|---:|---:|---:|---:|---:|
| 1 |137.8925|137.8|78.6073|86.7|11547.90|
| 2 |130.0320|130.0|77.9274|85.9|11541.16|
| 3 |139.6941|139.7|78.0976|86.4|11583.05|
| 4 |129.7920|129.8|77.5935|85.8|11577.33|

Tmax agreement is within 0.093 °C using printed COR. Heating RMSE 8.1445 min; zero-GD retention RMSE 1.9199 min. Mean implied heating S = 11562.36 J/(K m²), approximately 10.43% higher than Table 1. The source does not state this larger normalization; this is a reverse calculation, not a confirmed author input.

## 3. Independent reconstruction of the published red exponential curves

Extracted 1000 vertices per plotted fitted curve, separate from hollow markers (red path sequence pairs 93/94, 115/116, 135/136, 155/156). Calibrated y from above and x from curve endpoints (0–120 min). SciPy curve_fit on T(t)=Tinf+A exp(-kt) with t in seconds. Fit residual SD ~0.016–0.017 °C, reflecting PDF vector plotting precision, not experimental error.

For the continuous model, b=S k, a=b(Tinf-Ta)/G. At tabulated S=10470, the reconstructed a and b do not match Table 2 in magnitude, although their ratio approximately matches COR. Finite-step averaging and printed precision are minor caveats.

| Day | k (1/s) | Tinf (°C) | a at S=10470 | b at S=10470 | Table 2 b | Implied S=b_table/k |
|---|---:|---:|---:|---:|---:|---:|
|1|0.000138174|138.524|0.196450|1.446680|1.586|11478.30|
|2|0.000160692|130.537|0.202954|1.682444|1.843|11469.16|
|3|0.000134646|140.773|0.189403|1.409740|1.545|11474.56|
|4|0.000161620|130.636|0.204853|1.692166|1.854|11471.32|

All four independently recovered scale discrepancies are consistent (Table 2 a and b are approximately 9.3–9.6% larger than those implied by Table 1 load and the published fitted curves). This is not explained simply by COR rounding. Exact origin is unresolved: loading, effective area, normalization convention, unpublished details, or a numerical/reporting discrepancy are possibilities; none is proven.

## 4. Diagnostic sensitivity, not an independently validated model

Using S=11550 J/(K m²) as a single post-hoc diagnostic scale and printed COR:
- Heating RMSE compared to theoretical Table 2: 0.1631 min.
- Retention RMSE compared to theoretical Table 2, conditional on GD=0: 0.1063 min.
- Pooled same-day temperature RMSE compared to 32 noninitial Fig. 3a markers: 0.9469 °C.
- This corresponds to an effective aperture of 0.34776 m² if water mass and heat capacity are held fixed (not a verified physical area).

This near-match is a diagnostic consistency result only. It explains why the earlier assumed steel-pot thermal capacity improved reconstruction: it increases the effective thermal-capacity-to-area ratio. It DOES NOT establish that actual pot thermal mass explains the discrepancy. The prior cross-day score of 1.465 °C remains a conditional empirical transfer score for the water+pots sensitivity case, not external validation.

## 5. Implications for SolarCookLab

- PASS: source marker extraction; analytic formula implementation; approximate reproduction of published COR-based response and theoretical outputs under disclosed scale assumptions.
- NOT established: exact reproduction of the published parameter derivation using the published loading, actual pot mass, effective aperture, cooling irradiance, or a physics-based TES model.
- Paper provides rock mass, cp, density, conductivity and geometry; Fig. 5 reports separate water/absorber/ambient/irradiance trials and is a promising source of independent temporal targets. The paper does not supply a time-resolved rock internal state in those curves. Establish the recoverable data and identifiability before calibration.
- Recommend asking authors for original temperature/weather data, effective aperture, normalization used to compute Fig. 3b and Table 2, pot mass, and cooling-period irradiance. Preserve existing benchmark scripts and results; do not silently replace the published load by the inferred scale.
