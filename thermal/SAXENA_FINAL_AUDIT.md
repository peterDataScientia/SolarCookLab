# Saxena (2026) final benchmark audit — 2026-12-27

Source: Saxena et al., Sustainable Energy Technologies and Assessments 92, 105168, DOI 10.1016/j.seta.2026.105168. Table 1 and Fig. 3 (p. 6), Table 2 (p. 7), Appendix A (pp. 12–13).

## Scope and status
Four repository scripts and the 36-point Fig. 3a vector-derived CSV were reviewed. Independent arithmetic was recomputed from the current CSV and published Table 2 in JavaScript, rather than importing the Python implementation. The source Table 1, Table 2 and Appendix A were reread. The original PDF vector-coordinate extraction was not independently rerun in this audit; it had previously been performed. All three cited Actions jobs returned success: 52065149562 (pots), 52071234218 (transient), 52071239078 (crossday).

**Decision: accept as an approximate empirical COR benchmark only. Exact reproduction, independent external validation and material-specific TES validation remain unestablished.**

## Harmonized errors
Same-day and cross-day scores below exclude the observed initial temperature (used to initialize each prediction), giving 32 same-day evaluated points and 96 cross-day prediction/observation pairs (12 directed day pairs; not 96 independent observations). Report pooled RMSE as primary; mean daily/pair RMSE shown separately. Calculations use the full idealized mass precision. All temperature errors in degrees C.

| Metric | Water only | Water + pots | Water + pots + lids |
|---|---:|---:|---:|
| Heat capacity (J/K) |4016.64|4348.39|4438.87|
| Same-day pooled RMSE |3.000|0.981|1.003|
| Same-day mean daily RMSE |2.987|0.956|0.998|
| Cross-day pooled RMSE |3.183|1.465|1.484|
| Cross-day mean pair RMSE |3.065|1.406|1.438|
| Cross-day pooled MAE |2.862|1.183|1.248|
| Cross-day maximum absolute residual |5.889|3.123|3.705|
| Cooking-time RMSE vs paper theoretical (min) |7.745|1.282|0.556|
| Retention-time RMSE vs paper theoretical (min) |1.644|0.144|0.292|
| Cooking-time RMSE vs paper experimental (min) |10.709|4.490|2.992|
| Retention-time RMSE vs paper experimental (min) |4.481|2.978|2.570|

The earlier transient script includes the initial zero-error point, which explains its smaller RMSE. It is not directly comparable to the cross-day score. Cross-day transfer uses the source day's published fitted coefficients and the target day's measured median weather and initial temperature. Model configuration has been compared on the same four-day dataset, so it is not a fully untouched validation dataset.

## Essential caveats
- Appendix A Eq. (1) defines useful heat using *water* heat capacity. Its regression slopes/intercepts are empirical, not independently measured optical/loss coefficients. Adding pots while keeping those coefficients fixed changes the original model and is a sensitivity test, not a demonstrated correction of the authors' equations. Idealized pots (0.66350 kg total) and optional lids (0.18096 kg total) assume 1-mm steel, density 8000 kg/m3 and cp 500 J/kg/K; actual masses unverified. Do not interpret the improved match as proof of actual mass.
- The assumed 0.38 m2 effective aperture is approximate: water load normalization implies 0.38363 m2, while rock load normalization using 930 J/kg/K implies about 0.36578 m2. The physical meaning of the effective aperture requires clarification.
- Appendix A Eq. (5) includes cooling-period irradiance GD. Our calculations assume GD=0; this is not verified for the reported tests. Table 2's printed COR is not exactly a/b; the ratio-based Tmax differs from the tabulated theoretical value by about 0.40–0.78 C.
- Fig. 3a temperatures are PDF-vector-derived, not instrument raw measurements. Linear interpolation of the 50–95 C crossing yields durations 86.24, 85.91, 84.73, 85.20 min for days 1–4, versus Table 2 reported experimental 88, 87, 90, 91 min; these are distinct reference targets and must not be conflated.
- Constant median weather forcing and published same-day coefficients are retrospective; neither tests prediction using time-varying forcing nor isolates TES effects. Table 1 gives rock mass 2.47 kg, cp 920–940 J/kg/K, conductivity 1.16 W/m/K and density 3186 kg/m3, but none enter the present empirical COR model as an explicit storage state.

## Next work
Freeze this benchmark. Develop a distinct physical energy-balance model with an explicit storage state. Fig. 5 is described as four additional trials separate from the COR tests; assess recoverable time-varying weather, absorber and water data before fitting, and verify available TES state information and parameter identifiability. Reserve an untouched trial where possible. Do not transfer the Saxena COR coefficients as intrinsic soapstone/granite material properties.
