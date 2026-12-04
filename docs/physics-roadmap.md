# Physics roadmap

The CAD module is independent of the future simulation modules. Use SI units internally for physics and explicitly convert millimetres at the CAD boundary.

The first thermal model will have glass, absorber, internal air, vessel and water nodes. For each node, solve dU/dt = sum(Q_in) - sum(Q_out). Pairwise exchanges must be antisymmetric to conserve energy. Solar inputs should distinguish direct, diffuse and reflected radiation and avoid double-counting optical power. Exterior losses should include convection, radiation and conduction. Material properties and boundary conditions must have units and provenance.

Verification: zero-input equilibrium, energy conservation in an isolated system, analytical single-node limiting case, time-step tolerance sensitivity.

Validation: independent published heating and stagnation data with measured irradiance, ambient temperature, wind, geometry and materials. Report uncertainty, errors and assumptions. Do not claim CFD or validated predictive accuracy until demonstrated.
