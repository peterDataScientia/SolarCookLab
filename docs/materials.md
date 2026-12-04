# Thermophysical materials database v0.1.0

Nine reference materials, covering the four existing CAD components. Each populated property has its source URL, basis, status and SI unit. A reference value refers to the specific reported material; representative denotes a selected midpoint of a reported interval; proxy denotes transfer from a different grade, surface or product. None denotes not supplied, not zero.

Bulk density, conductivity and specific heat are constant reference values, not temperature-dependent models. Optical values refer to specific solar bands or measurement conditions; longwave emissivity is separate. Do not assume hemispheric reflectance is the fraction redirected to the aperture. The soda-lime optical data refer to 4 mm glazing. The borosilicate and coatings use independent optical references. Verify actual material specification and temperature, moisture, surface finish, and safety before predictive use. No maximum service temperature or food-contact suitability is certified.

Mass = CAD solid volume in mm³ × 10⁻⁹ × density. Heat capacity = mass × cp. These omit cladding, hinges, fasteners, coating mass and pot. Insulation is represented as a single homogeneous solid. Thermal diffusivity = k/(rho cp).

The library is not an experimental validation of the cooker. A subsequent solver must check required properties, explicitly handle missing values and document boundary conditions. Sources are embedded in materials.py and exported per property.
