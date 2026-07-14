# Scientific visualizations

The scientific commands generate dependency-free SVG alongside their typed
JSON/CSV outputs. SVG is used because it is machine-validatable, scalable, and
can be embedded directly in HTML without a plotting runtime. Every file has an
accessible title, description, and metadata element stating the physical
quantity and units.

| Command | Automatic output | Meaning |
|---|---|---|
| `path` | `<out>_path_visualization.svg` | Continuously unwrapped XY/XZ path projections, energy profile and selected TS markers |
| `diffusion` | `<out>_diffusion_visualization.svg` | Principal-direction glyph, normalized principal diffusivities, effective dimension and winding rank |
| `diffusion --validate-with-kmc` | `<out>_uncertainty_visualization.svg` | Analytical versus kMC diagonal tensor estimates and run-bootstrap 95% intervals |
| `mixture` | `<out>_separation_visualization.svg` | Maxwell--Stefan, framework-only and Onsager flux magnitudes plus distinct selectivity definitions |
| `mixture` | `<out>_upgrade_visualization.svg` | L0--L6 ladder, current/recommended level, triggered rules, cost and expected resolution |
| `direct-transport` | `<out>_direct_transport_visualization.svg` | Signed repeated-run flux intervals, transport-matrix heatmap and direct flux selectivity |

The mixture plot deliberately labels its bars as magnitudes because component
sign is already tied to the supplied chemical-potential-gradient convention in
the CSV. The direct-transport plot retains signed flux and draws a zero axis.
Transport-matrix heatmaps use blue for nonnegative and red for negative entries.

Visualizations never substitute for the typed results: exact numbers,
uncertainties, availability states, force-field provenance, and upgrade reasons
remain in JSON/CSV. A failed SVG write makes the scientific command fail rather
than silently dropping a requested deliverable.

The unit and CLI tests check automatic output creation, scientific labels,
unavailable/zero-direction behavior, XML escaping, and XML well-formedness in
the Release gate when `xmllint` is available.

