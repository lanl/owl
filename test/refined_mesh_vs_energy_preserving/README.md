Two experiments that compare the free-surface methods of `OWL` with exact solutions of Lamb's problem.

| Script | Experiment | Output |
|---|---|---|
| `error_vs_sampling.py` | Flat surface, 20 S wavelengths from the source, 6 to 13 grid points per S wavelength; computed from the stencils, without running `OWL` | `error_vs_sampling.png` |
| `lamb_30deg.py` | Surface tilted by 30 degrees, 8.7 grid points per S wavelength; modeled with `owl_modeling2` | `lamb_30deg.png` |

| Legend | Free-surface method |
|---|---|
| Refinement | `free_surface_method = refined-mesh`, `free_surface_dz_refine = 4` |
| Energy conserving | `free_surface_method = energy-preserving` |
| Summation-by-parts FD | Stencils of [Prochnow et al. (2017)](https://github.com/ooreilly/sbp); not in `OWL` |

```bash
python error_vs_sampling.py
python lamb_30deg.py [path of owl_modeling2]
```
