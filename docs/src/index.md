```@meta
CurrentModule = CLASSmodel
```

# CLASSmodel

CLASS, the Chemistry Land-surface Atmosphere Soil Slab model, is a mixed-layer model of the
convective boundary layer coupled to a land surface. This package is a Julia implementation of
CLASS that combines features of three codes:

- [modelpy](https://github.com/classmodel/modelpy), the Python version: the mixed layer, surface
  layer, radiation, land surface (Jarvis-Stewart and A-Gs) and shallow cumulus. The results agree
  with modelpy to round-off in the cases of the test suite.
- [modelgui](https://github.com/classmodel/modelgui), the C++ model of the CLASS GUI: the gas-phase
  chemistry of 22 species and 28 reactions, the cumulus link to the radiation, the diurnal cycle
  of the surface fluxes and the soil and surface presets.
- MXLCH, the Fortran version with chemistry: the sea surface option and the form of the A-Gs
  minimum conductance. It is also the reference for the reaction table.

The page [Known limits](about/limits.md) lists where the model keeps the behaviour of a source. The page [Source versions](about/sources.md) compares the sources by feature.

## Contents

| Section | Pages |
|:--|:--|
| Using the model | [Running the model](using/running.md), [Inputs](using/inputs.md), [Outputs](using/outputs.md) |
| Model description | [Switches](model/switches.md), [Flux shapes](model/fluxes.md), [Species and chemistry](model/chemistry.md) |
| Reference | [API](reference/api.md) |
| About | [Known limits](about/limits.md), [Source versions](about/sources.md) |

## Quick start

```@example quickstart
using CLASSmodel

x = ModelInput(; runtime = 12 * 3600, dt = 60)   # the default case: a dry, growing mixed layer
out = run_model(x)
(h = out.h[end], theta = out.theta[end], q = out.q[end])
```
