```@meta
CurrentModule = CLASSmodel
```

# CLASSmodel

CLASSmodel.jl is a Julia implementation of CLASS, the Chemistry Land-surface Atmosphere Soil Slab model. CLASS is a mixed-layer model of the convective boundary layer, coupled to a land surface.

This page shows the sources of the package and the pages of the manual. The [First run](using/tutorial.md) page shows how to run the model.

## Sources

The package combines features of three CLASS codes.

| Source | Language | What the package takes from it |
|:--|:--|:--|
| [modelpy](https://github.com/classmodel/modelpy) | Python | The mixed layer, surface layer, radiation, land surface (Jarvis-Stewart and A-Gs) and shallow cumulus. The results agree with modelpy to round-off in the cases of the test suite. |
| [modelgui](https://github.com/classmodel/modelgui) | C++ | The gas-phase chemistry of 22 species and 28 reactions, the cumulus link to the radiation, the diurnal cycle of the surface fluxes, and the soil and surface presets. |
| MXLCH | Fortran | The sea surface option and the form of the A-Gs minimum conductance. It is also the reference for the reaction table. |

[Known limits](about/limits.md) lists where the model keeps the behaviour of a source. [Source versions](about/sources.md) compares the sources feature by feature.

## Pages

| Section | Page | Read it to |
|:--|:--|:--|
| Using the model | [First run](using/tutorial.md) | Run the model and read the result in five steps. |
| | [Running the model](using/running.md) | Run in one call, run step by step, or stop a run early. |
| | [Inputs](using/inputs.md) | Find every input field, its unit and its default. |
| | [Outputs](using/outputs.md) | Find every output column and read a profile. |
| Model description | [Switches](model/switches.md) | Switch on the components of the model. |
| | [Flux shapes](model/fluxes.md) | Give a surface flux that changes in time. |
| | [Species and chemistry](model/chemistry.md) | Set the species and the reactions. |
| Reference | [API](reference/api.md) | Look up every exported name and see which parts are stable. |
| About | [Known limits](about/limits.md) | Find the places where the model can surprise you. |
| | [Source versions](about/sources.md) | Compare CLASSmodel.jl with the other CLASS codes. |
