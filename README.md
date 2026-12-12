# CLASSmodel

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://EnvDroneSense.github.io/CLASSmodel.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://EnvDroneSense.github.io/CLASSmodel.jl/dev/)
[![Build Status](https://github.com/EnvDroneSense/CLASSmodel.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/EnvDroneSense/CLASSmodel.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/EnvDroneSense/CLASSmodel.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/EnvDroneSense/CLASSmodel.jl)

A Julia implementation of CLASS, the Chemistry Land-surface Atmosphere Soil Slab model: a mixed-layer model of the convective boundary layer coupled to a land surface. It combines features of three CLASS codes:

- [modelpy](https://github.com/classmodel/modelpy), the Python version: the mixed layer, surface layer, radiation, land surface (Jarvis-Stewart and A-Gs) and shallow cumulus. The results agree with modelpy to round-off in the cases of the test suite (the CHANGELOG lists the fixes that change a result).
- [modelgui](https://github.com/classmodel/modelgui), the C++ model of the CLASS GUI: the gas-phase chemistry of 22 species and 28 reactions, the cumulus link to the radiation, the diurnal cycle of the surface fluxes and the soil and surface presets.
- MXLCH, the Fortran version with chemistry: the sea surface option and the form of the A-Gs minimum conductance. It is also the reference for the reaction table.

It needs Julia 1.10 or later.

## Installation

```julia
using Pkg
Pkg.add("CLASSmodel")
```

## Usage

```julia
using CLASSmodel

x = ModelInput(; runtime = 12 * 3600, dt = 60, sw_rad = true, sw_sl = true, sw_ls = true)
out = run_model(x)       # a NamedTuple of vectors, also a table (Tables.jl)
out.h[end]               # boundary layer height at the end of the run [m]
```

Switch on the chemistry with `sw_chem = true`. The mixing ratios of the 22 species (`out.O3`, `out.NO2`, ...) are in ppb.

```julia
x = ModelInput(; runtime = 3600, sw_chem = true)
out = run_model(x)
out.NO2[end], out.phi[end]
```

A flux of a step, such as a `Sine` flux, is taken at the end of the step.
`init_model` and `step!` advance the model one time step at a time. `input_info` and `variable_info` give the title, unit and symbol of each input and output. See the [documentation](https://EnvDroneSense.github.io/CLASSmodel.jl/stable/) for the switches, the output variables, their units and the parts of the API that are stable.

The [known limits](https://EnvDroneSense.github.io/CLASSmodel.jl/stable/about/limits/) page lists
the places where the model keeps the behaviour of modelpy or the C++ code and can surprise a user.

## Citing

If you use CLASSmodel.jl, cite it with the data in [CITATION.cff](CITATION.cff), and cite the
CLASS model: Vilà-Guerau de Arellano, J., van Heerwaarden, C. C., van Stratum, B. J. H., and
van den Dries, K. (2015), *Atmospheric Boundary Layer: Integrating Air Chemistry and Land
Interactions*, Cambridge University Press.

To change the code, read [CONTRIBUTING.md](CONTRIBUTING.md).

## Licence

GPL-3.0-or-later, the licence of CLASS, modelpy and modelgui. The copyright of the CLASS authors (Meteorology and Air Quality section, Wageningen University and Research centre; Jordi Vila-Guerau de Arellano, Chiel van Heerwaarden, Bart van Stratum, Kees van den Dries) is kept. See [LICENSE](LICENSE).
