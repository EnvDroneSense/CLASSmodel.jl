# Source versions

This page compares the CLASS versions that are related to this package. It shows where CLASSmodel.jl has a feature, where it differs, and where it has no feature.

The tables are grouped by topic. The list [Differences that change results](#Differences-that-change-results) is ranked by effect. For the behaviour that can surprise a user, see [Known limits](limits.md).

## The versions

| Version | Language | Role in this package | Licence |
|:--|:--|:--|:--|
| [modelpy](https://github.com/classmodel/modelpy) | Python | Source. The mixed layer, surface layer, radiation, land surface (Jarvis-Stewart and A-Gs) and shallow cumulus follow it. The results agree to round-off in the cases of the test suite. | GPL-3 |
| [modelgui](https://github.com/classmodel/modelgui) | C++ (Qt) | Source. The gas-phase chemistry of 22 species and 28 reactions, the cumulus link to the radiation, the diurnal cycle of the surface fluxes and the soil and surface presets follow it. | GPL-3 |
| MXLCH | Fortran | Source. The sea surface option, the form of the A-Gs minimum conductance and the reaction table follow it. | No licence file found in the folder |
| [class-web](https://github.com/classmodel/class-web) | TypeScript | For comparison only. The module header and the README do not list it as a source. | GPL-3.0-only |
| CLASSmodel.jl | Julia | This package. | GPL-3.0-or-later |

CLASSmodel.jl keeps the copyright of the CLASS authors. See the licence section of the README.

The comparison was made on 2026-12-06 by reading the sources. Only the Julia code was run.
Statements about a difference in results come from earlier runs of the versions and are marked as such.

**Cell values.** *yes*, *no*, *partial* (a part of the feature) and *different* (the feature
exists with another equation, default or unit). *not checked* means that the source did not prove
the cell. For class-web only the model package was read, not the web application.

## Core model

| Feature | modelpy | modelgui | MXLCH | class-web | CLASSmodel.jl |
|:--|:--|:--|:--|:--|:--|
| Mixed layer: theta, q | yes | yes | yes (q in g kg-1) | yes | yes |
| Mixed layer: CO2 | yes | yes | yes | no | yes |
| Mixed layer: wind | yes | yes | yes | yes (fixed `fc`) | yes |
| Passive scalar | no | yes | yes (species `INERT`) | no | different: species `Inert` |
| Several species in the layer | no | yes (22) | yes | no | yes, any list |
| Entrainment closure with `beta` | yes | yes | yes | yes | yes |
| Encroachment | no | yes | yes | no | yes |
| Shear term | yes | yes | yes | no | yes |
| Fixed free troposphere | yes | yes | yes | no | yes |
| Subsidence | yes | yes | yes | yes | yes |
| Radiative divergence `dFz` | yes | yes | different: `DeltaF`, `Rdistr` | no | yes |
| Large-scale advection | yes: all | yes: all, also scalar | partial: theta, q | partial: theta, q, u, v | yes: all, also species |
| Advection of the free troposphere | no | no | yes | no | no |
| Lapse rate, one value | yes | yes | yes | yes | yes |
| Lapse rate in segments | no | no | partial: theta, two segments | yes | yes: theta, q, CO2, u, v |
| Geostrophic wind as input | no | no | yes | no | no |
| Pressure at `h` and LCL | linear | exponential | exponential | linear (RH), exponential (LCL) | linear |
| Time stepping | fixed `dt`, 60 s | fixed, 60 s | fixed `dtime`; 2 s cap with chemistry | fixed `dt`, 60 s | fixed `dt`, 60 s |

## Surface

| Feature | modelpy | modelgui | MXLCH | class-web | CLASSmodel.jl |
|:--|:--|:--|:--|:--|:--|
| Surface layer, Monin-Obukhov | yes | yes | yes | no | yes |
| Jarvis-Stewart | yes | yes | yes | no | yes |
| A-Gs, C3 and C4 | yes | yes | yes | no | yes |
| A-Gs parameters as input | no | no | not checked | no | yes (`AGsParameters`) |
| Soil | two layers | two layers | two layers | no | two layers |
| Sea surface | no | yes | yes | no | yes |
| Presets: soil and surface | no | yes | partial: case files | no | yes |

## Radiation and clouds

| Feature | modelpy | modelgui | MXLCH | class-web | CLASSmodel.jl |
|:--|:--|:--|:--|:--|:--|
| Radiation | yes | yes | yes | no | yes |
| Clouds in radiation | partial: `cc` input, shortwave | partial: `cc` input; 0 with `sw_cu` and no `sw_curad` | partial: `cc` input, shortwave | no | partial: `cc` input, shortwave |
| Aerosol shortwave forcing | no | no | yes | no | no |
| Shallow cumulus | yes | yes | different: 30 passes, factor `ca` | no | yes |
| Cloud cover from cumulus (`sw_curad`) | no | yes (`cc = 2 ac`, no limit) | no | no | yes (`min(2 ac, 1)`) |

## Chemistry

| Feature | modelpy | modelgui | MXLCH | class-web | CLASSmodel.jl |
|:--|:--|:--|:--|:--|:--|
| Chemistry scheme | no | yes, fixed | yes, from a file | no | yes |
| Number of species | 0 | 22 | 26 or 29, by file | 0 | 22 by default, any number |
| Photolysis | no | yes | yes | no | yes |
| Constant chemistry state | no | yes | yes | no | yes |
| Reactions as input (custom scheme) | no | not checked | yes, from a file | no | yes (`Reaction`) |
| Larger schemes (OP3, MOZART) | no | no | yes | no | no, but a user can enter one |
| Species sources and deposition | no | partial: constant, sine, sun | yes, six functions | no | yes (`wC`) |
| Biogenic emission, SOA | no | no | yes | no | no |
| Production and loss output | no | no | yes | no | no |

## Fluxes

| Feature | modelpy | modelgui | MXLCH | class-web | CLASSmodel.jl |
|:--|:--|:--|:--|:--|:--|
| Constant | yes | yes | yes | yes | yes |
| Sine | no | different: sine for all time | yes, window and offset | no | different: window, zero outside |
| Cosine, block | no | no | yes | no | yes |
| Table | no | no | no | yes, hourly | yes (`Interpolated`) |
| Solar elevation (`Sun`) | no | partial: species only | no | no | yes, all fluxes |
| Deposition | no | no | partial: species | no | yes, species and CO2 |

## Input and output

| Feature | modelpy | modelgui | MXLCH | class-web | CLASSmodel.jl |
|:--|:--|:--|:--|:--|:--|
| Input validation | no (only `ls_type`) | not checked | partial: stops and warnings | yes, JSON schema | yes (`validate`) |
| Input metadata (title, unit, range) | no | not checked | no | yes | yes (`input_info`) |
| Output variables | about 67 | with name, unit, text | text files | 22 | 70 and the species (92 by default) |
| Output metadata | no | yes | no | yes | yes (`variable_info`) |
| Fire plume diagnostic | no | no | no | yes | no |

## Tooling

| Feature | modelpy | modelgui | MXLCH | class-web | CLASSmodel.jl |
|:--|:--|:--|:--|:--|:--|
| Interface | script | GUI (Qt) | CLI with namelist | web app and CLI | package API only |
| API style | attributes of an input object | GUI | namelist file | JSON config | `ModelInput` with keywords; `run_model`; `init_model` and `step!` |
| Tests and references | none found | none found | example output | test files | test suite with a reference test against modelpy, Aqua and JET |

The cells marked *not checked* are cells that the source did not prove: the A-Gs parameters of
MXLCH, the reaction switches of modelgui, the validation and input metadata of modelgui.
The run time of the versions is not compared.

## Differences that change results

The list is ranked by the size of the effect on results, then by features. The numbers come
from earlier runs.

1. **Cumulus.** The four versions with cumulus use four closures. The pressure and the
   saturation pressure at the layer top differ (modelpy and CLASSmodel.jl: linear and Tetens;
   modelgui and MXLCH: exponential and Clausius-Clapeyron). The floor of the variance differs.
   MXLCH iterates 30 times with a factor 0.5. The mass flux and the cloud core fraction
   differ by up to 100 % between CLASSmodel.jl and modelgui. The LCL height differs by 1.4 %.
2. **Chemistry coefficients.** CLASSmodel.jl follows the 28 reactions of modelgui. The
   photolysis rate r01 differs from MXLCH. The rate coefficients of the other reactions were not
   compared with MXLCH here.
3. **Land surface at step 1.** `ustar` differs by 18 % and `H` by 13 to 15 % between
   CLASSmodel.jl and modelgui. The cause is not analysed. A-Gs uses `w2` for the water stress
   (modelgui uses `wg`) and has the extra input `c_beta`.
4. **Cloud cover with cumulus.** modelgui sets `cc = 0` in radiation and chemistry when `sw_cu`
   is on and `sw_curad` is off. CLASSmodel.jl uses the input `cc`. modelgui sets
   `cc = 2 ac` with no limit (it reached 2.13). CLASSmodel.jl limits it to 1.
5. **Units.** The CO2 flux `wCO2` is in mg CO2 m-2 s-1 in CLASSmodel.jl and in ppm m s-1 in
   modelpy. MXLCH uses g kg-1 for `q` and hPa for pressure.
6. **Sine flux.** modelgui continues the sine for all time, so the flux is negative after the
   half period. MXLCH and CLASSmodel.jl give zero outside the window.
7. **Encroachment.** CLASSmodel.jl needs `beta = 0`, `dtheta = 0`, `dq = 0`, `gammatheta > 0`
   and no `sw_cu`. modelgui tests only the virtual jump and has an open bug for `dtheta = 0`
   with `beta = 0`. modelpy and class-web have no encroachment.
8. **A-Gs `fmin`.** modelpy and modelgui have a wrong bracket in `fmin`. MXLCH and CLASSmodel.jl
   have the right form. The effect is 3e-11 or less.
9. **Time step with chemistry.** MXLCH caps the step at 2 s. CLASSmodel.jl makes four
   Gauss-Seidel passes with no convergence test. Keep `dt` at 60 s or less.
   See [Known limits](limits.md).
10. **Small constants.** The surface-layer functions use `pi = 3.14159265`, as modelpy.
    class-web uses other constants for the saturation pressure and for `cp`.

## Features that CLASSmodel.jl does not have

MXLCH: advection of the free troposphere, geostrophic wind input, aerosol shortwave forcing,
biogenic emission and SOA, production and loss output, the schemes OP3 and MOZART.
class-web and modelgui: the fire plume, an output interval, profiles of `p`, `rho`, `T` and
`Td`, flux profiles, CSV export and a GUI. CLASSmodel.jl gives the corner points of the
profiles of theta and q only, see [`mixed_layer_profile`](@ref).

## Features that only CLASSmodel.jl has, or has in the widest form

- `Sun` for heat and moisture, `Deposition` for CO2 and any species, `Interpolated` for any flux.
- Lapse-rate segments for CO2, u and v.
- A species list as input, and reactions with checks.
- The `step!` API and a free number type.
- Input and output metadata with ranges.
