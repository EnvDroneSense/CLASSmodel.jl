# Changelog

Notable changes to CLASSmodel.jl, in the spirit of
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Each version uses
these sections, in this order, and leaves out the empty ones:

| Section | Holds |
|:--|:--|
| Breaking changes | What a caller has to change: renamed or removed names, new signatures, new errors |
| Changes to model results | Every change to the numbers a run returns |
| Features | New things a user can do |
| Changes | Other changes a user can notice |
| Fixes | Wrong behaviour corrected, results unchanged |
| Documentation | The README, the docs site and the docstrings |
| Tools and tests | CI, the test suite and maintainer scripts |

An entry outside "Changes to model results" leaves results unchanged.

## [1.0.0] - YYYY-MM-DD

Version 0.3.0 was never tagged or registered: its changes (below) ship with 1.0.0. From
0.2.0, read both sections. The API stability rules are on the API page of the docs.

### Breaking changes

- `soil` and `surface` are renamed to `soil_preset` and `surface_preset` (`surface` collided with
  Makie).
- `PlantType`, `C3` and `C4` are removed. `AGsParameters(C3())` becomes `AGsParameters(:c3)`.
  `AGsParameters` has a new field `c3c4`, and a `plant` whose type differs from `input.c3c4` is an
  `ArgumentError`.
- The output columns `dz` and `zlcl` are renamed to `dz_h` and `lcl`.
- The flux shape `Table` is renamed to `Interpolated`.
- The built-in flux shapes of a `ModelInput{T}` hold numbers of type `T`; `Sun(1)` and
  `Deposition(1)` hold floats. The field `interval` of `Interpolated` has the type of its values.
- `PhysicalConstants.Rv` is removed: the model did not use it.
- `ModelInput` rejects more inputs with an `ArgumentError`: `theta <= 0`, negative `q`, `beta` or
  `ustar`, `alpha` outside [0, 1], `lat` outside [-90, 90]; with `sw_sl`, `z0m` or `z0h` of `0.1 h`
  or more; on land, `LAI`, `Wmax`, `wg`, `b`, `p`, `CGsat`, `C1sat` or `rsmin` of zero or less, negative `a`, `C2ref`,
  `wwilt`, `gD`, `rssoilmin`, `Lambda` or `Wl`, `wsat` outside [0, 1] and `wg > wsat`.
- `ModelInput` rejects duplicate species and species with the name of an output column.
- `ModelInput` rejects inputs without effect: a nonzero `wCO2` with `ls_type = :ags` on land, and
  `sw_curad` without `sw_cu` and `sw_rad`.
- With `sw_chem`, a reaction needs a unique name, finite constants and coefficients, input
  coefficients of at least 1, `A >= 0`, and `B > 0` for `:power`.
- `Sine`, `Cosine` and `Block` need `period > 0`, `Interpolated` needs a value and `interval > 0`,
  and `Deposition` needs `vd >= 0` and is not accepted for `wtheta` and `wq`.
- `run_model` needs `progress_every > 0`, and `init_model` checks the input again, also the
  `Segments` of the lapse rates, whose vectors can be changed after construction.
- `ModelInput` rejects a `q` above the saturation value at `theta` and `Ps`. A value of the wrong
  type, such as `sw_ml = 2`, is an `ArgumentError` that names the field, not an `InexactError`.
- `run_model` throws a `DomainError` when the mixed-layer temperature is not above 0 K (a
  blown-up run, for example `dt` too large for the surface heat flux), and when the CO2 of the
  mixed layer is below -2 times the compensation point with A-Gs. Before, the run ended in a bare
  `DomainError` from a power or from `E1`, or gave `NaN`.
- `run_model` also throws a `DomainError` when the mixed layer reaches the top of the atmosphere
  (no pressure left, for example a shear entrainment that blows up) and when the wind is not
  finite (for example `dt` too large for the surface friction of a thin layer). Before, the run
  ended in a bare `DomainError` from a power in the radiation, or gave `Inf` and `NaN`.
- `ModelInput` rejects a species with `C + dC < 0`.
- `run_model` throws a `DomainError` when the mixed layer becomes thinner than 10 m, for example
  through subsidence at night or the cloud mass flux of a saturated top. Before, `h` went below
  zero and `wstar` threw a bare `DomainError`, or the run gave `NaN` or nonsense.
- The rate constants of `:constant`, `:arrhenius` and `:power` take their units from the order of
  the reaction, the sum of its input coefficients. A custom scheme that scales `A` to compensate
  has to drop the factor.

Renames of this version (old name to new name):

| Old | New |
|:----|:----|
| `soil(name)` | `soil_preset(name)` |
| `surface(name)` | `surface_preset(name)` |
| `Table(values; interval)` | `Interpolated(values; interval)` |
| `AGsParameters(C3())`, `AGsParameters(C4())` | `AGsParameters(:c3)`, `AGsParameters(:c4)` |
| `PlantType`, `C3`, `C4` | removed: use the symbols `:c3` and `:c4` |
| output column `dz` | `dz_h` |
| output column `zlcl` | `lcl` |
| `PhysicalConstants.Rv` | removed (no effect) |

### Changes to model results

- The window of `Sine`, `Cosine` and `Block` is `start < t <= start + period`. A `Block` with
  `start > 0` gives one step less, and adjacent blocks no longer both act at the common time.
- `run_model` no longer loses a step when `runtime / dt` is just below an integer, as in
  `runtime = 0.3, dt = 0.1`.
- With `z0h >= 2` the outputs `T2m`, `q2m`, `e2m` and `esat2m` are `NaN`, and with `z0m >= 2` so are
  `u2m` and `v2m` (the tree presets). The 2 m height is not above the roughness length there.
- Custom reactions of the forms `:constant` and `:arrhenius` with other than two input molecules,
  and of `:power` with other than three, get rate constants in the right units. The default
  reactions do not change.
- With `sw_curad`, `cc = 2 ac` could exceed 1, which made the photolysis rates smaller than half
  the clear-sky value, and negative above 2. The cloud cover is now limited to 1 (see below).
- With `sw_curad` the radiation and the output `cc` use a cloud cover of at most 1: `2 ac` reached
  2.1, which left almost no sunlight. In the `cu` case with `sw_curad`, `h` at the end of the run
  changes by up to 848 m against the C++ model. The photolysis no longer needs its own limit.
- With `dFz != 0` the entrainment fluxes of moisture, CO2, species and wind use the growth `we + wf`
  of the layer, as the heat does. Before, moisture, CO2, species and wind were not conserved
  (the C++ model and modelpy have the same error).
- With `sw_fixft`, `sw_wind` and a nonzero `gammau` or `gammav`, the free-troposphere wind jump
  follows the subsidence, as the scalar jumps do (modelpy omits this term, the C++ model has it).
- The factor of the vapor-pressure deficit in A-Gs is at least 0.1, so `rs` stays positive for dew
  (`Ds` below `-Dstar`). The Jarvis-Stewart temperature factor has a lower limit of 1e-3 of its
  denominator, so `rs` is positive outside 273 to 323 K.
- Without `sw_sl`, A-Gs uses `theta` as the leaf temperature. Before, it used the initial `theta`
  for the whole run.
- The effective wind has a floor of 0.01 m s-1 in the land surface too, so `ra` is finite for a
  calm run. The soil moisture `wg` stays above 1e-3 in a very dry soil.
- The variance of the cloud fluxes at the top of the layer counts as zero when it is negative.
  Before, a run became `NaN` for good when the jump `dq` or the flux changed sign.
- The lifting condensation level is `NaN` when the iteration does not converge (air too dry to
  saturate). Before, it grew without limit.
- With `sw_chem_constant = false` a negative humidity (`q + dq`) counts as zero in the chemistry.
  Before, it gave negative H2O and negative rate constants.
- Without `sw_chem` the outputs `phi` and `k_r05` are `NaN`. Before, they were 0.

### Features

- `AGsParameters` takes keywords that replace values of the plant type: `AGsParameters(:c3; gmin = 1e-3)`.
- `CLASSmodel.flux`, `CLASSmodel.SPECIES` and `CLASSmodel.REACTIONS` are public (declared on Julia
  1.11 and later).

### Changes

- Writing the output of a step is much faster: a run without land surface takes about a
  quarter of the time it took before.
- `ModelInput`, `Segments`, `Interpolated` and `Reaction` compare by value with `==` and `hash`.
- The slider ranges of `a`, `wsat`, `wfc` and `wwilt` in `input_info` include the soil presets.
- The unit of `gD` in `input_info` is `hPa-1` (it was `-`).
- Every entry of `input_info` has the keys `title`, `unit`, `symbol`, `min`, `max` and `options`,
  with `nothing` where one does not apply.
- The package precompiles a default run and a run with all components (new dependency `PrecompileTools`). The first `run_model` call takes less than 0.1 s instead of about 5 s.
- A step allocates no memory for the prescribed fluxes: `step!` of a run with all components went from 704 to 0 bytes.

### Fixes

- With `sw_cu`, a mixed layer with no lifting condensation level (`lcl` is `NaN`) and a cloud
  fraction above 0 no longer writes `NaN` into the state: the transition layer thickness stays as
  it is.
- `step!` allocated 48 bytes for each flux shape in `wtheta`, `wq`, `wCO2` and `wC`: it allocates
  0 bytes with every shape.
- The `Deposition` error for `wtheta` and `wq` names the field.
- Each `ModelInput` holds its own copy of `species`, `reactions`, `Segments` and `Interpolated`
  values: a change of one input no longer changes the default reactions of later inputs.
- `mixed_layer_profile` has a corner at each height of `Segments` in `gammatheta` and `gammaq`.
- The convergence warnings of the lifting condensation level and of the Obukhov length come once for
  each session, and a surface layer with a prescribed `wtheta` that puts `thetasurf` more than 20 K
  from `theta` warns once.
- The chemistry warns once when transport makes a species negative, which the solver clips to zero.

### Documentation

- The API page states which parts of the API are stable, and documents `CLASSmodel.flux`.
- The page "Known limits" lists the behaviour that the model keeps from modelpy and the C++ code.
- The docstrings of `PhysicalConstants` and `AGsParameters` have a table of the fields, defaults
  and units. The units of `E0` (J mol-1), `CO2comp298` (mg kg-1), `gD` (hPa-1), `wsat`, `wfc`
  and `wwilt` (m3 m-3) are corrected.
- The docstring of `Reaction` gives the formula of every form, the constants that it uses and the
  special species names. The docstring of `ModelInput` says that `gammaC` and the `adv*` fields
  take numbers only, and that `lon` is positive east.
- The docstrings of `step!`, `run_model` and `ags!` say which values belong to which time.
- The chemistry page says where `H2O` comes from and how the cloud cover reduces the photolysis.
- The README and the home page of the docs describe the package as a combination of modelpy, the C++ model modelgui and MXLCH, not as a port of modelpy only.
- The README gives the minimum Julia version and a "Citing" section; `CITATION.cff` is new.

### Tools and tests

- CI also tests the current Julia release (`'1'`). CompatHelper is removed: Dependabot updates the
  compat entries. `CONTRIBUTING.md` has a release list, a corrected "Add an output" recipe and the
  command to install JuliaFormatter 1. The docs environment accepts CLASSmodel 1.
- The tests compare a few rows of five cases with stored modelpy output, and the chemistry (reaction
  table, nitrogen balance, rate constants and two runs) with stored numbers of the C++ CLASS model.

## [0.3.0] - 2026-11-21

Not released: there is no tag and no registry entry. These changes are part of 1.0.0.

### Breaking changes

- The species are an input: `species` lists them (default the 22 of `CLASSmodel.SPECIES`). `C`, `dC`,
  `gammaC`, `advC` and `wC` are vectors, not tuples, with one value for each species. The output has
  one column for each species. `run_model` returns a `NamedTuple` whose names depend on `species`.
- The inputs `sw_reactions` and `stocoef` are removed. The input `reactions` is a vector of `Reaction`
  (default `CLASSmodel.REACTIONS`). Leave a reaction out to switch it off; the OH yield of r19 is the
  coefficient of OH in its `Reaction`. `phi` and `k_r05` are `NaN` when the scheme has no `:r05` or `:r21`.
- The inputs `sinperiod`, `sw_wtheta`, `sw_wq` and `sw_wC` are removed. Give `wtheta`, `wq`,
  `wCO2` or an entry of `wC` a `FluxShape` instead: `sw_wtheta = true` with `sinperiod = P`
  becomes `wtheta = Sine(wtheta; period = P)`, and `sw_wC` 2 becomes `Sun(wC)`.

### Changes to model results

- The output columns `qsat`, `e` and `esat` have values in runs without `sw_ls`. Before, they were `NaN`.

### Features

- `soil(name)` and `surface(name)` give the soil and vegetation parameters of the CLASS model GUI as
  keywords: `ModelInput(; soil(:sand)..., surface(:maize)...)`.
- `Reaction` is exported: a user can give `reactions` a scheme of their own. Its `form` is a symbol such as
  `:photolysis` or `:arrhenius`. `ModelInput` checks the reactions, finite flux shapes and `Segments`, and
  `gammatheta > 0` in a run without an inversion.
- Encroachment: a run with `dtheta = 0`, `beta = 0` and `dq = 0` has no inversion and the layer grows
  into the stable air above it, `h^2 = h0^2 + 2 wtheta t / gammatheta`. Before, `dtheta = 0` was an error.
  It is still an error with `sw_cu`.
- `Segments(z, gamma)`: a lapse rate that changes with height for `gammatheta`, `gammaq`,
  `gammaCO2`, `gammau` and `gammav`. `mixed_layer_profile` follows the segments.
- Surface flux shapes `Sine`, `Cosine`, `Block`, `Table`, `Sun` and `Deposition` for `wtheta`,
  `wq`, `wCO2` and each entry of `wC`. `Sine` is zero outside its window.

## [0.2.0] - 2026-11-18

### Breaking changes

- `run_model` with `ls_type = :ags` throws a `DomainError` with a clear message when the vapour
  pressure deficit is above `f0 / ad`. Before, it threw a bare `DomainError` from `log`.

### Changes to model results

- A-Gs: the minimum leaf conductance `fmin` now uses the root of its quadratic, as in MXLCH and DALES.
  Results with `ls_type = :ags` move by 3e-11 or less (relative to the column maximum).

### Features

- Diurnal cycle of the prescribed surface fluxes: `sw_wtheta`, `sw_wq` and `sinperiod` make `wtheta`
  and `wq` follow a half sine (only without `sw_ls`).
- 22 chemical species: inputs `C`, `dC`, `gammaC`, `advC`, `wC` and `sw_wC` (tuples with one
  value for each species of `CLASSmodel.SPECIES`, in ppb) and 22 output columns, one for each species.
  The species are transported like CO2; `Inert` takes part in no reaction and is the passive
  scalar. `sw_wC` is 0 (constant), 1 (sine) or 2 (sun).
- Gas-phase chemistry of the C++ model: `sw_chem` runs its 28 reactions (`sw_reactions` switches each one)
  with an implicit Gauss-Seidel solver. `sw_chem_constant` and `sw_photo_constant` fix the rates at a
  reference state (`P_ref`, `Tcbl_ref`, `Tft_ref`, `qcbl_ref`, `qft_ref`, `tod_ref`); `stocoef` is the OH yield of
  RO2 + HO2. New output columns `phi` (photostationary state) and `k_r05` (NO2 photolysis rate).
  Compared with the C++ model, the powers use double precision (the C++ model uses single precision
  in a few terms, a relative difference of 1e-8) and the photolysis of the free troposphere is zero at night
  (the C++ model keeps its last daytime value). With `sw_chem_constant` and `sw_photo_constant` the
  difference after sunset is up to 10 % in some species.
- `sw_curad`: with `sw_cu` and `sw_rad`, the cloud cover of the radiation is `2 ac` of the previous step.
  New output column `cc`.
- `sw_sea`: with `sw_ls`, the land surface becomes open water at the fixed `Ts` (no soil, no
  land-input checks). `G` and `LEref` are `NaN`.
- `run_model(input; progress, progress_every)`: a callback `progress(i, n, out)` reports the
  progress and stops the run when it returns `false`.
- `input_info(name)`: title, unit, symbol and slider range of each `ModelInput` field.
- `variable_info(name)`: title, unit and symbol of each output variable.
- `mixed_layer_profile(input, out, i)`: theta and q profiles of the mixed layer at output row `i`.
- `run_model` and `init_model` take a `plant` keyword: an `AGsParameters` that replaces the
  preset of `c3c4`.

### Tools and tests

- CompatHelper installs Julia before it runs. The daily run failed with "julia: command not found".
- `[compat]` entries for the test and docs environments (Aqua, JET, Documenter, CLASSmodel). The CI
  actions `checkout`, `julia-actions/cache` and `codecov-action` move to v7, v3 and v7.

## [0.1.0] - 2026-11-10

First release. A port of modelpy, the Python version of CLASS, that reproduces its
results to round-off.

### Features

- `ModelInput`, `PhysicalConstants` and `AGsParameters`, checked by `validate`;
  the numeric type can be any `T <: Real`.
- `run_model(input)` returns a `ModelOutput`, a table with one column per variable.
  `init_model` and `step!` run the model one step at a time.
- Mixed-layer model, radiation, surface layer, land surface, the A-Gs
  photosynthesis model (C3 and C4) and the cumulus scheme, each with its switch.

### Documentation

- README with install and usage, and a documentation site.

### Tools and tests

- Aqua and JET tests, and a CI check of the formatting (JuliaFormatter).
