# First run

This page takes you from install to a first result in five steps. Each step has code that you can run. The next pages give the details: [Running the model](running.md), [Inputs](inputs.md) and [Outputs](outputs.md).

```@setup quickstart
using CLASSmodel
```

## 1. Install

The package needs Julia 1.10 or later.

```julia
using Pkg
Pkg.add("CLASSmodel")
```

## 2. Run the default case

`ModelInput` holds the input. Every field has a default. The default case is a dry, growing mixed layer. `run_model` runs the whole period and returns the output.

```@example quickstart
using CLASSmodel

x = ModelInput(; runtime = 12 * 3600, dt = 60)
out = run_model(x)
(h = out.h[end], theta = out.theta[end], q = out.q[end])
```

## 3. Read the output

The output is a `NamedTuple` of vectors. Read a column by its name. `out.t` is the time in hours since midnight of the start day.

```@example quickstart
(rows = length(out.t), first_hour = out.t[1], last_hour = out.t[end])
```

The [Outputs](outputs.md) page lists every column.

## 4. Switch on components

Only the mixed layer (`sw_ml`) is on by default. Switch on the radiation, the surface layer and the land surface to compute the surface fluxes.

```@example quickstart
x = ModelInput(; runtime = 12 * 3600, sw_rad = true, sw_sl = true, sw_ls = true)
out = run_model(x)
(H = maximum(out.H), LE = maximum(out.LE))
```

The [Switches](../model/switches.md) page lists all switches.

## 5. Switch on the chemistry

`sw_chem` runs the gas-phase chemistry. The output then holds the mixing ratios of the 22 default species in ppb.

```@example quickstart
x = ModelInput(; runtime = 3600, sw_chem = true)
out = run_model(x)
(NO2 = out.NO2[end], O3 = out.O3[end], phi = out.phi[end])
```

See [Species and chemistry](../model/chemistry.md) for the species and the reactions. Use `dt` of 60 s or less with `sw_chem` ([Known limits](../about/limits.md)).
