# Outputs

This page describes the result of `run_model`: its form, the columns, and the mixed-layer profile.

```@setup quickstart
using CLASSmodel
```

## Output table

The output is a `NamedTuple` of vectors. It is also a table in the sense of [Tables.jl](https://tables.juliadata.org). `DataFrame(out)` and `CSV.write("run.csv", out)` work once those packages are loaded.

`out.t` is the time in hours since midnight of the start day.

## Output information

`variable_info(name)` returns the title, unit and symbol of an output variable.

```@example quickstart
variable_info(:k_r05)
```

## Output variables

The output has one column for each variable below, then one column for each species in ppb.

```@eval
using CLASSmodel, Markdown
rows = map(keys(CLASSmodel.BASE_INFO)) do name
    info = variable_info(name)
    "| `$name` | $(info.title) | $(info.unit) |"
end
Markdown.parse(join(["| Column | Title | Unit |", "|:--|:--|:--|", rows...], "\n"))
```

## Mixed-layer profile

`mixed_layer_profile(input, out, i)` gives the corner points `(z, theta, q)` of the profiles at output row `i`.

The profile is constant up to `h` and has a jump at `h`. Above `h`, it follows the lapse rates of the input up to `ztop` (default `2h`).

```@example quickstart
x = ModelInput()
out = run_model(x)
mixed_layer_profile(x, out, length(out.t))
```

## See also

- [Inputs](inputs.md): the fields that set a run.
- [Species and chemistry](../model/chemistry.md): the species columns and the `phi` and `k_r05` columns.
- [API](../reference/api.md): which parts of the output are stable.
