# Inputs

This page lists every field of `ModelInput` with its title, unit and default. It also shows how to read the metadata of one field in code.

```@setup quickstart
using CLASSmodel
```

## Input information

`input_info(name)` returns the title, unit, symbol, slider range (`min`, `max`) and `options` of a `ModelInput` field. A key that does not apply is `nothing`.

The slider range is not a validity rule. `validate` checks the input when `ModelInput` is constructed. It throws an `ArgumentError` if the input cannot be run.

```@example quickstart
input_info(:wtheta)
```

## Input fields

The table comes from `input_info` and the defaults of `ModelInput()`. A vector field holds one value for each species or reaction. Its row gives the unit of one element.

```@eval
using CLASSmodel, Markdown
x = ModelInput()
fmt(v::AbstractVector) = "$(length(v)) values"
fmt(v) = "`$(repr(v))`"
rows = map(fieldnames(ModelInput)) do name
    info = input_info(name)
    "| `$name` | $(info.title) | $(info.unit) | $(fmt(getfield(x, name))) |"
end
Markdown.parse(join(["| Field | Title | Unit | Default |", "|:--|:--|:--|:--|", rows...], "\n"))
```

## See also

- [First run](tutorial.md): a short run with the default input.
- [Switches](../model/switches.md), [Flux shapes](../model/fluxes.md) and [Species and chemistry](../model/chemistry.md): the meaning of the groups of fields.
- [Outputs](outputs.md): the columns that a run returns.
