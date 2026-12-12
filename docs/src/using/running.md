# Running the model

This page shows the three ways to run the model. Use `run_model` for a whole run. Use `init_model` and `step!` to control each time step. Use a progress callback to stop a run early.

```@setup quickstart
using CLASSmodel
```

| Task | Call |
|:--|:--|
| Run the whole period | `run_model(x)` |
| Advance one time step at a time | `init_model(x)`, then `step!(s)` |
| Stop a run early | `run_model(x; progress = f)` |

## Step by step

`init_model` returns a model state. `step!` advances it by one time step. The component states, such as `s.mixed_layer`, hold the values.

```@example quickstart
s = init_model(ModelInput(; runtime = 600))
step!(s)
s.mixed_layer.h
```

## Progress and early stop

`run_model` calls `progress(i, n, out)` after every `progress_every` steps and after the last step `n`. If the callback returns `false`, the run stops. The output then holds the rows `1:i`.

```@example quickstart
stop_at_one_hour(i, n, out) = out.t[i] - out.t[1] < 1
out = run_model(ModelInput(); progress = stop_at_one_hour, progress_every = 10)
length(out.t)
```

## See also

- [Inputs](inputs.md): the fields of `ModelInput`.
- [Outputs](outputs.md): the columns of the result.
- [API](../reference/api.md): `ModelState` and the component states.
