# Flux shapes

This page lists the shapes that give a surface flux that changes in time. Use them for `wtheta`, `wq`, `wCO2` and the species fluxes `wC`.

```@setup quickstart
using CLASSmodel
```

## Surface fluxes that change in time

Without `sw_ls`, `wtheta` and `wq` are prescribed. `wtheta`, `wq`, `wCO2` and each entry of `wC` take a number (constant flux) or a [`FluxShape`](@ref).

In the table, `t` is the time in seconds from the start of the run. `period` and `start` are in seconds. Their defaults are 43200 and 0. The window is `start < t <= start + period`. A step uses the flux at its end.

| Shape | Flux |
|:------|:-----|
| `Sine(a; period, start)` | `a * sin(pi (t - start) / period)` in the window, zero outside |
| `Cosine(a; period, start)` | `a / 2 * (1 - cos(2 pi (t - start) / period))` in the window, zero outside |
| `Block(a; period, start)` | `a` in the window, zero outside |
| `Interpolated(values; interval)` | linear interpolation of `values`, one every `interval` seconds (default 3600); after the last value the flux stays constant |
| `Sun(a)` | `a` times the sine of the solar elevation divided by its noon value, zero at night |
| `Deposition(vd)` | `-vd` times the mixed-layer value, with `vd >= 0` in m s-1 and `vd dt` below `h`; not for `wtheta` and `wq` |

!!! note "Land surface"
    With `sw_ls`, a shape for `wtheta` or `wq` is an error, because the land surface gives these fluxes. With `ls_type = :ags` on land, A-Gs gives the CO2 flux and `wCO2` must be 0.

```@example quickstart
x = ModelInput(; wtheta = Sine(0.1; period = 12 * 3600), wq = Sine(0.1e-3; period = 12 * 3600))
out = run_model(x)
maximum(out.wtheta)
```

## See also

- [Species and chemistry](chemistry.md): `Sun` and `Deposition` fluxes for species.
- [Switches](switches.md): `sw_ls` and the land-surface fluxes.
- [API](../reference/api.md): the docstring of each shape.
