# Switches

```@setup quickstart
using CLASSmodel
```

## Switches

Only `sw_ml` is on by default among the components. Switch the others on in the input. The
chemistry switches `sw_chem_constant` and `sw_photo_constant` are also on by default.

| Switch | Component |
|:-------|:----------|
| `sw_ml` | mixed-layer growth, entrainment and tendencies (default on) |
| `sw_shearwe` | shear contribution to entrainment |
| `sw_fixft` | free troposphere fixed under subsidence |
| `sw_wind` | prognostic wind |
| `sw_sl` | surface layer: `ustar`, drag coefficients, 2 m diagnostics |
| `sw_rad` | radiation: solar angle, net radiation |
| `sw_ls` | land surface, with `ls_type = :js` (Jarvis-Stewart) or `:ags` (A-Gs, needs `sw_rad`) |
| `sw_sea` | with `sw_ls`: open water at the fixed `Ts` instead of land. `G` and `LEref` are `NaN` |
| `sw_cu` | shallow cumulus: mass flux and cloud core fraction |
| `sw_curad` | needs `sw_cu` and `sw_rad`: the cloud cover of the radiation is `min(2 ac, 1)` of the previous step |
| `sw_chem` | gas-phase chemistry of the input species (see [Species and chemistry](chemistry.md)) |

```@example quickstart
x = ModelInput(; sw_rad = true, sw_sl = true, sw_ls = true, ls_type = :ags, c3c4 = :c4)
out = run_model(x)
(H = maximum(out.H), LE = maximum(out.LE), wCO2A = minimum(out.wCO2A))
```

`c3c4` selects the A-Gs parameters. To change one of them, give [`run_model`](@ref) a `plant`
of the same type.

```@example quickstart
out = run_model(x; plant = AGsParameters(:c4; gmin = 1e-3))
minimum(out.wCO2A)
```

## Encroachment

With `dtheta = 0`, `beta = 0` and `dq = 0` there is no inversion. The mixed layer then grows into
the stable air above it, with `we = w'thetav' / (gammatheta h)`. With a constant `gammatheta` the
height follows `h^2 = h0^2 + 2 wtheta t / gammatheta` when `wq = 0`; with moisture flux
the layer grows faster. `sw_cu` does not allow it.

```@example quickstart
x = ModelInput(; runtime = 3600, beta = 0, dtheta = 0, dq = 0, wq = 0)
run_model(x).h[end]
```

## Lapse rate that changes with height

`gammatheta`, `gammaq`, `gammaCO2`, `gammau` and `gammav` take a number or
[`Segments`](@ref)`(z, gamma)`. `gamma[i]` holds below `z[i]` [m] and `gamma[end]` above
`z[end]`, so `gamma` has one entry more than the ascending `z`. The lapse rate is the one at
the height `h` of the mixed layer.

```@example quickstart
x = ModelInput(; runtime = 3 * 3600, gammatheta = Segments([1500.0], [0.006, 0.002]))
run_model(x).h[end]
```

## Surface fluxes that change in time

Without `sw_ls`, `wtheta` and `wq` are prescribed. `wtheta`, `wq`, `wCO2` and each entry of
`wC` take a number (constant flux) or a [`FluxShape`](@ref). `t` is the time in seconds from
the start of the run. `period` and `start` are in seconds; the defaults are 43200 and 0. The
window is `start < t <= start + period`, and a step uses the flux at its end.

| Shape | Flux |
|:------|:-----|
| `Sine(a; period, start)` | `a * sin(pi (t - start) / period)` in the window, zero outside |
| `Cosine(a; period, start)` | `a / 2 * (1 - cos(2 pi (t - start) / period))` in the window, zero outside |
| `Block(a; period, start)` | `a` in the window, zero outside |
| `Interpolated(values; interval)` | linear interpolation of `values`, one every `interval` seconds |
| `Sun(a)` | `a` times the sine of the solar elevation divided by its noon value, zero at night |
| `Deposition(vd)` | `-vd` times the mixed-layer value, with `vd >= 0` in m s-1 and `vd dt` below `h`; not for `wtheta` and `wq` |

With `sw_ls`, a shape for `wtheta` or `wq` is an error: the land surface gives these fluxes.
With `ls_type = :ags` on land, A-Gs gives the CO2 flux and `wCO2` must be 0.

```@example quickstart
x = ModelInput(; wtheta = Sine(0.1; period = 12 * 3600), wq = Sine(0.1e-3; period = 12 * 3600))
out = run_model(x)
maximum(out.wtheta)
```
