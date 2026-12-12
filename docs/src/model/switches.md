# Switches

This page shows how to switch on the components of the model. It also covers encroachment and lapse rates that change with height.

```@setup quickstart
using CLASSmodel
```

## Component switches

Among the components, only `sw_ml` is on by default. Switch the others on in the input. The chemistry switches `sw_chem_constant` and `sw_photo_constant` are also on by default.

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

`c3c4` selects the A-Gs parameters. To change one of them, give [`run_model`](@ref) a `plant` of the same type.

```@example quickstart
out = run_model(x; plant = AGsParameters(:c4; gmin = 1e-3))
minimum(out.wCO2A)
```

## Encroachment

With `dtheta = 0`, `beta = 0` and `dq = 0` there is no inversion. The mixed layer then grows into the stable air above it, with `we = w'thetav' / (gammatheta h)`.

With a constant `gammatheta` and `wq = 0`, the height follows `h^2 = h0^2 + 2 wtheta t / gammatheta`, up to the error of the time step. With a positive moisture flux, the layer grows faster. `sw_cu` does not allow encroachment.

```@example quickstart
x = ModelInput(; runtime = 3600, beta = 0, dtheta = 0, dq = 0, wq = 0)
run_model(x).h[end]
```

## Lapse rate that changes with height

`gammatheta`, `gammaq`, `gammaCO2`, `gammau` and `gammav` take a number or [`Segments`](@ref)`(z, gamma)`.

`gamma[i]` holds below `z[i]` [m] and `gamma[end]` holds above `z[end]`. Thus `gamma` has one entry more than the ascending `z`. The model uses the lapse rate at the height `h` of the mixed layer.

```@example quickstart
x = ModelInput(; runtime = 3 * 3600, gammatheta = Segments([1500.0], [0.006, 0.002]))
run_model(x).h[end]
```

## See also

- [Flux shapes](fluxes.md): fluxes that change in time when `sw_ls` is off.
- [Species and chemistry](chemistry.md): the `sw_chem` component.
- [Known limits](../about/limits.md): the behaviour of each component that can surprise you.
