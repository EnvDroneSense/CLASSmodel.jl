# Known limits

This page lists the places where the model can surprise you. Most of them follow modelpy or the C++ CLASS model on purpose, so that the results agree. A change would alter normal results.

The list is grouped as mixed layer and surface, land surface, chemistry, and API. For the comparison with the other codes, see [Source versions](sources.md).

## Mixed layer and surface

- Without `sw_ls`, `qsurf` is almost equal to `q`: it follows the surface resistance `rs` (1e6 s m-1), not the moisture flux `wq`.
- With `sw_ls`, `wthetav`, `wstar`, the entrainment and the cumulus use the surface flux of the previous step.
- When `dthetav` is negative, the entrainment `we` is set to 0 and the layer stops growing. A `dthetav` of exactly 0 gives an infinite `we`, so `h` becomes `Inf`.
- The cloud fraction `ac` of the cumulus closure reaches 1.07 for a saturated mixed-layer top, as in modelpy and the C++ model. It is not capped at 1.
- A start with `q` above the saturation value at `h` (relative humidity above 1) and `sw_cu` gives a mass flux `M` of about 1 m s-1 in the first steps. The layer shrinks and `q` can become negative.
- A lapse rate keeps its sign at all heights. In a deep layer, `q + dq + gammaq (h - h0)` and the same sum for the species can become negative. The model does not clip `q`; the chemistry clips a negative species to zero.
- A run that becomes unstable ends with a `DomainError` (temperature not above 0 K, layer thinner than 10 m, layer at the top of the atmosphere with no pressure left, a wind that is not finite, or CO2 below -2 times the compensation point with A-Gs). Typical causes: `dt` too large for the surface heat flux, a surface layer with `u` above 30 m s-1 and `z0m` of 1 m or more (`ustar` grows, `ra` goes to 0), or a negative `dthetav` that grows.
- With `dFz != 0` and a very small `dtheta`, the growth `wf` has no limit: `h` can jump in one step.
- Encroachment ignores `gammaq`. With `wq != 0`, `dtheta` and `dq` can leave zero: they cancel in `dthetav`.
- `lon` is positive east. The default -4.93 is west of Greenwich, so solar noon is at 12.33 h UTC.
- Row 1 of the output is stored after a second compute at `t = 0`. With `sw_sl`, `ra` and `L` differ from the state of `init_model`.
- The surface-layer functions use `pi = 3.14159265`, as modelpy. `psim(0)` is -1.8e-9, not 0.
- Without a component, its columns hold start values: `Cm` and `Cs` are 1e12, `rs` is 1e6 s m-1, and `thetasurf` stays at the initial `theta` without `sw_sl`.

## Land surface

- Dew does not wet the leaves when `Wl = 0`, and `Wl` has no upper limit.
- `rssoil` can fall below `rssoilmin` when `wg` is above `wfc`.
- A-Gs differs from the C++ model in some places: it uses `w2` for the water stress (C++ `wg`), counts PAR with `cveg`, has the term `c_beta`, and has no 0.001 in `C2`. With `sw_cu` and no `sw_curad`, C++ sets `cc` to 0; here the input `cc` is used.

## Chemistry

- The solver makes four Gauss-Seidel passes with no convergence test. Use `dt` of 60 s or less with `sw_chem`. Example: with `sw_ml = false`, 10 ppb NO and 10 ppb NO2 and the default reactions, the nitrogen balance drifts by 0.015 % in 3 h at 60 s and by 7 % at 600 s.
- The default reactions are the C++ set. They have no HO2 + O3, r15 gives 1 MVK, r06 gives no CO, and r01 differs from MXLCH.
- With `sw_chem_constant` off, the temperature of the free troposphere is `theta - g / cp h`. It ignores `dtheta`.
- `N2`, `O2`, `H2O` and `Product` are never solved. The input `C`, `dC` and `wC` of `H2O` have no effect.
- The spin-up step is `dt / 1000`, so row 1 depends on `dt`. With `sw_photo_constant`, a `tod_ref` with the sun below the horizon gives no photolysis all day.

## API

- The input names follow modelpy and the CLASS literature (`gammatheta`, `T2` and `T2m`, `a`, `b`, `p`). They are not renamed.
- `variable_info` of a custom species needs the keyword `species`. List the output names with `keys(out)`.
- A wrong keyword or a wrong type gives a plain Julia `MethodError`. `ArgumentError` is for a wrong value.
