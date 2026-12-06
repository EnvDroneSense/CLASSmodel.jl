# CLASSmodel.jl, a Julia implementation of the CLASS mixed-layer model
#
# Copyright (c) 2010-2015 Meteorology and Air Quality section, Wageningen University and Research centre
# Copyright (c) 2011-2015 Jordi Vila-Guerau de Arellano, Chiel van Heerwaarden, Bart van Stratum, Kees van den Dries
# Copyright (c) 2026 Thomas Struys
#
# This program is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later
# version. It is distributed in the hope that it will be useful, but WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
# PARTICULAR PURPOSE. See the GNU General Public License for more details.

"""
    CLASSmodel

CLASS, the Chemistry Land-surface Atmosphere Soil Slab model: a mixed-layer model of the
convective boundary layer coupled to a land surface. This package combines features of modelpy
(Python), the C++ GUI model modelgui and MXLCH (Fortran).

```julia
using CLASSmodel
out = run_model(ModelInput(; runtime = 12 * 3600))   # a table with one column per variable
out.h                                                # boundary-layer height [m]
```

For a run step by step use [`init_model`](@ref) and [`step!`](@ref).
"""
module CLASSmodel

export ModelInput, soil_preset, surface_preset, PhysicalConstants, AGsParameters, validate
export ModelOutput, run_model, mixed_layer_profile, variable_info, input_info
export ModelState, init_model, step!
export FluxShape, Sine, Cosine, Block, Interpolated, Sun, Deposition, Segments, Reaction
# 1.10 cannot parse `public`
VERSION >= v"1.11" && eval(Expr(:public, :flux, :SPECIES, :REACTIONS))

include("physics/thermo.jl")
include("io/lapse.jl")
include("io/fluxes.jl")
include("physics/reactions.jl")
include("io/input.jl")
include("io/input_info.jl")
include("io/presets.jl")
include("core/state.jl")
include("physics/mixed_layer.jl")
include("physics/radiation.jl")
include("physics/surface_layer.jl")
include("physics/ags.jl")
include("physics/land_surface.jl")
include("physics/cumulus.jl")
include("physics/chemistry.jl")
include("io/output_info.jl")
include("io/output.jl")
include("core/model.jl")

using PrecompileTools: @compile_workload

# Compile a default run and a run with all components, so the first call is fast.
@compile_workload begin
    run_model(ModelInput(; runtime = 120, dt = 60))
    run_model(ModelInput(;
        runtime = 120, dt = 60, sw_rad = true, sw_sl = true, sw_ls = true,
        sw_cu = true, sw_chem = true))
end

end
