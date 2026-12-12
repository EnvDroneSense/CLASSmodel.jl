# API

```@meta
CurrentModule = CLASSmodel
```

This page lists every exported name with its docstring, grouped as input, run and output. It also states which parts of the API follow semantic versioning.

## Module

```@docs
CLASSmodel
```

## API stability

The version number follows [semantic versioning](https://semver.org) for these parts:

- The exported names, and `CLASSmodel.flux`, `CLASSmodel.SPECIES` and `CLASSmodel.REACTIONS`.
- The keyword constructors.
- The `ModelState` fields `t`, `input` and the component states (`mixed_layer` to `chemistry`).
- The fields of a component state that have the name of an output column. The unit can differ.

These parts can change in each release:

- Other state fields.
- Internal functions.
- Positional constructors.
- The order of the output columns. Read a column by its name.

## Input

```@docs
ModelInput
validate
input_info
soil_preset
surface_preset
FluxShape
CLASSmodel.flux
Sine
Cosine
Block
Interpolated
Sun
Deposition
Segments
Reaction
CLASSmodel.REACTIONS
CLASSmodel.SPECIES
PhysicalConstants
AGsParameters
```

## Run

```@docs
run_model
init_model
step!
ModelState
MixedLayerState
WindState
RadiationState
SurfaceLayerState
LandSurfaceState
CumulusState
SpeciesState
ChemistryState
```

## Output

```@docs
ModelOutput
variable_info
mixed_layer_profile
```

## Index

```@index
```
