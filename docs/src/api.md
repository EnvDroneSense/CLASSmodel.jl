# API

```@meta
CurrentModule = CLASSmodel
```

## Module

```@docs
CLASSmodel
```

## API stability

The version number follows [semantic versioning](https://semver.org) for these parts:

- the exported names and `CLASSmodel.flux`, `CLASSmodel.SPECIES` and `CLASSmodel.REACTIONS`;
- the keyword constructors;
- the `ModelState` fields `t`, `input` and the component states (`mixed_layer` to `chemistry`);
- the fields of a component state that have the name of an output column (the unit can differ).

Other state fields, internal functions, positional constructors and the order of the output
columns can change in each release. Read a column by its name.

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
