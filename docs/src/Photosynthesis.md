
# Photosynthesis

```@meta
CurrentModule = Ecophys.Photosynthesis
```

## Data types

Ecophys uses two kinds of objects: models, which store parameters, and the results
returned by the functions.

Models are created with keyword arguments that have default values. Each model has a
version without units and a version with units from Unitful.jl (ending in `Q`):

| Model | Without units | With units | Mutable |
|:------|:--------------|:-----------|:--------|
| C3 photosynthesis and stomatal conductance | [`C3`](@ref) | [`C3Q`](@ref) | yes |
| C4 photosynthesis and stomatal conductance | [`C4`](@ref) | [`C4Q`](@ref) | yes |
| Boundary layer conductance (leaf size) | [`simplegb`](@ref) | [`simplegbQ`](@ref) | no |
| Boundary layer conductance (leaf size, angle and shape) | [`gbAngle`](@ref) | [`gbAngleQ`](@ref) | no |
| Leaf optical properties | [`SimpleOptical`](@ref) | [`SimpleOptical`](@ref) | no |

The fields of the models, documented in their docstrings, are part of the public API:
read a parameter with dot notation (e.g., `p.Vcmax25`) and, for mutable models,
modify it in place (e.g., `p.Vcmax25 = 100.0`). To change a parameter of an immutable
model, create a new object.

Functions return `NamedTuple` objects (or single numbers). Their fields may be
accessed by name (e.g., `out.A`) or by destructuring (e.g., `A, gs = photosynthesis(...)`):

| Function | Returns |
|:---------|:--------|
| [`photosynthesis`](@ref) | `(A, gs)`: CO2 assimilation (μmol/m^2/s) and stomatal conductance to CO2 (mol/m^2/s) |
| [`solve_energy_balance`](@ref) | `(Tleaf, A, Tr)`: leaf temperature (K), CO2 assimilation (μmol/m^2/s) and transpiration (mol/m^2/s) |
| [`gb`](@ref) | `(gbh, gbw, gbc)`: boundary layer conductance to heat, water vapour and CO2 (mol/m^2/s) |
| [`transpiration`](@ref) | Transpiration (mol/m^2/s) |
| [`energybalance`](@ref) | Residual of the energy balance (W/m^2) |

The results are plain numbers when the inputs have no units, and `Quantity` objects
when they have units.

## Public API

```@autodocs
Modules = [Photosynthesis]
Public = true
Private = false
```

## Private

Private functions, types or constants from `Photosynthesis`. These are not exported, so you need to prefix the function name with `Ecophys.` to access them. Also bear in mind that these are not part of the public API, so they may change without notice.

```@autodocs
Modules = [Photosynthesis]
Public = false
Private = true
```
