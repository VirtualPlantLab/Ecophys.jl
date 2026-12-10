
# Growth

```@meta
CurrentModule = Ecophys.Growth
```

## Data types

The parameters of the growth model of an organ are stored in an [`Organ`](@ref)
object (or [`OrganQ`](@ref), with units from Unitful.jl), created with keyword
arguments that have default values. Both are mutable. The fields, documented in their
docstrings, are part of the public API: read a parameter with dot notation (e.g.,
`organ.wmax`) and modify it in place (e.g., `organ.tt += 10.0` to update the current
thermal time).

| Function | Returns |
|:---------|:--------|
| [`compute_potential_GR`](@ref) | Potential growth rate per unit of thermal time (g/(°C d)) |
| [`compute_ASRQ`](@ref) | `(ASRQ, CO2PFF, CF)`: assimilate requirement, CO2 production factor and carbon fraction of new dry matter |

## Public API

```@autodocs
Modules = [Growth]
Public = true
Private = false
```

## Private

Private functions, types or constants from `Growth`. These are not exported, so you need to prefix the function name with `Ecophys.` to access them. Also bear in mind that these are not part of the public API, so they may change without notice.

```@autodocs
Modules = [Growth]
Public = false
Private = true
```
