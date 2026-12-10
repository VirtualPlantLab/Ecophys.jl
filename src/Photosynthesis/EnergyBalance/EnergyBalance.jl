### This file contains public API ###
# SimpleOptical
# energybalance
# solve_energy_balance

import Roots: find_zero, A42

abstract type Optical end

"""
    SimpleOptical(; αPAR = 0.85, αNIR = 0.20, ϵ = 0.95)

Simple optical properties of a leaf, used by [`energybalance`](@ref) and
[`solve_energy_balance`](@ref). The same object is used with and without units, as
all the properties are dimensionless.

# Fields

- `αPAR`: Absorption coefficient of PAR
- `αNIR`: Absorption coefficient of NIR
- `ϵ`: Emissivity for thermal radiation

The fields are part of the public API and can be read with dot notation (e.g.,
`p.αPAR`). `SimpleOptical` is immutable: to change a property, create a new object
(e.g., `SimpleOptical(αPAR = 0.8)`). The properties may be given as integers or
floating-point numbers of any precision, and are converted to a common floating-point
type.
"""
Base.@kwdef struct SimpleOptical{T <: Real} <: Optical
    αPAR::T = 0.85
    αNIR::T = 0.20
    ϵ::T = 0.95
end
# Accept integers and mixed numerical types (converted to a common floating-point type)
SimpleOptical(args...) = SimpleOptical{parameter_type(args...)}(args...)

"""
    energybalance(Tleaf, pgb, pAgs, pEb, PAR, NIR, ws, RH, Tair, Ca, P, O2; gsw = nothing)

Calculate the residual of the energy balance of a leaf (W/m^2) at a given leaf
temperature, that is, the absorbed radiation minus the losses of sensible heat,
latent heat and thermal radiation. The energy balance is solved when the residual is
zero (see [`solve_energy_balance`](@ref)).

# Arguments

- `Tleaf`: Leaf temperature (K)
- `pgb`: Boundary layer conductance model (see [`gb`](@ref))
- `pAgs`: Photosynthesis and stomatal conductance model ([`C3`](@ref), [`C3Q`](@ref),
          [`C4`](@ref) or [`C4Q`](@ref))
- `pEb`: Optical properties of the leaf ([`SimpleOptical`](@ref))
- `PAR`: Photosynthetically active radiation (umol/m2/s)
- `NIR`: Near-infrared radiation (W/m2)
- `ws`: Wind speed (m/s)
- `RH`: Relative humidity of the air
- `Tair`: Air temperature (K)
- `Ca`: Atmospheric CO2 concentration (μmol/mol)
- `P`: Air pressure (Pa)
- `O2`: Atmospheric O2 concentration (μmol/mol)
- `gsw`: Stomatal conductance to water vapour (mol/m2/s). If `nothing` (default), it
         is calculated by the photosynthesis and stomatal conductance model.

# Details

Inputs maybe be either `Real` or `Quantity` types (i.e., with physical units).
If `Quantity` types are used, the output will be a `Quantity` type and the
temperatures may be given in any temperature unit (e.g., °C).

Transpiration is driven by the leaf-to-air vapour pressure deficit, that is, the
difference between the vapour pressure at saturation at leaf temperature and the
vapour pressure of the air (`RH` at `Tair`).

# Returns

The residual of the energy balance (W/m^2): a plain number without units, or a
`Quantity` in W/m^2 with units (whatever the units of the inputs).
"""
function energybalance(Tleaf, pgb, pAgs, pEb, PAR, NIR, ws, RH, Tair, Ca, P, O2;
    gsw = nothing)
    # Temperatures with units may be given in any unit (e.g., °C)
    Tleaf, Tair = to_kelvin(Tleaf), to_kelvin(Tair)
    mode = typeof(PAR)
    Tavg = (Tleaf + Tair) / 2
    # Boundary layer conductance
    gbh, gbw, gbc = gb(pgb, ws, Tleaf, Tair, P)
    # Stomatal conductance to water vapour (calculated by the model or supplied)
    gsw = stomatal_conductance_water(gsw, pAgs, PAR, RH, Tleaf, Tair, Ca, O2, gbc)
    # Solar radiation absorbed by the leaf
    pe = PAREnergy(mode) # Conversion of PAR from umol/m2/s to W/m2
    Q = PAR * pe * pEb.αPAR + NIR * pEb.αNIR
    # Sensible heat
    Mv = MolarVolume(Tavg, P)
    ρ = AirDensity(Tavg)
    Cp = SpecificHeat(Tavg)
    H = (Tleaf - Tair) * ρ * Cp * gbh * Mv
    # Latent heat
    vap_heat = MolarHeatVapour(Tavg)
    vpd = VPD(Tleaf, Tair, RH)
    Tr = 1 / (1 / gsw + 1 / gbw) * vpd / P
    LE = vap_heat * Tr
    # Simple model of thermal radiation
    Rb = thermal(Tair, pEb) - thermal(Tleaf, pEb)
    # Residue of energy balance
    res = Q + Rb - H - LE
    flux_in_W(res)
end

# With units, express an energy flux in W/m^2 (otherwise the units would depend on the
# inputs and be shown in SI base units, kg s^-3). Without units, the number is
# returned unchanged.
flux_in_W(res::Quantity) = uconvert(W / m^2, res)
flux_in_W(res) = res

# Stomatal conductance to water vapour: calculated by the photosynthesis and stomatal
# conductance model or supplied by the user
function stomatal_conductance_water(::Nothing, pAgs, PAR, RH, Tleaf, Tair, Ca, O2, gbc)
    _, gsc = photosynthesis(pAgs,
        PAR = PAR,
        RH = RH,
        Tleaf = Tleaf,
        Tair = Tair,
        Ca = Ca,
        O2 = O2,
        gb = gbc)
    return gsc * 1.6
end
function stomatal_conductance_water(gsw, pAgs, PAR, RH, Tleaf, Tair, Ca, O2, gbc)
    gsc_from_gsw(gsw) # Check that gsw is valid
    return gsw
end

# Two-side emmission of thermal radiation
function thermal(Tleaf, p::Optical)
    mode = typeof(Tleaf)
    σ = StefanBoltzmann(mode)
    2 * p.ϵ * σ * Tleaf^4
end

"""
    solve_energy_balance(Ags::Union{C3Q, C4Q}; gb = simplegbQ(),
                         opt = SimpleOptical(), PAR = 1000.0μmol/m^2/s,
                         NIR = 250.0W/m^2, ws = 1.0m/s, RH = 0.75,
                         Tair = 298.0K, Ca = 400.0μmol/mol, P = 101.0kPa,
                         O2 = 210.0mmol/mol, order = A42(), xatol = 0.01,
                         maxfnevals = 100, net = true, verbose = false,
                         gsw = nothing)
    solve_energy_balance(Ags::Union{C3, C4}; gb = simplegb(),
                         opt = SimpleOptical(), PAR = 1000.0, NIR = 250.0,
                         ws = 1.0, RH = 0.75, Tair = 298.0, Ca = 400.0,
                         P = 101.0e3, O2 = 210.0e3, order = A42(), xatol = 0.01,
                         maxfnevals = 100, net = true, verbose = false,
                         gsw = nothing)

Solve the leaf energy balance coupled to photosynthesis and transpiration. Leaf
temperature is searched within ±20 K of air temperature.

# Arguments

- `Ags`: Photosynthesis and stomatal conductance model ([`C3`](@ref), [`C3Q`](@ref),
         [`C4`](@ref) or [`C4Q`](@ref))
- `gb`: Boundary layer conductance model ([`simplegb`](@ref), [`simplegbQ`](@ref),
        [`gbAngle`](@ref) or [`gbAngleQ`](@ref))
- `opt`: Optical properties of the leaf ([`SimpleOptical`](@ref))
- `PAR`: Photosynthetically active radiation (umol/m2/s)
- `NIR`: Near-infrared radiation (W/m2)
- `ws`: Wind speed (m/s)
- `RH`: Relative humidity of the air
- `Tair`: Air temperature (K)
- `Ca`: Atmospheric CO2 concentration (μmol/mol)
- `P`: Air pressure (Pa)
- `O2`: Atmospheric O2 concentration (μmol/mol)
- `order`: Order of the root solving algorithm that finds leaf temperature
          (see Roots.jl package for more information).
- `xatol`: Absolute tolerance of the root solving algorithm (see Roots.jl package for more information),
- `maxfnevals`: Maximum number of function evaluations of the root solving algorithm (see Roots.jl package for more information).
- `net`: Whether to return net or gross CO2 assimilation.
- `verbose`: Whether to print the trace of the root solving algorithm (see Roots.jl package for more information).
- `gsw`: Stomatal conductance to water vapour (mol/m2/s). If `nothing` (default), it
         is calculated by the photosynthesis and stomatal conductance model.

# Details

Inputs maybe be either `Real` or `Quantity` types from Unitful.jl (i.e., with
physical units). If `Quantity` types are used, the output will be a `Quantity`
type and the air temperature may be given in any temperature unit (e.g., °C),
but the leaf temperature is always returned in K.

Transpiration is driven by the leaf-to-air vapour pressure deficit, that is, the
difference between the vapour pressure at saturation at leaf temperature and the
vapour pressure of the air (`RH` at `Tair`). The same deficit is used by the stomatal
conductance model.

When the stomatal conductance is supplied by the user (`gsw`, e.g., measured or
reduced by water stress), leaf temperature does not depend on photosynthesis and CO2
assimilation is calculated for the supplied conductance at the resulting leaf
temperature (see [`photosynthesis`](@ref)). `gsw` must be positive.

# Returns

A `NamedTuple` with fields `Tleaf` (leaf temperature, K), `A` (CO2 assimilation,
μmol/m^2/s; net or gross depending on the argument `net`) and `Tr` (transpiration,
mol/m^2/s). They are plain numbers for `C3` and `C4`, and `Quantity` objects in the
units given above for `C3Q` and `C4Q`. Access them by name (`out.Tleaf`) or by
destructuring (`Tleaf, A, Tr = solve_energy_balance(...)`).

# Examples

```jldoctest
julia> wet = solve_energy_balance(C3(), PAR = 1500.0, NIR = 300.0, RH = 0.5, Tair = 298.15);

julia> dry = solve_energy_balance(C3(), PAR = 1500.0, NIR = 300.0, RH = 0.5, Tair = 298.15, gsw = 0.05);

julia> dry.Tleaf > wet.Tleaf && dry.Tr < wet.Tr && dry.A < wet.A
true
```
"""
function solve_energy_balance(Ags::Union{C3Q, C4Q}; gb = simplegbQ(),
    opt = SimpleOptical(), PAR = 1000.0μmol / m^2 / s,
    NIR = 250.0W / m^2, ws = 1.0m / s, RH = 0.75,
    Tair = 298.0K, Ca = 400.0μmol / mol, P = 101.0kPa,
    O2 = 210.0mmol / mol, order = A42(), xatol = 0.01,
    maxfnevals = 100, net = true, verbose = false, gsw = nothing)
    solve_energy_balance(Ags, gb, opt, PAR, NIR, ws, RH, to_kelvin(Tair), Ca, P, O2,
        order, xatol, maxfnevals, net, verbose, gsw)
end
function solve_energy_balance(Ags::Union{C3, C4}; gb = simplegb(),
    opt = SimpleOptical(), PAR = 1000.0, NIR = 250.0,
    ws = 1.0, RH = 0.75, Tair = 298.0, Ca = 400.0,
    P = 101.0e3, O2 = 210.0e3, order = A42(), xatol = 0.01,
    maxfnevals = 100, net = true, verbose = false, gsw = nothing)
    solve_energy_balance(Ags, gb, opt, PAR, NIR, ws, RH, Tair, Ca, P, O2,
        order, xatol, maxfnevals, net, verbose, gsw)
end

# Range of leaf temperatures (relative to air temperature) where the solution
# of the energy balance is searched for (K)
const ΔTleaf = 20

function solve_energy_balance(pAgs, pgb, pEb, PAR, NIR, ws, RH, Tair, Ca, P, O2,
    order = A42(), xatol = 0.01, maxfnevals = 100, net = true, verbose = false,
    gsw = nothing)
    # Find the temperature
    Tleaf = find_zero(x -> energybalance(x, pgb, pAgs, pEb, PAR, NIR, ws, RH, Tair,
            Ca, P, O2, gsw = gsw),
        (Tair - ΔTleaf, Tair + ΔTleaf), order, xatol = xatol, maxfnevals = maxfnevals,
        verbose = verbose)
    energy_balance_fluxes(Tleaf, pAgs, pgb, PAR, ws, RH, Tair, Ca, P, O2, net, gsw)
end
function solve_energy_balance(pAgs, pgb, pEb, PAR::Quantity, NIR::Quantity,
    ws::Quantity, RH, Tair::Quantity, Ca::Quantity,
    P::Quantity, O2::Quantity, order = A42(),
    xatol = 0.01, maxfnevals = 100, net = true, verbose = false, gsw = nothing)
    Tair = to_kelvin(Tair)
    Tau = Tair / 1.0K
    Tleaf = find_zero(x -> energybalance(x * K, pgb, pAgs, pEb, PAR, NIR, ws, RH, Tair,
            Ca, P, O2, gsw = gsw),
        (Tau - ΔTleaf, Tau + ΔTleaf), order, xatol = xatol, maxfnevals = maxfnevals,
        verbose = verbose)
    energy_balance_fluxes(Tleaf * 1K, pAgs, pgb, PAR, ws, RH, Tair, Ca, P, O2, net, gsw)
end

# CO2 assimilation and transpiration at the leaf temperature that solves the energy
# balance
function energy_balance_fluxes(Tleaf, pAgs, pgb, PAR, ws, RH, Tair, Ca, P, O2, net, gsw)
    # Boundary layer conductances
    gbh, gbw, gbc = gb(pgb, ws, Tleaf, Tair, P)
    # A and gsc
    A, gsc = photosynthesis(pAgs,
        PAR = PAR,
        Tleaf = Tleaf,
        Tair = Tair,
        RH = RH,
        Ca = Ca,
        O2 = O2,
        gb = gbc,
        net = net,
        gsw = gsw)
    # Transpiration (with the conductance supplied by the user, if any, so that it is
    # not affected by rounding errors or changes of units in gsc)
    Tr = transpiration(gsw = isnothing(gsw) ? gsc * 1.6 : gsw,
        gbw = gbw,
        Tleaf = Tleaf,
        Tair = Tair,
        P = P,
        RH = RH)
    # Return the temperature and two fluxes
    return (Tleaf = Tleaf, A = A, Tr = Tr)
end

"""
    transpiration(;gsw = 0.1, gbw = 1.0, Tleaf = 300.0, Tair = 298.0, P = 101e3,
                   RH = 0.75)

Compute transpiration rate (mol/m^2/s) from conductance to water vapor and
environmental variables. Transpiration is driven by the leaf-to-air vapour pressure
deficit, that is, the difference between the vapour pressure at saturation at leaf
temperature and the vapour pressure of the air (`RH` at `Tair`). It is negative
(condensation) when the leaf is colder than the dew point of the air.

# Arguments
- `gsw`: Stomatal conductance to water vapor (mol/m^2/s)
- `gbw`: Boundary layer conductance to water vapor (mol/m^2/s)
- `Tleaf`: Leaf temperature (K)
- `Tair`: Air temperature (K)
- `P`: Air pressure (Pa)
- `RH`: Relative humidity of the air

# Details

Inputs may be either `Real` or `Quantity` types from Unitful.jl (i.e., with
physical units). If `Quantity` types are used, temperatures may be given in any
temperature unit (e.g., °C).

# Returns

The transpiration rate (mol/m^2/s): a plain number without units, or a `Quantity` in
mol/m^2/s with units (whatever the units of the inputs).
"""
function transpiration(; gsw = 0.1, gbw = 1.0, Tleaf = 300.0, Tair = 298.0, P = 101e3,
    RH = 0.75)
    vpd = VPD(to_kelvin(Tleaf), to_kelvin(Tair), RH)
    Tr = 1 / (1 / gsw + 1 / gbw) * vpd / P
    return flux_in_mol(Tr)
end

# With units, express a flux of water in mol/m^2/s. Otherwise the units would
# depend on the inputs (e.g., vpd in Pa and P in kPa give mol Pa m^-2 kPa^-1 s^-1).
# Without units, the number is returned unchanged.
flux_in_mol(Tr::Quantity) = uconvert(mol / m^2 / s, Tr)
flux_in_mol(Tr) = Tr
