### This file contains public API ###
# gb
# simplegb
# simplegbQ
# gbAngle
# gbAngleQ

import SpecialFunctions: beta

abstract type gbType end

"""
    gb(p::gbType, ws, Tleaf, Tair, P)

Compute boundary layer conductance for heat, water vapor and CO2.

# Arguments
- `p`: Model of boundary layer conductance ([`simplegb`](@ref), [`simplegbQ`](@ref),
       [`gbAngle`](@ref) or [`gbAngleQ`](@ref))
- `ws`: Wind speed (m/s)
- `Tleaf`: Leaf temperature (K)
- `Tair`: Air temperature (K)
- `P`: Air pressure (Pa)

# Returns

A `NamedTuple` with fields:
- `gbh`: Boundary layer conductance for heat (mol/m2/s)
- `gbw`: Boundary layer conductance for water vapor (mol/m²/s)
- `gbc`: Boundary layer conductance for CO2 (mol/m²/s)

The conductances are plain numbers when the inputs are plain numbers (temperatures in
K, wind speed in m/s, pressure in Pa) and `Quantity` objects when they have units.
Access them by name (`out.gbw`) or by destructuring (`gbh, gbw, gbc = gb(...)`).

# Examples

```jldoctest
julia> out = gb(simplegb(d = 0.05), 1.0, 300.0, 298.0, 101e3);

julia> out.gbw > out.gbc
true
```
"""
function gb(p::gbType, ws, Tleaf, Tair, P)
    # Temperatures with units may be given in any unit (e.g., °C)
    Tleaf, Tair = to_kelvin(Tleaf), to_kelvin(Tair)
    # Compute constants with the proper units
    mode = typeof(ws)
    Tavg = (Tleaf + Tair) / 2
    a = ThermalExpansion(Tavg)
    g = Gravity(mode)
    ν = KinematicViscosity(Tavg)
    k = ThermalDiffusivity(Tavg)
    Mv = MolarVolume(Tavg, P)
    R = GasConstant(mode)

    # Nusselt number under free convection
    # DO NOT USE EXPONENTIATION BECAUSE IT MESSES UP INTEGRATION WITH UNITFUL.JL
    Gr::Float64 = a * g * p.d * p.d * p.d * abs(Tleaf - Tair) / (ν * ν) # Grashof number
    Nufree::Float64 = 0.5 * Gr^0.25 # Horizontal flat plate - laminar flow

    # Forced convection with effect of aspect ratio and inclination
    Re::Float64 = p.d * ws / ν
    Nuforced::Float64 = Nuforc(Re) # Flat plate - laminar & turbulent flow
    front::Float64, back::Float64 = enhancegb(p) # Empirical model based on data reviewed by Schuepp(1993)
    Nuforced = Nuforced / 2 * (front + back)

    # Mixed convection formula proposed by Schuepp (1993)
    Nu::Float64 = (Nufree^3.5 + Nuforced^3.5)^(1 / 3.5)
    # Boundary layer conductances
    gbh = Nu * k / p.d / Mv
    gbw = gbh / 0.93
    gbc = gbw / 1.37 # CO2 diffuses more slowly than water vapour

    (gbh = gbh, gbw = gbw, gbc = gbc)
end

# Transition from laminar to turbulent flow
transition() = (log(999) / 5e3, 2e4)

# Compute Nusselt number under forced convection for a horizontal flat plate
Nulam(Re) = 0.6 * Re^0.5
Nuturb(Re) = 0.032 * Re^0.8
# Weight of turbulent flow: goes from 0 (laminar, low Re) to 1 (turbulent, high Re)
Nulog(Re, k, Reo) = 1 / (1 + exp(-k * (Re - Reo)))
function Nuforc(Re)
    k, Reo = transition()
    w = Nulog(Re, k, Reo)
    (1 - w) * Nulam(Re) + w * Nuturb(Re)
end

##### Classic model of boundary layer conductance #####

abstract type simplegbType <: gbType end

"""
    simplegb(; d = 0.01)

Simple model of boundary layer conductance, which only accounts for the
characteristic length of the leaf. Used by [`gb`](@ref) and
[`solve_energy_balance`](@ref). See [`simplegbQ`](@ref) for the same model with
physical units.

# Fields
- `d`: Characteristic leaf length (m)

The field is part of the public API and can be read with dot notation (`p.d`).
`simplegb` is immutable: to change the characteristic length, create a new object
(e.g., `simplegb(d = 0.05)`).
"""
Base.@kwdef struct simplegb{T <: Real} <: simplegbType
    d::T = 0.01 # Characteristic length (m)
end
# Accept integers (converted to floating-point numbers)
simplegb(d::Integer) = simplegb(float(d))

"""
    simplegbQ(; d = 0.01m)

Simple model of boundary layer conductance with the characteristic length as a
`Quantity` from Unitful.jl. Same as [`simplegb`](@ref), but `d` may be given in any
unit of length (e.g., `d = 5.0cm`), and is stored in the unit given.

# Fields
- `d`: Characteristic leaf length (m)

The field is part of the public API and can be read with dot notation (`p.d`).
`simplegbQ` is immutable: to change the characteristic length, create a new object.
"""
Base.@kwdef struct simplegbQ{T <: Real} <: simplegbType
    d::Quantity{T, dimension(m)} = 0.01m # Characteristic length (m)
end
# Accept integers (converted to floating-point numbers)
simplegbQ(d::Quantity{<:Integer, dimension(m)}) = simplegbQ(float(d))

function enhancegb(p::simplegbType)
    return (1.0, 1.0)
end

##### Effect of leaf angle and aspect ratio on boundary layer conductance #####

abstract type gbAngleType <: gbType end
"""
    gbAngle(; d = 0.01, ang = 0.0, ar = 1.0, fangm = 1.381, fangk = 0.034,
    α = 2.738, b0_0 = 0.455, d_b0 = 2.625, b0_n = 0.373, b0_KAR = 28.125,  db_0 = 0.085,
    d_db = 0.437, db_n = 5.175, db_KAR = 0.884,  β_0 = 3.362, d_β = 17.664, β_n = 4.727,
    β_KAR = 0.677)

Model of boundary layer conductance that accounts for the inclination angle and the
aspect ratio of the leaf, as well as the differences between the front and back side
of the leaf. It uses unpublished equations fitted to the data reviewed by Schuepp
(1993). Used by [`gb`](@ref) and [`solve_energy_balance`](@ref). See
[`gbAngleQ`](@ref) for the same model with physical units.

# Fields
- `d`: Characteristic leaf length (m)
- `ang`: Leaf inclination angle (°)
- `ar`: Leaf aspect ratio (length/width)
- `fangm`: Maximum enhancement factor of the front side due to inclination angle
- `fangk`: Rate of increase of the enhancement factor of the front side with inclination angle (1/°)
- `α`: First shape parameter of the beta function of inclination angle (back side)
- `b0_0`, `d_b0`, `b0_n`, `b0_KAR`: Effect of aspect ratio on the baseline `b0` of the
  enhancement factor of the back side (value at `ar = 0`, maximum increase, exponent
  and aspect ratio at half of the increase)
- `db_0`, `d_db`, `db_n`, `db_KAR`: Same for the height factor `db` of the beta function
- `β_0`, `d_β`, `β_n`, `β_KAR`: Same for the second shape parameter `β` of the beta
  function

# Details

The forced-convection conductance of a flat plate is multiplied by the average of
the enhancement factors of the front and back sides of the leaf. For the front side,
the factor increases with the inclination angle (`ang`, in degrees):

    front = fangm - (fangm - 1) * exp(-fangk * ang)

For the back side, the factor is a beta function of the inclination angle (relative
to 90°), whose parameters depend on the aspect ratio (`ar`):

    back = b0 + db * (ang/90)^(α - 1) * (1 - ang/90)^(β - 1) / B(α, β)

where `B` is the beta function and each of `b0`, `db` and `β` is calculated from the
aspect ratio as `X = X_0 + d_X * ar^X_n / (X_KAR^X_n + ar^X_n)`. Below 3° the
factor of the back side is interpolated linearly to 1 at 0°.

The fields are part of the public API and can be read with dot notation (e.g.,
`p.ang`). `gbAngle` is immutable: to change a parameter, create a new object (e.g.,
`gbAngle(d = 0.05, ang = 30)`). Parameters may be given as integers or floating-point numbers of any precision
(e.g., `ang = 30`): they are all converted to a common floating-point type
(`Float64` unless all of them have a lower precision).

# References

Schuepp, P. H. (1993). Tansley Review No. 59. Leaf boundary layers. New Phytologist,
125(3), 477-507. https://doi.org/10.1111/j.1469-8137.1993.tb03898.x
"""
Base.@kwdef struct gbAngle{T <: Real} <: gbAngleType
    d::T = 0.01   # Characteristic length (m)
    ang::T = 0.0  # Leaf inclination angle (°)
    ar::T = 1.0  # Leaf aspect ratio (length/width)
    # Enhancement of front boundary layer conductance due to leaf inclination angle
    fangm::T = 1.381 # Maximum enhancement factor
    fangk::T = 0.034 # Exponent in response
    # Effect on back boundary layer conductance due to leaf inclination angle and aspect ratio
    α::T = 2.738
    # 1. Effect of aspect ratio on the baseline of the enhancement factor (back side)
    b0_0::T = 0.455
    d_b0::T = 2.625
    b0_n::T = 0.373
    b0_KAR::T = 28.125
    # 2. Effect of aspect ratio on height factor of beta density function
    db_0::T = 0.085
    d_db::T = 0.437
    db_n::T = 5.175
    db_KAR::T = 0.884
    # 3. Effect of aspect ratio on the second shape parameter of the beta function
    β_0::T = 3.362
    d_β::T = 17.664
    β_n::T = 4.727
    β_KAR::T = 0.677
end
# Accept integers and mixed numerical types (converted to a common floating-point type)
gbAngle(args...) = gbAngle{parameter_type(args...)}(args...)

"""
    gbAngleQ(; d = 0.01m, ang = 0.0, ar = 1.0, fangm = 1.381, fangk = 0.034,
    α = 2.738, b0_0 = 0.455, d_b0 = 2.625, b0_n = 0.373, b0_KAR = 28.125,  db_0 = 0.085,
    d_db = 0.437, db_n = 5.175, db_KAR = 0.884,  β_0 = 3.362, d_β = 17.664, β_n = 4.727,
    β_KAR = 0.677)

Model of boundary layer conductance that accounts for the inclination angle and the
aspect ratio of the leaf, with the characteristic length as a `Quantity` from
Unitful.jl. Same as [`gbAngle`](@ref), but `d` may be given in any unit of length
(e.g., `d = 5.0cm`) and is stored in the unit given. The other parameters are plain
numbers (the inclination angle in degrees).

# Fields
- `d`: Characteristic leaf length (m)
- `ang`: Leaf inclination angle (°)
- `ar`: Leaf aspect ratio (length/width)
- `fangm`: Maximum enhancement factor of the front side due to inclination angle
- `fangk`: Rate of increase of the enhancement factor of the front side with inclination angle (1/°)
- `α`: First shape parameter of the beta function of inclination angle (back side)
- `b0_0`, `d_b0`, `b0_n`, `b0_KAR`: Effect of aspect ratio on the baseline `b0` of the
  enhancement factor of the back side (value at `ar = 0`, maximum increase, exponent
  and aspect ratio at half of the increase)
- `db_0`, `d_db`, `db_n`, `db_KAR`: Same for the height factor `db` of the beta function
- `β_0`, `d_β`, `β_n`, `β_KAR`: Same for the second shape parameter `β` of the beta
  function

# Details

The forced-convection conductance of a flat plate is multiplied by the average of
the enhancement factors of the front and back sides of the leaf. For the front side,
the factor increases with the inclination angle (`ang`, in degrees):

    front = fangm - (fangm - 1) * exp(-fangk * ang)

For the back side, the factor is a beta function of the inclination angle (relative
to 90°), whose parameters depend on the aspect ratio (`ar`):

    back = b0 + db * (ang/90)^(α - 1) * (1 - ang/90)^(β - 1) / B(α, β)

where `B` is the beta function and each of `b0`, `db` and `β` is calculated from the
aspect ratio as `X = X_0 + d_X * ar^X_n / (X_KAR^X_n + ar^X_n)`. Below 3° the
factor of the back side is interpolated linearly to 1 at 0°.

The fields are part of the public API and can be read with dot notation (e.g.,
`p.ang`). `gbAngleQ` is immutable: to change a parameter, create a new object.
"""
Base.@kwdef struct gbAngleQ{T <: Real, dT} <: gbAngleType
    d::dT = 0.01m # Characteristic length (m)
    ang::T = 0.0 # Leaf inclination angle (°)
    ar::T = 1.0 # Leaf aspect ratio (length/width)
    # Enhancement of front boundary layer conductance due to leaf inclination angle
    fangm::T = 1.381 # Maximum enhancement factor
    fangk::T = 0.034 # Exponent in response
    # Effect on back boundary layer conductance due to leaf inclination angle and aspect ratio
    α::T = 2.738
    # 1. Effect of aspect ratio on the baseline of the enhancement factor (back side)
    b0_0::T = 0.455
    d_b0::T = 2.625
    b0_n::T = 0.373
    b0_KAR::T = 28.125
    # 2. Effect of aspect ratio on height factor of beta density function
    db_0::T = 0.085
    d_db::T = 0.437
    db_n::T = 5.175
    db_KAR::T = 0.884
    # 3. Effect of aspect ratio on the second shape parameter of the beta function
    β_0::T = 3.362
    d_β::T = 17.664
    β_n::T = 4.727
    β_KAR::T = 0.677
end
# Accept integers and mixed numerical types (converted to a common floating-point type)
gbAngleQ(d, args...) = gbAngleQ{parameter_type(args...), typeof(float(d))}(float(d), args...)

# Compute the effects of leaf angle and aspect ratio on the front and back boundary layer conductance
function enhancegb(p::gbAngleType)
    # Enhancement on the front side
    front = (p.fangm - (p.fangm - 1.0) * exp(-p.ang * p.fangk))
    # Efect on the back side
    b0 = p.b0_0 + p.d_b0 * p.ar^p.b0_n / (p.b0_KAR^p.b0_n + p.ar^p.b0_n)
    db = p.db_0 + p.d_db * p.ar^p.db_n / (p.db_KAR^p.db_n + p.ar^p.db_n)
    β = p.β_0 + p.d_β * p.ar^p.β_n / (p.β_KAR^p.β_n + p.ar^p.β_n)
    thres = b0 + db * ((3.0 / 90.0)^(p.α - 1) * (1 - 3.0 / 90.0)^(β - 1)) / beta(p.α, β)
    back = ifelse(p.ang > 3.0,
        b0 + db * ((p.ang / 90)^(p.α - 1) * (1 - p.ang / 90)^(β - 1)) / beta(p.α, β),
        1 + (thres - 1) / 3 * p.ang)
    (front, back)
end
