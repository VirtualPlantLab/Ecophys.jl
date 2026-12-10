# In development. If you find any issue, please report it to the repository. Thank you for your collaboration!

### This file contains public API ###
# Organ, OrganQ
# compute_potential_GR

abstract type OrganType end

# Units of thermal time in OrganQ (°C d, which is the same as K d for differences in temperature)
const ThermalTime = u"K*d"

"""
    Organ(; f = [0.53, 0.25, 0.05, 0.05, 0.06, 0.06], te = 100.0, tm = 50.0,
          tb = 10.0, wmax = 0.1, tt = 20.0)

Parameters of the growth model of a plant organ, used by
[`compute_potential_GR`](@ref) (thermal times and weight) and [`compute_ASRQ`](@ref)
(`f`). See [`OrganQ`](@ref) for the same parameters with physical units.

# Fields
- `f`: fraction of dry matter allocated to different carbon pools of newly formed material, [carbohydrates, proteins, lipids, lignin, organic acids, minerals]
- `te`: thermal time at which growth ends, [°C d]
- `tm`: thermal time at which growth rate is maximum, [°C d]
- `tb`: thermal time at which growth begins, [°C d]
- `wmax`: maximum (final) weight of the organ, [g]
- `tt`: current thermal time, [°C d]

The parameters must satisfy `tb ≤ tm < te`.

# Accessing and modifying parameters

The fields listed above are part of the public API. Read a parameter with dot
notation (`p.wmax`) and, since `Organ` is mutable, modify it in place. This is how the
current thermal time is updated during a simulation:

```jldoctest
julia> organ = Organ(tt = 20.0);

julia> organ.tt += 10.0;

julia> organ.tt
30.0
```
"""
Base.@kwdef mutable struct Organ <: OrganType
    f::Vector{Float64} = [0.53, 0.25, 0.05, 0.05, 0.06, 0.06] # Fractions of dry matter allocated to different carbon pools of newly formed material
    te::Float64 = 100.0 # Thermal time at which growth ends, [°C d]
    tm::Float64 = 50.0 # Thermal time at which growth rate is maximum, [°C d]
    tb::Float64 = 10.0 # Thermal time at which growth begins, [°C d]
    wmax::Float64 = 0.1 # Maximum organ weight, [g]
    tt::Float64 = 20.0 # Current thermal time, [°C d]
end

"""
    OrganQ(; f = [0.53, 0.25, 0.05, 0.05, 0.06, 0.06], te = 100.0u"K*d",
           tm = 50.0u"K*d", tb = 10.0u"K*d", wmax = 0.1u"g", tt = 20.0u"K*d")

Data structure to store all parameters for the growth model of a plant organ
using `Quantity` objects from Unitful.jl. Same as [`Organ`](@ref) but thermal
times must have dimensions of temperature × time and `wmax` of mass. Thermal time
is expressed in K d by default, which is equivalent to °C d (Unitful.jl does not
allow multiplying °C by a time). Any other units of the right dimensions may be
used (e.g., `2400.0u"K*hr"` or `100.0u"mg"`).

# Fields
- `f`: fraction of dry matter allocated to different carbon pools of newly formed material, [carbohydrates, proteins, lipids, lignin, organic acids, minerals]
- `te`: thermal time at which growth ends
- `tm`: thermal time at which growth rate is maximum
- `tb`: thermal time at which growth begins
- `wmax`: maximum (final) weight of the organ
- `tt`: current thermal time

The parameters must satisfy `tb ≤ tm < te`.

# Accessing and modifying parameters

The fields listed above are part of the public API. Read a parameter with dot
notation (`p.wmax`) and, since `OrganQ` is mutable, modify it in place with a value
of the right dimension (e.g., `p.tt += 10.0u"K*d"`; a value with the wrong dimension
throws a `Unitful.DimensionError`). The numerical values may be integers or
floating-point numbers (e.g., `tt = 30u"K*d"`), and are converted to a common
floating-point type.
"""
Base.@kwdef mutable struct OrganQ{T <: Real} <: OrganType
    f::Vector{T} = [0.53, 0.25, 0.05, 0.05, 0.06, 0.06] # Fractions of dry matter allocated to different carbon pools of newly formed material
    te::Quantity{T, dimension(ThermalTime)} = 100.0ThermalTime # Thermal time at which growth ends
    tm::Quantity{T, dimension(ThermalTime)} = 50.0ThermalTime # Thermal time at which growth rate is maximum
    tb::Quantity{T, dimension(ThermalTime)} = 10.0ThermalTime # Thermal time at which growth begins
    wmax::Quantity{T, dimension(g)} = 0.1g # Maximum organ weight
    tt::Quantity{T, dimension(ThermalTime)} = 20.0ThermalTime # Current thermal time
end
# Accept integers and mixed numerical types (converted to a common floating-point type)
function OrganQ(f, args...)
    T = float(promote_type(eltype(f), map(x -> typeof(ustrip(x)), args)...))
    OrganQ{T}(f, args...)
end

"""
    compute_potential_GR(t = 20.0, te = 100.0, tm = 50.0, tb = 10.0, wmax = 0.1)
    compute_potential_GR(par::Organ)
    compute_potential_GR(par::OrganQ)

Compute the potential growth rate of an organ as a function of thermal time
using the beta growth function of Yin et al. (2003), i.e., their eqn (7) with
δ = 1:

    c = cm * (te - t)/(te - tm) * ((t - tb)/(tm - tb))^((tm - tb)/(te - tm))

for `tb ≤ t ≤ te` and `c = 0` otherwise. The maximum growth rate `cm`, reached
at `tm`, is calculated such that the integral of the growth rate between `tb`
and `te` equals `wmax` (eqn 9 of Yin et al. (2003), shifted to start at `tb`):

    cm = wmax * (2te - tm - tb)/((te - tb)(te - tm)) * ((tm - tb)/(te - tb))^((tm - tb)/(te - tm))

The arguments (or the fields of `par`) are:
- `t` (`tt` in `par`): current thermal time, [°C d]
- `te`: thermal time at which growth ends, [°C d]
- `tm`: thermal time at which growth rate is maximum, [°C d]
- `tb`: thermal time at which growth begins, [°C d]
- `wmax`: maximum (final) weight of the organ, [g]

The parameters must satisfy `tb ≤ tm < te`, otherwise an `ArgumentError` is
thrown.

# Returns
The potential growth rate per unit of thermal time: a plain number in g/(°C d) for
the version without units (or the units of `wmax` divided by the units of thermal
time) and for `Organ`, and a `Quantity` in g/(K d) for `OrganQ` (equivalent to
g/(°C d)).

# Examples
```julia
compute_potential_GR()
compute_potential_GR(Organ())
compute_potential_GR(OrganQ())
```

# References
Yin, X., Goudriaan, J., Lantinga, E. A., Vos, J., & Spiertz, H. J. (2003). A
flexible sigmoid function of determinate growth. Annals of Botany, 91(3), 361-371.
https://doi.org/10.1093/aob/mcg029
"""
function compute_potential_GR(t = 20.0, te = 100.0, tm = 50.0, tb = 10.0, wmax = 0.1)
    tb <= tm < te || throw(ArgumentError("The parameters of the growth model must satisfy tb ≤ tm < te (got tb = $tb, tm = $tm, te = $te)"))
    # Maximum growth rate (reached at tm)
    q = (tm - tb) / (te - tm)
    cm = wmax * (2 * te - tm - tb) / ((te - tb) * (te - tm)) * ((tm - tb) / (te - tb))^q
    # Growth rate
    (t > te || t < tb) ? zero(cm) : cm * ((te - t) / (te - tm)) * ((t - tb) / (tm - tb))^q
end

function compute_potential_GR(par::Organ)
    compute_potential_GR(par.tt, par.te, par.tm, par.tb, par.wmax)
end

function compute_potential_GR(par::OrganQ)
    # Convert to canonical units before removing them
    t, te, tm, tb = (ustrip(ThermalTime, x) for x in (par.tt, par.te, par.tm, par.tb))
    wmax = ustrip(g, par.wmax)
    compute_potential_GR(t, te, tm, tb, wmax) * g / ThermalTime
end
