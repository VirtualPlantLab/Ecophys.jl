
# Constants are takemn from NIST Reference on Constants, Units and Uncertainty
# https://physics.nist.gov/cuu/Constants/index.html

# Air properties that vary time are fitted to The Engineering Toolbox
# https://www.engineeringtoolbox.com/

# This needs to be revised to include the effecty of humidity with the equations
# by Tsilingris (2007, Thermophysical and transport properties of humid air
# at temperature range between 0 °C and 100 °C)

###############################################################################
################################## Constants ##################################
###############################################################################

# Gas constant
GasConstant(::Type{T}) where {T <: Real} = T(8.31446261815324) # J/K/mol
GasConstant(::Type{T}) where {T <: Quantity} = 8.31446261815324J / K / mol

# Stefan-Boltzmann constant for thermal radiation emmission
StefanBoltzmann(::Type{T}) where {T <: Real} = T(5.670374419e-8) # W/m2/K4
StefanBoltzmann(::Type{T}) where {T <: Quantity} = 5.670374419e-8W / m^2 / K^4

# Earth gravity
Gravity(::Type{T}) where {T <: Real} = T(9.7803274) # m/s^2
Gravity(::Type{T}) where {T <: Quantity} = 9.7803274m / s^2

# Energy of a umol of PAR
PAREnergy(::Type{T}) where {T <: Real} = T(1 / 4.56) # J/umol
PAREnergy(::Type{T}) where {T <: Quantity} = 1 / 4.56 * J / μmol

# 25 Celsius in Kelvin
Tref(::Type{T}) where {T <: Real} = T(298.15)
Tref(::Type{T}) where {T <: Quantity} = 298.15K

# 0 Celsius in Kelvin
T0(::Type{T}) where {T <: Real} = T(273.15)
T0(::Type{T}) where {T <: Quantity} = 273.15K

# Temperature in Murray's model for es(T)
Tb(::Type{T}) where {T <: Real} = T(35.86)
Tb(::Type{T}) where {T <: Quantity} = 35.86K

# es(T = 35.86 K) in Murray's model
es0(::Type{T}) where {T <: Real} = T(610.78) # Pa
es0(::Type{T}) where {T <: Quantity} = 610.78Pa

# 0 umol/m2/s
zeroflux(::Type{T}) where {T <: Real} = T(0.0) # μmol/m^2/s
zeroflux(::Type{T}) where {T <: Quantity} = 0.0μmol / m^2 / s

# 0 umol/mol
zeroconc(::Type{T}) where {T <: Real} = T(0.0) # μmol/mol
zeroconc(::Type{T}) where {T <: Quantity} = 0.0μmol / mol

# Express temperatures with units in Kelvin (e.g., when given in °C). Plain
# numbers are assumed to be in Kelvin already.
to_kelvin(T::Quantity) = uconvert(K, T)
to_kelvin(T) = T

###############################################################################
############################ Model constructors ###############################
###############################################################################

# Floating-point type shared by the parameters of a model, calculated from the
# numerical values of all the parameters given to the constructor (Bool flags are
# ignored). This allows creating models with integers (e.g., `Vcmax25 = 100`) or a
# mix of numerical types, which are converted to this type. Arguments of other types
# are left for the default constructor to reject with its usual error
parameter_type(args...) = float(promote_type(map(numeric_type, args)...))
numeric_type(::Bool) = Union{}
numeric_type(x::Real) = typeof(x)
numeric_type(x::Quantity) = typeof(ustrip(x))
numeric_type(x) = Union{}

###############################################################################
########################### Temperature responses #############################
###############################################################################

# Based on Yin & Struik (2009, NJAS-Wageningen Journal of Life Sciences)

# Exponential increase with temperature, no optimum, normalized at 25 °C
function arrhenius(p25, Ha, Tk)
    mode = typeof(Ha)
    R = GasConstant(mode)
    T₂₅ = Tref(mode)
    p25 * exp((Tk - T₂₅) * Ha / (T₂₅ * R * Tk))
end

# Increase with temperature with an optimum, normalized at 25 °C
function peaked(p25, Ha, Hd, S, Tk)
    mode = typeof(Ha)
    R = GasConstant(mode)
    T₂₅ = Tref(mode)
    term1 = arrhenius(p25, Ha, Tk)
    term2 = 1.0 + exp((T₂₅ * S - Hd) / (T₂₅ * R))
    term3 = 1.0 + exp((Tk * S - Hd) / (Tk * R))
    term1 * term2 / term3
end

###############################################################################
################################ VPD responses ################################
###############################################################################

# Equation by Murray (1967, Internal Report at the RAND corporation)
# Compute saturate air vapour pressure as a function of absolute temperature
function es(T)
    mode = typeof(T)
    T₀ = T0(mode)
    b = Tb(mode)
    es₀ = es0(mode)
    es₀ * exp(17.2693882 * (T - T₀) / (T - b))
end

# Compute VPD as a function of temperature and relative humidity
function VPD(T, RH)
    es(T) * (1.0 - RH)
end

# Leaf-to-air VPD: difference between the vapour pressure inside the leaf (saturated
# at leaf temperature) and the vapour pressure of the air (relative humidity RH at
# air temperature). It is negative when the leaf is colder than the dew point of the air
function VPD(Tleaf, Tair, RH)
    es(Tleaf) - RH * es(Tair)
end

###############################################################################
######################### User-supplied conductance ###########################
###############################################################################

# Stomatal conductance to CO2 from the conductance to water vapour supplied by the
# user (ratio of diffusivities of water vapour and CO2 in air). With units, the
# result is expressed in mol/m^2/s so that units do not pile up in the solvers
function gsc_from_gsw(gsw)
    gsw > zero(gsw) ||
        throw(ArgumentError("stomatal conductance to water vapour (gsw) must be positive, got $gsw"))
    canonical_conductance(gsw / 1.6)
end
canonical_conductance(g::Quantity) = uconvert(mol / m^2 / s, g)
canonical_conductance(g) = g

###############################################################################
################################ Air properties ###############################
###############################################################################

# Air thermal expansion coefficient
function ThermalExpansion(Tavg::T) where {T <: Real}
    1e-3 / (0.001Tavg + 0.0047)
end

function ThermalExpansion(Tavg::T) where {T <: Quantity}
    1e-3 / (0.001Tavg + 0.0047K)
end

# Kinematic viscosity
function KinematicViscosity(Tavg::T) where {T <: Real}
    T((1e-5Tavg * Tavg + 0.0034Tavg - 0.3328) * 1e-5) # m^2/s
end
function KinematicViscosity(Tavg::T) where {T <: Quantity}
    (1e-5 / K^2 * Tavg * Tavg + 0.0034 / K * Tavg - 0.3328) * 1e-5m^2 / s # m^2/s
end

# Thermal diffusivity
function ThermalDiffusivity(Tavg::T) where {T <: Real}
    T((0.0001Tavg * Tavg + 0.0561Tavg - 6.1952) * 1e-6) # m^2/s
end
function ThermalDiffusivity(Tavg::T) where {T <: Quantity}
    (0.0001Tavg * Tavg / K^2 + 0.0561 * Tavg / K - 6.1952) * 1e-6m^2 / s # m^2/s
end

# Molar volume
MolarVolume(Tavg, P) = GasConstant(typeof(Tavg)) * Tavg / P

# Air density
AirDensity(Tavg::T) where {T <: Real} = 1 / (0.0028Tavg + 0.0002) # kg/m^3
AirDensity(Tavg::T) where {T <: Quantity} = kg / m^3 / (0.0028 / K * Tavg + 0.0002)

# Specific heat of the air
SpecificHeat(Tavg::T) where {T <: Real} = (4e-7Tavg^2 - 0.0002Tavg + 1.0308) * 1e3 # J/kg/K
function SpecificHeat(Tavg::T) where {T <: Quantity}
    (4e-7Tavg * Tavg / (K^2) - 0.0002 / K * Tavg + 1.0308) * 1e3J / kg / K
end

# Molar heat of vaporization
MolarHeatVapour(Tavg::T) where {T <: Real} = 56.897e3 - 0.043e3 * Tavg # J/mol
MolarHeatVapour(Tavg::T) where {T <: Quantity} = (56.897e3 - 0.043e3 / K * Tavg) * J / mol
