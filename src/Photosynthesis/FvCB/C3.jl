### This file contains public API ###
# C3
# C3Q
# photosynthesis

abstract type FvCB <: Ags end
abstract type C3Type <: FvCB end

"""
    C3(; Sco25 = 2800.0, E_Sco = -24.46e3, Kmc25 = 270.0, E_Kmc = 80.99e3,
        Kmo25 = 165.0e3, E_Kmo = 23.72e3, Vcmax25 = 120.0, E_Vcmax = 65.33e3,
        simpleJ = false, k2ll = 0.35, theta = 0.7, Phi2 = 0.82, sigma2 = 0.5,
        beta = 0.85, fcyc = 0.1,
        fpseudo = 0.05, Jmax25 = 230.0, E_Jmax = 30.0e3, D_Jmax = 200.0e3,
        S_Jmax = 650.0, TPU25 = 12.0, E_TPU = 53.1e3, D_TPU = 201.8e3,
        S_TPU = 650.0, Rd25 = 1.2, E_Rd = 46.39e3, gm25 = 0.4, E_gm = 49.6e3,
        D_gm = 437.4e3, S_gm = 1400.0, gso = 0.01, a1 = 0.85, b1 = 0.14e-3)

Parameters of the C3 model of photosynthesis and stomatal conductance (Yin & Struik,
2009), used by [`photosynthesis`](@ref) and [`solve_energy_balance`](@ref). See
[`C3Q`](@ref) for the same model with physical units.

Each parameter is a keyword argument of the constructor (the defaults correspond to
Table 2 of Yin & Struik, 2009) and is stored in the field with the same name.

# Fields
- `Sco25`: Sc/o parameter at 25 °C (dimensionless)
- `E_Sco`: Apparent activation energy of Sc/o (J/mol)
- `Kmc25`: Km for CO2 at 25 C (μmol/mol)
- `E_Kmc`: Activation energy of Kmc (J/mol)
- `Kmo25`: Km for O2 at 25 C (umol/mol)
- `E_Kmo`: Activation energy of Kmo (J/mol)
- `Vcmax25`: Maximum rate of carboxylation at 25 C (μmol/m2/s)
- `E_Vcmax`: Activation energy of Vcmax (J/mol)
- `theta`: Curvature parameter
- `simpleJ`: Use k2ll rather than calculating from other parameters
- `k2ll`: Low-light use efficiency for electron transport
- `Phi2`: Low-light PSII quantum yield
- `sigma2`: Partitioning of excitation between PSII and PSI
- `beta`: Leaf absorptance of PAR
- `fcyc`:  Fraction of electrons at PSI that follow cyclic transport around PSI
- `fpseudo`: Fraction of electrons at PSI that are used by alternative electron sinks
- `Jmax25`: Maximum rate of electron transport (μmol/m2/s)
- `E_Jmax`: Activation energy Jmax (J/mol)
- `D_Jmax`: Deactivation energy of Jmax (J/mol)
- `S_Jmax`: Entropy term for Jmax (J/K/mol)
- `TPU25`: Maximum rate of triose phosphate utilisation (μmol/m2/s)
- `E_TPU`: Activation energy TPU (J/mol)
- `D_TPU`: Deactivation energy of TPU (J/mol)
- `S_TPU`: Entropy term for TPU (J/K/mol)
- `Rd25`: Respiration rate at 25 C (μmol/m2/s)
- `E_Rd`: Activation energy of Rd (J/mol)
- `gm25`: Mesophyll conductance at 25 C (mol/m2/s)
- `E_gm`: Activation energy of gm (J/mol)
- `D_gm`: Deactivation energy of gm (J/mol)
- `S_gm`: Entropy term for gm (J/K/mol)
- `gso`: Minimum stomatal conductance to fluxes of CO2 in darkness (mol/m2/s)
- `a1`: Empirical parameter in gs formula
- `b1`: Empirical parameter in gs formula (1/Pa)

# Accessing and modifying parameters

The fields listed above are part of the public API. Read a parameter with dot
notation (`p.Vcmax25`) and, since `C3` is mutable, modify it in place (e.g.,
`p.Vcmax25 = 100.0`). Parameters (except `simpleJ`, which is a `Bool`) may be given as integers or floating-point numbers of any precision
(e.g., `Vcmax25 = 100`): they are all converted to a common floating-point type
(`Float64` unless all of them have a lower precision).

# Examples

```jldoctest
julia> p = C3(Vcmax25 = 100.0);

julia> p.Vcmax25
100.0

julia> p.Vcmax25 = 150.0;

julia> photosynthesis(p, PAR = 1500.0).A > photosynthesis(C3(Vcmax25 = 100.0), PAR = 1500.0).A
true
```

# References

Yin, X., & Struik, P. C. (2009). C3 and C4 photosynthesis models: An overview from
the perspective of crop modelling. NJAS - Wageningen Journal of Life Sciences, 57(1),
27-38. https://doi.org/10.1016/j.njas.2009.07.001
"""
Base.@kwdef mutable struct C3{T <: Real} <: C3Type
    # Rubisco CO2/O2 specificity
    Sco25::T = 2800.0 # Sc/o parameter at 25 C
    E_Sco::T = -24.46e3 # Apparent activation energy of Sc/o (J/mol)
    # Michaelis-Menten constants carboxylation (J/mol/K)
    Kmc25::T = 270.0 # Km for CO2 at 25 C (μmol/mol)
    E_Kmc::T = 80.99e3 # Activation energy of Kmc (J/mol)
    # Michaelis-Menten constants oxygenation
    Kmo25::T = 165.0e3 # Km for O2 at 25 C (umol/mol)
    E_Kmo::T = 23.72e3 # Activation energy of Kmo (J/mol)
    # Rubisco activity
    Vcmax25::T = 120.0 # Maximum rate of carboxylation at 25 C (μmol/m2/s)
    E_Vcmax::T = 65.33e3 # Activation energy of Vcmax (J/mol)
    # Electron transport
    simpleJ::Bool = false # Use k2ll rather than calculating from other parameters
    k2ll::T = 0.35 # Low-light use efficiency for electron transport (only when simpleJ = true)
    theta::T = 0.7 # Curvature parameter
    Phi2::T = 0.82 # Low-light PSII quantum yield
    sigma2::T = 0.5# Partitioning of excitation between PSII and PSI
    beta::T = 0.85 # Leaf absorptance of PAR
    fcyc::T = 0.1 #  Fraction of electrons at PSI that follow cyclic transport around PSI
    fpseudo::T = 0.05 # Fraction of electrons at PSI that are used by alternative electron sinks
    Jmax25::T = 230.0 # Maximum rate of electron transport (μmol/m2/s)
    E_Jmax::T = 30.0e3 # Activation energy Jmax (J/mol)
    D_Jmax::T = 200.0e3 # Deactivation energy of Jmax (J/mol)
    S_Jmax::T = 650.0 # Entropy term for Jmax (J/K/mol)
    # Triose phosphate utilisation
    TPU25::T = 12.0 # Maximum rate of triose phosphate utilisation (μmol/m2/s)
    E_TPU::T = 53.1e3 # Activation energy TPU (J/mol)
    D_TPU::T = 201.8e3 # Deactivation energy of TPU (J/mol)
    S_TPU::T = 650.0 # Entropy term for TPU (J/K/mol)
    # Respiration
    Rd25::T = 1.2 # Respiration rate at 25 C (μmol/m2/s)
    E_Rd::T = 46.39e3 # Activation energy of Rd (J/mol)
    # Mesophyll conductance
    gm25::T = 0.4 # Mesophyll conductance at 25 C (mol/m2/s)
    E_gm::T = 49.6e3 # Activation energy of gm (J/mol)
    D_gm::T = 437.4e3 # Deactivation energy of gm (J/mol)
    S_gm::T = 1400.0 # Entropy term for gm (J/K/mol)
    # Stomatal conductance
    gso::T = 0.01 # Minimum stomatal conductance to fluxes of CO2 in darkness (mol/m2/s)
    a1::T = 0.85 # Empirical parameter in gs formula
    b1::T = 0.14e-3 # Empirical parameter in gs formula (1/Pa)
end
# Accept integers and mixed numerical types (converted to a common floating-point type)
C3(args...) = C3{parameter_type(args...)}(args...)

"""
    C3Q(; Sco25 = 2800.0, E_Sco = -24.46e3J/mol, Kmc25 = 270.0μmol/mol, E_Kmc = 80.99e3J/mol,
         Kmo25 = 165.0e3μmol/mol, E_Kmo = 23.72e3J/mol, Vcmax25 = 120.0μmol/m^2/s, E_Vcmax = 65.33e3J/mol,
         simpleJ = false, k2ll = 0.35, theta = 0.7, Phi2 = 0.82, sigma2 = 0.5, beta = 0.85, fcyc = 0.1, fpseudo = 0.05,
         Jmax25 = 230.0μmol/m^2/s, E_Jmax = 30.0e3J/mol, D_Jmax = 200.0e3J/mol, S_Jmax = 650.0J/mol/K,
         TPU25 = 12.0μmol/m^2/s, E_TPU = 53.1e3J/mol, D_TPU = 201.8e3J/mol, S_TPU = 650.0J/mol/K,
         Rd25 = 1.2μmol/m^2/s, E_Rd = 46.39e3J/mol, gm25 = 0.4mol/m^2/s, E_gm = 49.6e3J/mol,
         D_gm = 437.4e3J/mol, S_gm = 1400.0J/mol/K, gso = 0.01mol/m^2/s, a1 = 0.85, b1 = 0.14e-3/Pa)

Parameters of the C3 model of photosynthesis and stomatal conductance (Yin & Struik,
2009) as `Quantity` objects from Unitful.jl, used by [`photosynthesis`](@ref) and
[`solve_energy_balance`](@ref). Same as [`C3`](@ref), but the parameters with physical
dimensions are stored with units. They may be given in any unit of the right dimension
(e.g., `Vcmax25 = 0.1mmol/m^2/s` or `E_Vcmax = 65.33kJ/mol`) and are stored in the
units given. Dimensionless parameters (`Sco25`, `k2ll`, `theta`, `Phi2`, `sigma2`,
`beta`, `fcyc`, `fpseudo` and `a1`) are plain numbers.

# Fields
- `Sco25`: Sc/o parameter at 25 °C (dimensionless)
- `E_Sco`: Apparent activation energy of Sc/o (J/mol)
- `Kmc25`: Km for CO2 at 25 C (μmol/mol)
- `E_Kmc`: Activation energy of Kmc (J/mol)
- `Kmo25`: Km for O2 at 25 C (umol/mol)
- `E_Kmo`: Activation energy of Kmo (J/mol)
- `Vcmax25`: Maximum rate of carboxylation at 25 C (μmol/m2/s)
- `E_Vcmax`: Activation energy of Vcmax (J/mol)
- `theta`: Curvature parameter
- `simpleJ`: Use k2ll rather than calculating from other parameters
- `k2ll`: Low-light use efficiency for electron transport
- `Phi2`: Low-light PSII quantum yield
- `sigma2`: Partitioning of excitation between PSII and PSI
- `beta`: Leaf absorptance of PAR
- `fcyc`:  Fraction of electrons at PSI that follow cyclic transport around PSI
- `fpseudo`: Fraction of electrons at PSI that are used by alternative electron sinks
- `Jmax25`: Maximum rate of electron transport (μmol/m2/s)
- `E_Jmax`: Activation energy Jmax (J/mol)
- `D_Jmax`: Deactivation energy of Jmax (J/mol)
- `S_Jmax`: Entropy term for Jmax (J/K/mol)
- `TPU25`: Maximum rate of triose phosphate utilisation (μmol/m2/s)
- `E_TPU`: Activation energy TPU (J/mol)
- `D_TPU`: Deactivation energy of TPU (J/mol)
- `S_TPU`: Entropy term for TPU (J/K/mol)
- `Rd25`: Respiration rate at 25 C (μmol/m2/s)
- `E_Rd`: Activation energy of Rd (J/mol)
- `gm25`: Mesophyll conductance at 25 C (mol/m2/s)
- `E_gm`: Activation energy of gm (J/mol)
- `D_gm`: Deactivation energy of gm (J/mol)
- `S_gm`: Entropy term for gm (J/K/mol)
- `gso`: Minimum stomatal conductance to fluxes of CO2 in darkness (mol/m2/s)
- `a1`: Empirical parameter in gs formula
- `b1`: Empirical parameter in gs formula (1/Pa)

# Accessing and modifying parameters

The fields listed above are part of the public API. Read a parameter with dot
notation (`p.Vcmax25`) and, since `C3Q` is mutable, modify it in place with a value of
the right dimension (e.g., `p.Vcmax25 = 100.0μmol/m^2/s`; a value with the wrong
dimension throws a `Unitful.DimensionError`). As for [`C3`](@ref), the numerical
values may be integers or floating-point numbers, and are converted to a common
floating-point type.

# Examples

```jldoctest
julia> using Unitful

julia> p = C3Q(Vcmax25 = 100.0u"μmol/m^2/s");

julia> p.Vcmax25
100.0 μmol m^-2 s^-1

julia> p.Vcmax25 = 0.15u"mmol/m^2/s";

julia> photosynthesis(p, PAR = 1500.0u"μmol/m^2/s").A > 0.0u"μmol/m^2/s"
true
```
"""
Base.@kwdef mutable struct C3Q{T <: Real} <: C3Type
    # Rubisco CO2/O2 specificity
    Sco25::T = 2800.0 # Sc/o parameter at 25 C
    E_Sco::Quantity{T, dimension(J / mol)} = -24.46e3J / mol # Apparent activation energy of Sc/o (J/mol)
    # Michaelis-Menten constants carboxylation (J/mol/K)
    Kmc25::Quantity{T, dimension(μmol / mol)} = 270.0μmol / mol # Km for CO2 at 25 C (μmol/mol)
    E_Kmc::Quantity{T, dimension(J / mol)} = 80.99e3J / mol # Activation energy of Kmc (J/mol)
    # Michaelis-Menten constants oxygenation
    Kmo25::Quantity{T, dimension(μmol / mol)} = 165.0e3μmol / mol # Km for O2 at 25 C (umol/mol)
    E_Kmo::Quantity{T, dimension(J / mol)} = 23.72e3J / mol # Activation energy of Kmo (J/mol)
    # Rubisco activity
    Vcmax25::Quantity{T, dimension(μmol / m^2 / s)} = 120.0μmol / m^2 / s # Maximum rate of carboxylation at 25 C (μmol/m2/s)
    E_Vcmax::Quantity{T, dimension(J / mol)} = 65.33e3J / mol # Activation energy of Vcmax (J/mol)
    # Electron transport
    simpleJ::Bool = false # Use k2ll rather than calculating from other parameters
    k2ll::T = 0.35 # Low-light use efficiency for electron transport (only when simpleJ = true)
    theta::T = 0.7 # Curvature parameter
    Phi2::T = 0.82 # Low-light PSII quantum yield
    sigma2::T = 0.5 # Partitioning of excitation between PSII and PSI
    beta::T = 0.85 # Leaf absorptance of PAR
    fcyc::T = 0.1 #  Fraction of electrons at PSI that follow cyclic transport around PSI
    fpseudo::T = 0.05 # Fraction of electrons at PSI that are used by alternative electron sinks
    Jmax25::Quantity{T, dimension(μmol / m^2 / s)} = 230.0μmol / m^2 / s # Maximum rate of electron transport (μmol/m2/s)
    E_Jmax::Quantity{T, dimension(J / mol)} = 30.0e3J / mol # Activation energy Jmax (J/mol)
    D_Jmax::Quantity{T, dimension(J / mol)} = 200.0e3J / mol # Deactivation energy of Jmax (J/mol)
    S_Jmax::Quantity{T, dimension(J / K / mol)} = 650.0J / K / mol # Entropy term for Jmax (J/K/mol)
    # Triose phosphate utilisation
    TPU25::Quantity{T, dimension(μmol / m^2 / s)} = 12.0μmol / m^2 / s # Maximum rate of triose phosphate utilisation (μmol/m2/s)
    E_TPU::Quantity{T, dimension(J / mol)} = 53.1e3J / mol # Activation energy TPU (J/mol)
    D_TPU::Quantity{T, dimension(J / mol)} = 201.8e3J / mol # Deactivation energy of TPU (J/mol)
    S_TPU::Quantity{T, dimension(J / K / mol)} = 650.0J / K / mol # Entropy term for TPU (J/K/mol)
    # Respiration
    Rd25::Quantity{T, dimension(μmol / m^2 / s)} = 1.2μmol / m^2 / s # Respiration rate at 25 C (μmol/m2/s)
    E_Rd::Quantity{T, dimension(J / mol)} = 46.39e3J / mol # Activation energy of Rd (J/mol)
    # Mesophyll conductance
    gm25::Quantity{T, dimension(mol / m^2 / s)} = 0.4mol / m^2 / s # Mesophyll conductance at 25 C (mol/m2/s)
    E_gm::Quantity{T, dimension(J / mol)} = 49.6e3J / mol # Activation energy of gm (J/mol)
    D_gm::Quantity{T, dimension(J / mol)} = 437.4e3J / mol # Deactivation energy of gm (J/mol)
    S_gm::Quantity{T, dimension(J / K / mol)} = 1400.0J / K / mol # Entropy term for gm (J/K/mol)
    # Stomatal conductance
    gso::Quantity{T, dimension(mol / m^2 / s)} = 0.01mol / m^2 / s # Minimum stomatal conductance to fluxes of CO2 in darkness (mol/m2/s)
    a1::T = 0.85 # Empirical parameter in gs formula
    b1::Quantity{T, dimension(1 / Pa)} = 0.14e-3 / Pa # Empirical parameter in gs formula (1/Pa)
end
# Accept integers and mixed numerical types (converted to a common floating-point type)
C3Q(args...) = C3Q{parameter_type(args...)}(args...)

"""
    photosynthesis(par::C3; PAR = 1000.0, RH = 0.75, Tleaf = 298.0, Ca = 400.0, O2 = 210e3, gb = 0.5, net = true, Tair = Tleaf, gsw = nothing)
    photosynthesis(par::C4; PAR = 1000.0, RH = 0.75, Tleaf = 298.0, Ca = 400.0, O2 = 210e3, gb = 0.5, net = true, Tair = Tleaf, gsw = nothing)
    photosynthesis(par::C3Q; PAR = 1000.0μmol/m^2/s, RH = 0.75, Tleaf = 298.0K, Ca = 400.0μmol/mol, O2 = 210e3μmol/mol, gb = 0.5mol/m^2/s, net = true, Tair = Tleaf, gsw = nothing)
    photosynthesis(par::C4Q; PAR = 1000.0μmol/m^2/s, RH = 0.75, Tleaf = 298.0K, Ca = 400.0μmol/mol, O2 = 210e3μmol/mol, gb = 0.5mol/m^2/s, net = true, Tair = Tleaf, gsw = nothing)

Calculate net or gross CO2 assimilation (umol/m2/s)
and stomatal condutance to fluxes of CO2 (mol/m2/s) as a function of
photosynthetically active
radiation (PAR, umol/m2/s), relative humidity of the air (RH), leaf temperature (Tleaf,
K), air CO2 partial pressure (Ca, μmol/mol), oxygen (O2, μmol/mol) and boundary layer
conductance to CO2 (gb, mol/m2/s). Environmental inputs must be scalar. The argument
`net` indicates whether the net or gross CO2 assimilation should be returned.

By default, stomatal conductance is calculated by the model as a function of CO2
assimilation and the leaf-to-air vapour pressure deficit. The latter is calculated
from the vapour pressure at saturation at leaf temperature and the vapour pressure of
the air, given by `RH` at air temperature (`Tair`, K). If `Tair` is not given, it is
assumed to be equal to `Tleaf`.

Alternatively, the stomatal conductance to water vapour may be supplied by the user
(`gsw`, mol/m2/s; e.g., measured, or reduced by water stress), in which case CO2
assimilation is calculated for that conductance, the parameters of the stomatal
conductance model (`gso`, `a1` and `b1`) are ignored and so are `RH` and `Tair`.
`gsw` must be positive (the cuticular conductance should be included). The stomatal
conductance returned by the function is always the conductance to CO2 (`gsw/1.6` when
`gsw` is supplied).

For the unitful models (`C3Q` and `C4Q`), inputs and parameters may be given in
any unit of the right dimension (e.g., `Tleaf` in °C, `O2` in mmol/mol, `gsw` in
mmol/m^2/s or activation energies in kJ/mol). The outputs are always returned in
μmol/m^2/s (CO2 assimilation) and mol/m^2/s (stomatal conductance).

# Returns

A `NamedTuple` with fields `A` (net or gross CO2 assimilation, μmol/m^2/s) and `gs`
(stomatal conductance to CO2, mol/m^2/s). Both are plain numbers for `C3` and `C4`,
and `Quantity` objects for `C3Q` and `C4Q`.
Access them by name (`out.A`) or by destructuring (`A, gs = photosynthesis(...)`).

# Examples

```jldoctest
julia> out = photosynthesis(C3(), PAR = 1500.0, Tleaf = 300.0, gb = 1.0);

julia> out2 = photosynthesis(C3(), PAR = 1500.0, Tleaf = 300.0, gb = 1.0, gsw = 1.6 * out.gs);

julia> out2.A ≈ out.A
true

julia> photosynthesis(C3(), PAR = 1500.0, Tleaf = 300.0, gb = 1.0, gsw = 0.05).A < out.A
true
```
"""
function photosynthesis(p::C3;
    PAR = 1000.0,
    RH = 0.75,
    Tleaf = 298.0,
    Ca = 400.0,
    O2 = 210e3,
    gb = 0.5,
    net = true,
    Tair = Tleaf,
    gsw = nothing)
    if isnothing(gsw)
        photosynthesis(p, PAR, RH, Tleaf, Ca, O2, gb, net, Tair)
    else
        photosynthesis_fixed_gs(p, PAR, Tleaf, Ca, O2, gb, gsc_from_gsw(gsw), net)
    end
end
function photosynthesis(p::C3Q; PAR = 1000.0μmol / m^2 / s, RH = 0.75, Tleaf = 298.0K,
    Ca = 400.0μmol / mol, O2 = 210e3μmol / mol, gb = 0.5mol / m^2 / s, net = true,
    Tair = Tleaf, gsw = nothing)
    out = if isnothing(gsw)
        photosynthesis(p, PAR, RH, to_kelvin(Tleaf), Ca, O2, gb, net, to_kelvin(Tair))
    else
        photosynthesis_fixed_gs(p, PAR, to_kelvin(Tleaf), Ca, O2, gb, gsc_from_gsw(gsw), net)
    end
    canonical_output(out)
end

# Express outputs of the unitful models in the documented units, independently of
# the units used for the inputs and parameters
canonical_output(out) = (A = uconvert(μmol / m^2 / s, out.A),
    gs = uconvert(mol / m^2 / s, out.gs))

# Values of the parameters of the C3 model at leaf temperature (and the rate of
# electron transport at the given PAR). Shared by the model with stomatal
# conductance calculated by the model and the model with stomatal conductance
# supplied by the user
function C3_rates(p::C3Type, PAR, Tleaf, O2)
    Rd = arrhenius(p.Rd25, p.E_Rd, Tleaf) # μmol/m2/s
    Sco = arrhenius(p.Sco25, p.E_Sco, Tleaf)
    Vcmax = arrhenius(p.Vcmax25, p.E_Vcmax, Tleaf) # μmol/m2/s
    Kmc = arrhenius(p.Kmc25, p.E_Kmc, Tleaf) # μmol/mol
    Kmo = arrhenius(p.Kmo25, p.E_Kmo, Tleaf) # μmol/mol
    Jmax = peaked(p.Jmax25, p.E_Jmax, p.D_Jmax, p.S_Jmax, Tleaf) # μmol/m2/s
    TPU = peaked(p.TPU25, p.E_TPU, p.D_TPU, p.S_TPU, Tleaf) # μmol/m2/s
    gm = peaked(p.gm25, p.E_gm, p.D_gm, p.S_gm, Tleaf) # mol/m2/s
    # CO2 compensation point in the absence of Rd
    gamma_star = 0.5 * O2 / Sco # μmol/mol
    # Electron transport
    alpha = p.simpleJ ? p.k2ll : p.Phi2 * p.sigma2 * p.beta * (1 - p.fpseudo / (1 - p.fcyc))
    J = (alpha * PAR + Jmax -
         sqrt((alpha * PAR + Jmax)^2.0 - 4.0 * p.theta * alpha * Jmax * PAR)) /
        (2 * p.theta) # μmol/m2/s
    return (Rd = Rd, Vcmax = Vcmax, Kmc = Kmc, Kmo = Kmo, J = J, TPU = TPU, gm = gm,
        gamma_star = gamma_star)
end

# Effect of the leaf-to-air vapour pressure deficit on stomatal conductance (model of
# Yin & Struik, 2009). Negative deficits (leaf colder than the dew point of the air)
# are treated as zero, as the empirical model is not defined for them
function fvpd_gs(p, Tleaf, Tair, RH)
    vpd = VPD(Tleaf, Tair, RH) # Pa
    vpd = max(vpd, zero(vpd))
    max(1.0 / (1.0 / (p.a1 - p.b1 * vpd) - 1.0), 0.0)
end

function photosynthesis(p::C3Type, PAR, RH, Tleaf, Ca, O2, gb, net, Tair = Tleaf)
    # Effect of leaf-to-air VPD on stomatal conductance
    fvpd = fvpd_gs(p, Tleaf, Tair, RH)

    # Calculate values of parameters at Tleaf
    (; Rd, Vcmax, Kmc, Kmo, J, TPU, gm, gamma_star) = C3_rates(p, PAR, Tleaf, O2)

    # Parameters for CO2 diffusion
    Ci_star = gamma_star - Rd / gm # μmol/mol

    # Photosynthesis limited by Rubisco
    x1_c = Vcmax # μmol/m2/s
    x2_c = Kmc * (1 + O2 / Kmo) # μmol/mol
    Ac = solveAC3(gm, gb, p.gso, fvpd, x2_c, x1_c, gamma_star, Rd, Ca) # μmol/m2/s

    # Limitation by electron transport
    x1_j = J / 4.0 # μmol/m2/s
    x2_j = 2 * gamma_star # μmol/mol
    Aj = solveAC3(gm, gb, p.gso, fvpd, x2_j, x1_j, gamma_star, Rd, Ca) # μmol/m2/s

    # Limitation by TPU
    Ap = 3.0 * TPU - Rd # μmol/m2/s

    # Minimum of three potential rates
    An = min(Ac, min(Aj, Ap)) # μmol/m2/s

    # Stomatal conductance. CO2 diffuses from the air (Ca) through the boundary layer
    # to the leaf surface (Cs) and then through the stomata into the leaf (Ci). In the
    # C3 model, gs depends on Ci, so we first calculate Cs and then Ci from Cs
    Cs = Ca - An / gb
    Ci = CalcCi(p.gso, An, Cs, Ci_star, Rd, fvpd)
    gsc = p.gso + ((An + Rd) / (Ci - Ci_star)) * fvpd

    # Choose the right output
    A = net ? An : An + Rd
    return (A = A, gs = gsc)
end

# Analytical solution of cubic equation due to coupling of A, gb, gs and gm
function solveAC3(gm, gb, gso, fvpd, x2, x1, gamma_star, Rd, Ca)
    a = gso * (x2 + gamma_star) + (gso / gm + fvpd) * (x1 - Rd)
    b = Ca * (x1 - Rd) - gamma_star * x1 - Rd * x2
    c = Ca + x2 + (x1 - Rd) * (1 / gm + 1 / gb)
    d = x2 + gamma_star + (x1 - Rd) / gm
    m = 1 / gm + (gso / gm + fvpd) * (1 / gm + 1 / gb)
    p = -(d + (x1 - Rd) / gm + a * (1 / gm + 1 / gb) + (gso / gm + fvpd) * c) / m
    q = (d * (x1 - Rd) + a * c + (gso / gm + fvpd) * b) / m
    r = (-a * b) / m
    U = (2 * p^3 - 9 * p * q + 27 * r) / 54
    Q = (p^2 - 3 * q) / 9
    psi = acos(min(1.0, U / sqrt(Q^3)))
    A = -2 * sqrt(Q) * cos(psi / 3) - p / 3
end

# Calculation of internal CO2 concentration from the CO2 concentration at the leaf
# surface (Cs) by solving Ci = Cs - An/gs with gs = gs0 + (An + Rd)/(Ci - Ci_star)*fvpd
function CalcCi(gs0, An, Cs, Ci_star, Rd, fvpd)
    a = gs0
    b = An - gs0 * Cs - gs0 * Ci_star + (An + Rd) * fvpd
    c = -An * Ci_star + gs0 * Cs * Ci_star - (An + Rd) * Cs * fvpd
    Ci = (-b + sqrt(b^2 - 4 * a * c)) / (2 * a)
end
