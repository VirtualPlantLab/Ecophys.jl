### This file contains public API ###
# C4
# C4Q

abstract type C4Type <: FvCB end

"""
    C4(; Sco25 = 2590.0, E_Sco = -24.46e3, Kmc25 = 650.0, E_Kmc = 79.43e3, Kmo25 = 450e3,
       E_Kmo = 36380.0, Vcmax25 = 120.0, E_Vcmax = 65.33e3, theta = 0.7, Phi2 = 0.83, sigma2 = 0.5,
       beta = 0.85, fQ = 1.0, fpseudo = 0.1, h = 4.0, Jmax25 = 230.0, E_Jmax = 48e3, D_Jmax = 200e3,
       S_Jmax = 630.0, x = 0.4, alpha = 0.1, kp25 = 0.7, E_kp = 46.39e3, gbs = 0.003, Rd25 = 1.2,
       E_Rd = 46.39e3, gso = 0.01, a1 = 0.9, b1 = 0.15e-3)

Parameters of the C4 model of photosynthesis and stomatal conductance (Yin & Struik,
2009), used by [`photosynthesis`](@ref) and [`solve_energy_balance`](@ref). See
[`C4Q`](@ref) for the same model with physical units.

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
- `Phi2`: Low-light PSII quantum yield
- `sigma2`: Partitioning of excitation between PSII and PSI
- `beta`: Leaf absorptance of PAR
- `fQ`: Fraction of electrons at reduced plastoquinone that follow the Q-cycle
- `fpseudo`: Fraction of electrons at PSI that are used by alternative electron sinks
- `h`: Number of protons required to produce one ATP
- `Jmax25`: Maximum rate of electron transport (μmol/m2/s)
- `E_Jmax`: Activation energy Jmax (J/mol)
- `D_Jmax`: Deactivation energy of Jmax (J/mol)
- `S_Jmax`: Entropy coefficient of Jmax (J/mol/K)
- `x`: Fraction of electron transport partitioned to mesophyll cells
- `alpha`: Fraction of O2 evolution occuring in the bundle sheath
- `kp25`: Initial carboxylation efficiency of the PEP carboxylase (mol/m2/s)
- `E_kp`: Activation energy of kp (J/mol)
- `gbs`: Bundle sheath conductance (mol/m^2/s)
- `Rd25`: Respiration rate at 25 C (μmol/m2/s)
- `E_Rd`: Activation energy of Rd (J/mol)
- `gso`: Minimum stomatal conductance to fluxes of CO2 in darkness (mol/m2/s)
- `a1`: Empirical parameter in gs formula
- `b1`: Empirical parameter in gs formula (1/Pa)

# Accessing and modifying parameters

The fields listed above are part of the public API. Read a parameter with dot
notation (`p.Vcmax25`) and, since `C4` is mutable, modify it in place (e.g.,
`p.Vcmax25 = 100.0`). Parameters may be given as integers or floating-point numbers of any precision
(e.g., `Vcmax25 = 100`): they are all converted to a common floating-point type
(`Float64` unless all of them have a lower precision).

# Examples

```jldoctest
julia> p = C4(Vcmax25 = 100.0);

julia> p.Vcmax25
100.0

julia> p.gbs = 0.002;

julia> photosynthesis(p, PAR = 1500.0).A > 0
true
```

# References

Yin, X., & Struik, P. C. (2009). C3 and C4 photosynthesis models: An overview from
the perspective of crop modelling. NJAS - Wageningen Journal of Life Sciences, 57(1),
27-38. https://doi.org/10.1016/j.njas.2009.07.001
"""
Base.@kwdef mutable struct C4{T <: Real} <: C4Type
    # Rubisco
    Sco25::T = 2590.0 # Sc/o parameter at 25 C
    E_Sco::T = -24.46e3 # Apparent activation energy of Sc/o (J/mol)
    Kmc25::T = 650.0 # Km for CO2 at 25 C (μmol/mol)
    E_Kmc::T = 79.43e3 # Activation energy of Kmc (J/mol)
    Kmo25::T = 450e3 # Km for O2 at 25 C (umol/mol)
    E_Kmo::T = 36380.0 # Activation energy of Kmo (J/mol)
    Vcmax25::T = 120.0 # Maximum rate of carboxylation at 25 C (μmol/m2/s)
    E_Vcmax::T = 65.33e3 # Activation energy of Vcmax (J/mol)
    # Electron transport
    theta::T = 0.7 # Curvature parameter
    Phi2::T = 0.83 # Low-light PSII quantum yield
    sigma2::T = 0.5 # Partitioning of excitation between PSII and PSI
    beta::T = 0.85 # Leaf absorptance of PAR
    fQ::T = 1.0 # Fraction of electrons at reduced plastoquinone that follow the Q-cycle
    fpseudo::T = 0.1 # Fraction of electrons at PSI that follow cyclic transport around PSI
    h::T = 4.0 # Number of protons required to produce one ATP
    Jmax25::T = 230.0 # Maximum rate of electron transport (μmol/m2/s)
    E_Jmax::T = 48e3 # Activation energy Jmax (J/mol)
    D_Jmax::T = 200e3 # Deactivation energy of Jmax (J/mol)
    S_Jmax::T = 630.0 # Entropy coefficient of Jmax (J/mol/K)
    x::T = 0.4 # Fraction of electron transport partitioned to mesophyll cells
    alpha::T = 0.1 # Fraction of O2 evolution occuring in the bundle sheath
    # PEP carboxylation
    kp25::T = 0.7 # Initial carboxylation efficiency of the PEP carboxylase (mol/m2/s)
    E_kp::T = 46.39e3 # Activation energy of kp (J/mol)
    # Bundle sheath conductance
    gbs::T = 0.003 # Bundle sheath conductance (mol/m^2/s)
    # Respiration
    Rd25::T = 1.2 # Respiration rate at 25 C (μmol/m2/s)
    E_Rd::T = 46.39e3 # Activation energy of Rd (J/mol)
    # Stomatal conductance
    gso::T = 0.01 # Minimum stomatal conductance to fluxes of CO2 in darkness (mol/m2/s)
    a1::T = 0.9 # Empirical parameter in gs formula
    b1::T = 0.15e-3 # Empirical parameter in gs formula (1/Pa)
end
# Accept integers and mixed numerical types (converted to a common floating-point type)
C4(args...) = C4{parameter_type(args...)}(args...)

"""
    C4Q(; Sco25 = 2590.0, E_Sco = -24.46e3J/mol, Kmc25 = 650.0μmol/mol, E_Kmc = 79.43e3J/mol,
       Kmo25 = 450e3μmol/mol, E_Kmo = 36380.0J/mol, Vcmax25 = 120.0μmol/m^2/s, E_Vcmax = 65.33e3J/mol,
       theta = 0.7, Phi2 = 0.83, sigma2 = 0.5, beta = 0.85, fQ = 1.0, fpseudo = 0.1, h = 4.0,
       Jmax25 = 230.0μmol/m^2/s, E_Jmax = 48e3J/mol, D_Jmax = 200e3J/mol, S_Jmax = 630.0J/mol/K,
       x = 0.4, alpha = 0.1, kp25 = 0.7mol/m^2/s, E_kp = 46.39e3J/mol, gbs = 0.003mol/m^2/s,
       Rd25 = 1.2μmol/m^2/s, E_Rd = 46.39e3J/mol, gso = 0.01mol/m^2/s, a1 = 0.9, b1 = 0.15e-3/Pa)

Parameters of the C4 model of photosynthesis and stomatal conductance (Yin & Struik,
2009) as `Quantity` objects from Unitful.jl, used by [`photosynthesis`](@ref) and
[`solve_energy_balance`](@ref). Same as [`C4`](@ref), but the parameters with physical
dimensions are stored with units. They may be given in any unit of the right dimension
(e.g., `Vcmax25 = 0.1mmol/m^2/s` or `E_Vcmax = 65.33kJ/mol`) and are stored in the
units given. Dimensionless parameters (`Sco25`, `theta`, `Phi2`, `sigma2`, `beta`,
`fQ`, `fpseudo`, `h`, `x`, `alpha` and `a1`) are plain numbers.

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
- `Phi2`: Low-light PSII quantum yield
- `sigma2`: Partitioning of excitation between PSII and PSI
- `beta`: Leaf absorptance of PAR
- `fQ`: Fraction of electrons at reduced plastoquinone that follow the Q-cycle
- `fpseudo`: Fraction of electrons at PSI that are used by alternative electron sinks
- `h`: Number of protons required to produce one ATP
- `Jmax25`: Maximum rate of electron transport (μmol/m2/s)
- `E_Jmax`: Activation energy Jmax (J/mol)
- `D_Jmax`: Deactivation energy of Jmax (J/mol)
- `S_Jmax`: Entropy coefficient of Jmax (J/mol/K)
- `x`: Fraction of electron transport partitioned to mesophyll cells
- `alpha`: Fraction of O2 evolution occuring in the bundle sheath
- `kp25`: Initial carboxylation efficiency of the PEP carboxylase (mol/m2/s)
- `E_kp`: Activation energy of kp (J/mol)
- `gbs`: Bundle sheath conductance (mol/m^2/s)
- `Rd25`: Respiration rate at 25 C (μmol/m2/s)
- `E_Rd`: Activation energy of Rd (J/mol)
- `gso`: Minimum stomatal conductance to fluxes of CO2 in darkness (mol/m2/s)
- `a1`: Empirical parameter in gs formula
- `b1`: Empirical parameter in gs formula (1/Pa)

# Accessing and modifying parameters

The fields listed above are part of the public API. Read a parameter with dot
notation (`p.Vcmax25`) and, since `C4Q` is mutable, modify it in place with a value of
the right dimension (e.g., `p.Vcmax25 = 100.0μmol/m^2/s`; a value with the wrong
dimension throws a `Unitful.DimensionError`). As for [`C4`](@ref), the numerical
values may be integers or floating-point numbers, and are converted to a common
floating-point type.

# Examples

```jldoctest
julia> using Unitful

julia> p = C4Q(Vcmax25 = 100.0u"μmol/m^2/s");

julia> p.Vcmax25
100.0 μmol m^-2 s^-1

julia> p.gbs = 2.0u"mmol/m^2/s";

julia> photosynthesis(p, PAR = 1500.0u"μmol/m^2/s").A > 0.0u"μmol/m^2/s"
true
```
"""
Base.@kwdef mutable struct C4Q{T <: Real} <: C4Type
    # Rubisco
    Sco25::T = 2590.0 # Sc/o parameter at 25 C
    E_Sco::Quantity{T, dimension(J / mol)} = -24.46e3J / mol # Apparent activation energy of Sc/o (J/mol)
    Kmc25::Quantity{T, dimension(μmol / mol)} = 650.0μmol / mol # Km for CO2 at 25 C (μmol/mol)
    E_Kmc::Quantity{T, dimension(J / mol)} = 79.43e3J / mol # Activation energy of Kmc (J/mol)
    Kmo25::Quantity{T, dimension(μmol / mol)} = 450e3μmol / mol # Km for O2 at 25 C (umol/mol)
    E_Kmo::Quantity{T, dimension(J / mol)} = 36380.0J / mol # Activation energy of Kmo (J/mol)
    Vcmax25::Quantity{T, dimension(μmol / m^2 / s)} = 120.0μmol / m^2 / s # Maximum rate of carboxylation at 25 C (μmol/m2/s)
    E_Vcmax::Quantity{T, dimension(J / mol)} = 65.33e3J / mol # Activation energy of Vcmax (J/mol)
    # Electron transport
    theta::T = 0.7 # Curvature parameter
    Phi2::T = 0.83 # Low-light PSII quantum yield
    sigma2::T = 0.5 # Partitioning of excitation between PSII and PSI
    beta::T = 0.85 # Leaf absorptance of PAR
    fQ::T = 1.0 # Fraction of electrons at reduced plastoquinone that follow the Q-cycle
    fpseudo::T = 0.1 # Fraction of electrons at PSI that are used by alternative electron sinks
    h::T = 4.0 # Number of protons required to produce one ATP
    Jmax25::Quantity{T, dimension(μmol / m^2 / s)} = 230.0μmol / m^2 / s # Maximum rate of electron transport (μmol/m2/s)
    E_Jmax::Quantity{T, dimension(J / mol)} = 48e3J / mol # Activation energy Jmax (J/mol)
    D_Jmax::Quantity{T, dimension(J / mol)} = 200e3J / mol # Deactivation energy of Jmax (J/mol)
    S_Jmax::Quantity{T, dimension(J / K / mol)} = 630.0J / K / mol # Entropy coefficient of Jmax (J/mol/K)
    x::T = 0.4 # Fraction of electron transport partitioned to mesophyll cells
    alpha::T = 0.1 # Fraction of O2 evolution occuring in the bundle sheath
    # PEP carboxylation
    kp25::Quantity{T, dimension(mol / m^2 / s)} = 0.7mol / m^2 / s # Initial carboxylation efficiency of the PEP carboxylase (mol/m2/s)
    E_kp::Quantity{T, dimension(J / mol)} = 46.39e3J / mol # Activation energy of kp (J/mol)
    # Bundle sheath conductance
    gbs::Quantity{T, dimension(mol / m^2 / s)} = 0.003mol / m^2 / s # Bundle sheath conductance (mol/m^2/s)
    # Respiration
    Rd25::Quantity{T, dimension(μmol / m^2 / s)} = 1.2μmol / m^2 / s # Respiration rate at 25 C (μmol/m2/s)
    E_Rd::Quantity{T, dimension(J / mol)} = 46.39e3J / mol # Activation energy of Rd (J/mol)
    # Stomatal conductance
    gso::Quantity{T, dimension(mol / m^2 / s)} = 0.01mol / m^2 / s # Minimum stomatal conductance to fluxes of CO2 in darkness (mol/m2/s)
    a1::T = 0.9 # Empirical parameter in gs formula
    b1::Quantity{T, dimension(1 / Pa)} = 0.15e-3 / Pa # Empirical parameter in gs formula (1/Pa)
end
# Accept integers and mixed numerical types (converted to a common floating-point type)
C4Q(args...) = C4Q{parameter_type(args...)}(args...)

function photosynthesis(p::C4;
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
function photosynthesis(p::C4Q; PAR = 1000.0μmol / m^2 / s, RH = 0.75, Tleaf = 298.0K,
    Ca = 400.0μmol / mol, O2 = 210e3μmol / mol, gb = 0.5mol / m^2 / s, net = true,
    Tair = Tleaf, gsw = nothing)
    out = if isnothing(gsw)
        photosynthesis(p, PAR, RH, to_kelvin(Tleaf), Ca, O2, gb, net, to_kelvin(Tair))
    else
        photosynthesis_fixed_gs(p, PAR, to_kelvin(Tleaf), Ca, O2, gb, gsc_from_gsw(gsw), net)
    end
    canonical_output(out)
end

# Values of the parameters of the C4 model at leaf temperature (and the rates of
# electron transport at the given PAR). Shared by the model with stomatal
# conductance calculated by the model and the model with stomatal conductance
# supplied by the user
function C4_rates(p::C4Type, PAR, Tleaf)
    Rd = arrhenius(p.Rd25, p.E_Rd, Tleaf) # μmol/m2/s
    Sco = arrhenius(p.Sco25, p.E_Sco, Tleaf)
    Vcmax = arrhenius(p.Vcmax25, p.E_Vcmax, Tleaf) # μmol/m2/s
    Kmc = arrhenius(p.Kmc25, p.E_Kmc, Tleaf) # μmol/mol
    Kmo = arrhenius(p.Kmo25, p.E_Kmo, Tleaf) # μmol/mol
    Jmax = peaked(p.Jmax25, p.E_Jmax, p.D_Jmax, p.S_Jmax, Tleaf) # μmol/m2/s
    kp = arrhenius(p.kp25, p.E_kp, Tleaf) # mol/m2/s
    # Respiration in the mesophyll cells
    Rm = 0.5 * Rd # μmol/m2/s
    # Half the reciprocal of Sc/o
    Y = 0.5 / Sco
    # Electron transport
    fcyc = 1 -
           (4 * (1 - p.x) * (1 + p.fQ) + 3 * p.h * p.fpseudo) / (3 * p.h - 4 * (1 - p.x))
    k2ll = p.Phi2 * p.sigma2 * p.beta * (1 - p.fpseudo / (1 - fcyc))
    J = (k2ll * PAR + Jmax -
         sqrt((k2ll * PAR + Jmax)^2 - 4 * p.theta * k2ll * Jmax * PAR)) / (2 * p.theta)
    z = (2 + p.fQ - fcyc) / (p.h * (1 - fcyc))
    # PEP carboxylation limited by electron transport
    VpJ2 = p.x * J * z / 2
    # Electron transport available for the C3 cycle
    x1J = (1 - p.x) * J * z / 3
    return (Rd = Rd, Rm = Rm, Y = Y, Vcmax = Vcmax, Kmc = Kmc, Kmo = Kmo, kp = kp,
        VpJ2 = VpJ2, x1J = x1J)
end

function photosynthesis(p::C4Type, PAR, RH, Tleaf, Ca, O2, gb, net, Tair = Tleaf)

    # Check whether we are using plain numbers of physical quantities
    mode = typeof(Ca)

    # Effect of leaf-to-air VPD on stomatal conductance
    fvpd = fvpd_gs(p, Tleaf, Tair, RH)

    # Calculate values of parameters at Tleaf
    (; Rd, Rm, Y, Vcmax, Kmc, Kmo, kp, VpJ2, x1J) = C4_rates(p, PAR, Tleaf)

    # CO2 compensation point at leaf surface
    Cs_star = (p.gbs * Y * O2 - Rd * (1 + (Y * p.alpha) / 0.047) + Rm) / (p.gbs + kp)

    # C3 limited by Rubisco - C4 limited by PEP carboxylase
    x1_c1 = Vcmax
    x2_c1 = Kmc / Kmo
    x3_c1 = Kmc
    a_c1 = 1 + kp / p.gbs
    b_c1 = zeroflux(mode)
    Ac1 = solveAC4(fvpd,
        p.gso,
        gb,
        Ca,
        Cs_star,
        Y,
        Rd,
        p.alpha,
        x3_c1,
        x2_c1,
        x1_c1,
        p.gbs,
        Rm,
        O2,
        a_c1,
        b_c1)

    # C3 limited by Rubisco. C4 limited by electron transport
    x1_c2 = Vcmax
    x2_c2 = Kmc / Kmo
    x3_c2 = Kmc
    b_c2 = VpJ2
    Ac2 = solveAC4(fvpd,
        p.gso,
        gb,
        Ca,
        Cs_star,
        Y,
        Rd,
        p.alpha,
        x3_c2,
        x2_c2,
        x1_c2,
        p.gbs,
        Rm,
        O2,
        1.0,
        b_c2)

    # C3 limited by electron transport. C4 limited by PEPC
    x1_j1 = x1J
    x2_j1 = 7 * Y / 3
    x3_j1 = zeroconc(mode)
    a_j1 = 1 + kp / p.gbs
    b_j1 = zeroflux(mode)
    Aj1 = solveAC4(fvpd,
        p.gso,
        gb,
        Ca,
        Cs_star,
        Y,
        Rd,
        p.alpha,
        x3_j1,
        x2_j1,
        x1_j1,
        p.gbs,
        Rm,
        O2,
        a_j1,
        b_j1)

    # C3 limited by electron transport. C4 limited by electron transport
    x1_j2 = x1J
    x2_j2 = 7 * Y / 3
    x3_j2 = zeroconc(mode)
    b_j2 = VpJ2
    Aj2 = solveAC4(fvpd,
        p.gso,
        gb,
        Ca,
        Cs_star,
        Y,
        Rd,
        p.alpha,
        x3_j2,
        x2_j2,
        x1_j2,
        p.gbs,
        Rm,
        O2,
        1.0,
        b_j2)

    # Take limiting factor
    Ac = min(Ac1, Ac2)
    Aj = min(Aj1, Aj2)
    An = min(Ac, Aj)

    # Stomatal conductance. CO2 diffuses from the air (Ca) through the boundary layer
    # to the leaf surface (Cs) and then through the stomata into the leaf. In the C4
    # model, gs depends on Cs (the same equation used inside solveAC4)
    Cs = Ca - An / gb
    gsc = p.gso + ((An + Rd) / (Cs - Cs_star)) * fvpd

    # Choose the right output
    A = net ? An : An + Rd
    return (A = A, gs = gsc)
end

# Analytical solution of the cubic equation that results from coupling the C4
# biochemistry with CO2 diffusion through the boundary layer (gb) and stomata (gs),
# where gs depends on the CO2 concentration at the leaf surface (Cs = Ca - A/gb):
#   gs = gso + (A + Rd) / (Cs - Cs_star) * fvpd
# The cubic is l*A^3 + c2*A^2 + c1*A + c0 = 0, which is equivalent to
# (A + Rd) * (l*A^2 + j*A + i) = h*A^2 + g*A + f
function solveAC4(fvpd, gso, gb, Ca, Cs_star, Y, Rd, alpha, x3, x2, x1, gbs, Rm, O2, a, b)
    d = gso * Ca - gso * Cs_star + fvpd * Rd
    m = fvpd - gso / gb
    g = (b - Rm - Y * O2 * gbs) * x1 * m - ((alpha * Y) / 0.047 + 1) * x1 * d +
        a * gbs * x1 * (Ca * m - d / gb - Ca + Cs_star)
    f = (b - Rm - Y * O2 * gbs) * x1 * d + a * gbs * x1 * Ca * d
    h = -(((alpha * Y) / 0.047 + 1) * x1 * m + (a * gbs * x1 * (m - 1)) / gb)
    i = (b - Rm + gbs * x3 + x2 * gbs * O2) * d + a * gbs * Ca * d
    j = (b - Rm + gbs * x3 + x2 * gbs * O2) * m + ((alpha * x2) / 0.047 - 1) * d +
        a * gbs * (Ca * m - d / gb - Ca + Cs_star)
    l = ((alpha * x2) / 0.047 - 1) * m - (a * gbs * (m - 1)) / gb
    # Coefficients of the cubic l*A^3 + c2*A^2 + c1*A + c0 = 0, obtained by expanding
    # (A + Rd) * (l*A^2 + j*A + i) - (h*A^2 + g*A + f) = 0
    c2 = j - h + l * Rd
    c1 = i + j * Rd - g
    c0 = i * Rd - f

    # A cubic equation has up to three solutions (roots), but only one of them is the
    # CO2 assimilation we are looking for. A root is only valid if:
    #   1. Gross assimilation is not negative (A + Rd >= 0), and
    #   2. The CO2 concentration at the leaf surface (Cs = Ca - A/gb) is above the
    #      compensation point (Cs_star). Below it, the stomatal conductance model
    #      would give a negative or infinite conductance.
    # Imagine increasing A from -Rd (darkness) upwards: the first value of A at which
    # the CO2 demanded by photosynthesis equals the CO2 supplied by diffusion is the
    # solution. That is the smallest valid root.
    # We cannot simply pick "the first", "the middle" or "the last" root because their
    # order changes with the conditions (e.g., at high VPD or low gb one root goes off
    # to infinity and comes back from the other side).
    # If no root is valid, this process never limits photosynthesis and we return Inf
    # so that it is ignored when taking the minimum across limitations.

    # Small tolerance so that a root equal to -Rd is not rejected because of rounding
    # errors. ustrip() removes the units (if any) because eps() needs a plain number;
    # multiplying by Rd puts the units back.
    tol = sqrt(eps(ustrip(Rd))) * Rd
    # Short function that checks the two conditions described above (plus that the
    # root is a proper number and not Inf or NaN)
    valid(A) = isfinite(ustrip(A)) && A + Rd >= -tol && Ca - A / gb > Cs_star
    # Start with Inf (with the same units as Rd) and keep the smallest valid root
    best = typemax(ustrip(Rd)) * oneunit(Rd)
    for A in cubic_real_roots(l, c2, c1, c0)
        if valid(A) && A < best
            best = A
        end
    end
    return best
end

# Calculate all the real roots of the cubic equation l*A^3 + c2*A^2 + c1*A + c0 = 0.
# Returns a tuple with one or three values (or zero, one or two when l = 0).
# The formulas follow the classical solution of the cubic (e.g., Numerical Recipes,
# section 5.6).
function cubic_real_roots(l, c2, c1, c0)
    # When l = 0 there is no A^3 term and the equation is a quadratic
    if iszero(l)
        return quadratic_real_roots(c2, c1, c0)
    end
    # Divide by l so that the equation becomes A^3 + p*A^2 + q*A + r = 0
    p = c2 / l
    q = c1 / l
    r = c0 / l
    # Auxiliary variables of the classical solution. Comparing U^2 with Q^3 tells
    # us whether the cubic has three real roots or only one
    Q = (p^2 - 3 * q) / 9
    U = (2 * p^3 - 9 * p * q + 27 * r) / 54
    if Q > zero(Q) && U^2 <= Q^3
        # Three real roots, calculated with the trigonometric formula.
        # U/sqrt(Q^3) should be between -1 and 1, but rounding errors can push it
        # slightly outside, where acos() would fail, so we clamp it to that range.
        Psi = acos(clamp(U / sqrt(Q^3), -1, 1))
        root1 = -2 * sqrt(Q) * cos(Psi / 3) - p / 3
        root2 = -2 * sqrt(Q) * cos((Psi + 2pi) / 3) - p / 3
        root3 = -2 * sqrt(Q) * cos((Psi - 2pi) / 3) - p / 3
        roots = (root1, root2, root3)
    else
        # Only one real root (the other two are complex numbers), calculated with
        # Cardano's formula. cbrt() is the cube root and sign(U) is -1, 0 or 1
        S = -sign(U) * cbrt(abs(U) + sqrt(U^2 - Q^3))
        # T = Q/S, but avoid dividing by zero when S = 0 (then T = 0 too)
        T = iszero(S) ? zero(S) : Q / S
        roots = (S + T - p / 3,)
    end
    # When l is very close to zero, p, q and r are very large numbers and the roots
    # lose accuracy. One step of Newton's method on the original equation fixes this
    return map(A -> newton_cubic(A, l, c2, c1, c0), roots)
end

# One step of Newton's method to improve an approximate root A of the cubic equation
# F(A) = l*A^3 + c2*A^2 + c1*A + c0 = 0. The new estimate is A - F(A)/F'(A), where
# F'(A) = 3*l*A^2 + 2*c2*A + c1 is the derivative of F.
function newton_cubic(A, l, c2, c1, c0)
    # F and its derivative written in nested form (same result, fewer rounding errors)
    F = ((l * A + c2) * A + c1) * A + c0
    dF = (3 * l * A + 2 * c2) * A + c1
    Anew = A - F / dF
    # If the step fails (e.g., dF = 0 gives Inf or NaN), keep the original estimate
    return isfinite(ustrip(Anew)) ? Anew : A
end

# Calculate the real roots of the quadratic equation c2*A^2 + c1*A + c0 = 0.
# Returns a tuple with zero, one or two values.
# The usual formula (-c1 ± sqrt(disc))/(2*c2) loses accuracy when one of the roots is
# much smaller than the other (subtraction of two almost equal numbers). Instead, we
# first compute w = -(c1 ± sqrt(disc))/2, choosing the sign that adds two numbers
# of the same sign, and then the roots are w/c2 and c0/w (which is equivalent).
function quadratic_real_roots(c2, c1, c0)
    disc = c1^2 - 4 * c2 * c0
    # A negative discriminant means that there are no real roots
    if disc < zero(disc)
        return ()
    end
    # copysign(1, c1) is +1 or -1 depending on the sign of c1 (ustrip removes units)
    w = -(c1 + copysign(one(ustrip(c1)), ustrip(c1)) * sqrt(disc)) / 2
    # If c2 = 0 the equation is linear (c1*A + c0 = 0) with a single root -c0/c1 = c0/w
    if iszero(c2)
        return (c0 / w,)
    end
    # If w = 0 then c1 = 0 and c0 = 0, so A = 0 is a double root
    if iszero(w)
        return (w / c2,)
    end
    return (w / c2, c0 / w)
end
