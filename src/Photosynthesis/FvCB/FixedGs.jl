#=
Photosynthesis with stomatal conductance supplied by the user (e.g., measured or
reduced by water stress, see Yin & Struik, 2017, Supplementary Material S3) rather
than calculated by the stomatal conductance model.

When the stomatal conductance is known, CO2 diffuses from the air to the site of
carboxylation through conductances in series that do not depend on A. The CO2 (and
O2) concentrations at the site of carboxylation are then linear functions of A and
each limitation of the FvCB model,

    A = x1 * N(A) / D(A) - Rd,

with N(A) = n0 + n1*A and D(A) = d0 + d1*A (numerator and denominator of the
Michaelis-Menten type response to CO2), becomes a quadratic equation in A:

    d1*A^2 + (d0 + Rd*d1 - x1*n1)*A + (Rd*d0 - x1*n0) = 0

The solution is the root with a positive denominator (D(A) > 0): in that range the
CO2 demand by photosynthesis decreases with A while A itself increases, so there is
only one solution. The other root is an artefact of multiplying by D(A).
=#

# Solve A = x1 * (n0 + n1*A) / (d0 + d1*A) - Rd for A (see above). Returns Inf when
# there is no valid root, so that the limitation is ignored when taking the minimum
function solve_fixed_gs(x1, Rd, n0, n1, d0, d1)
    c2 = d1
    c1 = d0 + Rd * d1 - x1 * n1
    c0 = Rd * d0 - x1 * n0
    # Start with Inf (with the same units as Rd) and keep the smallest valid root
    best = typemax(ustrip(Rd)) * oneunit(Rd)
    for A in quadratic_real_roots(c2, c1, c0)
        D = d0 + d1 * A
        if isfinite(ustrip(A)) && D > zero(D) && A < best
            best = A
        end
    end
    return best
end

# C3 model: CO2 diffuses from the air (Ca) through the boundary layer (gb), stomata
# (gsc) and mesophyll (gm) to the chloroplast, so Cc = Ca - A/gt with gt the total
# conductance. The limitations by Rubisco and electron transport have the form
# A = x1*(Cc - gamma_star)/(Cc + x2) - Rd
function photosynthesis_fixed_gs(p::C3Type, PAR, Tleaf, Ca, O2, gb, gsc, net)
    # Calculate values of parameters at Tleaf
    (; Rd, Vcmax, Kmc, Kmo, J, TPU, gm, gamma_star) = C3_rates(p, PAR, Tleaf, O2)

    # Total conductance to CO2 from the air to the chloroplast (mol/m2/s)
    gt = 1 / (1 / gb + 1 / gsc + 1 / gm)

    # Photosynthesis limited by Rubisco
    x2_c = Kmc * (1 + O2 / Kmo) # μmol/mol
    Ac = solve_fixed_gs(Vcmax, Rd, Ca - gamma_star, -1 / gt, Ca + x2_c, -1 / gt)

    # Limitation by electron transport
    x2_j = 2 * gamma_star # μmol/mol
    Aj = solve_fixed_gs(J / 4, Rd, Ca - gamma_star, -1 / gt, Ca + x2_j, -1 / gt)

    # Limitation by TPU
    Ap = 3.0 * TPU - Rd # μmol/m2/s

    # Minimum of three potential rates
    An = min(Ac, Aj, Ap) # μmol/m2/s

    # Choose the right output
    A = net ? An : An + Rd
    return (A = A, gs = gsc)
end

# C4 model: CO2 diffuses from the air (Ca) through the boundary layer (gb) and the
# stomata (gsc) to the mesophyll (Cm = Ca - A/gt). In the bundle sheath, the CO2
# concentration is Cc = Cm + (Vp - A - Rm)/gbs, where PEP carboxylation (Vp) is
# limited by PEPC (Vp = kp*Cm) or electron transport (Vp = VpJ2), and the O2
# concentration is Oc = alpha*A/(0.047*gbs) + O2. The C3 cycle is limited by Rubisco
# or electron transport: A = x1*(Cc - Y*Oc)/(Cc + x2*Oc + x3) - Rd
function photosynthesis_fixed_gs(p::C4Type, PAR, Tleaf, Ca, O2, gb, gsc, net)
    # Calculate values of parameters at Tleaf
    (; Rd, Rm, Y, Vcmax, Kmc, Kmo, kp, VpJ2, x1J) = C4_rates(p, PAR, Tleaf)

    # Total conductance to CO2 from the air to the mesophyll (mol/m2/s)
    gt = 1 / (1 / gb + 1 / gsc)

    # O2 in the bundle sheath: Oc = Oc0 + Oc1*A
    Oc0 = O2
    Oc1 = p.alpha / (0.047 * p.gbs)

    # Solve the C3 cycle in the bundle sheath when PEP carboxylation is Vp = Vp0 + Vp1*A
    function C3cycle(x1, x2, x3, Vp0, Vp1)
        # CO2 in the bundle sheath: Cc = Cc0 + Cc1*A
        Cc0 = Ca + (Vp0 - Rm) / p.gbs
        Cc1 = -1 / gt + (Vp1 - 1) / p.gbs
        solve_fixed_gs(x1, Rd,
            Cc0 - Y * Oc0, Cc1 - Y * Oc1,
            Cc0 + x2 * Oc0 + x3, Cc1 + x2 * Oc1)
    end

    # PEP carboxylation limited by PEPC (Vp = kp*Cm) or electron transport (Vp = VpJ2)
    PEPC = (kp * Ca, -kp / gt)
    PEPJ = (VpJ2, zero(kp / gt))

    # C3 limited by Rubisco - C4 limited by PEPC or electron transport
    Ac1 = C3cycle(Vcmax, Kmc / Kmo, Kmc, PEPC...)
    Ac2 = C3cycle(Vcmax, Kmc / Kmo, Kmc, PEPJ...)
    # C3 limited by electron transport - C4 limited by PEPC or electron transport
    Aj1 = C3cycle(x1J, 7 * Y / 3, zero(Kmc), PEPC...)
    Aj2 = C3cycle(x1J, 7 * Y / 3, zero(Kmc), PEPJ...)

    # Take limiting factor
    An = min(Ac1, Ac2, Aj1, Aj2)

    # Choose the right output
    A = net ? An : An + Rd
    return (A = A, gs = gsc)
end
