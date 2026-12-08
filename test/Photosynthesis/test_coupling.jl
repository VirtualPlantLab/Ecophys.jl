#=
Tests of the coupling between the biochemistry of photosynthesis and CO2 diffusion.

The C3 and C4 models solve analytically (cubic equations) the system formed by the
biochemical model, the stomatal conductance model and CO2 diffusion through the
boundary layer and stomata. Here the same system is solved numerically, without the
cubic equations: starting from zero gross assimilation (A = -Rd), the solution is the
first value of A where the biochemical demand meets the diffusive supply of CO2. The
analytical and numerical solutions (A and gs) must agree, also under conditions where
the selection of the root of the cubic is not trivial (high VPD, low gb, high
temperature), which caused the C4 model to fail or return a spurious root.
=#

using Test
import Ecophys
import Unitful
import Unitful: K, mol, m, μmol, s, @u_str
PH = Ecophys.Photosynthesis

let

    ###########################################################################
    ############################ Numerical solution ###########################
    ###########################################################################

    # Bisection on G within [lo, hi] assuming G(lo) >= 0 and G(hi) <= 0
    function bisect(G, lo, hi)
        for _ in 1:300
            mid = (lo + hi) / 2
            G(mid) > 0 ? (lo = mid) : (hi = mid)
            hi - lo < 1e-13 * max(1, abs(lo)) && break
        end
        (lo + hi) / 2
    end

    # First A in [lo, hi] where G changes from positive to negative. Sign changes
    # due to poles (rather than roots) are skipped. Steps are finer at low A.
    function first_crossing(G, lo, hi; n = 4000)
        As = lo .+ (hi - lo) .* range(0, 1, length = n) .^ 3
        G(As[1]) <= 0 && return As[1]
        for k in 2:n
            if G(As[k]) <= 0
                A = bisect(G, As[k - 1], As[k])
                abs(G(A)) < 1e-6 && return A
            end
        end
        NaN
    end

    fvpd_of(p, T, RH) = max(1 / (1 / (p.a1 - p.b1 * PH.VPD(T, RH)) - 1), 0.0)

    # C3: Ci = Ca - A/gb - A/gs, gs = gso + (A + Rd)*fvpd/(Ci - Ci_star), Cc = Ci - A/gm
    function numerical_C3(p, PAR, RH, T, Ca, O2, gb)
        fvpd = fvpd_of(p, T, RH)
        Rd = PH.arrhenius(p.Rd25, p.E_Rd, T)
        Sco = PH.arrhenius(p.Sco25, p.E_Sco, T)
        Vcmax = PH.arrhenius(p.Vcmax25, p.E_Vcmax, T)
        Kmc = PH.arrhenius(p.Kmc25, p.E_Kmc, T)
        Kmo = PH.arrhenius(p.Kmo25, p.E_Kmo, T)
        Jmax = PH.peaked(p.Jmax25, p.E_Jmax, p.D_Jmax, p.S_Jmax, T)
        TPU = PH.peaked(p.TPU25, p.E_TPU, p.D_TPU, p.S_TPU, T)
        gm = PH.peaked(p.gm25, p.E_gm, p.D_gm, p.S_gm, T)
        Gstar = 0.5 * O2 / Sco
        Ci_star = Gstar - Rd / gm
        alpha = p.simpleJ ? p.k2ll : p.Phi2 * p.sigma2 * p.beta * (1 - p.fpseudo / (1 - p.fcyc))
        J = (alpha * PAR + Jmax - sqrt((alpha * PAR + Jmax)^2 - 4p.theta * alpha * Jmax * PAR)) /
            (2p.theta)
        # Ci for a given A: solve (Cs - Ci)*(gso*(Ci - Ci_star) + (A + Rd)*fvpd) = A*(Ci - Ci_star)
        function Ci_of(A)
            Cs = Ca - A / gb
            a = -p.gso
            b = p.gso * (Cs + Ci_star) - (A + Rd) * fvpd - A
            c = -p.gso * Ci_star * Cs + (A + Rd) * fvpd * Cs + A * Ci_star
            (-b - sqrt(b^2 - 4a * c)) / (2a)
        end
        gs_of(A) = p.gso + (A + Rd) * fvpd / (Ci_of(A) - Ci_star)
        function G(A)
            Cc = Ci_of(A) - A / gm
            Ac = Vcmax * (Cc - Gstar) / (Cc + Kmc * (1 + O2 / Kmo))
            Aj = J / 4 * (Cc - Gstar) / (Cc + 2Gstar)
            min(Ac, Aj, 3TPU) - Rd - A
        end
        A = first_crossing(G, -Rd * (1 + 1e-9), gb * (Ca - Ci_star) * (1 - 1e-9))
        (A = A, gs = gs_of(A))
    end

    # C4: Cs = Ca - A/gb, gs = gso + (A + Rd)*fvpd/(Cs - Cs_star), Cm = Cs - A/gs and
    # Cc = Cm + (Vp - A - Rm)/gbs with Vp = kp*Cm (PEPC) or Vp = VpJ2 (electron transport)
    function numerical_C4(p, PAR, RH, T, Ca, O2, gb)
        fvpd = fvpd_of(p, T, RH)
        Rd = PH.arrhenius(p.Rd25, p.E_Rd, T)
        Sco = PH.arrhenius(p.Sco25, p.E_Sco, T)
        Vcmax = PH.arrhenius(p.Vcmax25, p.E_Vcmax, T)
        Kmc = PH.arrhenius(p.Kmc25, p.E_Kmc, T)
        Kmo = PH.arrhenius(p.Kmo25, p.E_Kmo, T)
        Jmax = PH.peaked(p.Jmax25, p.E_Jmax, p.D_Jmax, p.S_Jmax, T)
        kp = PH.arrhenius(p.kp25, p.E_kp, T)
        Rm = 0.5Rd
        Y = 0.5 / Sco
        Cs_star = (p.gbs * Y * O2 - Rd * (1 + Y * p.alpha / 0.047) + Rm) / (p.gbs + kp)
        fcyc = 1 - (4(1 - p.x) * (1 + p.fQ) + 3p.h * p.fpseudo) / (3p.h - 4(1 - p.x))
        k2ll = p.Phi2 * p.sigma2 * p.beta * (1 - p.fpseudo / (1 - fcyc))
        J = (k2ll * PAR + Jmax - sqrt((k2ll * PAR + Jmax)^2 - 4p.theta * k2ll * Jmax * PAR)) /
            (2p.theta)
        z = (2 + p.fQ - fcyc) / (p.h * (1 - fcyc))
        VpJ2 = p.x * J * z / 2
        x1J = (1 - p.x) * J * z / 3
        gs_of(A) = p.gso + (A + Rd) * fvpd / (Ca - A / gb - Cs_star)
        Cm_of(A) = Ca - A / gb - A / gs_of(A)
        # C3 cycle in the bundle sheath (Rubisco- or electron transport-limited)
        function C3cycle(A, Cm, Vp, x1, x2, x3)
            Cc = Cm + (Vp - A - Rm) / p.gbs
            Oc = p.alpha * A / (0.047p.gbs) + O2
            x1 * (Cc - Y * Oc) / (Cc + x2 * Oc + x3) - Rd
        end
        function G(A)
            Cm = Cm_of(A)
            min(C3cycle(A, Cm, kp * Cm, Vcmax, Kmc / Kmo, Kmc),
                C3cycle(A, Cm, VpJ2, Vcmax, Kmc / Kmo, Kmc),
                C3cycle(A, Cm, kp * Cm, x1J, 7Y / 3, 0.0),
                C3cycle(A, Cm, VpJ2, x1J, 7Y / 3, 0.0)) - A
        end
        # Search within the range where Cs > Cs_star and Cm >= 0
        lo = -Rd * (1 + 1e-9)
        hi = gb * (Ca - Cs_star) * (1 - 1e-9)
        Cm_of(hi) < 0 && (hi = bisect(Cm_of, lo, hi))
        A = first_crossing(G, lo, hi)
        (A = A, gs = gs_of(A))
    end

    numerical(p::PH.C3, args...) = numerical_C3(p, args...)
    numerical(p::PH.C4, args...) = numerical_C4(p, args...)

    # Compare analytical and numerical solutions. Returns `nothing` when the
    # numerical solution could not be found (counted separately)
    function compare(p, PAR, RH, T, Ca, gb; O2 = 210e3)
        num = numerical(p, PAR, RH, T, Ca, O2, gb)
        isnan(num.A) && return nothing
        out = PH.photosynthesis(p, PAR, RH, T, Ca, O2, gb, true)
        isapprox(out.A, num.A, rtol = 1e-6, atol = 1e-6) &&
            isapprox(out.gs, num.gs, rtol = 1e-6)
    end

    # Deterministic, well-spread pseudo-random numbers in [0, 1) (Weyl sequence)
    weyl(k, i) = mod(k * sqrt((2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)[i]), 1.0)

    ###########################################################################
    ################################## Tests ##################################
    ###########################################################################

    @testset "Analytical vs numerical solution: default parameters" begin
        for p in (PH.C3(), PH.C3(simpleJ = true), PH.C4())
            nfail = 0
            nok = 0
            for PAR in (0.0, 50.0, 500.0, 2000.0), Ca in (100.0, 400.0, 1000.0),
                RH in (0.1, 0.3, 0.6, 0.9), gb in (0.05, 0.2, 1.0, 3.0),
                T in 273.15 .+ (5.0:2.5:45.0)

                ok = compare(p, PAR, RH, T, Ca, gb)
                isnothing(ok) && (nfail += 1; continue)
                nok += ok
                ok || @info "Mismatch" typeof(p) PAR RH T Ca gb
            end
            @test nfail == 0
            @test nok == 4 * 3 * 4 * 4 * 17
        end
    end

    @testset "Analytical vs numerical solution: random parameters and conditions" begin
        N = 3000
        u(k, i) = weyl(k, i)
        nfail = Dict(:C3 => 0, :C4 => 0)
        nbad = Dict(:C3 => 0, :C4 => 0)
        for k in 1:N
            # Environmental conditions
            PAR = u(k, 1) < 0.1 ? 0.0 : 2500u(k, 1)
            RH = 0.05 + 0.94u(k, 2)
            T = 273.15 + 50u(k, 3)
            Ca = 50 + 1950u(k, 4)
            gb = exp(log(0.02) + u(k, 5) * log(5 / 0.02))
            # Parameters
            gso = 0.001 + 0.05u(k, 6)
            a1 = 0.7 + 0.25u(k, 7)
            b1 = (0.05 + 0.3u(k, 8)) * 1e-3
            Vcmax25 = 40 + 120u(k, 9)
            Jmax25 = 100 + 300u(k, 10)
            c3 = PH.C3(Vcmax25 = Vcmax25, Jmax25 = Jmax25, gm25 = 0.1 + 0.6u(k, 11),
                TPU25 = 5 + 15u(k, 12), gso = gso, a1 = a1, b1 = b1,
                simpleJ = isodd(k))
            c4 = PH.C4(Vcmax25 = Vcmax25, Jmax25 = Jmax25, kp25 = 0.2 + 1.3u(k, 11),
                gbs = 0.001 + 0.01u(k, 12), gso = gso, a1 = a1, b1 = b1,
                x = 0.3 + 0.3u(k, 1), alpha = 0.3u(k, 2))
            for (key, p) in ((:C3, c3), (:C4, c4))
                ok = compare(p, PAR, RH, T, Ca, gb)
                isnothing(ok) && (nfail[key] += 1; continue)
                ok || (nbad[key] += 1; @info "Mismatch" p PAR RH T Ca gb)
            end
        end
        for key in (:C3, :C4)
            @test nbad[key] == 0
            # The numerical solution may occasionally fail under extreme conditions
            @test nfail[key] < 0.01N
        end
    end

    @testset "C4 under conditions that used to fail (high VPD, low gb)" begin
        c4 = PH.C4()
        # These conditions threw a DomainError (acos) in previous versions
        for (T, PAR, Ca, gb) in ((303.15, 1000.0, 1000.0, 0.1), (308.15, 200.0, 100.0, 1.0),
            (308.15, 1000.0, 400.0, 0.1), (313.15, 2000.0, 400.0, 1.0))
            out = PH.photosynthesis(c4, PAR = PAR, RH = 0.3, Tleaf = T, Ca = Ca, gb = gb)
            @test isfinite(out.A) && isfinite(out.gs)
            @test compare(c4, PAR, 0.3, T, Ca, gb)
        end
        # In darkness net assimilation equals -Rd at any VPD (a spurious root was
        # returned at high VPD in previous versions)
        for T in 273.15 .+ (5.0:1.0:45.0), RH in (0.1, 0.3, 0.8)
            A = PH.photosynthesis(c4, PAR = 0.0, RH = RH, Tleaf = T, Ca = 400.0, gb = 1.0).A
            @test A ≈ -PH.arrhenius(c4.Rd25, c4.E_Rd, T) rtol = 1e-6
        end
        # A spurious root (A < -Rd) was returned with very low gb and RH
        out = PH.photosynthesis(c4, PAR = 2000.0, RH = 0.1, Tleaf = 306.65, Ca = 100.0,
            gb = 0.05)
        @test out.A > 0.0
        @test compare(c4, 2000.0, 0.1, 306.65, 100.0, 0.05)
        # The response to temperature is continuous (no jumps between roots)
        for RH in (0.1, 0.3), gb in (0.1, 1.0), Ca in (100.0, 400.0, 1000.0)
            As = [PH.photosynthesis(c4, PAR = 1500.0, RH = RH, Tleaf = T, Ca = Ca, gb = gb).A
                  for T in 278.15:0.1:318.15]
            @test maximum(abs.(diff(As))) < 1.0
        end
    end

    @testset "C4Q under conditions that used to fail" begin
        c4 = PH.C4()
        c4q = PH.C4Q()
        for T in (30.0, 35.0, 40.0, 45.0), gb in (0.05, 0.1, 1.0), Ca in (100.0, 400.0, 1000.0)
            out = PH.photosynthesis(c4, PAR = 1000.0, RH = 0.3, Tleaf = T + 273.15,
                Ca = Ca, gb = gb)
            outq = PH.photosynthesis(c4q, PAR = 1000.0μmol / m^2 / s, RH = 0.3,
                Tleaf = T * u"°C", Ca = Ca * μmol / mol, gb = gb * mol / m^2 / s)
            @test Unitful.ustrip(μmol / m^2 / s, outq.A) ≈ out.A rtol = 1e-10
            @test Unitful.ustrip(mol / m^2 / s, outq.gs) ≈ out.gs rtol = 1e-10
        end
    end

    @testset "Stomatal conductance accounts for the boundary layer" begin
        # The C3 output must satisfy Ci = Ca - A/gb - A/gs and the gs model in terms of
        # Ci, while the C4 gs model is defined in terms of Cs = Ca - A/gb
        c3 = PH.C3()
        c4 = PH.C4()
        for gb in (0.1, 0.5, 2.0), RH in (0.3, 0.8), T in (288.15, 298.15, 308.15)
            # C3
            out = PH.photosynthesis(c3, PAR = 1000.0, RH = RH, Tleaf = T, Ca = 400.0, gb = gb)
            Rd = PH.arrhenius(c3.Rd25, c3.E_Rd, T)
            gm = PH.peaked(c3.gm25, c3.E_gm, c3.D_gm, c3.S_gm, T)
            Ci_star = 0.5 * 210e3 / PH.arrhenius(c3.Sco25, c3.E_Sco, T) - Rd / gm
            Ci = 400.0 - out.A / gb - out.A / out.gs
            @test out.gs ≈ c3.gso + (out.A + Rd) * fvpd_of(c3, T, RH) / (Ci - Ci_star)
            # C4
            out = PH.photosynthesis(c4, PAR = 1000.0, RH = RH, Tleaf = T, Ca = 400.0, gb = gb)
            @test compare(c4, 1000.0, RH, T, 400.0, gb)
        end
        # Lower gb means lower CO2 at the leaf surface and, hence, lower A
        for p in (c3, c4)
            As = [PH.photosynthesis(p, gb = gb).A for gb in (0.05, 0.1, 0.5, 1.0, 5.0)]
            @test issorted(As)
        end
    end
end
