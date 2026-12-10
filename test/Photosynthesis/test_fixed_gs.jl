#=
Tests of photosynthesis and the energy balance when the stomatal conductance is
supplied by the user (keyword `gsw`, conductance to water vapour).

With gs known, each limitation of the C3 and C4 models is solved analytically
(quadratic equations). Here the same problem is solved numerically: CO2 at the site of
carboxylation is a linear function of A, and the solution is where the biochemical
demand meets the diffusive supply of CO2. The values of the parameters at leaf
temperature are taken from the model (C3_rates and C4_rates), as they are shared
with the model that calculates gs, which is tested independently in test_coupling.jl.
=#

using Test
import Ecophys
import Unitful
import Unitful: K, mol, mmol, m, μmol, s, W, Pa, kPa, °C, ustrip, unit
using Roots: A42
PH = Ecophys.Photosynthesis

let

    ###########################################################################
    ############################ Numerical solution ###########################
    ###########################################################################

    # Bisection on G within [lo, hi] assuming G(lo) > 0 and G(hi) <= 0
    function bisect(G, lo, hi)
        for _ in 1:300
            mid = (lo + hi) / 2
            G(mid) > 0 ? (lo = mid) : (hi = mid)
            hi - lo < 1e-13 * max(1, abs(lo)) && break
        end
        (lo + hi) / 2
    end

    # Scan G on a fine grid within [lo, hi] and return the solution (bisection on the
    # first crossing) and the number of crossings found (it must be one)
    function scan(G, lo, hi; n = 4000)
        As = range(lo, hi, length = n)
        crossings = 0
        A = NaN
        for k in 2:n
            if G(As[k - 1]) > 0 && G(As[k]) <= 0
                crossings += 1
                crossings == 1 && (A = bisect(G, As[k - 1], As[k]))
            end
        end
        (A = A, crossings = crossings)
    end

    # C3: Cc = Ca - A/gt with 1/gt = 1/gb + 1/gsc + 1/gm
    function numerical_C3(p, PAR, T, Ca, O2, gb, gsc)
        r = PH.C3_rates(p, PAR, T, O2)
        Gstar = r.gamma_star
        gt = 1 / (1 / gb + 1 / gsc + 1 / r.gm)
        function G(A)
            Cc = Ca - A / gt
            Ac = r.Vcmax * (Cc - Gstar) / (Cc + r.Kmc * (1 + O2 / r.Kmo))
            Aj = r.J / 4 * (Cc - Gstar) / (Cc + 2Gstar)
            min(Ac, Aj, 3r.TPU) - r.Rd - A
        end
        # From very low A (demand > A) to Cc = 0 (demand < A)
        scan(G, -r.Rd - r.Vcmax - r.J - 10, Ca * gt * (1 - 1e-12))
    end

    # C4: Cm = Ca - A/gt with 1/gt = 1/gb + 1/gsc, Cc = Cm + (Vp - A - Rm)/gbs with
    # Vp = kp*Cm (PEPC) or Vp = VpJ2 (electron transport), Oc = alpha*A/(0.047gbs) + O2
    function numerical_C4(p, PAR, T, Ca, O2, gb, gsc)
        r = PH.C4_rates(p, PAR, T)
        gt = 1 / (1 / gb + 1 / gsc)
        function C3cycle(A, Cm, Vp, x1, x2, x3)
            Cc = Cm + (Vp - A - r.Rm) / p.gbs
            Oc = p.alpha * A / (0.047p.gbs) + O2
            x1 * (Cc - r.Y * Oc) / (Cc + x2 * Oc + x3) - r.Rd
        end
        function G(A)
            Cm = Ca - A / gt
            min(C3cycle(A, Cm, r.kp * Cm, r.Vcmax, r.Kmc / r.Kmo, r.Kmc),
                C3cycle(A, Cm, r.VpJ2, r.Vcmax, r.Kmc / r.Kmo, r.Kmc),
                C3cycle(A, Cm, r.kp * Cm, r.x1J, 7r.Y / 3, 0.0),
                C3cycle(A, Cm, r.VpJ2, r.x1J, 7r.Y / 3, 0.0)) - A
        end
        # From low A to Cm = 0 or Cc = 0, whichever comes first (beyond that, CO2
        # concentrations are negative and the denominators of the C3 cycle may change
        # sign, which creates spurious solutions)
        Cc_min(A) = (Cm = Ca - A / gt;
        min(Cm, Cm + (r.kp * Cm - A - r.Rm) / p.gbs, Cm + (r.VpJ2 - A - r.Rm) / p.gbs))
        lo = -r.Rd - r.Vcmax - r.x1J - 10
        hi = Ca * gt * (1 - 1e-12)
        Cc_min(hi) < 0 && (hi = bisect(Cc_min, lo, hi))
        scan(G, lo, hi)
    end

    numerical(p::PH.C3, args...) = numerical_C3(p, args...)
    numerical(p::PH.C4, args...) = numerical_C4(p, args...)

    # Compare analytical and numerical solutions
    function compare(p, PAR, T, Ca, gb, gsw; O2 = 210e3)
        num = numerical(p, PAR, T, Ca, O2, gb, gsw / 1.6)
        out = PH.photosynthesis(p, PAR = PAR, Tleaf = T, Ca = Ca, O2 = O2, gb = gb,
            gsw = gsw)
        ok = num.crossings == 1 && isapprox(out.A, num.A, rtol = 1e-6, atol = 1e-6) &&
             out.gs == gsw / 1.6
        ok || @info "Mismatch" p PAR T Ca gb gsw out.A num.A num.crossings
        ok
    end

    # Deterministic, well-spread pseudo-random numbers in [0, 1) (Weyl sequence)
    weyl(k, i) = mod(k * sqrt((2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)[i]), 1.0)

    ###########################################################################
    ############################ Photosynthesis ###############################
    ###########################################################################

    @testset "Fixed gs: analytical vs numerical solution, default parameters" begin
        for p in (PH.C3(), PH.C3(simpleJ = true), PH.C4())
            nok = 0
            for PAR in (0.0, 50.0, 500.0, 2000.0), Ca in (100.0, 400.0, 1000.0),
                gsw in (0.01, 0.1, 0.4, 2.0), gb in (0.05, 0.2, 1.0, 3.0),
                T in 273.15 .+ (5.0:5.0:45.0)

                nok += compare(p, PAR, T, Ca, gb, gsw)
            end
            @test nok == 4 * 3 * 4 * 4 * 9
        end
    end

    @testset "Fixed gs: analytical vs numerical solution, random parameters" begin
        N = 2000
        u(k, i) = weyl(k, i)
        nbad = Dict(:C3 => 0, :C4 => 0)
        for k in 1:N
            # Environmental conditions
            PAR = u(k, 1) < 0.1 ? 0.0 : 2500u(k, 1)
            gsw = exp(log(0.005) + u(k, 2) * log(2 / 0.005))
            T = 273.15 + 50u(k, 3)
            Ca = 50 + 1950u(k, 4)
            gb = exp(log(0.02) + u(k, 5) * log(5 / 0.02))
            # Parameters
            Vcmax25 = 40 + 120u(k, 9)
            Jmax25 = 100 + 300u(k, 10)
            c3 = PH.C3(Vcmax25 = Vcmax25, Jmax25 = Jmax25, gm25 = 0.1 + 0.6u(k, 11),
                TPU25 = 5 + 15u(k, 12), simpleJ = isodd(k))
            c4 = PH.C4(Vcmax25 = Vcmax25, Jmax25 = Jmax25, kp25 = 0.2 + 1.3u(k, 11),
                gbs = 0.001 + 0.01u(k, 12), x = 0.3 + 0.3u(k, 6), alpha = 0.3u(k, 7))
            for (key, p) in ((:C3, c3), (:C4, c4))
                compare(p, PAR, T, Ca, gb, gsw) || (nbad[key] += 1)
            end
        end
        @test nbad[:C3] == 0
        @test nbad[:C4] == 0
    end

    @testset "Fixed gs reproduces the stomatal conductance model" begin
        # Calculating A with the gs given by the model must give the same A
        for p in (PH.C3(), PH.C3(simpleJ = true), PH.C4()),
            PAR in (0.0, 100.0, 1000.0, 2000.0), Ca in (200.0, 400.0, 800.0),
            RH in (0.3, 0.8), gb in (0.1, 1.0), T in (283.15, 298.15, 313.15),
            dT in (-2.0, 0.0, 3.0)

            out = PH.photosynthesis(p, PAR = PAR, RH = RH, Tleaf = T, Tair = T + dT,
                Ca = Ca, gb = gb)
            fix = PH.photosynthesis(p, PAR = PAR, Tleaf = T, Ca = Ca, gb = gb,
                gsw = 1.6 * out.gs)
            @test fix.A ≈ out.A rtol = 1e-8 atol = 1e-10
            @test fix.gs ≈ out.gs rtol = 1e-14
        end
    end

    @testset "Fixed gs: behaviour" begin
        for p in (PH.C3(), PH.C4())
            # A increases with gsw and the stomatal conductance is returned for CO2
            gsws = (0.005, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 5.0)
            As = [PH.photosynthesis(p, PAR = 1500.0, gsw = g).A for g in gsws]
            @test issorted(As)
            @test PH.photosynthesis(p, gsw = 0.32).gs ≈ 0.2
            # Darkness: A = -Rd, gross A = 0
            Rd = PH.arrhenius(p.Rd25, p.E_Rd, 298.0)
            @test PH.photosynthesis(p, PAR = 0.0, gsw = 0.1).A ≈ -Rd
            @test PH.photosynthesis(p, PAR = 0.0, gsw = 0.1, net = false).A ≈ 0 atol = 1e-12
            # Net and gross assimilation
            An = PH.photosynthesis(p, PAR = 800.0, gsw = 0.1).A
            Ag = PH.photosynthesis(p, PAR = 800.0, gsw = 0.1, net = false).A
            @test Ag ≈ An + Rd
            # RH, Tair and the parameters of the gs model are ignored
            A = PH.photosynthesis(p, PAR = 800.0, gsw = 0.1, RH = 0.2, Tair = 280.0).A
            @test A == An
            q = deepcopy(p)
            q.gso, q.a1 = 0.1, 0.5
            @test PH.photosynthesis(q, PAR = 800.0, gsw = 0.1).A == An
        end
        # C3: no limitation by diffusion gives FvCB at Cc = Ca
        p = PH.C3(gm25 = 1e8)
        r = PH.C3_rates(p, 1500.0, 298.0, 210e3)
        Cc, Gs = 400.0, r.gamma_star
        Afvcb = min(r.Vcmax * (Cc - Gs) / (Cc + r.Kmc * (1 + 210e3 / r.Kmo)),
            r.J / 4 * (Cc - Gs) / (Cc + 2Gs), 3r.TPU) - r.Rd
        @test PH.photosynthesis(p, PAR = 1500.0, gb = 1e8, gsw = 1e8).A ≈ Afvcb rtol = 1e-6
    end

    @testset "Fixed gs: invalid conductance" begin
        for p in (PH.C3(), PH.C4())
            @test_throws ArgumentError PH.photosynthesis(p, gsw = 0.0)
            @test_throws ArgumentError PH.photosynthesis(p, gsw = -0.1)
            @test_throws ArgumentError PH.solve_energy_balance(p, gsw = 0.0)
        end
        @test_throws ArgumentError PH.photosynthesis(PH.C3Q(), gsw = 0.0mol / m^2 / s)
    end

    @testset "Fixed gs: units" begin
        FLUX = μmol / m^2 / s
        COND = mol / m^2 / s
        for (p, q) in ((PH.C3(), PH.C3Q()), (PH.C4(), PH.C4Q()))
            out = PH.photosynthesis(p, PAR = 1200.0, Tleaf = 303.15, Ca = 500.0,
                gb = 0.8, gsw = 0.25)
            out_q = PH.photosynthesis(q, PAR = 1200.0FLUX, Tleaf = 30.0°C,
                Ca = 500.0μmol / mol, gb = 800.0mmol / m^2 / s, gsw = 250.0mmol / m^2 / s)
            @test ustrip(FLUX, out_q.A) ≈ out.A rtol = 1e-10
            @test ustrip(COND, out_q.gs) ≈ out.gs rtol = 1e-12
            @test unit(out_q.A) == FLUX
            @test unit(out_q.gs) == COND
        end
    end

    ###########################################################################
    ############################ Energy balance ###############################
    ###########################################################################

    @testset "Energy balance with fixed gs" begin
        env = (PAR = 1500.0, NIR = 300.0, RH = 0.5, Tair = 298.15, ws = 1.0,
            P = 101325.0, xatol = 1e-10)
        for p in (PH.C3(), PH.C4())
            # Solution with gs calculated by the model
            sol = PH.solve_energy_balance(p; env...)
            # Stomatal conductance at that solution
            _, _, gbc = PH.gb(PH.simplegb(), env.ws, sol.Tleaf, env.Tair, env.P)
            gsc = PH.photosynthesis(p, PAR = env.PAR, RH = env.RH, Tleaf = sol.Tleaf,
                Tair = env.Tair, gb = gbc).gs
            # Supplying that conductance gives the same solution
            fix = PH.solve_energy_balance(p; env..., gsw = 1.6gsc)
            @test fix.Tleaf ≈ sol.Tleaf atol = 1e-8
            @test fix.A ≈ sol.A rtol = 1e-8
            @test fix.Tr ≈ sol.Tr rtol = 1e-8
            # Residual of the energy balance is zero at the solution
            res = PH.energybalance(fix.Tleaf, PH.simplegb(), p, PH.SimpleOptical(),
                env.PAR, env.NIR, env.ws, env.RH, env.Tair, 400.0, env.P, 210e3,
                gsw = 1.6gsc)
            @test abs(res) < 1e-6
            # Water stress: lower gsw, warmer leaf, less transpiration and assimilation
            dry = PH.solve_energy_balance(p; env..., gsw = 0.4gsc)
            @test dry.Tleaf > sol.Tleaf
            @test dry.Tr < sol.Tr
            @test dry.A < sol.A
            # Transpiration is calculated with the supplied conductance
            gbw = PH.gb(PH.simplegb(), env.ws, dry.Tleaf, env.Tair, env.P)[2]
            @test dry.Tr ≈ PH.transpiration(gsw = 0.4gsc, gbw = gbw, Tleaf = dry.Tleaf,
                Tair = env.Tair, P = env.P, RH = env.RH)
            # A is calculated at the leaf temperature with the supplied conductance
            gbc_dry = PH.gb(PH.simplegb(), env.ws, dry.Tleaf, env.Tair, env.P)[3]
            @test dry.A == PH.photosynthesis(p, PAR = env.PAR, Tleaf = dry.Tleaf,
                gb = gbc_dry, gsw = 0.4gsc).A
        end
    end

    @testset "Energy balance with fixed gs: units" begin
        for (p, q) in ((PH.C3(), PH.C3Q()), (PH.C4(), PH.C4Q()))
            sol = PH.solve_energy_balance(p, PAR = 1200.0, NIR = 250.0, RH = 0.6,
                Tair = 300.0, P = 101e3, gsw = 0.15, xatol = 1e-8)
            sol_q = PH.solve_energy_balance(q, gb = PH.simplegbQ(),
                PAR = 1200.0μmol / m^2 / s, NIR = 250.0W / m^2, RH = 0.6,
                Tair = (300.0 - 273.15)°C, P = 101.0kPa, gsw = 150.0mmol / m^2 / s,
                xatol = 1e-8)
            @test ustrip(K, sol_q.Tleaf) ≈ sol.Tleaf atol = 1e-6
            @test ustrip(μmol / m^2 / s, sol_q.A) ≈ sol.A rtol = 1e-6
            @test ustrip(mol / m^2 / s, sol_q.Tr) ≈ sol.Tr rtol = 1e-6
        end
    end

end
