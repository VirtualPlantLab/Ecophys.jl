using Test, Ecophys, Unitful
import Unitful: g, mg, K, d, hr
GR = Ecophys.Growth

let

    pGR = GR.compute_potential_GR

    # Weight of the organ according to eqn (11) of Yin et al. (2003) with wb = 0,
    # implemented independently of the package. Its derivative is the growth rate.
    function weight(t, te, tm, tb, wmax)
        t <= tb && return 0.0
        t >= te && return wmax
        wmax * (1 + (te - t) / (te - tm)) * ((t - tb) / (te - tb))^((te - tb) / (te - tm))
    end

    # Integral of the growth rate between tb and te (trapezoidal rule)
    function total_growth(te, tm, tb, wmax; n = 200_000)
        ts = range(tb, te, length = n + 1)
        cs = pGR.(ts, te, tm, tb, wmax)
        step(ts) * (sum(cs) - (cs[1] + cs[end]) / 2)
    end

    # Parameter combinations (te, tm, tb, wmax) used in several tests, including
    # early (tm close to tb) and late (tm close to te) maximum growth rates
    pars = [(100.0, 50.0, 10.0, 0.1), (100.0, 50.0, 0.0, 0.1),
        (300.0, 200.0, 20.0, 2.0), (1384.77, 936.43, 0.0, 1213.3),
        (500.0, 60.0, 50.0, 5.0), (500.0, 480.0, 50.0, 5.0), (80.0, 40.0, 40.0, 0.5)]

    @testset "Maximum growth rate against Yin et al. (2003)" begin
        # Table 2 of Yin et al. (2003): wmax (mg), tm (d), te (d) and cm (mg/d)
        # calculated from their eqn (9) with tb = 0. G5 at 20/15 °C (cm = 2.36)
        # is excluded as eqn (9) gives 2.315 with the rounded parameters in Table 2.
        table2 = [(48.09, 19.54, 41.37, 1.72), (52.20, 19.92, 42.95, 1.79),
            (50.53, 13.05, 37.27, 1.96), (48.09, 12.53, 35.50, 1.95),
            (42.51, 14.58, 34.59, 1.79), (39.73, 14.47, 28.01, 2.15),
            (44.96, 14.87, 25.94, 2.74), (42.54, 9.79, 24.80, 2.48),
            (41.98, 10.34, 21.60, 2.88), (45.17, 9.75, 27.11, 2.40),
            (39.90, 10.31, 25.77, 2.24)]
        for (wmax, tm, te, cm) in table2
            # Maximum growth rate is reached at tm
            @test abs(pGR(tm, te, tm, 0.0, wmax) - cm) < 0.006
        end
    end

    @testset "Special cases with closed-form solutions" begin
        te, tb, wmax = 90.0, 10.0, 0.3
        for t in range(tb, te, length = 21)
            # Symmetric growth, tm = (tb + te)/2 (derivative of eqn 13B)
            tm = (tb + te) / 2
            @test pGR(t, te, tm, tb, wmax) ≈
                  6wmax * (t - tb) * (te - t) / (te - tb)^3 atol = 1e-12
            # Maximum growth rate at the start of growth, tm = tb (derivative of eqn 12B)
            @test pGR(t, te, tb, tb, wmax) ≈ 2wmax * (te - t) / (te - tb)^2 atol = 1e-12
        end
    end

    @testset "Growth rate integrates to wmax" begin
        for (te, tm, tb, wmax) in pars
            @test total_growth(te, tm, tb, wmax) ≈ wmax rtol = 1e-4
        end
    end

    @testset "Growth rate is the derivative of the beta growth function" begin
        for (te, tm, tb, wmax) in pars, x in (0.05, 0.2, 0.5, 0.8, 0.95)
            t = tb + x * (te - tb)
            h = 1e-7 * (te - tb)
            dwdt = (weight(t + h, te, tm, tb, wmax) - weight(t - h, te, tm, tb, wmax)) / 2h
            @test pGR(t, te, tm, tb, wmax) ≈ dwdt rtol = 1e-6
        end
    end

    @testset "Shape of the growth rate curve" begin
        for (te, tm, tb, wmax) in pars
            cm = pGR(tm, te, tm, tb, wmax)
            # No growth before tb, after te and (unless tm = tb) at tb and te
            @test pGR(tb - 1.0, te, tm, tb, wmax) == 0.0
            @test pGR(te + 1.0, te, tm, tb, wmax) == 0.0
            @test pGR(te, te, tm, tb, wmax) == 0.0
            tm > tb && @test pGR(tb, te, tm, tb, wmax) == 0.0
            # Maximum growth rate at tm, increasing before and decreasing after
            ts = range(tb, te, length = 1001)
            cs = pGR.(ts, te, tm, tb, wmax)
            @test maximum(cs) <= cm
            @test all(diff(cs[ts .<= tm]) .>= 0)
            @test all(diff(cs[ts .>= tm]) .<= 0)
            # Growth rate is proportional to wmax
            @test pGR(tm, te, tm, tb, 2wmax) ≈ 2cm
        end
    end

    @testset "Invalid parameters" begin
        @test_throws ArgumentError pGR(20.0, 100.0, 100.0, 10.0, 0.1) # tm = te
        @test_throws ArgumentError pGR(20.0, 100.0, 120.0, 10.0, 0.1) # tm > te
        @test_throws ArgumentError pGR(20.0, 100.0, 5.0, 10.0, 0.1)   # tm < tb
        @test_throws ArgumentError pGR(Organ(tm = 150.0))
        @test_throws ArgumentError pGR(OrganQ(tb = 60.0u"K*d"))
    end

    @testset "Organ and default arguments" begin
        # Default values (t = 20, te = 100, tm = 50, tb = 10, wmax = 0.1)
        cm = 0.1 * 140 / (90 * 50) * (40 / 90)^0.8
        c = cm * (80 / 50) * (10 / 40)^0.8
        @test pGR() ≈ c
        @test pGR() ≈ 8.5830e-4 rtol = 1e-4 # 0.0031 before fixing cm
        @test pGR(Organ()) == pGR()
        # Fields of Organ are passed in the right order
        organ = Organ(tt = 35.0, te = 120.0, tm = 70.0, tb = 15.0, wmax = 0.4)
        @test pGR(organ) == pGR(35.0, 120.0, 70.0, 15.0, 0.4)
        # Organ is mutable, so thermal time may be updated during a simulation
        organ.tt = 70.0
        @test pGR(organ) == pGR(70.0, 120.0, 70.0, 15.0, 0.4)
    end

    @testset "OrganQ" begin
        # Same result as without units, in g/(K d) (the same as g/(°C d))
        c_q = pGR(OrganQ())
        @test dimension(c_q) == dimension(g / (K * d))
        @test unit(c_q) == g / (K * d)
        @test ustrip(g / (K * d), c_q) ≈ pGR(Organ())
        organ_q = OrganQ(tt = 35.0u"K*d", te = 120.0u"K*d", tm = 70.0u"K*d",
            tb = 15.0u"K*d", wmax = 0.4g)
        @test ustrip(g / (K * d), pGR(organ_q)) ≈ pGR(35.0, 120.0, 70.0, 15.0, 0.4)
        # Results do not depend on the units used for the parameters
        organ_q2 = OrganQ(tt = 35.0 * 24u"K*hr", te = 120.0 * 24u"K*hr",
            tm = 70.0 * 24u"K*hr", tb = 15.0 * 24u"K*hr", wmax = 400.0mg)
        @test pGR(organ_q2) ≈ pGR(organ_q)
        @test uconvert(mg / (K * hr), pGR(organ_q2)) ≈ pGR(organ_q)
        # Parameters must have the right dimensions
        @test_throws Exception OrganQ(te = 100.0u"d")
        @test_throws Exception OrganQ(wmax = 0.1u"m")
        # Integers and mixed numerical types are converted to Float64 (#7)
        organ_int = OrganQ(tt = 35u"K*d", wmax = 1u"g", f = [1, 0, 0, 0, 0, 0])
        @test organ_int isa OrganQ{Float64}
        @test organ_int.tt === 35.0u"K*d"
        @test organ_int.f == [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        @test pGR(organ_int) ≈ pGR(OrganQ(tt = 35.0u"K*d", wmax = 1.0u"g"))
        @test Organ(tt = 35, wmax = 1).tt === 35.0
    end
end
