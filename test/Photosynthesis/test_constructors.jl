# Models can be created with integers and mixed numerical types, which are converted
# to a common floating-point type (#7)
let
    using Test
    import Ecophys
    import Ecophys: C3, C3Q, C4, C4Q, simplegb, simplegbQ, gbAngle, gbAngleQ,
                    SimpleOptical, photosynthesis, energybalance
    import Unitful
    import Unitful: @u_str, unit, ustrip
    PH = Ecophys.Photosynthesis

    # Common floating-point type of the parameters
    @test PH.parameter_type(1, 2.0) == Float64
    @test PH.parameter_type(1, 2) == Float64
    @test PH.parameter_type(1.0f0, 2) == Float32
    @test PH.parameter_type(1.0f0, true) == Float32 # Bool flags are ignored
    @test PH.parameter_type(1u"μmol/m^2/s", 2.0f0u"J/mol") == Float32

    # C3 and C4 without units
    for (M, kw) in ((C3, (Vcmax25 = 100, Jmax25 = 200)),
                    (C4, (Vcmax25 = 100, Jmax25 = 200)))
        p = M(; kw...)
        @test p isa M{Float64}
        @test p.Vcmax25 === 100.0
        @test photosynthesis(p, PAR = 1500.0) == photosynthesis(M(Vcmax25 = 100.0, Jmax25 = 200.0), PAR = 1500.0)
        # Lower precision only given for some parameters: promoted to Float64
        @test M(Vcmax25 = 100.0f0) isa M{Float64}
        # Invalid values are still rejected
        @test_throws MethodError M(Vcmax25 = "100")
    end
    @test C3(Vcmax25 = 100, simpleJ = true).simpleJ === true

    # C3Q and C4Q: integer quantities, mixed units, and dimension checks
    for M in (C3Q, C4Q)
        p = M(Vcmax25 = 100u"μmol/m^2/s", E_Vcmax = 65u"kJ/mol")
        @test p isa M{Float64}
        @test p.Vcmax25 === 100.0u"μmol/m^2/s"
        @test p.E_Vcmax === 65.0u"kJ/mol"
        ref = M(Vcmax25 = 100.0u"μmol/m^2/s", E_Vcmax = 65.0e3u"J/mol")
        @test photosynthesis(p, PAR = 1500.0u"μmol/m^2/s").A ≈ photosynthesis(ref, PAR = 1500.0u"μmol/m^2/s").A
        @test_throws Unitful.DimensionError M(Vcmax25 = 100.0)
        @test_throws Unitful.DimensionError M(Vcmax25 = 100u"J/mol")
    end

    # Boundary layer models and optical properties
    @test simplegb(d = 1) isa simplegb{Float64}
    @test simplegb(d = 1).d === 1.0
    @test simplegbQ(d = 5u"cm") isa simplegbQ{Float64}
    @test simplegbQ(d = 5u"cm").d === 5.0u"cm"
    @test gbAngle(ang = 30) isa gbAngle{Float64}
    @test gbAngle(ang = 30).ang === 30.0
    @test gbAngle(d = 0.05, ang = 30) == gbAngle(d = 0.05, ang = 30.0)
    pa = gbAngleQ(d = 5u"cm", ang = 30)
    @test pa.ang === 30.0
    @test pa.d === 5.0u"cm"
    @test PH.gb(pa, 1.0u"m/s", 300.0u"K", 298.0u"K", 101.0u"kPa").gbw ≈
          PH.gb(gbAngleQ(d = 0.05u"m", ang = 30.0), 1.0u"m/s", 300.0u"K", 298.0u"K", 101.0u"kPa").gbw
    @test SimpleOptical(αPAR = 1) isa SimpleOptical{Float64}
    @test SimpleOptical(αPAR = 1).αPAR === 1.0

    # The residual of the energy balance with units is expressed in W/m^2
    res_q = energybalance(300.0u"K", simplegbQ(), C3Q(), SimpleOptical(),
        1000.0u"μmol/m^2/s", 250.0u"W/m^2", 1.0u"m/s", 0.75, 25.0u"°C",
        400.0u"μmol/mol", 101.0u"kPa", 210.0u"mmol/mol")
    res_f = energybalance(300.0, simplegb(), C3(), SimpleOptical(), 1000.0, 250.0, 1.0,
        0.75, 298.15, 400.0, 101.0e3, 210.0e3)
    @test unit(res_q) == u"W/m^2"
    @test ustrip(res_q) ≈ res_f
end
