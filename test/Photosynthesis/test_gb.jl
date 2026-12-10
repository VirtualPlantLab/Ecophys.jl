
let
    using Test
    import Ecophys
    import Unitful
    import Unitful: m, s, K, Pa, mol, dimension
    PH = Ecophys.Photosynthesis

    # Conditions for testing
    ws_f = 1.0
    Tl_f = 300.0
    Ta_f = 298.0
    P_f = 101325.0

    ws_q = 1.0m / s
    Tl_q = 300.0K
    Ta_q = 298.0K
    P_q = 101325.0Pa

    # Forced convection: laminar flow at low Re and turbulent flow at high Re (#19)
    k, Reo = PH.transition()
    @test PH.Nulog(1e2, k, Reo) < 1e-6
    @test PH.Nulog(1e6, k, Reo) > 1 - 1e-6
    for Re in (10.0, 1e2, 1e3, 5e3)
        @test PH.Nuforc(Re) ≈ PH.Nulam(Re) rtol = 1e-6
    end
    for Re in (5e4, 1e5, 1e6)
        @test PH.Nuforc(Re) ≈ PH.Nuturb(Re) rtol = 1e-6
    end
    # Smooth transition between both regimes
    @test PH.Nuforc(Reo) ≈ (PH.Nulam(Reo) + PH.Nuturb(Reo)) / 2
    @test all(diff(PH.Nuforc.(range(1e2, 1e6, length = 1000))) .> 0)

    # Classic boundary layer conductance - no units
    gb_f = PH.simplegb()
    @test gb_f.d == 0.01
    gbh_f, gbw_f, gbc_f = PH.gb(gb_f, ws_f, Tl_f, Ta_f, P_f)
    @test gbh_f ≈ 1.2019709907402578
    @test gbw_f ≈ 1.2924419255271589
    @test gbc_f ≈ 0.9433882668081451
    # CO2 diffuses more slowly than water vapour (#19)
    @test gbw_f ≈ gbh_f / 0.93
    @test gbc_f ≈ gbw_f / 1.37
    @test gbc_f < gbw_f
    # The conductances are returned as a NamedTuple (#7), in the same order as before
    out_f = PH.gb(gb_f, ws_f, Tl_f, Ta_f, P_f)
    @test out_f isa NamedTuple{(:gbh, :gbw, :gbc)}
    @test out_f.gbh == gbh_f && out_f.gbw == gbw_f && out_f.gbc == gbc_f
    @test Tuple(out_f) == (gbh_f, gbw_f, gbc_f)

    # Conductance increases with wind speed and leaf-air temperature difference
    @test PH.gb(gb_f, 2ws_f, Tl_f, Ta_f, P_f)[1] > gbh_f
    @test PH.gb(gb_f, 0.1ws_f, Tl_f + 5, Ta_f, P_f)[1] >
          PH.gb(gb_f, 0.1ws_f, Tl_f, Ta_f, P_f)[1]

    # Classic boundary layer conductance - units
    gb_q = PH.simplegbQ()
    @test gb_q.d == 0.01m
    @test PH.enhancegb(gb_f) == (1.0, 1.0)
    @test PH.enhancegb(gb_q) == (1.0, 1.0)
    gbh_q, gbw_q, gbc_q = PH.gb(gb_q, ws_q, Tl_q, Ta_q, P_q)
    @test gbh_q ≈ gbh_f * mol / m^2 / s
    @test gbw_q ≈ gbw_f * mol / m^2 / s
    @test gbc_q ≈ gbc_f * mol / m^2 / s
    @test PH.gb(gb_q, ws_q, Tl_q, Ta_q, P_q) isa NamedTuple{(:gbh, :gbw, :gbc)}

    # Novel boundary layer conductance model - no units (horizontal leaf with
    # aspect ratio of 1 is the same as the classic model)
    gba_f = PH.gbAngle()
    @test gba_f.d == 0.01
    @test PH.enhancegb(gba_f) == (1.0, 1.0)
    gbah_f, gbaw_f, gbac_f = PH.gb(gba_f, ws_f, Tl_f, Ta_f, P_f)
    @test gbah_f ≈ gbh_f
    @test gbaw_f ≈ gbw_f
    @test gbac_f ≈ gbc_f

    # Novel boundary layer conductance model - units
    gba_q = PH.gbAngleQ()
    @test gba_q.d == 0.01m
    @test PH.enhancegb(gba_q) == (1.0, 1.0)
    gbh_q, gbw_q, gbc_q = PH.gb(gba_q, ws_q, Tl_q, Ta_q, P_q)
    @test gbh_q ≈ gbh_f * mol / m^2 / s
    @test gbw_q ≈ gbw_f * mol / m^2 / s
    @test gbc_q ≈ gbc_f * mol / m^2 / s

    # Inclined leaf
    gba_q = PH.gbAngleQ(ang = 45.0)
    @test gba_q.ang == 45.0
    @test all(PH.enhancegb(gba_q) .≈ (1.2984999107526014, 1.0432376629376556))
    gbh_q, gbw_q, gbc_q = PH.gb(gba_q, ws_q, Tl_q, Ta_q, P_q)
    @test abs(gbh_q - 1.4072mol / m^2 / s) < 1e-4mol / m^2 / s
    @test abs(gbw_q - 1.5131mol / m^2 / s) < 1e-4mol / m^2 / s
    @test abs(gbc_q - 1.1045mol / m^2 / s) < 1e-4mol / m^2 / s
    gbh_f45, gbw_f45, gbc_f45 = PH.gb(PH.gbAngle(ang = 45.0), ws_f, Tl_f, Ta_f, P_f)
    @test gbh_q ≈ gbh_f45 * mol / m^2 / s
    @test gbc_q ≈ gbc_f45 * mol / m^2 / s
end
