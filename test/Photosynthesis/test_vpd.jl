#=
Tests of the leaf-to-air vapour pressure deficit, used by the stomatal conductance
model and transpiration.
=#

using Test
import Ecophys
import Unitful: K, Pa
PH = Ecophys.Photosynthesis

@testset "Leaf-to-air VPD" begin
    # Definition and consistency with the VPD at a single temperature
    @test PH.VPD(300.0, 295.0, 0.6) == PH.es(300.0) - 0.6 * PH.es(295.0)
    @test PH.VPD(300.0, 300.0, 0.6) ≈ PH.VPD(300.0, 0.6)
    @test PH.VPD(300.0K, 298.15K, 0.6) ≈ PH.VPD(300.0, 298.15, 0.6) * Pa
    # Transpiration uses the leaf-to-air VPD, so it is negative when the leaf is
    # colder than the dew point of the air
    Tr = PH.transpiration(gsw = 0.2, gbw = 1.0, Tleaf = 300.0, Tair = 298.0,
        P = 101e3, RH = 0.7)
    @test Tr ≈ 1 / (1 / 0.2 + 1) * PH.VPD(300.0, 298.0, 0.7) / 101e3
    @test PH.transpiration(Tleaf = 285.0, Tair = 298.0, RH = 0.9) < 0
    # By default, photosynthesis assumes Tair = Tleaf (same as before)
    for p in (PH.C3(), PH.C4())
        @test PH.photosynthesis(p, PAR = 800.0, Tleaf = 303.0, RH = 0.5) ==
              PH.photosynthesis(p, PAR = 800.0, Tleaf = 303.0, RH = 0.5, Tair = 303.0)
        # A leaf warmer than the air sees a larger VPD and closes its stomata
        warm = PH.photosynthesis(p, PAR = 800.0, Tleaf = 303.0, RH = 0.5, Tair = 298.0)
        same = PH.photosynthesis(p, PAR = 800.0, Tleaf = 303.0, RH = 0.5)
        @test warm.gs < same.gs
        # A leaf colder than the dew point of the air behaves as if VPD = 0
        # (the empirical model is not defined for negative VPD)
        cold = PH.photosynthesis(p, PAR = 800.0, Tleaf = 285.0, RH = 0.9, Tair = 298.0)
        sat = PH.photosynthesis(p, PAR = 800.0, Tleaf = 285.0, RH = 1.0)
        @test isfinite(cold.gs)
        @test cold.gs ≈ sat.gs
        @test cold.A ≈ sat.A
    end
end
