using Test, Ecophys
GR = Ecophys.Growth

let

    # Coefficients of Penning de Vries & van Laar (1982) for each carbon pool:
    # [carbohydrates, proteins, lipids, lignin, organic acids, minerals]
    CF = [0.4504, 0.5321, 0.7733, 0.6899, 0.3746, 0.0]
    ASRQ = [1.242, 2.7, 3.106, 2.174, 0.929, 0.05]
    CO2PFF = [0.170, 2.009, 1.720, 0.659, -0.011, 0.073]

    @testset "Accuracy of compute_ASRQ" begin
        # Default composition of an organ
        f = [0.53, 0.25, 0.05, 0.05, 0.06, 0.06]
        out = GR.compute_ASRQ(f)
        @test out.ASRQ ≈ 1.656
        @test out.CO2PFF ≈ 0.71502
        @test out.CF ≈ 0.467373
        @test out == GR.compute_ASRQ(Organ().f)
        # Positional destructuring follows the order (ASRQ, CO2PFF, CF)
        a, c, cf = out
        @test (a, c, cf) == (out.ASRQ, out.CO2PFF, out.CF)
    end

    @testset "compute_ASRQ for pure carbon pools" begin
        # Tissue made of a single carbon pool returns the coefficients of that pool
        for i in 1:6
            f = zeros(6)
            f[i] = 1.0
            out = GR.compute_ASRQ(f)
            @test out.ASRQ ≈ ASRQ[i]
            @test out.CO2PFF ≈ CO2PFF[i]
            @test out.CF ≈ CF[i]
        end
        # No dry matter, no costs
        @test GR.compute_ASRQ(zeros(6)) == (ASRQ = 0.0, CO2PFF = 0.0, CF = 0.0)
    end

    @testset "compute_ASRQ is linear in the composition" begin
        f1 = [0.7, 0.1, 0.02, 0.1, 0.05, 0.03]
        f2 = [0.4, 0.35, 0.1, 0.05, 0.05, 0.05]
        o1 = GR.compute_ASRQ(f1)
        o2 = GR.compute_ASRQ(f2)
        o12 = GR.compute_ASRQ(0.3 .* f1 .+ 0.7 .* f2)
        @test o12.ASRQ ≈ 0.3o1.ASRQ + 0.7o2.ASRQ
        @test o12.CO2PFF ≈ 0.3o1.CO2PFF + 0.7o2.CO2PFF
        @test o12.CF ≈ 0.3o1.CF + 0.7o2.CF
        # Tissues rich in proteins and lipids are more expensive than those rich
        # in carbohydrates
        @test o2.ASRQ > o1.ASRQ
        @test o2.CO2PFF > o1.CO2PFF
    end
end
