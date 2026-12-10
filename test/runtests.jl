using Ecophys
using Test
using Documenter
import Aqua

@testset "Photosynthesis" begin

    # Test examples on documentation (jldoctest blocks)
    DocMeta.setdocmeta!(Ecophys,
        :DocTestSetup,
        :(using Ecophys);
        recursive = true)
    doctest(Ecophys)

    # Aqua
    @testset "Aqua" begin
        Aqua.test_all(Ecophys, ambiguities = false, project_extras = false)
        Aqua.test_ambiguities([Ecophys])
    end

    # Unit tests
    include("Photosynthesis/test_components.jl")
    include("Photosynthesis/test_C3.jl")
    include("Photosynthesis/test_C4.jl")
    include("Photosynthesis/test_C3_properties.jl")
    include("Photosynthesis/test_C4_properties.jl")
    include("Photosynthesis/test_units_consistency.jl")
    include("Photosynthesis/test_coupling.jl")
    include("Photosynthesis/test_gb.jl")
    include("Photosynthesis/test_energybalance.jl")
    include("Photosynthesis/test_vpd.jl")
    include("Photosynthesis/test_fixed_gs.jl")
    include("Photosynthesis/test_constructors.jl")
end

@testset "Growth" begin
    include("Growth/test_GrowthComponents.jl")
    include("Growth/test_GrowthModels.jl")
end
