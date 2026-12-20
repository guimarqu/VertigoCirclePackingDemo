# julia --project=. test/runtests.jl
using Test
include("../run.jl")

path(name) = joinpath(@__DIR__, "..", "instances", "$name.txt")

@testset "Reference values of the first version" begin
    for (name, root_lp, nb_bins) in [("example", 2.5, 3), ("equal_5_per_bin", 2.0, 2), ("mixed_20", 6.0, 6)]
        result = solve(read_instance(path(name)))
        @test result.root_lp ≈ root_lp atol = 1e-9
        @test lower_bound(result) == nb_bins
        @test length(result.bins) == nb_bins
        @test is_optimal(result)
    end
end
