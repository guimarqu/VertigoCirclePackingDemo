# julia --project=. test/runtests.jl
using Random
using Test
include("../run.jl")
include("../tools/reference.jl")
include("../tools/read_bks.jl")
include("../tools/check_oracle.jl")

path(name) = joinpath(@__DIR__, "..", "instances", "$name.txt")

# Four to eight circles of two to eight radii, small enough for the reference.
function random_instance(rng)
    sizes = rand(rng, [0.13, 0.17, 0.21, 0.24, 0.26, 0.3, 0.35], rand(rng, 4:8))
    return CirclePackingInstance("random", 1.0, sizes)
end

# An oracle that gives up on `radii`, as if its limits were lower.
function give_up!(pricer, radii)
    pricer.results[radii] = PackingResult(undecided, [])
    push!(pricer.hard_sets, radii)
end

@testset "README example and values of the first version" begin
    for (name, root_lp, nb_bins) in [("example", 2.5, 3), ("equal_5_per_bin", 2.0, 2), ("mixed_20", 6.0, 6)]
        inst = read_instance(path(name))
        result = solve(inst)
        @test result.root_lp ≈ root_lp atol = 1e-9
        @test lower_bound(result) == nb_bins
        @test check_solution(inst, result.bins) == nb_bins
        @test is_optimal(result)
    end
end

@testset "Oracle against published radii" begin
    @test redirect_stdout(() -> check_oracle(9), devnull)
end

@testset "No false proof of impossibility for tight sets, at any scale" begin
    # Largest radius of n equal circles in a square of side 1, in closed form.
    tight = [2 => 1 / (2 + sqrt(big(2))), 4 => big(1) / 4, 5 => 1 / (2 + 2sqrt(big(2)))]
    rng = Xoshiro(1)
    for (n, radius) in tight, exponent in -6:3:12, _ in 1:20
        side = 10.0^exponent * (1 + rand(rng))
        @test !is_proved_impossible(fill(Float64(radius * side, RoundDown), n), side, 2000)
    end
end

@testset "Pricer against a MIP over every set that fits" begin
    rng = Xoshiro(2)
    for _ in 1:6
        inst = random_instance(rng)
        verdicts = try_all_sets(inst)
        fits = [set for (set, verdict) in verdicts if verdict == packed]
        pricer = CircleBinPricer(inst; use_repair = false)
        fast_pricer = CircleBinPricer(inst)
        for _ in 1:5
            costs = [-rand(rng, length(inst.r)); 1.0]
            circles, bound = price!(pricer, costs)

            mip = Model(HiGHS.Optimizer)
            set_silent(mip)
            @variable(mip, λ[eachindex(fits)], Bin)
            @constraint(mip, sum(λ) <= 1)
            @objective(mip, Min, 1 + sum(sum(costs[fits[s]]) * λ[s] for s in eachindex(fits)))
            optimize!(mip)
            best = objective_value(mip)

            @test pack!(pricer, circles).verdict == packed
            @test bound <= best + 1e-6
            circles_of_fast, bound_of_fast = price!(fast_pricer, costs)
            @test pack!(fast_pricer, circles_of_fast).verdict == packed
            @test bound_of_fast <= best + 1e-6
            if undecided ∉ values(verdicts)
                # The fast pricer stops early, but never misses that a column improves.
                reduced_cost = 1 + sum(costs[circles_of_fast])
                @test reduced_cost < -IMPROVING_TOL || isapprox(reduced_cost, best; atol = 2e-5)
                @test 1 + sum(costs[circles]) ≈ best atol = 1e-6
                @test bound ≈ best atol = 1e-6
            end
        end
    end
end

@testset "Optimum against the reference" begin
    rng = Xoshiro(3)
    for _ in 1:6
        inst = random_instance(rng)
        lower, upper = reference_bounds(inst)
        result = solve(inst)
        @test lower_bound(result) <= upper
        @test length(result.bins) >= lower
        if is_optimal(result)
            @test lower <= length(result.bins) <= upper
        end
    end
end

@testset "The bound survives undecided sets and the time limit" begin
    # Three circles that fit together: the optimum is one bin.
    inst = CirclePackingInstance("three", 1.0, fill(0.2, 3))
    pricer = CircleBinPricer(inst; use_repair = false)
    give_up!(pricer, inst.r)
    circles, bound = price!(pricer, [-0.5, -0.5, -0.5, 1.0])
    @test length(circles) == 2
    @test bound ≈ -0.5 atol = 1e-6             # of the set that could not be decided
    @test pricer.bins_bound ≈ 1 atol = 1e-6    # not 1.5, the LP over the sets that were packed

    pricer = CircleBinPricer(inst; time_limit = 0.0)
    circles, bound = price!(pricer, [-0.5, -0.2, -0.1, 1.0])
    @test (circles, bound, pricer.bins_bound) == ([1], -Inf, 0.0)

    inst = read_instance(path("mixed_20"))     # optimum: 6
    @test isnothing(solve(inst; time_limit = 0.0).root_lp)
    for time_limit in (0.0, 0.1, 0.5)
        result = solve(inst; time_limit)
        @test lower_bound(result) <= 6
        @test length(result.bins) >= 6
    end
end

@testset "Checker refuses wrong solutions" begin
    inst = CirclePackingInstance("two", 1.0, [0.25, 0.25])
    a, b = PlacedCircle(1, 0.25, 0.25), PlacedCircle(2, 0.75, 0.75)
    @test check_solution(inst, [[a, b]]) == 1
    @test_throws ErrorException check_solution(inst, [[a]])
    @test_throws ErrorException check_solution(inst, [[a, PlacedCircle(2, 0.6, 0.25)]])
    @test_throws ErrorException check_solution(inst, [[a, PlacedCircle(2, 0.8, 0.75)]])
end

@testset "Literature instances" begin
    bks = read_bks("cbpp_fixed")
    @test length(bks) == 13
    for (name, best) in bks
        inst = read_instance(path("cbpp_fixed/$name"))
        n0 = parse(Int, last(split(name, '_')))
        @test sort(inst.r) == repeat(1.0:n0; inner = 5)
        # The published number of bins is at least the area bound.
        area_bound = ceil(Int, sum(π * r^2 for r in inst.r) / inst.L^2)
        @test best.value >= area_bound
        @test best.is_optimal == (best.value == area_bound)
    end
end
