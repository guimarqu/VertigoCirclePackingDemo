# Solve a small instance without Vertigo: try every set of circles, then cover the circles
# with a HiGHS integer program over the sets that fit.
#
#   julia --project=. tools/reference.jl INSTANCE
#
# It shares the placement oracle with the demo; tools/check_oracle.jl checks that oracle
# against published values. The number of sets is exponential: up to about ten circles.
using HiGHS
using JuMP
include("../model.jl")
include("../geometry/packing.jl")
include("read_instance.jl")

"""
    try_all_sets(inst) -> Dict{Vector{Int},Verdict}

The answer of the oracle for every non-empty set of circles. A set that contains an
impossible one is impossible.
"""
function try_all_sets(inst)
    n = length(inst.r)
    if n > 12
        throw(ArgumentError("$n circles are too many to try every set"))
    end
    by_radii = Dict{Vector{Float64},Verdict}()
    verdicts = Dict{Vector{Int},Verdict}()
    for code in sort(1:(2^n - 1); by = count_ones)
        set = [i for i in 1:n if isodd(code >> (i - 1))]
        has_impossible_part = length(set) > 1 &&
            any(verdicts[setdiff(set, i)] == impossible for i in set)
        verdicts[set] = if has_impossible_part
            impossible
        else
            radii = sort(inst.r[set]; rev = true)
            get!(() -> pack_circles(radii, inst.L).verdict, by_radii, radii)
        end
    end
    return verdicts
end

"""
    least_bins(inst, sets) -> Int

The least number of `sets` that cover every circle.
"""
function least_bins(inst, sets)
    model = Model(HiGHS.Optimizer)
    set_silent(model)
    set_attribute(model, "threads", 1)
    @variable(model, λ[eachindex(sets)], Bin)
    @constraint(model, [i in eachindex(inst.r)],
        sum(λ[s] for s in eachindex(sets) if i in sets[s]) >= 1)
    @objective(model, Min, sum(λ))
    optimize!(model)
    assert_is_solved_and_feasible(model)
    return round(Int, objective_value(model))
end

"""
    reference_bounds(inst, verdicts = try_all_sets(inst)) -> (lower, upper)

Bounds on the optimal number of bins. They differ only if the oracle left sets undecided.
"""
function reference_bounds(inst, verdicts = try_all_sets(inst))
    may_fit = [set for (set, verdict) in verdicts if verdict != impossible]
    fits = [set for (set, verdict) in verdicts if verdict == packed]
    return least_bins(inst, may_fit), least_bins(inst, fits)
end

if abspath(PROGRAM_FILE) == @__FILE__
    lower, upper = reference_bounds(read_instance(only(ARGS)))
    println("between $lower and $upper bins")
end
