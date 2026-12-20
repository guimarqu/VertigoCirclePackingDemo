# Pricing of one bin: the set of circles of least reduced cost that fits in the square.
#
# It replaces the MIP of the subproblem, which only knows the area. Two steps, repeated until
# a set fits:
#   1. a HiGHS MIP selects the circles of best reduced cost, within the area;
#   2. `pack_circles` (geometry/packing.jl) tries to place them, with three possible answers.
#
#   Answer      | Meaning                                  | What the pricer does
#   packed      | positions were found                     | returns the set as a column
#   impossible  | proved that no placement exists          | forbids the set for good
#   undecided   | neither, within the limits of the oracle | forbids it for this call only
#
# Why the bound stays valid: it is the bound of the MIP of step 1, read before the first
# undecided set is forbidden. At that point the MIP only excludes sets proved impossible, so
# it is a relaxation of the true pricing problem, whatever the oracle failed to find.
#
# Deciding whether circles fit in a square is NP-hard (Demaine, Fekete, Lang 2010), and both
# steps are exponential in the worst case.

using JuMP
using HiGHS
using Vertigo

struct CircleBinPricer
    inst::CirclePackingInstance
    selection::Model                               # step 1
    undecided_cuts::Vector{ConstraintRef}          # of the current call
    results::Dict{Vector{Float64},PackingResult}   # by radii, in decreasing order
end

function CircleBinPricer(inst)
    (; L, r) = inst
    selection = Model(HiGHS.Optimizer)
    set_silent(selection)
    set_attribute(selection, "mip_rel_gap", 0.0)
    @variable(selection, z[eachindex(r)], Bin)
    @constraint(selection, sum(π * r[i]^2 * z[i] for i in eachindex(r)) <= L^2)
    return CircleBinPricer(
        inst, selection, ConstraintRef[], Dict{Vector{Float64},PackingResult}()
    )
end

by_decreasing_radius(inst, circles) = sort(circles; by = i -> (-inst.r[i], i))

# The centers of the result follow `by_decreasing_radius(inst, circles)`.
function pack!(pricer, circles)
    (; inst, results) = pricer
    radii = inst.r[by_decreasing_radius(inst, circles)]
    return get!(() -> pack_circles(radii, inst.L), results, radii)
end

# At most |circles| - 1 circles among `circles` and all those at least as large as the
# largest of them: replacing a circle by a larger one never helps to fit.
function forbid!(pricer, circles)
    r = pricer.inst.r
    largest = maximum(r[circles])
    extended = [i for i in eachindex(r) if i in circles || r[i] >= largest]
    z = pricer.selection[:z]
    return @constraint(pricer.selection, sum(z[i] for i in extended) <= length(circles) - 1)
end

"""
    price!(pricer, costs) -> (circles, bound)

Return the circles of the best bin found, and a lower bound on the reduced cost of every bin.
`costs` holds the reduced cost of each circle, then the one of the bin.
"""
function price!(pricer, costs)
    (; selection, undecided_cuts) = pricer
    z = selection[:z]
    @objective(selection, Min, costs[end] + sum(costs[i] * z[i] for i in eachindex(z)))
    bound = nothing
    while true
        optimize!(selection)
        assert_is_solved_and_feasible(selection)
        relaxed = objective_bound(selection)
        circles = findall(i -> value(z[i]) > 0.5, eachindex(z))
        # A bin without any circle always fits.
        verdict = isempty(circles) ? packed : pack!(pricer, circles).verdict
        if verdict == impossible
            forbid!(pricer, circles)
        elseif verdict == undecided
            bound = something(bound, relaxed)
            push!(undecided_cuts, forbid!(pricer, circles))
        else
            delete.(selection, undecided_cuts)
            empty!(undecided_cuts)
            return circles, something(bound, relaxed)
        end
    end
end

"""
    price_bin(pricer, query) -> OracleAnswer

The pricing function for `set_pricer!`. The variables are the circles, then `y`.
"""
function price_bin(pricer, query)
    circles, bound = price!(pricer, query.costs)
    solutions = Vector{Float64}[]
    if !isempty(circles)
        push!(solutions, [[Float64(i in circles) for i in eachindex(pricer.inst.r)]; 1.0])
    end
    return OracleAnswer(solutions, bound)
end
