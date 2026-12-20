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
# Two shortcuts, which do not touch the bound:
# - a set that does not fit is repaired by dropping circles. If the result still has a negative
#   reduced cost, it is returned at once. The exact loop thus only runs when column generation
#   is about to end, and so do the long proofs of impossibility;
# - the set returned is completed with every circle that still fits. It costs nothing in the
#   covering master, and gives better columns to the integer program.
#
# The argument on the bound also gives a bound on the number of bins that Vertigo does not need to compute:
# see `raise_bins_bound!`.
#
# Deciding whether circles fit in a square is NP-hard (Demaine, Fekete, Lang 2010,
# https://arxiv.org/abs/1008.1224), and both steps are exponential in the worst case.

using JuMP
using HiGHS
using Vertigo

mutable struct CircleBinPricer
    const inst::CirclePackingInstance
    const copies::Vector{Vector{Int}}                    # circles of each radius, largest first
    const selection::Model                               # step 1
    const undecided_cuts::Vector{ConstraintRef}          # of the current call
    const results::Dict{Vector{Float64},PackingResult}   # by radii, in decreasing order
    const hard_sets::Set{Vector{Float64}}                # still undecided after the long proof
    const use_repair::Bool
    const deadline::Float64                              # `time()` after which nothing is proved
    bins_bound::Float64                                  # proved lower bound on the number of bins
    is_cut::Bool                                         # did the deadline stop a call?
end

"""
    CircleBinPricer(inst; time_limit = Inf, use_repair = true)

Without `use_repair`, every call returns the best set that fits, as far as the oracle can tell.
After `time_limit` seconds, the pricer only returns sets it already packed, without a bound.
"""
function CircleBinPricer(inst; time_limit = Inf, use_repair = true)
    (; L, r) = inst
    copies = [findall(==(radius), r) for radius in sort(unique(r); rev = true)]
    T = eachindex(copies)
    selection = Model(HiGHS.Optimizer)
    set_silent(selection)
    set_attribute(selection, "threads", 1)
    set_attribute(selection, "mip_rel_gap", 0.0)
    # z[t, j] = 1 if the bin holds at least j circles of radius t. Counting copies instead of
    # naming them lets one constraint forbid a set for every choice of copies.
    @variable(selection, z[t in T, j in eachindex(copies[t])], Bin)
    @constraint(selection, [t in T, j in 2:length(copies[t])], z[t, j] <= z[t, j - 1])
    @constraint(selection,
        sum(π * r[copies[t][1]]^2 * z[t, j] for t in T, j in eachindex(copies[t])) <= L^2)
    return CircleBinPricer(
        inst, copies, selection, ConstraintRef[], Dict{Vector{Float64},PackingResult}(),
        Set{Vector{Float64}}(), use_repair, time() + time_limit, 0.0, false
    )
end

by_decreasing_radius(inst, circles) = sort(circles; by = i -> (-inst.r[i], i))

sorted_radii(inst, circles) = inst.r[by_decreasing_radius(inst, circles)]

# A quick answer. The centers of the result follow `by_decreasing_radius(inst, circles)`.
function pack!(pricer, circles)
    (; inst, results) = pricer
    radii = sorted_radii(inst, circles)
    return get!(() -> pack_circles(radii, inst.L; max_boxes = QUICK_BOXES), results, radii)
end

# Try the long proof on a set that the quick answer left undecided, once.
function prove!(pricer, circles)
    (; inst, results, hard_sets) = pricer
    radii = sorted_radii(inst, circles)
    if results[radii].verdict == undecided && radii ∉ hard_sets
        if is_proved_impossible(radii, inst.L, MAX_BOXES)
            results[radii] = PackingResult(impossible, [])
        else
            push!(hard_sets, radii)
        end
    end
    return results[radii].verdict
end

# Forbid the sets with at least counts[t] circles of each radius t, and those where some of
# these circles are replaced by larger ones: that never helps to fit. Among the circles of
# radius t, up to counts[t] of them, and all those at least as large as the largest of the
# set, at most |set| - 1 can be taken.
function forbid!(pricer, counts)
    (; copies, selection) = pricer
    z = selection[:z]
    largest = findfirst(>(0), counts)
    units = [z[t, j] for t in eachindex(copies) for j in eachindex(copies[t])
        if t <= largest || j <= counts[t]]
    return @constraint(selection, sum(units) <= sum(counts) - 1)
end

# Vertigo adds a column when its reduced cost is below -1e-6.
const IMPROVING_TOL = 1e-5

"""
    price!(pricer, costs) -> (circles, bound)

Return the circles of a bin, and a lower bound on the reduced cost of every bin. `costs` holds
the reduced cost of each circle, then the one of the bin. The reduced cost of the set returned
is negative unless no set with a negative one was found to fit.
"""
function price!(pricer, costs)
    (; copies, selection, undecided_cuts) = pricer
    # Among circles of the same radius, the cheapest ones go first.
    cheapest = [sort(circles; by = i -> costs[i]) for circles in copies]
    z = selection[:z]
    @objective(selection, Min, costs[end] +
        sum(costs[cheapest[t][j]] * z[t, j] for t in eachindex(copies), j in eachindex(copies[t])))

    bound = -Inf      # the best one among the relaxations that exclude no undecided set
    circles = nothing
    while isnothing(circles)
        counts, relaxed = select(pricer)
        if isempty(undecided_cuts)
            bound = max(bound, relaxed)
        end
        if isnothing(counts)
            pricer.is_cut = true
            circles = best_known_set(pricer, costs, cheapest)
        else
            circles = try_set!(pricer, costs, cheapest, counts)
        end
    end
    delete.(selection, undecided_cuts)
    empty!(undecided_cuts)
    raise_bins_bound!(pricer, costs, bound)
    return circles, bound
end

# The circles to return for the set `counts` chosen by the selection, or `nothing` after
# forbidding it.
function try_set!(pricer, costs, cheapest, counts)
    chosen = taken(cheapest, counts)
    if isempty(chosen)
        return chosen                           # an empty bin always fits
    elseif pack!(pricer, chosen).verdict == packed
        return complete!(pricer, chosen, cheapest)
    end
    if pricer.use_repair
        repaired = repair!(pricer, chosen, costs)
        if costs[end] + sum(costs[repaired]) < -IMPROVING_TOL
            return complete!(pricer, repaired, cheapest)
        end
    end
    verdict = prove!(pricer, chosen)
    cut = forbid!(pricer, counts)
    if verdict == undecided
        push!(pricer.undecided_cuts, cut)
    end
    return nothing
end

# Drop the circles that are worth the least per unit of area until the others fit.
function repair!(pricer, circles, costs)
    r = pricer.inst.r
    kept = sort(circles; by = i -> costs[i] / r[i]^2)
    while pack!(pricer, kept).verdict != packed
        pop!(kept)
    end
    return kept
end

# The counts of the best set that is not forbidden, or `nothing` once the time is up, and a
# lower bound on the reduced cost of those sets, `-Inf` if there is none.
function select(pricer)
    (; copies, selection, deadline) = pricer
    time_left = deadline - time()
    if time_left <= 0
        return nothing, -Inf
    end
    if isfinite(time_left)
        set_time_limit_sec(selection, time_left)
    end
    optimize!(selection)
    if termination_status(selection) == MOI.TIME_LIMIT
        return nothing, objective_bound(selection)
    end
    assert_is_solved_and_feasible(selection)
    z = selection[:z]
    counts = [count(j -> value(z[t, j]) > 0.5, eachindex(copies[t])) for t in eachindex(copies)]
    return counts, objective_bound(selection)
end

const COMPLETION_STARTS = 3    # of Ipopt: a missed completion is not an error

# Add circles to a packed set, largest first, as long as they are found to fit.
function complete!(pricer, circles, cheapest)
    (; inst, results, deadline) = pricer
    circles = copy(circles)
    for copies in cheapest
        for i in setdiff(copies, circles)
            candidate = by_decreasing_radius(inst, [circles; i])
            radii = inst.r[candidate]
            if time() >= deadline || sum(r -> π * r^2, radii) > inst.L^2
                break
            end
            if !haskey(results, radii)
                centers = find_placement(radii, inst.L; nb_starts = COMPLETION_STARTS)
                if !isnothing(centers)
                    results[radii] = PackingResult(packed, centers)
                end
            end
            if !haskey(results, radii) || results[radii].verdict != packed
                break    # another copy does not fit either
            end
            circles = candidate
        end
    end
    return circles
end

taken(cheapest, counts) = [i for (t, n) in enumerate(counts) for i in cheapest[t][1:n]]

# The set of least reduced cost among those already packed and the single circles, which
# always fit: column generation can thus end on a feasible master once the time is up.
function best_known_set(pricer, costs, cheapest)
    radii = [pricer.inst.r[first(circles)] for circles in pricer.copies]
    sets = [[circles[1]] for circles in cheapest]
    for (set, result) in pricer.results
        if result.verdict == packed
            push!(sets, taken(cheapest, [count(==(radius), set) for radius in radii]))
        end
    end
    return argmin(circles -> sum(costs[circles]), sets)
end

"""
    raise_bins_bound!(pricer, costs, bound)

Farley's bound on the number of bins (Operations Research 38(5), 1990, 922-923), from one
pricing call. The reduced cost of circle i is
-π[i], where π[i] >= 0 is its dual, and the circles of a bin are worth at most
`V = costs[end] - bound`. So π / V is feasible for the dual of the master LP, and its value
Σπ / V is a lower bound.

It needs neither the cost of the bin nor the phase of column generation, so it holds even in
a run that is stopped. It is also much stronger than the bound of Vertigo after an
`undecided`, which counts the error of pricing once per copy of the bin.
"""
function raise_bins_bound!(pricer, costs, bound)
    worth = costs[end] - bound
    if isfinite(worth) && worth > 0
        total = sum(max(0.0, -cost) for cost in costs[1:(end - 1)])
        pricer.bins_bound = max(pricer.bins_bound, total / worth)
    end
    return nothing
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
