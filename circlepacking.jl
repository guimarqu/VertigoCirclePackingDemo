using JuMP
using HiGHS
using Vertigo
import MathOptInterface as MOI

include("packing.jl")
include("svg.jl")

# ── Instance ──────────────────────────────────────────────────────────────────

struct CirclePackingInstance
    name::String
    side::Float64             # side of the square bins
    radii::Vector{Float64}
end

"""
    parse_instance(path) -> CirclePackingInstance

Read the side of the bins, then one radius per line. `#` starts a comment.
"""
function parse_instance(path)
    lines = strip.(first.(split.(readlines(path), '#')))
    values = parse.(Float64, filter(!isempty, lines))
    side, radii = values[1], values[2:end]
    if any(r -> r <= 0 || 2r > side, radii)
        throw(ArgumentError("$path: a radius must be positive and at most half the side"))
    end
    return CirclePackingInstance(first(splitext(basename(path))), side, radii)
end

# ── Pricing ───────────────────────────────────────────────────────────────────

"""
    CirclePricer

Prices a bin in place of the MOI model of the subproblem. It chooses the
circles with a MIP, `selection`, and places them with `pack_circles`.

The positions stay here. Vertigo only sees which circles are in the bin, so
every variable it knows is binary.
"""
struct CirclePricer
    inst::CirclePackingInstance
    circle_vars::Vector{MOI.VariableIndex}   # circle_vars[i]: is circle i in the bin?
    selection::Model
    undecided_cuts::Vector{ConstraintRef}
    results::Dict{Vector{Float64},PackingResult}   # by radii, in decreasing order
end

function CirclePricer(inst, circle_vars)
    circles = eachindex(inst.radii)
    selection = Model(HiGHS.Optimizer)
    set_silent(selection)
    set_attribute(selection, "mip_rel_gap", 0.0)
    @variable(selection, z[circles], Bin)
    @constraint(selection, sum(π * inst.radii[i]^2 * z[i] for i in circles) <= inst.side^2)
    return CirclePricer(
        inst, circle_vars, selection, ConstraintRef[],
        Dict{Vector{Float64},PackingResult}()
    )
end

by_decreasing_radius(inst, circles) = sort(circles; by=i -> (-inst.radii[i], i))

# The centers of the result follow `by_decreasing_radius(inst, circles)`.
function pack!(p::CirclePricer, circles)
    radii = p.inst.radii[by_decreasing_radius(p.inst, circles)]
    return get!(() -> pack_circles(radii, p.inst.side), p.results, radii)
end

# At most |circles| - 1 circles among `circles` and all those at least as large
# as the largest of them.
function forbid!(p::CirclePricer, circles)
    largest = maximum(p.inst.radii[circles])
    extended = [i for i in eachindex(p.inst.radii) if i in circles || p.inst.radii[i] >= largest]
    z = p.selection[:z]
    return @constraint(p.selection, sum(z[i] for i in extended) <= length(circles) - 1)
end

"""
    price!(pricer, costs) -> (circles, bound)

Return the circles of the best bin found and a lower bound on the value of
every bin. `costs` holds the reduced cost of each circle, then the one of the
bin.

A set proved impossible is forbidden for good. An undecided set is forbidden
only while looking for a column: the bound is read before, so it stays valid
if that set does fit.
"""
function price!(p::CirclePricer, costs)
    z = p.selection[:z]
    @objective(p.selection, Min, costs[end] + sum(costs[i] * z[i] for i in eachindex(z)))
    bound = nothing
    while true
        optimize!(p.selection)
        assert_is_solved_and_feasible(p.selection)
        relaxed = objective_bound(p.selection)
        circles = findall(i -> value(z[i]) > 0.5, eachindex(z))
        # A bin without any circle always fits.
        verdict = isempty(circles) ? packed : pack!(p, circles).verdict
        if verdict == impossible
            forbid!(p, circles)
        elseif verdict == undecided
            bound = something(bound, relaxed)
            push!(p.undecided_cuts, forbid!(p, circles))
        else
            delete.(p.selection, p.undecided_cuts)
            empty!(p.undecided_cuts)
            return circles, something(bound, relaxed)
        end
    end
end

"""
    price_bin(pricer, query) -> OracleAnswer

Price one bin. The variables are the circles, then `y`.
"""
function price_bin(p::CirclePricer, query::OracleQuery)
    circles, bound = price!(p, query.costs)
    solutions = Vector{Float64}[]
    if !isempty(circles)
        push!(solutions, [[Float64(i in circles) for i in eachindex(p.inst.radii)]; 1.0])
    end
    return OracleAnswer(solutions, bound)
end

# ── Model ─────────────────────────────────────────────────────────────────────

"""
    build_model(inst) -> (decomp, pricer)

The compact model of one representative bin, decomposed by the DML. The model
only holds the area of the bin: the pricer handles the geometry.
"""
function build_model(inst::CirclePackingInstance)
    circles = eachindex(inst.radii)
    K = identical(:bins, length(circles))

    model = Model(HiGHS.Optimizer)
    set_silent(model)
    @variable(model, x[k in K, i in circles], Bin)
    @variable(model, y[k in K], Bin)
    @constraint(model, area[k in K],
        sum(π * inst.radii[i]^2 * x[k, i] for i in circles) <= inst.side^2 * y[k])
    @constraint(model, cover[i in circles], sum(x[k, i] for k in K) >= 1)
    @objective(model, Min, sum(y[k] for k in K))

    decomp, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        y[k] => setup(k)
        area[k] => subproblem(k)
        cover[_] => master()
    end

    sp_var(v) = Vertigo.Reformulation.mapped_subproblem_var(decomp, v)[2]
    pricer = CirclePricer(inst, [sp_var(x[K, i]) for i in circles])
    set_pricer!(query -> price_bin(pricer, query), decomp, [[x[K, i] for i in circles]; y[K]])
    return decomp, pricer
end

# ── Solution ──────────────────────────────────────────────────────────────────

struct PlacedCircle
    id::Int
    radius::Float64
    x::Float64
    y::Float64
end

"""
    extract_bins(incumbent, pool, pricer) -> Vector{Vector{PlacedCircle}}

The circles of each bin, with their positions. The master covers a circle at
least once: a circle present in several bins is kept in the first one only.
"""
function extract_bins(incumbent, pool, pricer)
    records = Dict(columns(pool))
    circle_of = Dict(v => i for (i, v) in enumerate(pricer.circle_vars))
    placed = Set{Int}()
    bins = Vector{PlacedCircle}[]
    for (column, _) in incumbent.non_zero_integral
        entries = column_nonzero_entries(records[column])
        circles = [circle_of[v] for (v, _) in entries if haskey(circle_of, v)]
        centers = pack!(pricer, circles).centers
        bin = PlacedCircle[]
        for (i, (x, y)) in zip(by_decreasing_radius(pricer.inst, circles), centers)
            if !(i in placed)
                push!(placed, i)
                push!(bin, PlacedCircle(i, pricer.inst.radii[i], x, y))
            end
        end
        push!(bins, bin)
    end
    return bins
end

"""
    check_solution(inst, bins)

Throw unless every circle is in exactly one bin, inside the square, and
without overlap, up to 1e-6 of the side.
"""
function check_solution(inst, bins)
    tol = 1e-6 * inst.side
    if sort([c.id for bin in bins for c in bin]) != collect(eachindex(inst.radii))
        error("a circle is missing or placed twice")
    end
    for bin in bins, (k, c) in enumerate(bin)
        if min(c.x, c.y) < c.radius - tol || max(c.x, c.y) > inst.side - c.radius + tol
            error("circle $(c.id) is outside its bin")
        end
        for d in bin[(k+1):end]
            if hypot(c.x - d.x, c.y - d.y) < c.radius + d.radius - tol
                error("circles $(c.id) and $(d.id) overlap")
            end
        end
    end
    return nothing
end

# ── Command line ──────────────────────────────────────────────────────────────

const USAGE = """
usage: julia --project=. circlepacking.jl INSTANCE [--svg FILE] [--log]

  INSTANCE     the side of the bins, then one radius per line
  --svg FILE   draw the solution
  --log        print the column generation log
"""

function parse_args(args)
    path, svg, log = nothing, nothing, false
    k = 1
    while k <= length(args)
        if args[k] == "--svg" && k < length(args)
            svg = args[k+1]
            k += 1
        elseif args[k] == "--log"
            log = true
        elseif startswith(args[k], "-") || path !== nothing
            return nothing
        else
            path = args[k]
        end
        k += 1
    end
    return path === nothing ? nothing : (; path, svg, log)
end

function report(out, bins, pricer, elapsed)
    # A number of bins is an integer: the dual bound can be rounded up.
    lower = ceil(Int, out.best_dual_bound - 1e-6)
    verdicts = [r.verdict for r in values(pricer.results)]
    println("root LP      ", out.root_lp_value)
    println("dual bound   ", out.best_dual_bound, "  =>  at least ", lower, " bins")
    println("solution     ", bins === nothing ? "none" : "$(length(bins)) bins")
    println("optimal      ", bins !== nothing && length(bins) == lower ? "yes" : "not proved")
    println("sets tried   ", count(==(packed), verdicts), " packed, ",
        count(==(impossible), verdicts), " impossible, ", count(==(undecided), verdicts), " undecided")
    println("time         ", round(elapsed; digits=1), " s")
    for (k, bin) in enumerate(something(bins, []))
        println("bin $k: ", join(("$(c.id) (r=$(c.radius))" for c in bin), ", "))
    end
end

function (@main)(args)
    opts = parse_args(args)
    if opts === nothing
        print(USAGE)
        return 1
    end
    inst = parse_instance(opts.path)
    println(inst.name, ": ", length(inst.radii), " circles, bins of side ", inst.side)

    decomp, pricer = build_model(inst)
    # Only the root: with identical bins, Vertigo has nothing to branch on.
    config = BranchCutPriceConfig(node_limit=1, cg_log_level=opts.log ? 1 : 0)
    workspace = BranchCutPriceWorkspace(decomp, config)
    elapsed = @elapsed out = run_branch_and_price(workspace)

    bins = nothing
    if out.incumbent !== nothing
        bins = extract_bins(out.incumbent, Vertigo.BranchCutPrice.bp_pool(workspace.ws), pricer)
        check_solution(inst, bins)
        if opts.svg !== nothing
            write_svg(opts.svg, inst.side, bins)
        end
    end
    report(out, bins, pricer, elapsed)
    return 0
end
