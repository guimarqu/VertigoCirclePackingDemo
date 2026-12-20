# Solve one instance: puts together the model, the pricer and the checker.
#
#   julia --project=. run.jl INSTANCE [--svg FILE] [--log]
using HiGHS
using JuMP
using Vertigo
# Internal functions of Vertigo, which has no public way to read the columns of an integer
# solution of identical subproblems yet (Vertigo.jl#155).
using Vertigo.Branching: bp_pool
using Vertigo.Reformulation: mapped_original_var

include("model.jl")
include("geometry/packing.jl")
include("pricers/circle_bin.jl")
include("tools/read_instance.jl")
include("tools/check_solution.jl")
include("tools/svg.jl")

"""
What a run found and proved. `bins` is a checked solution, or `nothing`.
"""
struct CirclePackingResult
    bins::Union{Nothing,Vector{Vector{PlacedCircle}}}
    dual_bound::Float64
    root_lp::Float64                      # LP value over the columns found
    nb_sets::Dict{Verdict,Int}            # sets of circles given to the oracle
    time::Float64                         # seconds of the whole run
    nodes::Int
end

# A number of bins is an integer: the dual bound can be rounded up. The tolerance covers the
# one of HiGHS.
const BOUND_TOL = 1e-4
lower_bound(result) = ceil(Int, result.dual_bound - BOUND_TOL)
is_optimal(result) = !isnothing(result.bins) && length(result.bins) == lower_bound(result)

"""
    solve(inst; log = false) -> CirclePackingResult

Solve the root by column generation, then an integer program over its columns (Vertigo's
restricted master heuristic).
"""
function solve(inst; log = false)
    start = time()
    model = build_model(inst)
    set_optimizer(model, HiGHS.Optimizer)
    set_silent(model)
    decomposition = decompose(model)

    k = only(only(axes(model[:y])))
    x = [model[:x][k, i] for i in eachindex(inst.r)]
    pricer = CircleBinPricer(inst)
    set_pricer!(query -> price_bin(pricer, query), decomposition, [x; model[:y][k]])

    # Stop at the root: Vertigo could only branch on the number of bins, which the rounding
    # of the bound already does, and a child node can be closed wrongly when the oracle leaves
    # sets undecided (Vertigo.jl#176).
    config = BranchCutPriceConfig(node_limit = 1, cg_log_level = log ? 1 : 0)
    workspace = BranchCutPriceWorkspace(decomposition, config)
    output = run_branch_and_price(workspace)

    bins = nothing
    if !isnothing(output.incumbent)
        bins = incumbent_bins(decomposition, workspace, output, pricer, x)
        check_solution(inst, bins)
    end
    verdicts = [result.verdict for result in values(pricer.results)]
    nb_sets = Dict(verdict => count(==(verdict), verdicts) for verdict in instances(Verdict))
    return CirclePackingResult(
        bins, output.best_dual_bound, output.root_lp_value, nb_sets, time() - start,
        output.nodes_explored
    )
end

"""
    incumbent_bins(decomposition, workspace, output, pricer, x) -> Vector{Vector{PlacedCircle}}

The circles of each bin of the best solution, with their positions; `x[i]` is the variable of
circle `i`. The master covers each circle at least once: a circle in several bins is kept in
the first one.
"""
function incumbent_bins(decomposition, workspace, output, pricer, x)
    pool = columns(bp_pool(workspace.ws))
    circle_of = Dict(variable => i for (i, variable) in enumerate(x))
    is_placed = falses(length(x))
    bins = Vector{PlacedCircle}[]
    for (column_variable, _) in output.incumbent.non_zero_integral
        column = pool[column_variable]
        originals = [mapped_original_var(decomposition, column_sp_id(column), variable)
            for (variable, _) in column_nonzero_entries(column)]
        circles = [circle_of[variable] for variable in originals if haskey(circle_of, variable)]
        centers = pack!(pricer, circles).centers
        bin = PlacedCircle[]
        for (i, center) in zip(by_decreasing_radius(pricer.inst, circles), centers)
            if !is_placed[i]
                is_placed[i] = true
                push!(bin, PlacedCircle(i, center...))
            end
        end
        if !isempty(bin)
            push!(bins, bin)
        end
    end
    return bins
end

# ── Command line ─────────────────────────────────────────────────────────────

const USAGE = """
usage: julia --project=. run.jl INSTANCE [options]

  INSTANCE         the side of the bins, then one radius per line
  --svg FILE       draw the solution
  --log            print the column generation log
"""

function parse_args(args)
    options = Dict{String,Any}("log" => false)
    k = 1
    while k <= length(args)
        arg = args[k]
        if arg == "--svg" && k < length(args)
            options["svg"] = args[k + 1]
            k += 1
        elseif arg == "--log"
            options["log"] = true
        elseif startswith(arg, "-") || haskey(options, "path")
            return nothing
        else
            options["path"] = arg
        end
        k += 1
    end
    return haskey(options, "path") ? options : nothing
end

function report(inst, result)
    (; bins, nb_sets) = result
    println("root LP      ", round(result.root_lp; digits = 6))
    println("dual bound   ", round(result.dual_bound; digits = 6),
        "  =>  at least ", lower_bound(result), " bins")
    println("solution     ", isnothing(bins) ? "none" : "$(length(bins)) bins")
    println("optimal      ", is_optimal(result) ? "yes" : "not proved")
    println("sets tried   ", join(("$(nb_sets[v]) $v" for v in instances(Verdict)), ", "))
    println("time         ", round(result.time; digits = 1), " s")
    for (k, bin) in enumerate(something(bins, []))
        println("bin $k: ", join(("$(c.id) (r=$(inst.r[c.id]))" for c in bin), ", "))
    end
end

function main(args)
    options = parse_args(args)
    if isnothing(options)
        print(USAGE)
        return 1
    end
    inst = read_instance(options["path"])
    println(inst.name, ": ", length(inst.r), " circles, bins of side ", inst.L)
    result = solve(inst; log = options["log"])
    if haskey(options, "svg") && !isnothing(result.bins)
        write_svg(options["svg"], inst, result.bins)
    end
    report(inst, result)
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
