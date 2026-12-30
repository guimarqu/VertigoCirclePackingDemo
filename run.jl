# Solve one instance: puts together the model, the pricer and the checker.
#
#   julia --project=. run.jl INSTANCE [--time-limit S] [--svg FILE] [--log]
using HiGHS
using JuMP
using Vertigo
# Public names that recent versions of Vertigo no longer export.
using Vertigo: BranchCutPriceWorkspace, run_branch_and_price
# Internal functions of Vertigo, which has no public way to read the columns of an integer
# solution of identical subproblems yet (Vertigo.jl#155).
using Vertigo.Branching: bp_pool
using Vertigo.Reformulation: mapped_original_var

include("model.jl")
include("decomposition.jl")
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
    root_lp::Union{Nothing,Float64}       # LP value over the sets found, `nothing` if cut
    nb_sets::Dict{Verdict,Int}            # sets of circles given to the oracle
    root_time::Float64                    # seconds until the last pricing call
    time::Float64                         # seconds of the whole run
    nodes::Int
end

# A number of bins is an integer: the dual bound can be rounded up. The tolerance covers the
# one of HiGHS.
const BOUND_TOL = 1e-4
lower_bound(result) = ceil(Int, result.dual_bound - BOUND_TOL)
is_optimal(result) = !isnothing(result.bins) && length(result.bins) == lower_bound(result)

# Share of the time limit left to column generation; the rest goes to the integer program.
const COLGEN_SHARE = 0.8

"""
    solve(inst; time_limit = Inf, log = false) -> CirclePackingResult

Solve the root by column generation, then an integer program over its columns (Vertigo's
restricted master heuristic). A placement in progress is not interrupted, so a run can end
after `time_limit` seconds.
"""
function solve(inst; time_limit = Inf, log = false)
    start = time()
    model = build_area_model(inst; K = identical_bins(inst))
    set_optimizer(model, HiGHS.Optimizer)
    set_silent(model)
    set_attribute(model, "threads", 1)
    decomposition = decompose(model)

    k = only(only(axes(model[:y])))
    x = [model[:x][k, i] for i in eachindex(inst.r)]
    pricer = CircleBinPricer(inst; time_limit = COLGEN_SHARE * time_limit)
    last_pricing = Ref(start)
    set_pricer!(decomposition, [x; model[:y][k]]) do query
        answer = price_bin(pricer, query)
        last_pricing[] = time()
        return answer
    end

    # Guard against false proofs. Vertigo closes a node whose columns are integral, or that has
    # no column, even if the pricing bound is weaker: its status and its bound are wrong when
    # the oracle leaves sets undecided (ISSUES_DRAFT.md, Vertigo.jl#176). A time limit inside
    # column generation has the same effect. So:
    # - the dual bound is the one of the pricer, never the one of Vertigo;
    # - the pricer holds the deadline, and column generation ends normally after it;
    # - the search stops at the root. Vertigo could only branch on the number of bins, which
    #   the rounding of the bound already does.
    config = BranchCutPriceConfig(
        node_limit = 1, cg_log_level = log ? 1 : 0, rmp_time_ratio = Inf,
        rmp_time_limit = min(60.0, (1 - COLGEN_SHARE) * time_limit)
    )
    workspace = BranchCutPriceWorkspace(decomposition, config)
    output = run_branch_and_price(workspace)

    bins = nothing
    if !isnothing(output.incumbent)
        bins = incumbent_bins(decomposition, workspace, output, pricer, x)
        check_solution(inst, bins)
    end
    area_bound = sum(π * radius^2 for radius in inst.r) / inst.L^2
    dual_bound = max(area_bound, pricer.bins_bound)
    verdicts = [result.verdict for result in values(pricer.results)]
    nb_sets = Dict(verdict => count(==(verdict), verdicts) for verdict in instances(Verdict))
    return CirclePackingResult(
        bins, dual_bound, pricer.is_cut ? nothing : output.root_lp_value, nb_sets,
        last_pricing[] - start, time() - start, output.nodes_explored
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
  --time-limit S   seconds (default: no limit)
  --svg FILE       draw the solution
  --log            print the column generation log
"""

function parse_args(args)
    options = Dict{String,Any}("log" => false, "time-limit" => Inf)
    k = 1
    while k <= length(args)
        arg = args[k]
        if arg == "--svg" && k < length(args)
            options["svg"] = args[k + 1]
            k += 1
        elseif arg == "--time-limit" && k < length(args)
            options["time-limit"] = parse(Float64, args[k + 1])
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
    println("root LP      ", isnothing(result.root_lp) ? "not solved" : round(result.root_lp; digits = 6))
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
    result = solve(inst; time_limit = options["time-limit"], log = options["log"])
    if haskey(options, "svg") && !isnothing(result.bins)
        write_svg(options["svg"], inst, result.bins)
    end
    report(inst, result)
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
