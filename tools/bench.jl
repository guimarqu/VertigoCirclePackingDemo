# Benchmark runner.
#
#   julia --project=. tools/bench.jl --set quick|full [--time-limit S] [--threads 1]
#
# `--time-limit` is per instance, in seconds (default: 120 for quick, 1800 for full). Writes
# results/<UTC timestamp>-<set>.csv and .json, and prints a table. `m` is the number of distinct
# radii, `dual_bound` is rounded up, and `root_lp` is empty when the root was cut. Stops with an error if a
# solution is wrong.
using Dates
using JSON
using Printf
include("../run.jl")
include("read_bks.jl")

const ROOT = dirname(@__DIR__)
const DEMO = ["example", "equal_5_per_bin", "mixed_20"]
const FIXED = ["cbpp_fixed/fixed_$(lpad(n, 2, '0'))" for n in 8:20]
const SETS = Dict("quick" => [DEMO; FIXED[1]], "full" => [DEMO; FIXED])
const DEFAULT_TIME_LIMIT = Dict("quick" => 120.0, "full" => 1800.0)
const COLUMNS = [
    :instance, :n, :m, :status, :time_s, :root_lp, :root_time_s, :dual_bound, :primal_bound,
    :bks, :bks_optimal, :gap_pct, :gap_to_bks_pct, :nodes, :packed, :impossible, :undecided,
    :vertigo_version, :julia_version, :cpu
]

function parse_bench_args(args)
    options = Dict(args[k] => args[k + 1] for k in 1:2:(length(args) - 1))
    set = get(options, "--set", "quick")
    is_known = issubset(keys(options), ["--set", "--time-limit", "--threads"])
    if isodd(length(args)) || !is_known || !haskey(SETS, set)
        error("usage: tools/bench.jl --set quick|full [--time-limit S] [--threads 1]")
    end
    if get(options, "--threads", "1") != "1"
        error("the demo runs on one thread")
    end
    time_limit = parse(Float64, get(options, "--time-limit", string(DEFAULT_TIME_LIMIT[set])))
    return set, time_limit
end

# The version of Vertigo that runs, with its commit when it is a local checkout.
function vertigo_version()
    version, folder = string(pkgversion(Vertigo)), pkgdir(Vertigo)
    if ispath(joinpath(folder, ".git"))
        commit = readchomp(`git -C $folder describe --always --dirty --exclude "*"`)
        return "$version+$commit"
    end
    return version
end

function environment()
    return (
        vertigo_version = vertigo_version(),
        julia_version = string(VERSION), cpu = cpu_name()
    )
end

# Julia reports "unknown" on ARM Linux, where lscpu knows the name.
function cpu_name()
    name = Sys.cpu_info()[1].model
    if name == "unknown" && !isnothing(Sys.which("lscpu"))
        models = [strip(last(split(line, ':'))) for line in eachline(`lscpu`)
            if startswith(line, "Model name")]
        name = join(models, " + ")
    end
    return name
end

gap_pct(upper, lower) = round(100 * (upper - lower) / upper; digits = 2)

function bench(name, time_limit, bks)
    inst = read_instance(joinpath(ROOT, "instances", "$name.txt"))
    result = solve(inst; time_limit)
    primal = isnothing(result.bins) ? nothing : length(result.bins)
    best = get(bks, inst.name, (value = nothing, is_optimal = false))
    return (
        instance = inst.name, n = length(inst.r), m = length(unique(inst.r)),
        status = is_optimal(result) ? "OPTIMAL" :
            isnothing(result.root_lp) ? "TIME_LIMIT" : "ROOT_SOLVED",
        time_s = round(result.time; digits = 2), root_lp = result.root_lp,
        root_time_s = round(result.root_time; digits = 2),
        dual_bound = lower_bound(result), primal_bound = primal,
        bks = isnothing(best.value) ? nothing : Int(best.value), bks_optimal = isnothing(best.value) ? nothing : best.is_optimal,
        gap_pct = isnothing(primal) ? nothing : gap_pct(primal, lower_bound(result)),
        gap_to_bks_pct = isnothing(primal) || isnothing(best.value) ? nothing :
            round(100 * (primal - best.value) / best.value; digits = 2),
        nodes = result.nodes, packed = result.nb_sets[packed],
        impossible = result.nb_sets[impossible], undecided = result.nb_sets[undecided]
    )
end

cell(value) = isnothing(value) ? "" : string(value)

function print_table(rows)
    println("| Instance | n | Status | Root LP | Bound | Bins | BKS | Time (s) |")
    println("|---|---|---|---|---|---|---|---|")
    for row in rows
        root_lp = isnothing(row.root_lp) ? "" : @sprintf("%.4f", row.root_lp)
        bks = isnothing(row.bks) ? "" : string(row.bks)
        println("| ", join([row.instance, row.n, row.status, root_lp, row.dual_bound,
            cell(row.primal_bound), bks, row.time_s], " | "), " |")
    end
end

function main_bench(args)
    set, time_limit = parse_bench_args(args)
    env = environment()
    bks = merge(read_bks("demo"), read_bks("cbpp_fixed"))
    solve(read_instance(joinpath(ROOT, "instances", "example.txt")))    # compilation
    rows = []
    stem = joinpath(ROOT, "results", Dates.format(now(UTC), "yyyymmddTHHMMSSZ") * "-" * set)
    mkpath(dirname(stem))
    for name in SETS[set]
        push!(rows, merge(bench(name, time_limit, bks), env))
        println(stderr, rows[end].instance, " ", rows[end].status, " ", rows[end].time_s, " s")
        # After each instance: a long run that is stopped keeps its results.
        open("$stem.csv", "w") do io
            println(io, join(COLUMNS, ","))
            foreach(row -> println(io, join((cell(row[c]) for c in COLUMNS), ",")), rows)
        end
        write("$stem.json", JSON.json(rows, 2))
    end
    print_table(rows)
    println("\nwritten: $stem.csv and .json")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_bench(ARGS)
end
