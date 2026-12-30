# Do the model and the published values speak of the same problem?
#
# No solver of the reference environment handles the complete model, so packings made another
# way are put into it, to check that they are feasible and to read their cost:
#
# - `example`: 3 bins, by hand, the optimum;
# - `fixed_09`: 5 bins, the published value. The article prints no positions: those below were
#   found by Ipopt with geometry/packing.jl, for one copy of the nine circles in one bin.
#
# It also checks that the model refuses two circles that overlap.
#
#   julia --project=benchmark/reference benchmark/check_base.jl
include("reference/load_instance.jl")

# Center of the circle of radius 1, then 2, ..., then 9, in the bin of `fixed_09`.
const CENTERS_OF_FIXED_09 = [
    (14.001228629, 20.977004618),
    (2.166223070, 2.128104814),
    (19.671824344, 17.834341089),
    (29.743411311, 29.722526331),
    (28.715254457, 20.696172917),
    (19.990929682, 27.461223615),
    (7.000001940, 26.754305630),
    (25.754306114, 8.000000518),
    (9.000000036, 10.879796975),
]

# Relative to the radii in `apart`, absolute in the bounds of the centers.
const TOLERANCE = 1e-6

function published_value(instance)
    for line in eachline(joinpath(@__DIR__, "bks.csv"))
        name, _, value = split(line, ",")
        if name == instance
            return parse(Float64, value)
        end
    end
    error("$instance is not in bks.csv")
end

"""
    cost_and_violations(instance, bins) -> (cost, violations)

Put a packing into the model. `bins` holds, for each bin, the `(circle, center)` pairs.
"""
function cost_and_violations(instance, bins)
    model = build_model(joinpath(@__DIR__, "instances", "$instance.json"))
    point = Dict(variable => 0.0 for variable in all_variables(model))
    for (k, bin) in enumerate(bins)
        point[model[:y][k]] = 1.0
        for (i, (u, v)) in bin
            point[model[:x][k, i]] = 1.0
            point[model[:u][i]] = u
            point[model[:v][i]] = v
        end
    end
    violations = primal_feasibility_report(model, point; atol = TOLERANCE)
    return value(variable -> point[variable], objective_function(model)), violations
end

function check_packing(instance, bins, expected)
    cost, violations = cost_and_violations(instance, bins)
    if !isempty(violations) || cost != expected
        error("$instance: cost $cost, $expected expected, $(length(violations)) violations")
    end
    println(instance, ": a packing in ", Int(cost), " bins is feasible")
    return nothing
end

function main()
    corners = [(0.25, 0.25), (0.25, 0.75), (0.75, 0.25), (0.75, 0.75)]
    by_hand = [[(i, corners[mod1(i, 4)]) for i in bin] for bin in (1:4, 5:8, 9:10)]
    check_packing("example", by_hand, 3)

    # The five circles of each radius go to five different bins.
    radii = read_json(joinpath(@__DIR__, "instances", "fixed_09.json")).r
    copies = [findall(==(radius), radii) for radius in 1:9]
    one_copy_per_bin = [
        [(copies[radius][k], CENTERS_OF_FIXED_09[radius]) for radius in 1:9] for k in 1:5]
    check_packing("fixed_09", one_copy_per_bin, published_value("fixed_09"))

    overlapping = [[(i, i == 2 ? (0.3, 0.3) : center) for (i, center) in bin] for bin in by_hand]
    _, violations = cost_and_violations("example", overlapping)
    if isempty(violations)
        error("the model accepts two circles that overlap")
    end
    println("example: two circles that overlap are refused")
    return nothing
end

main()
