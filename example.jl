# Ten circles of radius 0.21 in square bins of side 1.
#
#   julia --project=. example.jl

# The model, its decomposition, and the pricer that places the circles.
include("run.jl")

function solve_example()
    side = 1.0
    radii = fill(0.21, 10)
    inst = CirclePackingInstance("example", side, radii)
    result = solve(inst)

    println("Bins needed: ", length(result.bins))
    println(is_optimal(result) ? "This is optimal." : "It may not be optimal.")
    for (k, bin) in enumerate(result.bins)
        println("Bin ", k)
        for circle in bin
            x, y = round.((circle.x, circle.y); digits = 3)
            println("  circle $(circle.id) centered at ($x, $y)")
        end
    end
    return nothing
end

solve_example()
