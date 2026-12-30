# Write the instances of `instances/` as JSON files in benchmark/instances/.
#
#   julia --project=. benchmark/convert_instances.jl
using JSON

include("../model.jl")
include("../tools/read_instance.jl")

function main()
    source, target = joinpath(@__DIR__, "..", "instances"), joinpath(@__DIR__, "instances")
    paths = [readdir(source; join = true); readdir(joinpath(source, "cbpp_fixed"); join = true)]
    for path in filter(endswith(".txt"), paths)
        (; name, L, r) = read_instance(path)
        write(joinpath(target, "$name.json"), JSON.json((; name, L, r)), "\n")
    end
    return nothing
end

main()
