# The only link between the benchmark and the model: a JSON file in, the unsolved model out.
import JSON

include("model.jl")

function read_json(instance_path)
    data = JSON.parsefile(instance_path)
    return CirclePackingInstance(data["name"], data["L"], Float64.(data["r"]))
end

build_model(instance_path::String) = build_model(read_json(instance_path))
