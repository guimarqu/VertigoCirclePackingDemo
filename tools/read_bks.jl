using DelimitedFiles

"""
    read_bks(set) -> Dict{String,NamedTuple}

The rows of instances/bks.csv that belong to `set`, by instance: `value` (or `nothing` when
no published value was found) and `is_optimal`.
"""
function read_bks(set)
    rows = readdlm(joinpath(@__DIR__, "..", "instances", "bks.csv"), ',', String; skipstart = 1)
    return Dict(
        row[1] => (value = tryparse(Float64, row[3]), is_optimal = row[4] == "true")
        for row in eachrow(rows) if row[2] == set
    )
end
