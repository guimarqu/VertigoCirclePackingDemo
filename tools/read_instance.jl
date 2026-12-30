"""
    read_instance(path) -> CirclePackingInstance

Read the side of the bins, then one radius per line. `#` starts a comment.
"""
function read_instance(path)
    lines = strip.(first.(split.(readlines(path), '#')))
    numbers = parse.(Float64, filter(!isempty, lines))
    L, r = numbers[1], numbers[2:end]
    if any(radius -> radius <= 0 || 2radius > L, r)
        throw(ArgumentError("$path: a radius must be positive and at most half the side"))
    end
    return CirclePackingInstance(first(splitext(basename(path))), L, r)
end
