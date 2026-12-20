# Independent of Vertigo, of the pricer and of the oracle: it only reads the instance and the
# positions.

struct PlacedCircle
    id::Int        # index in the instance
    x::Float64     # center, the origin being a corner of the bin
    y::Float64
end

const CHECK_TOL = 1e-6    # accepted overlap, relative to the side of the bin

"""
    check_solution(inst, bins) -> Int

Throw unless every circle is in exactly one bin, inside the square and without overlap, up to
`CHECK_TOL`. Return the cost, the number of bins.
"""
function check_solution(inst, bins)
    (; L, r) = inst
    tol = CHECK_TOL * L
    if sort([c.id for bin in bins for c in bin]) != collect(eachindex(r))
        error("a circle is missing or placed twice")
    end
    for bin in bins, (k, c) in enumerate(bin)
        if min(c.x, c.y) < r[c.id] - tol || max(c.x, c.y) > L - r[c.id] + tol
            error("circle $(c.id) is outside its bin")
        end
        for d in bin[(k + 1):end]
            if hypot(c.x - d.x, c.y - d.y) < r[c.id] + r[d.id] - tol
                error("circles $(c.id) and $(d.id) overlap")
            end
        end
    end
    return count(!isempty, bins)
end
