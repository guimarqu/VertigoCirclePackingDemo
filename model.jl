using JuMP

"""
One instance: pack every circle into as few identical square bins as possible.
"""
struct CirclePackingInstance
    name::String
    L::Float64            # side of a bin
    r::Vector{Float64}    # r[i]: radius of circle i, in the unit of L
end

"""
    build_model(inst) -> Model

The complete model, without a solver: which circles go in each bin, and where. It is not convex.
"""
function build_model(inst)
    model = build_area_model(inst)
    add_positions!(model, inst)
    return model
end

"""
    build_area_model(inst; K = eachindex(inst.r)) -> Model

The model without the positions: it only knows the area of the circles, so it is a relaxation.
`K` is the set of bins; by default, one per circle, which is always enough.
"""
function build_area_model(inst; K = eachindex(inst.r))
    (; L, r) = inst
    I = eachindex(r)

    model = Model()
    @variable(model, x[k in K, i in I], Bin)    # x[k, i] = 1 if circle i is in bin k
    @variable(model, y[k in K], Bin)            # y[k] = 1 if bin k is used
    # The circles of a bin are not larger than it, and a bin that is not used is empty.
    @constraint(model, area[k in K], sum(π * r[i]^2 * x[k, i] for i in I) <= L^2 * y[k])
    # Every circle is in at least one bin.
    @constraint(model, cover[i in I], sum(x[k, i] for k in K) >= 1)
    # Use as few bins as possible.
    @objective(model, Min, sum(y[k] for k in K))
    return model
end

"Add the center of each circle to the area model: inside the square, and without overlap."
function add_positions!(model, inst)
    (; L, r) = inst
    x = model[:x]
    K, I = axes(x)
    # Center (u[i], v[i]) of circle i, the origin being a corner of its bin.
    @variable(model, r[i] <= u[i in I] <= L - r[i])
    @variable(model, r[i] <= v[i in I] <= L - r[i])
    # Two circles of the same bin do not overlap: the square of their distance, divided by
    # (r[i] + r[j])^2, is at least 1. The right side is 0 or less if one of them is elsewhere.
    @constraint(model, apart[k in K, i in I, j in I; i < j],
        ((u[i] - u[j])^2 + (v[i] - v[j])^2) / (r[i] + r[j])^2 >= x[k, i] + x[k, j] - 1)
    return model
end
