using JuMP
using Vertigo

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

The compact model, written for one representative bin. It only knows the area of the circles:
the pricer (pricers/circle_bin.jl) also decides whether they fit in the square.
"""
function build_model(inst)
    (; L, r) = inst
    I = eachindex(r)
    # K has a single element k, which stands for up to |I| identical bins: in the master, a sum
    # over K is a sum over every bin used. JuMP only sees one bin, so `optimize!(model)` does
    # not solve the problem.
    K = identical(:bins, length(I))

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

"""
    decompose(model) -> DWReformulation

One subproblem, the content of a bin; the master covers the circles.
"""
function decompose(model)
    decomposition, _ = @dantzig_wolfe model begin
        x[k, _] => subproblem(k)
        # y is the setup variable: a column counts as one bin when its y is 1.
        y[k] => setup(k)
        area[k] => subproblem(k)
        cover[_] => master()
    end
    return decomposition
end
