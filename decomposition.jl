# How the area model of `model.jl` splits, for the branch-and-price of Vertigo. The positions are
# not in it: the pricer (pricers/circle_bin.jl) decides whether the circles of a bin fit.
using Vertigo

"""
    identical_bins(inst) -> IdenticalBlock

A set of bins for `build_area_model` with a single element, which stands for up to one bin per
circle, all identical. In the master, a sum over this set is a sum over every bin used. JuMP only
sees one bin, so `optimize!` with a MIP solver does not solve the problem.
"""
identical_bins(inst) = identical(:bins, length(inst.r))

"""
    decompose(area_model) -> DWReformulation

One subproblem, the content of a bin; the master covers the circles.
"""
function decompose(area_model)
    decomposition, _ = @dantzig_wolfe area_model begin
        x[k, _] => subproblem(k)
        # y is the setup variable: a column counts as one bin when its y is 1.
        y[k] => setup(k)
        area[k] => subproblem(k)
        cover[_] => master()
    end
    return decomposition
end
