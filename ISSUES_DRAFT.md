# Issues to open on Vertigo.jl

Not opened. Seen with Vertigo bf376be, Julia 1.12.2, HiGHS.jl 1.29.1.

## 1. A node with an integral master LP is closed even if its dual bound is weaker

Probably new. Close to #176 (a weak pricing bound makes a feasible problem
`INFEASIBLE`) and to PR #175 (no bound at all), but neither title covers it: here
the bound is finite, and the result is a false `OPTIMAL`.

### What happens

A pricing function may return a solution and a bound that do not meet
(`OracleAnswer`, "some | finite | the bound is proved"). Column generation then
ends with a master LP value above its dual bound. If that LP solution is
integral, branch-and-price returns `OPTIMAL`, with the LP value as dual bound.

The reason, read in the code: `TreeSearch.branch!`
(`src/BranchCutPrice/space.jl`) removes the node from `open_node_bounds`, and
keeps its bound in `unbranchable_node_bounds` only when the master solution is
fractional. For an integral one, no bound is left, and
`_recompute_global_dual_bound!` takes the value of the incumbent.

### Reproduction

Two items that fit together, so the optimum is 1. The pricer only finds single
items, and says so with a valid bound: the reduced cost of both items together.

```julia
using JuMP, HiGHS, Vertigo

K = identical(:bins, 2)
model = Model(HiGHS.Optimizer); set_silent(model)
@variable(model, x[k in K, i in 1:2], Bin)
@variable(model, y[k in K], Bin)
@constraint(model, knapsack[k in K], sum(x[k, i] for i in 1:2) <= 2 * y[k])
@constraint(model, cover[i in 1:2], sum(x[k, i] for k in K) >= 1)
@objective(model, Min, sum(y[k] for k in K))
decomp, _ = @dantzig_wolfe model begin
    x[k, _] => subproblem(k)
    y[k] => setup(k)
    knapsack[k] => subproblem(k)
    cover[_] => master()
end
k = only(only(axes(y)))
set_pricer!(decomp, [x[k, 1], x[k, 2], y[k]]) do query
    i = argmin(query.costs[1:2])
    values = [Float64(i == 1), Float64(i == 2), 1.0]
    return OracleAnswer([values], sum(min.(query.costs, 0.0)) + max(query.costs[3], 0.0))
end
output = run_branch_and_price(BranchCutPriceWorkspace(decomp, BranchCutPriceConfig()))
(output.status, output.best_dual_bound, output.incumbent.obj_value)
# (OPTIMAL, 2.0, 2.0)
```

The same happens with the bound `-Inf`, which the documentation allows.

### Expected

The node keeps its bound, as a fractional one does: `best_dual_bound` is 0 here,
and the status is not `OPTIMAL`.
