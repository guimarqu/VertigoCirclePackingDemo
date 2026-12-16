# Vertigo circle packing demo

Pack circles into as few identical square bins as possible, with
[Vertigo.jl](https://github.com/nablarise/Vertigo.jl). Each bin is a nonconvex
packing problem, solved by a custom pricer.

## Why this problem

Vertigo can combine several columns of a subproblem. With positions as
variables, that would be wrong: swap two circles in a packing, average the two
versions, and both circles land on the same spot.

So the positions are never declared to Vertigo. It only knows the binary
choice "circle `i` is in the bin". The pricer keeps the geometry.

## The model

```julia
K = identical(:bins, nb_circles)

@variable(model, x[k in K, i in circles], Bin)     # circle i is in the bin
@variable(model, y[k in K], Bin)                   # the bin is open
@constraint(model, area[k in K], sum(π * r[i]^2 * x[k, i] for i in circles) <= side^2 * y[k])
@constraint(model, cover[i in circles], sum(x[k, i] for k in K) >= 1)
@objective(model, Min, sum(y[k] for k in K))
```

The model holds the area only. `CirclePricer` replaces the subproblem and adds
the geometry.

## The pricer

1. A HiGHS MIP chooses the circles of best reduced cost, within the area.
2. `pack_circles` (`packing.jl`) tries to place them. It has three answers:

| Answer | How it is obtained | What pricing does |
|---|---|---|
| `packed` | Ipopt finds positions, from up to 30 starting points | returns the column |
| `impossible` | a branch-and-prune on the positions rules out every placement | forbids the set for good |
| `undecided` | neither, within the limits | looks for another column, but leaves the set in the dual bound |

Ipopt is a local solver: finding nothing proves nothing. This is why
`undecided` exists, and why the pricer returns two values, `primal_bound` and
`dual_bound`. The dual bound stays valid whatever Ipopt misses.

## Run

Requires Julia 1.11 or later, and a checkout of Vertigo.jl in `../Vertigo`, on
`main`.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. circlepacking.jl instances/equal_4_per_bin.txt
julia --project=. circlepacking.jl instances/mixed_20.txt --svg mixed_20.svg --log
```

An instance is the side of the bins, then one radius per line.

## Results

Apple M3 Pro, Julia 1.12, Vertigo.jl 8945b4a.

| Instance | Circles | Root LP | Bins | Optimal | Time |
|---|---|---|---|---|---|
| `equal_5_per_bin` | 10 | 2.0 | 2 | proved | 6 s |
| `equal_4_per_bin` | 10 | 2.5 | 3 | proved | 7 s |
| `mixed_20` | 20 | 6.0 | 6 | proved | 59 s |

The first two optima are also known by hand, see the comments in the files.
The time of the two small ones is mostly compilation.

## Checks

- Every solution is checked before it is printed: each circle in one bin,
  inside the square, without overlap (tolerance: 1e-6 of the side).
- `julia --project=. tools/check_oracle.jl` compares `pack_circles` with the
  best known radii for 2 to 9 equal circles in a square.

## Known limits

| What | Why |
|---|---|
| Only the root is solved | With identical bins, `x[k̂, i]` is always 1, so Vertigo has nothing to branch on. The solution comes from the restricted master heuristic. When it does not match the bound, the demo prints `not proved`. |
| Proofs get hard with many circles per bin | 9 equal circles are already `undecided` even 5% above the best radius. The dual bound is then weaker, but still valid. |
| The proofs use floating-point numbers | With a safety margin of 1e-9, not interval arithmetic. |
