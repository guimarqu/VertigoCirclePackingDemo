# Vertigo circle packing demo

Pack circles into as few identical square bins as possible, with
[Vertigo.jl](https://github.com/guimarqu/Vertigo.jl), a branch-cut-and-price
solver for JuMP. The point of the demo is its custom pricer: each bin is a
nonconvex packing problem, which no MIP solver handles.

## The problem

We have circles of given radii, and square bins of side $L$, all identical.
Each circle goes in one bin, inside the square, and two circles of the same bin
must not overlap. We look for the smallest number of bins. The area of the
circles gives a lower bound, but a weak one: circles always leave gaps.

With $r_i$ the radius of circle $i$, $x_{ki} = 1$ if circle $i$ is in bin $k$,
and $y_k = 1$ if bin $k$ is used:

$$
\begin{aligned}
\min\ & \sum_k y_k \\
\text{s.t.}\ & \sum_k x_{ki} \ge 1 && \text{for each circle } i \\
& \{i : x_{ki} = 1\} \text{ fits in a square of side } L && \text{for each bin } k \\
& x_{ki} \le y_k, \quad x_{ki}, y_k \in \{0, 1\}
\end{aligned}
$$

A set $S$ of circles fits if there are centers $(u_i, v_i) \in [r_i, L - r_i]^2$
with $\|(u_i, v_i) - (u_j, v_j)\| \ge r_i + r_j$ for all $i \ne j$ in $S$.

## An example

`instances/example.txt`: ten circles of radius 0.21, bins of side 1.

- Four circles fit in a bin: up to radius 0.25, put one in each corner.
- Five do not: the largest radius for five is 0.2071.
- So the optimum is ⌈10 / 4⌉ = **3 bins**. The area alone would allow seven
  circles per bin, hence 2 bins.
- The bound of column generation is 10 / 4 = **2.5**, rounded up to 3: the
  solution is optimal.

![The three bins of the example](docs/example.svg)

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. run.jl instances/example.txt --svg example.svg
```

It needs Julia 1.11 or later, and a checkout of Vertigo.jl in `../Vertigo`.

## The model

From `model.jl`, the file to read first:

```julia
K = identical(:bins, length(I))
@variable(model, x[k in K, i in I], Bin)    # x[k, i] = 1 if circle i is in bin k
@variable(model, y[k in K], Bin)            # y[k] = 1 if bin k is used
@constraint(model, area[k in K], sum(π * r[i]^2 * x[k, i] for i in I) <= L^2 * y[k])
@constraint(model, cover[i in I], sum(x[k, i] for k in K) >= 1)
@objective(model, Min, sum(y[k] for k in K))

decomposition, _ = @dantzig_wolfe model begin
    x[k, _] => subproblem(k)
    y[k] => setup(k)
    area[k] => subproblem(k)
    cover[_] => master()
end
```

- A **column** is a set of circles that fits in one bin.
- The **master** chooses the fewest columns that cover every circle.
- The **pricing** looks for the set of circles that is worth the most, with the
  duals of `cover` as values, and fits in the square.

The positions are not in the model. Vertigo may combine columns, and the
average of two placements is not a placement. The model only holds the area, and
`set_pricer!` replaces the subproblem by a function that knows the geometry.

## The pricer

There are no cuts. `pricers/circle_bin.jl` repeats two steps until a set fits:

1. a HiGHS MIP selects the circles of best reduced cost, within the area;
2. `geometry/packing.jl` tries to place them. It has three answers:

| Answer | How it is obtained | What the pricer does |
|---|---|---|
| `packed` | Ipopt finds positions, from up to 30 starting points | returns the set as a column |
| `impossible` | a branch-and-prune on the positions rules out every placement | forbids the set for good |
| `undecided` | neither, within the limits | forbids the set for this call, but leaves it in the bound |

Ipopt is a local solver: finding nothing proves nothing. This is why
`undecided` exists. **The bound stays valid** because it is read before any
undecided set is forbidden: at that point, the MIP only excludes sets that are
proved impossible.

The dual bound of a run is Farley's bound, which the pricer computes from its
own answers (Farley 1990,
[Operations Research 38(5), 922-923](https://ideas.repec.org/a/inm/oropre/v38y1990i5p922-923.html)).
Deciding whether circles fit in a square is NP-hard
([Demaine, Fekete, Lang 2010](https://arxiv.org/abs/1008.1224)). Pricing over
packings that are checked one by one, with a bound that keeps the unchecked
ones, is also the idea of the price-and-verify algorithm for recursive circle
packing ([Gleixner et al. 2020](https://arxiv.org/abs/1702.07799)).

## Instances and best known solutions

An instance file holds the side of the bins, then one radius per line.
`instances/bks.csv` holds the published values and their sources.

| Set | Instances | Published values |
|---|---|---|
| demo | `example`, `equal_5_per_bin`, `mixed_20` | none. The first two optima are known by hand, see the files |
| `cbpp_fixed` | 13, with 40 to 100 circles | He et al. 2020, Table 2 |
| `csq` | one bin, 1 to 30 equal circles: radii only, no file | Packomania; used to check the oracle |

**`cbpp_fixed`** is the "fixed" set with $r_i = i$ of He, Tole, Ni, Yuan and
Liao, [*Adaptive large neighborhood search for solving the circle bin packing
problem*](https://arxiv.org/abs/2001.07709): five copies of the circles of
radius 1 to $n_0$, for $n_0$ = 8 to 20. The side of the bins is the one of the
best known packing of a single copy, from E. Specht's
[Packomania](http://www.packomania.com/csqn/csqn.html). The authors do not
publish files, so we rebuilt them:

- The total area of their solutions matches ours: for $n_0$ = 8, 9 and 10, the
  densities of their bins add up to 3.78, 3.93 and 4.06, and ours to 3.78, 3.93
  and 4.06.
- We used the sides shown on Packomania on 2026-12-20. A record improved since
  2020 would make our bins slightly smaller than theirs.
- **Five bins are always enough**, by construction: one copy per bin. This
  relies on the Packomania records, whose coordinates we did not check. The
  published heuristic needs 6 bins for $n_0$ = 10 and for $n_0$ ≥ 13, so there
  the published value is not the best possible one. `bks.csv` holds the
  published value, and in `lb` the area bound, rounded up.

Left out, because the instances cannot be rebuilt:

- The "random" sets of the same article: the number of copies of each circle is
  not given.
- Its sets with $r_i = \sqrt{i}$: the densities in Table 4 add up to 2.72 for
  $n_0$ = 8, which does not fit the side described in the text.

Two related benchmarks are other problems: circular bins
([arXiv:2108.03203](https://arxiv.org/abs/2108.03203)), and rings that can be
nested (Gleixner et al.). Packomania and the article state no licence for their
data. This repository only holds the radii, the sides and the numbers of bins.

## Results

```sh
julia --project=. tools/bench.jl --set quick    # 3 demo instances and fixed_08, 120 s each
julia --project=. tools/bench.jl --set full     # with the whole cbpp_fixed set, 1800 s each
```

Vertigo bf376be, Julia 1.12.2, HiGHS.jl 1.29.1, Ipopt.jl 1.17.3, one thread.
Values of the quick set on a shared aarch64 machine (Cortex-X925 and A725):

| Instance | Circles | Root LP | Lower bound | Bins | Published | Time |
|---|---|---|---|---|---|---|
| `example` | 10 | 2.5 | 3 | 3, optimal | | pending full bench |
| `equal_5_per_bin` | 10 | 2.0 | 2 | 2, optimal | | pending full bench |
| `mixed_20` | 20 | 6.0 | 6 | 6, optimal | | pending full bench |
| `fixed_08` (120 s) | 40 | not solved | 4 | 6 | 5 | pending full bench |
| `fixed_09` to `fixed_20` | 45 to 100 | pending full bench | | | 5 or 6 | pending full bench |

The demo instances are solved to optimality. The literature instances are not:
on `fixed_08`, the root is cut by the time limit, and the demo finds 6 bins
where the published heuristic finds 5. Their bins are very tight, and the
oracle leaves many sets undecided, so the lower bound stays at the area bound.


## Checks

- `tools/check_solution.jl` checks every solution before it is printed: each
  circle in one bin, inside the square, without overlap (tolerance: 1e-6 of the
  side). It does not use Vertigo, nor the pricer.
- `tools/reference.jl` solves instances of up to about ten circles without
  Vertigo, by trying every set.
- `tools/check_oracle.jl` compares the oracle with the published radii.
- `julia --project=. test/runtests.jl` runs the tests.

## Known limits

| What | Why | Tracked in |
|---|---|---|
| The dual bound and the status of Vertigo are not used | When the oracle leaves sets undecided, Vertigo can return `OPTIMAL` for a solution that is not. The pricer computes the bound instead, see `solve` in `run.jl` | `ISSUES_DRAFT.md`; [#176](https://github.com/guimarqu/Vertigo.jl/issues/176) |
| The time limit is held by the pricer, not by Vertigo | A limit that falls inside column generation can give a wrong bound. After the limit, the pricer only returns sets it already knows, without a bound. A placement in progress is not interrupted, so a run can end late | not filed by this demo |
| Only the root is solved | With identical bins, the sum of `x[k, i]` over the bins is 1, so Vertigo can only branch on the number of bins. Rounding the bound up does the same. The solution comes from the restricted master heuristic | [#105](https://github.com/guimarqu/Vertigo.jl/issues/105) is related |
| The solution is read through internal functions | There is no public way to read the content of each copy of a bin | [#155](https://github.com/guimarqu/Vertigo.jl/issues/155) |
| Proofs get hard with many circles per bin | Nine equal circles are already `undecided` 5% above the best radius. The bound is then weaker, but still valid | a limit of this demo |
| The proofs use floating-point numbers | With a safety margin of 1e-9 of the side, not interval arithmetic | a limit of this demo |

## License

MIT, see [LICENSE](LICENSE).

The radii, sides and numbers of bins in `instances/cbpp_fixed/` come from published work that states
no licence, see "Instances and best known solutions". They are not covered.
