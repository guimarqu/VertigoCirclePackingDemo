# Review of the demo before its restructuring

Reviewed at 2eb744c, with Vertigo bf376be, Julia 1.12.2, HiGHS.jl 1.29.1 and
Ipopt.jl 1.17.3. Nothing was fixed during the review.

## README commands, run again

| Instance | Root LP | Bins | Optimal | README |
|---|---|---|---|---|
| `equal_5_per_bin` | 2.0 | 2 | yes | same |
| `equal_4_per_bin` | 2.5 | 3 | yes | same |
| `mixed_20` | 6.0 | 6 | yes | same |

On `mixed_20`, 23 sets were packed, 1170 proved impossible and 12 left
undecided. `tools/check_oracle.jl` passes (40 checks). The README times come
from another machine and were not compared.

## Is the dual bound valid when the pricer answers `undecided`?

At the root, yes. `price!` reads the bound of the selection MIP before it
forbids the first undecided set. Every set that may fit is still allowed in
that MIP, or was proved impossible. Three remarks:

1. **Valid but very weak (debt).** Vertigo multiplies the error of the pricing
   bound by the number of copies, here one per circle. With three circles that
   fit together, and an oracle forced to answer `undecided` on them, the root
   LP is 1.5 and the bound is 0.
2. **`root_lp_value` is then not a lower bound (debt).** It is the LP over the
   columns that were packed. The optimum of that example is 1, the "root LP"
   1.5. The README calls it "Root LP" without this reservation.
3. **Wrong as soon as Vertigo branches (bug, latent).** Same example, without
   `node_limit=1`: Vertigo branches on `y`, finds no packed column for
   `y <= 1`, closes the node as infeasible, and returns `OPTIMAL` with 2 bins.
   The optimum is 1. This is Vertigo issue #176. The demo avoids it because it
   stops at the root, but for another reason than this one, see below.

## Is the 1e-9 margin enough?

`PROOF_MARGIN` is an absolute length, while rounding errors grow with the side
of the bin. The test takes 2 to 5 equal circles of the largest radius that
fits, rounded down, so that `impossible` is always wrong.

| Side | False proofs of impossibility |
|---|---|
| 1 to 1e6 | 0 of 4800 |
| 1e8 to 1e14 | 755 of 4800 |

- **Bug:** the margin must be relative to the side. The three instances have a
  side of at most 10 and are not affected.
- The walls and the mirror symmetry carry no margin of their own. This is
  fine: moving a center by one rounding error is absorbed by the margin on the
  distances.
- `packed` accepts radii shrunk by 1e-8, so a set that fails to fit by less
  than that is accepted. This cannot make the bound wrong: it only adds columns.
- `forbid!` also forbids the sets with larger circles. Valid: replacing a
  circle by a larger one never makes a set easier to pack.

## Other findings

| What | Class |
|---|---|
| README: "Vertigo has nothing to branch on". No longer true: `y` is an original variable, and Vertigo branches on the number of bins | bug (documentation) |
| No time limit, and none inside the loop of `price!`, which can place hundreds of sets in one call | debt |
| With copies of the same circle, forbidding a set leaves every other choice of copies allowed | debt |
| `check_solution` sits next to the solver code and reads the positions the pricer cached | debt |
| `circlepacking.jl` mixes instance, reader, pricer, model, checker, report and CLI | debt |
| No test, no reference solver, no source or date for the radii of `check_oracle.jl` | debt |
| `extract_bins` ignores how many times a column is used, and can keep an empty bin | cosmetic: the cover stays correct |
| The radii of `check_oracle.jl` are truncated to six digits | cosmetic |
| `BIN_PIXELS`, font and colours in `svg.jl` | cosmetic |

No dead code. No workaround for a Vertigo issue, so nothing to remove. #128,
#137 and #159 are closed. #182 does not matter here: no known solution is given
to Vertigo.

## Readability of the model

The model itself is short and clear. It is hidden between the pricer and the
extraction of the solution, and `build_model` also builds and plugs the pricer.
