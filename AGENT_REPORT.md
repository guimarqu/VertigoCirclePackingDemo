# Agent report: demo 10, VertigoCirclePackingDemo

Branch `bks-bench`, Vertigo bf376be, Julia 1.12.2. Nothing was pushed.

## 1. Status of each step

| Step | Status | Notes |
|---|---|---|
| Review (`REVIEW.md`) | done | README values reproduced. Two bugs: false `OPTIMAL` when the oracle is undecided, proof margin too small for bins of side 1e8 and more |
| Restructuring | done | `model.jl` has 53 lines. Same numbers as before: 2.5 / 3, 2.0 / 2, 6.0 / 6, kept by a test |
| Pricer (`pricers/circle_bin.jl`) | done | Three answers, valid bound, time limit. `mixed_20`: 72 sets tried instead of 1205 |
| Single-bin BKS | done | 30 radii from Packomania, 24 of them proved optimal |
| Multi-bin BKS | partial | One benchmark found: He et al. 2020. 13 instances rebuilt; its other sets cannot be |
| Example | done | LP 2.5, optimum 3, `docs/example.svg` |
| Cuts | none | Not asked for by the prompt |
| Bench | done | Quick set run. Full set not run, as asked |

Choices made alone:

- The geometry is in `geometry/`, the SVG in `tools/`.
- `equal_4_per_bin` became `example`.
- The review found that the dual bound of Vertigo is not safe here. The demo
  uses Farley's bound, computed by the pricer from its own answers.
- The pricer repairs sets that do not fit and completes those that do. Without
  this, `mixed_20` ended with 7 bins once HiGHS ran on one thread.

## 2. Quick set (`tools/bench.jl --set quick --time-limit 120`)

Indicative times, on a shared machine.

| Instance | n | Status | Root LP | Bound | Bins | BKS | Time (s) |
|---|---|---|---|---|---|---|---|
| example | 10 | OPTIMAL | 2.5000 | 3 | 3 |  | 0.01 |
| equal_5_per_bin | 10 | OPTIMAL | 2.0000 | 2 | 2 |  | 0.14 |
| mixed_20 | 20 | OPTIMAL | 6.0000 | 6 | 6 |  | 1.65 |
| fixed_08 | 40 | TIME_LIMIT |  | 4 | 6 | 5 | 96.56 |

Single runs with a 300 s limit, outside the bench: `fixed_08` 6 bins,
`fixed_12` 6 (published: 5), `fixed_20` 7 (published: 6). None is proved optimal.
The demo does not match the published heuristic on the instances tried.

Tests: `julia --project=. test/runtests.jl`, 716 checks, all pass.

## 3. Best known solutions

- Multi-bin: 13 instances with a source (arXiv:2001.07709, Table 2), 3 without
  (the demo instances: `example`, `equal_5_per_bin`, `mixed_20`).
- Single bin: 30 radii with a source.
- Five bins are always enough for the 13 instances, by construction, if the
  Packomania records are right. The published value is 6 for nine of them.

## 4. Limits of Vertigo

- **Probably new:** a node with an integral master LP is closed even if its dual
  bound is weaker, hence a false `OPTIMAL`. Draft with a reproduction that was
  run: `ISSUES_DRAFT.md`.
- #176 (weak pricing bound): reproduced as a false `OPTIMAL` after branching.
- Time limit inside column generation: avoided, Vertigo gets no time limit here.
- #155 (solution of each copy): the demo reads internal functions.
- #182: does not matter here, no known solution is given to Vertigo.

## 5. Full set

```sh
julia --project=. tools/bench.jl --set full --time-limit 1800 --threads 1
```

About 5 to 6.5 hours: 13 instances that should all reach the limit. Results are
written after each instance.

## 6. To check first

1. The draft in `ISSUES_DRAFT.md`. The same cause could affect any demo whose
   pricer returns a bound weaker than its solution.
2. `raise_bins_bound!` in `pricers/circle_bin.jl`: every proof of the demo rests
   on it.
3. The sides in `instances/cbpp_fixed/`. They were read on Packomania through
   WebFetch. They agree with the radii and densities of the same page to 1e-11,
   but they may differ from the sides used in 2020.
4. Blocked: the download of the Packomania pages and coordinates with `curl` was
   refused by the session permissions. So no published packing was checked, and
   neither was the claim that five bins are enough. The archive is
   http://www.packomania.com/csqn/txt/csqn_coords.tar.gz.
5. The licence of the Packomania data is not stated. Only radii and sides are
   committed.
