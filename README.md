# Vertigo circle packing demo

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

## Instances and BKS

- **Instances**: the 13 instances `cbpp_fixed` are rebuilt from the description of He, Tole, Ni, Yuan and
  Liao (2020), [arXiv:2001.07709](https://arxiv.org/abs/2001.07709), who publish no files. The sides of the
  bins come from E. Specht's [Packomania](http://www.packomania.com/csqn/csqn.html). The three `demo`
  instances were made for this repository.
- **BKS**: Table 2 of the same article for `cbpp_fixed`. For equal circles in one square (`csq`),
  [Packomania](http://www.packomania.com/csq/csq.html), and E. Friedman's
  [Circles in Squares](https://erich-friedman.github.io/packing/cirinsqu/) for the proofs of optimality.
  The `demo` instances have no published value.

The values are in [`benchmark/bks.csv`](benchmark/bks.csv), each with its source.
