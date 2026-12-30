# Does a set of circles fit in a square? Three possible answers:
#
#   packed      a placement was found (Ipopt, from several starting points)
#   impossible  a search over the whole square proved that there is none
#   undecided   neither, within the limits below
#
# "No placement found" is not a proof, so pricing must tell the last two apart:
# only an impossible set may be removed from the dual bound.

using JuMP
using Ipopt
using Random

@enum Verdict packed impossible undecided

struct PackingResult
    verdict::Verdict
    centers::Vector{Tuple{Float64,Float64}}   # empty unless packed
end

const NB_STARTS = 30
const QUICK_BOXES = 1_000
const MAX_BOXES = 200_000
const SCALE_TOL = 1e-8      # accepted shrinking of the radii, relative
const PROOF_MARGIN = 1e-9   # keeps the proof safe from rounding errors, relative to the side

"""
    pack_circles(radii, side; max_boxes = MAX_BOXES) -> PackingResult

Decide whether circles of the given `radii` fit, without overlap, in a square
of side `side`. With fewer `max_boxes`, the answer is faster and more often
`undecided`.
"""
function pack_circles(radii, side; max_boxes = MAX_BOXES)
    # Most impossible sets have a short proof, cheaper than the starts of Ipopt.
    if sum(r -> π * r^2, radii) > side^2 || is_proved_impossible(radii, side, QUICK_BOXES)
        return PackingResult(impossible, [])
    end
    centers = find_placement(radii, side)
    if centers !== nothing
        return PackingResult(packed, centers)
    elseif max_boxes > QUICK_BOXES && is_proved_impossible(radii, side, max_boxes)
        return PackingResult(impossible, [])
    end
    return PackingResult(undecided, [])
end

# ── Finding a placement ───────────────────────────────────────────────────────

"""
    find_placement(radii, side; nb_starts = NB_STARTS) -> centers or nothing

Maximise the factor `t` by which all the radii can be scaled, with Ipopt. The
circles fit when `t >= 1`. The problem is not convex: Ipopt returns a local
optimum, hence the starting points, drawn with a fixed seed.
"""
function find_placement(radii, side; nb_starts = NB_STARTS)
    n = length(radii)
    model = Model(Ipopt.Optimizer)
    set_silent(model)
    set_attribute(model, "sb", "yes")
    @variable(model, 0 <= x[1:n] <= side)
    @variable(model, 0 <= y[1:n] <= side)
    @variable(model, t >= 0)
    @constraint(model, [i in 1:n], x[i] >= t * radii[i])
    @constraint(model, [i in 1:n], x[i] <= side - t * radii[i])
    @constraint(model, [i in 1:n], y[i] >= t * radii[i])
    @constraint(model, [i in 1:n], y[i] <= side - t * radii[i])
    @constraint(model, [i in 1:n, j in (i+1):n],
        (x[i] - x[j])^2 + (y[i] - y[j])^2 >= (t * (radii[i] + radii[j]))^2)
    @objective(model, Max, t)

    rng = Xoshiro(1)
    for _ in 1:nb_starts
        set_start_value.(x, side .* rand(rng, n))
        set_start_value.(y, side .* rand(rng, n))
        set_start_value(t, 0.1)
        optimize!(model)
        if is_solved_and_feasible(model) && value(t) >= 1 - SCALE_TOL
            return collect(zip(value.(x), value.(y)))
        end
    end
    return nothing
end

# ── Proving that there is none ────────────────────────────────────────────────

# The region that may hold the center of a circle.
struct Box
    xlo::Float64
    xhi::Float64
    ylo::Float64
    yhi::Float64
end

is_empty(b::Box) = b.xlo > b.xhi || b.ylo > b.yhi
width(b::Box) = max(b.xhi - b.xlo, b.yhi - b.ylo)

"""
    is_proved_impossible(radii, side, max_boxes) -> Bool

Split the square into boxes, one per center, until every combination of boxes
is ruled out. `false` means that the search stopped after `max_boxes`, or that
it reached boxes too small to split: it proves nothing.
"""
function is_proved_impossible(radii, side, max_boxes)
    radii = sort(radii; rev=true)
    boxes = [Box(r, side - r, r, side - r) for r in radii]
    # Mirroring the square puts the center of the first circle in its lower
    # left quarter.
    boxes[1] = Box(radii[1], side / 2, radii[1], side / 2)
    margin = PROOF_MARGIN * side
    stack = [boxes]
    explored = 0
    while !isempty(stack)
        explored += 1
        boxes = pop!(stack)
        if shrink!(boxes, radii, margin)
            k = argmax(width.(boxes))
            if explored >= max_boxes || width(boxes[k]) < 1e-6 * side
                return false
            end
            for half in halves(boxes[k])
                child = copy(boxes)
                child[k] = half
                push!(stack, child)
            end
        end
    end
    return true
end

function halves(b::Box)
    if b.xhi - b.xlo >= b.yhi - b.ylo
        mid = (b.xlo + b.xhi) / 2
        return (Box(b.xlo, mid, b.ylo, b.yhi), Box(mid, b.xhi, b.ylo, b.yhi))
    end
    mid = (b.ylo + b.yhi) / 2
    return (Box(b.xlo, b.xhi, b.ylo, mid), Box(b.xlo, b.xhi, mid, b.yhi))
end

# Cut from each box the places too close to every point of another box, until
# nothing moves much. `margin` is taken off each distance. Returns false when a box becomes empty.
function shrink!(boxes, radii, margin)
    moved = true
    while moved
        moved = false
        for i in eachindex(boxes), j in eachindex(boxes)
            if i != j
                old = boxes[i]
                new = cut_forbidden(old, boxes[j], radii[i] + radii[j] - margin)
                if i > 1 && radii[i] == radii[i-1]
                    # Equal circles are interchangeable: number them from left to right.
                    new = Box(max(new.xlo, boxes[i-1].xlo), new.xhi, new.ylo, new.yhi)
                end
                if i < length(boxes) && radii[i] == radii[i+1]
                    new = Box(new.xlo, min(new.xhi, boxes[i+1].xhi), new.ylo, new.yhi)
                end
                if is_empty(new)
                    return false
                end
                boxes[i] = new
                moved |= perimeter(new) < 0.9 * perimeter(old)
            end
        end
    end
    return true
end

perimeter(b::Box) = (b.xhi - b.xlo) + (b.yhi - b.ylo)

# `b` without the side strips whose points are all closer than `distance` to
# all the points of `other`.
function cut_forbidden(b::Box, other::Box, distance)
    xlo, xhi = trim(b.xlo, b.xhi, b.ylo, b.yhi, other.xlo, other.xhi, other.ylo, other.yhi, distance)
    if xlo > xhi
        return Box(xlo, xhi, b.ylo, b.yhi)
    end
    ylo, yhi = trim(b.ylo, b.yhi, xlo, xhi, other.ylo, other.yhi, other.xlo, other.xhi, distance)
    return Box(xlo, xhi, ylo, yhi)
end

# Trim the interval [lo, hi] of one axis. [from, to] is the part of that axis
# where the whole strip, as high as the box, is too close to `other`.
function trim(lo, hi, across_lo, across_hi, other_lo, other_hi, other_across_lo, other_across_hi, distance)
    gap = max(across_hi - other_across_lo, other_across_hi - across_lo)
    if gap >= distance
        return lo, hi
    end
    reach = sqrt(distance^2 - gap^2)
    from, to = other_hi - reach, other_lo + reach
    if from < lo && hi < to
        return Inf, -Inf
    elseif from < lo < to
        return to, hi
    elseif from < hi < to
        return lo, from
    end
    return lo, hi
end
