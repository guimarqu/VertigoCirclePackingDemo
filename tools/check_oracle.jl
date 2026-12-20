# Check the placement oracle against the largest radius for which n equal
# circles fit in the unit square, as published by E. Specht on Packomania
# (http://packomania.com). Just below that radius the circles must be packed,
# and the proof must not call them impossible. Above it, they must never be
# packed.
#
#   julia --project=. tools/check_oracle.jl
include("../geometry/packing.jl")

const BEST_RADIUS = [
    2 => 0.292893, 3 => 0.254333, 4 => 0.250000, 5 => 0.207106,
    6 => 0.187680, 7 => 0.174457, 8 => 0.170540, 9 => 0.166666,
]

function check_oracle()
    ok = true
    for (n, r) in BEST_RADIUS, (factor, accepted) in [
        0.999 => (packed,), 1.001 => (impossible, undecided),
        1.02 => (impossible, undecided), 1.05 => (impossible, undecided),
    ]
        elapsed = @elapsed result = pack_circles(fill(factor * r, n), 1.0)
        good = result.verdict in accepted
        ok &= good
        println("n=$n  radius x $(rpad(factor, 5))  ", rpad(result.verdict, 10),
            "  ", lpad(round(elapsed; digits=2), 6), " s  ", good ? "ok" : "WRONG")
    end
    for (n, r) in BEST_RADIUS
        good = !is_proved_impossible(fill(0.999 * r, n), 1.0, MAX_BOXES)
        ok &= good
        println("n=$n  radius x 0.999  no false proof  ", good ? "ok" : "WRONG")
    end
    return ok
end

exit(check_oracle() ? 0 : 1)
