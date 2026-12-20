# Compare the placement oracle with the largest radius for which n equal circles fit in the
# unit square, as published on Packomania (set `csq` of instances/bks.csv). Just below that
# radius the circles must be packed, and the proof must not call them impossible. Above it,
# they must never be packed when the radius is proved optimal.
#
#   julia --project=. tools/check_oracle.jl [MAX_N]      default: 9
include("../geometry/packing.jl")
include("read_bks.jl")

function check_oracle(max_n)
    best_radius = read_bks("csq")
    ok = true
    for n in 2:max_n
        (; value, is_optimal) = best_radius["csq_" * lpad(n, 2, '0')]
        above = is_optimal ? (impossible, undecided) : (packed, impossible, undecided)
        for (factor, accepted) in [
            0.999 => (packed,), 1.001 => above, 1.02 => above, 1.05 => above
        ]
            elapsed = @elapsed result = pack_circles(fill(factor * value, n), 1.0)
            good = result.verdict in accepted
            ok &= good
            println("n=$n  radius x $(rpad(factor, 5))  ", rpad(result.verdict, 10),
                "  ", lpad(round(elapsed; digits = 2), 6), " s  ", good ? "ok" : "WRONG")
        end
        good = !is_proved_impossible(fill(0.999 * value, n), 1.0, MAX_BOXES)
        ok &= good
        println("n=$n  radius x 0.999  no false proof  ", good ? "ok" : "WRONG")
    end
    return ok
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(check_oracle(isempty(ARGS) ? 9 : parse(Int, ARGS[1])) ? 0 : 1)
end
