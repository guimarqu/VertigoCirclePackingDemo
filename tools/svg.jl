# Draw the bins side by side, five per row, each circle labelled with its number.

const BIN_PIXELS = 200
const GAP_PIXELS = 20
const BINS_PER_ROW = 5

"""
    write_svg(path, inst, bins)

Write the bins, vectors of `PlacedCircle`, to the SVG file `path`.
"""
function write_svg(path, inst, bins)
    scale = BIN_PIXELS / inst.L
    step = BIN_PIXELS + GAP_PIXELS
    nb_rows = cld(length(bins), BINS_PER_ROW)
    width = GAP_PIXELS + step * min(length(bins), BINS_PER_ROW)
    height = GAP_PIXELS + step * nb_rows
    open(path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$width" height="$height" font-family="Inclusive Sans, sans-serif" font-size="14">""")
        println(io, """<rect width="$width" height="$height" fill="#FFFFFF"/>""")
        for (k, bin) in enumerate(bins)
            row, column = divrem(k - 1, BINS_PER_ROW)
            left, top = GAP_PIXELS + step * column, GAP_PIXELS + step * row
            println(io, """<rect x="$left" y="$top" width="$BIN_PIXELS" height="$BIN_PIXELS" fill="#F8FAFC" stroke="#00224C" stroke-width="2"/>""")
            for c in bin
                cx, cy = left + scale * c.x, top + scale * c.y
                println(io, """<circle cx="$cx" cy="$cy" r="$(scale * inst.r[c.id])" fill="#E0F2FE" stroke="#00B8FF"/>""")
                println(io, """<text x="$cx" y="$cy" fill="#00224C" text-anchor="middle" dominant-baseline="central">$(c.id)</text>""")
            end
        end
        println(io, "</svg>")
    end
end
