# Shared figure style. Line colours are from Paul Tol's colourblind-safe "muted" set, chosen for
# contrast rather than in Tol's order; line style or marker is a redundant cue for greyscale.

using CairoMakie

const INK = colorant"#191919"
const INK2 = colorant"#5f6368"
const RULE = colorant"#c4c7cc"
const GRIDC = colorant"#ececec"

const CASE_COLOR = Dict("baseline" => colorant"#cc6677", "uniform_l6" => colorant"#332288",
                        "uniform_l7" => colorant"#44aa99", "pluto" => colorant"#999933",
                        "reference_l8" => INK)
const AMR_LEVELS_LABEL = "5–7"   # must match AMR_LEVELS in simulation/orszag_tang.jl
const CASE_LABEL = Dict("baseline" => "AMR, levels $AMR_LEVELS_LABEL", "uniform_l6" => "uniform level 6",
                        "uniform_l7" => "uniform level 7", "reference_l8" => "uniform level 8",
                        "pluto" => "PLUTO")
const REF_CASE = "reference_l8"   # numerical reference for all error measurements
"""Scheme name for figure titles, from the run's metadata."""
function scheme_label(case)
    num = meta(case)["numerics"]
    es = num["dissipation"] == "matrix_hybrid" ? "entropy-stable " : ""
    return "$(es)DGSEM p = $(num["polydeg"])"
end
const FIELD_CASES = ["weak_field", "baseline", "strong_field"]
const FIELD_FACTOR = Dict("weak_field" => 0.5, "baseline" => 1.0, "strong_field" => 2.0)
const FIELD_COLOR = Dict("weak_field" => colorant"#117733", "baseline" => CASE_COLOR["baseline"],
                         "strong_field" => colorant"#332288")
const FIELD_STYLE = Dict("weak_field" => :dash, "baseline" => :solid, "strong_field" => :dashdot)

const FIG_WIDTH = 900
const L_DOM = 2pi   # must match L_DOMAIN in simulation/orszag_tang.jl

project_theme() = Theme(
    fontsize = 14, textcolor = INK, backgroundcolor = :white,
    figure_padding = (6, 14, 6, 10),
    Axis = (titlealign = :left, titlesize = 15, titlefont = :bold, titlegap = 10,
            titlecolor = INK,
            xlabelcolor = INK2, ylabelcolor = INK2, xlabelsize = 13, ylabelsize = 13,
            xticklabelcolor = INK2, yticklabelcolor = INK2,
            xticklabelsize = 12, yticklabelsize = 12,
            xgridcolor = GRIDC, ygridcolor = GRIDC, xminorgridvisible = false,
            topspinevisible = false, rightspinevisible = false,
            leftspinecolor = RULE, bottomspinecolor = RULE,
            xtickcolor = RULE, ytickcolor = RULE, xticksize = 4, yticksize = 4,
            xminorticksvisible = false, yminorticksvisible = false),
    Colorbar = (labelcolor = INK2, labelsize = 13, ticklabelcolor = INK2, ticklabelsize = 12,
                tickcolor = RULE, spinewidth = 0, size = 12, minorticksvisible = false),
    Legend = (framevisible = false, labelcolor = INK, labelsize = 13, patchsize = (22, 10),
              rowgap = 2, colgap = 14, padding = (0, 0, 0, 0)),
    Lines = (linewidth = 2.2,),
    Scatter = (markersize = 13, strokecolor = :white, strokewidth = 1.5),
)

function map_axis(pos; title = "", kw...)
    ax = Axis(pos; title, aspect = DataAspect(), kw...)
    hidedecorations!(ax)
    for s in (:left, :right, :top, :bottom)
        setproperty!(ax, Symbol(s, :spinevisible), true)
        setproperty!(ax, Symbol(s, :spinecolor), RULE)
    end
    limits!(ax, 0, L_DOM, 0, L_DOM)
    return ax
end

"""Square first `n` columns, so a colourbar in the same row matches the map height."""
function square_maps!(layout, n)
    for k in 1:n
        colsize!(layout, k, Aspect(1, 1.0))
    end
end

function save_figure(path, fig)
    mkpath(dirname(path))
    save(path, fig; px_per_unit = 2)
    println("wrote $(relpath(path, ROOT))")
end
