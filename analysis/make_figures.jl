# Analysis, figures and animation from the native Trixi output in results/<case>/out.
#
#   julia --project --threads=8 analysis/make_figures.jl                 # everything
#   julia --project --threads=8 analysis/make_figures.jl pluto field     # selected parts
#   julia --project --threads=8 analysis/make_figures.jl preview [i]     # one animation frame
#   julia --project analysis/make_figures.jl manifest                    # re-pin the PLUTO data

include(joinpath(@__DIR__, "dgio.jl"))
include(joinpath(@__DIR__, "pluto.jl"))
include(joinpath(@__DIR__, "theme.jl"))
include(joinpath(@__DIR__, "figures.jl"))
include(joinpath(@__DIR__, "animate.jl"))

const PARTS = ["sanity", "reference", "pluto", "efficiency", "field", "idp", "anim"]

function main(args)
    set_theme!(project_theme())
    if !isempty(args) && args[1] == "preview"
        return animate(preview = true, frame = length(args) > 1 ? parse(Int, args[2]) : 0)
    end
    if args == ["manifest"]
        return write_pluto_manifest()
    end
    parts = isempty(args) ? PARTS : args
    for p in parts
        p in PARTS || error("unknown part '$p'; choose from $PARTS, 'preview' or 'manifest'")
    end
    "sanity" in parts && sanity()
    "reference" in parts && (fetch_pluto(); describe_pluto(); check_normalisation())
    "pluto" in parts && pluto_comparison()
    "efficiency" in parts && efficiency()
    "field" in parts && field_study()
    "idp" in parts && (fetch_pluto(); idp_comparison())
    "anim" in parts && animate()
end

main(ARGS)
