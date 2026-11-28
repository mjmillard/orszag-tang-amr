# Run one or more Orszag-Tang cases.
#
#   julia --project --threads=8 simulation/run_study.jl baseline
#   julia --project --threads=8 simulation/run_study.jl uniform_l6 uniform_l7 --force
#
# Completed cases are skipped unless --force. A short in-process warmup keeps compilation
# out of the recorded solve time.

include(joinpath(@__DIR__, "orszag_tang.jl"))
include(joinpath(@__DIR__, "cases.jl"))

function is_complete(name)
    f = joinpath(RESULTS_DIR, name, "metadata.toml")
    isfile(f) && get(get(TOML.parsefile(f), "run", Dict()), "completed", false)
end

function main(args)
    force = "--force" in args
    names = filter(a -> !startswith(a, "--"), args)
    isempty(names) && error("usage: run_study.jl CASE [CASE...] [--force]; cases: $(sort(collect(keys(CASES))))")
    for n in names
        haskey(CASES, n) || error("unknown case $n")
    end

    warmed = Set{Bool}()  # AMR / non-AMR code paths compile separately
    for n in names
        if is_complete(n) && !force
            println("[$n] already complete, skipping (use --force to rerun)")
            continue
        end
        c = CASES[n]
        if !(c.amr in warmed)
            println("[warmup] amr = $(c.amr)")
            run_ot(; name = "_warmup", amr = c.amr, level = c.amr ? AMR_LEVELS.base : 4,
                      tend = 0.01, nsaves = 2, resultsdir = joinpath(tempdir(), "mhd_ot_warmup"), quiet = true)
            push!(warmed, c.amr)
        end
        println("[$n] running $(c)  threads = $(Threads.nthreads())")
        run_ot(; name = n, c...)
    end
end

main(ARGS)
