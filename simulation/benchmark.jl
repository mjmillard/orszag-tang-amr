# Wall-clock timing of the efficiency-study cases with BenchmarkTools.
#
#   julia --project --threads=8 simulation/benchmark.jl
#
# Times the solve only, with the callbacks that shape the step sequence (`output = false`), so
# each sample takes the same steps as the case's main run; the step count is checked against its
# metadata.toml. The problem is rebuilt in `setup` for every sample because AMR mutates the mesh.
# Results: results/timing.toml.

using BenchmarkTools, TOML, Dates
include(joinpath(@__DIR__, "orszag_tang.jl"))
include(joinpath(@__DIR__, "cases.jl"))

const TIMED = ["baseline", "uniform_l6", "uniform_l7", "reference_l8"]
# the slow uniform solves get fewer samples to bound the total time
const SAMPLES = Dict("baseline" => 5, "uniform_l6" => 5, "uniform_l7" => 3, "reference_l8" => 1)
median_of(v) = (w = sort(v); n = length(w); isodd(n) ? w[(n + 1) ÷ 2] : (w[n ÷ 2] + w[n ÷ 2 + 1]) / 2)

results = Dict{String, Any}()
for name in TIMED
    c = CASES[name]
    s = setup_ot(; c..., tend = 0.05, output = false)
    ot_solve(s.ode, s.callbacks, s.stage_limiter!)
    main_steps = TOML.parsefile(joinpath(RESULTS_DIR, name, "metadata.toml"))["run"]["accepted_steps"]
    println("[$name] warm; benchmarking $(SAMPLES[name]) samples")

    nsamples = SAMPLES[name]
    last_sol = Ref{Any}(nothing)
    b = @benchmark ($last_sol[] = ot_solve(s.ode, s.callbacks, s.stage_limiter!)) setup=(s = setup_ot(; $c..., output = false)) evals=1 samples=nsamples seconds=1e5
    nsteps = last_sol[].stats.naccept
    last_sol[].t[end] ≈ c.tend || error("[$name] timed run ended at $(last_sol[].t[end])")
    nsteps == main_steps ||
        error("[$name] timed run takes $nsteps steps, main run $main_steps: not the same solve")
    t = b.times ./ 1e9
    results[name] = Dict("amr" => c.amr, "level" => c.level, "nsaves" => c.nsaves,
                         "samples" => length(t), "times_s" => t, "min_s" => minimum(t),
                         "median_s" => median_of(t), "max_s" => maximum(t),
                         "accepted_steps" => nsteps,
                         "allocs" => b.allocs, "memory_bytes" => b.memory)
    println("[$name] $nsteps accepted steps (= main run)")
    println("[$name] min $(round(minimum(t), digits = 3)) s  median $(round(median_of(t), digits = 3)) s")
end

meta = Dict("date" => string(now()), "threads" => Threads.nthreads(),
            "cpu" => Sys.cpu_info()[1].model, "julia_version" => string(VERSION),
            "trixi_version" => string(pkgversion(Trixi)),
            "benchmarktools_version" => string(pkgversion(BenchmarkTools)),
            "policy" => "solve only (setup excluded), same step sequence as the main run " *
                        "(snapshot stop times kept, no output), after warmup, evals=1")
out = joinpath(RESULTS_DIR, "timing.toml")
open(io -> TOML.print(io, Dict("meta" => meta, "cases" => results); sorted = true), out, "w")
println("wrote results/timing.toml")
