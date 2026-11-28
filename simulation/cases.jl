# Shared by run_study.jl and benchmark.jl. All full-length cases stop at the same 125 snapshot
# times (the step sequence depends on them); only the baseline writes every snapshot.

const CASES = Dict(
    "smoke"        => (amr = true,  level = 5, bfactor = 1.0, tend = 1.0, nsaves = 3),
    "baseline"     => (amr = true,  level = 5, bfactor = 1.0, tend = 3.1, nsaves = 125),
    "uniform_l6"   => (amr = false, level = 6, bfactor = 1.0, tend = 3.1, nsaves = 125, final_only = true),
    "uniform_l7"   => (amr = false, level = 7, bfactor = 1.0, tend = 3.1, nsaves = 125, final_only = true),
    "reference_l8" => (amr = false, level = 8, bfactor = 1.0, tend = 3.1, nsaves = 125, final_only = true),
    "weak_field"   => (amr = true,  level = 5, bfactor = 0.5, tend = 3.1, nsaves = 125, final_only = true),
    "strong_field" => (amr = true,  level = 5, bfactor = 2.0, tend = 3.1, nsaves = 125, final_only = true),
)
