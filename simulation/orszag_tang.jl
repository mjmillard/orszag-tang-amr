# SPDX-License-Identifier: GPL-3.0-or-later AND MIT
# Modifications Copyright (c) 2026 Michael Millard (GPL-3.0-or-later); the upstream Trixi.jl
# portions remain under the MIT License (see NOTICE.md).
#
# Adapted from Trixi.jl v0.18.3 examples/tree_2d_dgsem/elixir_mhd_orszag_tang.jl
# https://github.com/trixi-framework/Trixi.jl/blob/v0.18.3/examples/tree_2d_dgsem/elixir_mhd_orszag_tang.jl
# (MIT License, Copyright (c) 2020-present The Trixi.jl Authors).
# Unchanged from upstream: GLM-MHD with Powell term, degree 3, HG shock capturing, CFL 1.25,
# GLM scale 0.5. Changed:
#   * PLUTO normalisation (data/README.md): upstream's flow with x, t scaled by 2pi, rho, p by
#     gamma^2 and B by gamma; PLUTO t = 3.1 is upstream t = 0.4934,
#   * surface and subcell FV flux flux_derigs_etal + DissipationMatrixGLM (upstream LLF);
#     volume flux flux_hindenlang_gassner (upstream flux_central),
#   * AMR: IndicatorLöhner, levels 5/6/7, thresholds 0.03/0.08, every 10 steps (upstream
#     IndicatorHennemannGassner, levels 4/6, threshold 0.01, every 6 steps),
#   * RDPK3Sp35 with fixed CFL-controlled steps (upstream CarpenterKennedy2N54),
#   * Zhang-Shu positivity limiter after every stage and in the AMR step,
#   * snapshots at fixed time intervals, each a solver stop, so the step sequence depends on
#     the snapshot cadence (timed runs keep the same stops); run wrapped in `run_ot`, with
#     extra analysis quantities and run metadata.

using OrdinaryDiffEqLowStorageRK
using Trixi
using Printf, TOML, Dates
include(joinpath(@__DIR__, "matrix_dissipation.jl"))

const GAMMA = 5 / 3
const RHO0, P0 = 25 / 9, 5 / 3   # PLUTO normalisation (gamma^2, gamma)
const B0 = 1.0                   # B = B0 (-sin y, sin 2x)
const L_DOMAIN = 2pi
const CFL_DEFAULT = 1.25
# surface and subcell FV flux: :llf (upstream) or :matrix_hybrid (matrix_dissipation.jl)
const DISSIPATION_DEFAULT = :matrix_hybrid

function fv_surface_flux(dissipation::Symbol)
    dissipation === :llf && return FluxLaxFriedrichs(max_abs_speed_naive)
    dissipation === :matrix_hybrid &&
        return FluxPlusDissipation(flux_derigs_etal, DissipationMatrixGLM())
    throw(ArgumentError("unknown dissipation $dissipation"))
end

const AMR_LEVELS = (base = 5, med = 6, max = 7)
const AMR_THRESHOLDS = (med = 0.03, max = 0.08)
const AMR_INTERVAL = 10
const RESULTS_DIR = normpath(joinpath(@__DIR__, "..", "results"))

"""
    CountingLimiter(limiter)

Counts, before each call, the elements with a node below the limiter thresholds: per stage,
per AMR step, and during initial-condition adaptation (where Trixi re-applies the exact initial
condition after each pass). In an AMR step Trixi limits only the new elements but the scan
covers the whole mesh, so AMR counts are an upper bound. The serial scan is inside production
wall times; benchmark.jl uses the bare limiter.
"""
struct CountingLimiter{L}
    limiter::L
    stage_elements::Base.RefValue{Int}
    stage_calls::Base.RefValue{Int}
    amr_elements::Base.RefValue{Int}
    amr_calls::Base.RefValue{Int}        # two per AMR step: refine, coarsen
    ic_amr_elements::Base.RefValue{Int}
end
CountingLimiter(limiter) = CountingLimiter(limiter, Ref(0), Ref(0), Ref(0), Ref(0), Ref(0))

function count_inadmissible(u, equations, solver, cache, thresholds)
    n = 0
    for element in eachelement(solver, cache)
        bad = false
        for j in eachnode(solver), i in eachnode(solver)
            v = Trixi.get_node_vars(u, equations, solver, i, j, element)
            bad |= Trixi.density(v, equations) < thresholds[1] ||
                   pressure(v, equations) < thresholds[2]
        end
        n += bad
    end
    return n
end

function (c::CountingLimiter)(u_ode, integrator, semi, t)
    _, equations, solver, cache = Trixi.mesh_equations_solver_cache(semi)
    u = Trixi.wrap_array(u_ode, semi)
    c.stage_elements[] += count_inadmissible(u, equations, solver, cache, c.limiter.thresholds)
    c.stage_calls[] += 1
    return c.limiter(u_ode, integrator, semi, t)
end

function (c::CountingLimiter)(u, mesh, equations, solver, cache, args...)
    n = count_inadmissible(u, equations, solver, cache, c.limiter.thresholds)
    if c.stage_calls[] == 0
        c.ic_amr_elements[] += n
    else
        c.amr_elements[] += n
        c.amr_calls[] += 1
    end
    return c.limiter(u, mesh, equations, solver, cache, args...)
end

"""
    initial_condition_orszag_tang(x, t, equations::IdealGlmMhdEquations2D; bfactor = 1)

PLUTO's normalisation (Test_Problems/MHD/Orszag_Tang): magnetic pressure |B|^2 / 2.
`bfactor` scales B0 only; rho, p and v are unchanged.
"""
function initial_condition_orszag_tang(x, t, equations::IdealGlmMhdEquations2D; bfactor = 1)
    RealT = eltype(x)
    b = convert(RealT, bfactor * B0)
    rho = convert(RealT, RHO0)
    v1 = -sin(x[2])
    v2 = sin(x[1])
    v3 = 0
    p = convert(RealT, P0)
    B1 = -b * sin(x[2])
    B2 = b * sin(2 * x[1])
    B3 = 0
    psi = 0
    return prim2cons(SVector(rho, v1, v2, v3, p, B1, B2, B3, psi), equations)
end

"""
    setup_ot(; amr = true, level = 3, bfactor = 1.0, tend = 3.1, output = true,
                nsaves = 75, outdir = "", quiet = false, cfl = CFL_DEFAULT,
                final_only = false, dissipation = DISSIPATION_DEFAULT,
                amr_levels = AMR_LEVELS, amr_thresholds = AMR_THRESHOLDS)

Build the semidiscretization, ODE problem and callbacks of one case without solving. With
AMR, `level` must equal `amr_levels.base`. `output = false` keeps only the callbacks that
shape the step sequence (AMR, step size, GLM speed, snapshot stops), for timing runs.
`final_only = true` writes only the t = tend snapshot but keeps all `nsaves` stops.
"""
function setup_ot(; amr = true, level = 3, bfactor = 1.0, tend = 3.1, output = true,
                     nsaves = 75, outdir = "", quiet = false, cfl = CFL_DEFAULT,
                     final_only = false, dissipation = DISSIPATION_DEFAULT,
                     amr_levels = AMR_LEVELS, amr_thresholds = AMR_THRESHOLDS)
    amr && level != amr_levels.base &&
        throw(ArgumentError("AMR runs use base level $(amr_levels.base); got level = $level"))
    equations = IdealGlmMhdEquations2D(GAMMA)
    initial_condition = (x, t, eq) -> initial_condition_orszag_tang(x, t, eq; bfactor = bfactor)

    surface_flux = (fv_surface_flux(dissipation), flux_nonconservative_powell)
    volume_flux = (flux_hindenlang_gassner, flux_nonconservative_powell)
    polydeg = 3
    basis = LobattoLegendreBasis(polydeg)
    # Trixi's shock capturing: Hennemann et al. (2021), https://doi.org/10.1016/j.jcp.2020.109935;
    # Powell terms in the subcell FV: Rueda-Ramirez et al. (2021), https://doi.org/10.1016/j.jcp.2021.110580
    indicator_sc = IndicatorHennemannGassner(equations, basis,
                                             alpha_max = 0.5,
                                             alpha_min = 0.001,
                                             alpha_smooth = true,
                                             variable = density_pressure)
    volume_integral = VolumeIntegralShockCapturingHG(indicator_sc;
                                                     volume_flux_dg = volume_flux,
                                                     volume_flux_fv = surface_flux)
    solver = DGSEM(basis, surface_flux, volume_integral)

    coordinates_min = (0.0, 0.0)
    coordinates_max = (L_DOMAIN, L_DOMAIN)
    base_level = amr ? amr_levels.base : level
    mesh = TreeMesh(coordinates_min, coordinates_max,
                    initial_refinement_level = base_level,
                    periodicity = true)

    semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition, solver;
                                        boundary_conditions = boundary_condition_periodic)

    tspan = (0.0, tend)
    ode = semidiscretize(semi, tspan)

    summary_callback = SummaryCallback()

    analysis_interval = 20
    analysis_callback = AnalysisCallback(semi, interval = analysis_interval,
                                         save_analysis = true,
                                         output_directory = outdir,
                                         extra_analysis_errors = (:l2_divb, :linf_divb,
                                                                  :conservation_error),
                                         # the default integrals include the entropy rate
                                         # int w . du/dt (column dsdu_ut)
                                         extra_analysis_integrals = (entropy, energy_total,
                                                                     energy_kinetic,
                                                                     energy_internal,
                                                                     energy_magnetic))

    alive_callback = AliveCallback(analysis_interval = quiet ? 0 : 100)

    save_solution = SaveSolutionCallback(dt = final_only ? tend : tend / (nsaves - 1),
                                         save_initial_solution = !final_only,
                                         save_final_solution = true,
                                         output_directory = outdir,
                                         solution_variables = cons2prim)

    # Trixi's Zhang-Shu limiter (Zhang & Shu 2011, https://doi.org/10.1098/rspa.2011.0153).
    # Thermal pressure is concave in u for rho > 0, so density is limited first. Thresholds
    # are far below the solution's minima (PLUTO at t = 3.1: rho >= 1.05, p >= 0.32): a safety net.
    stage_limiter! = PositivityPreservingLimiterZhangShu(thresholds = (5.0e-6, 5.0e-6),
                                                         variables = (Trixi.density, pressure))
    output && (stage_limiter! = CountingLimiter(stage_limiter!))

    stepsize_callback = StepsizeCallback(cfl = cfl)
    glm_speed_callback = GlmSpeedCallback(glm_scale = 0.5, cfl = cfl)

    history_t = Float64[0.0]
    history_n = Int[0]
    record_elements = DiscreteCallback((u, t, integrator) -> true,
                                       integrator -> begin
                                           s = integrator.p
                                           push!(history_t, integrator.t)
                                           push!(history_n, Trixi.nelements(s.solver, s.cache))
                                           u_modified!(integrator, false)
                                       end,
                                       save_positions = (false, false))

    # AMR precedes analysis and saving (upstream: after) so the t = 0 output is on the adapted
    # mesh; both only read the solution. SummaryCallback stays first so its timers include the
    # initial adaptation.
    cbs = output ? Any[summary_callback] : Any[]
    if amr
        # Trixi's IndicatorLöhner: Löhner (1987), https://doi.org/10.1016/0045-7825(87)90098-3
        amr_indicator = IndicatorLöhner(semi, variable = density_pressure)
        amr_controller = ControllerThreeLevel(semi, amr_indicator,
                                              base_level = amr_levels.base,
                                              med_level = amr_levels.med,
                                              med_threshold = amr_thresholds.med,
                                              max_level = amr_levels.max,
                                              max_threshold = amr_thresholds.max)
        amr_callback = AMRCallback(semi, amr_controller,
                                   interval = AMR_INTERVAL,
                                   adapt_initial_condition = true,
                                   adapt_initial_condition_only_refine = true,
                                   limiter! = stage_limiter!)
        push!(cbs, amr_callback)
    end
    output && push!(cbs, analysis_callback, alive_callback)
    # the stops of SaveSolutionCallback(dt = tend / (nsaves - 1)), without I/O
    snapshot_stops = Trixi.PeriodicCallback(integrator -> u_modified!(integrator, false),
                                            tend / (nsaves - 1),
                                            save_positions = (false, false))
    if output
        push!(cbs, save_solution, stepsize_callback, glm_speed_callback, record_elements)
        final_only && push!(cbs, snapshot_stops)
    else
        push!(cbs, snapshot_stops, stepsize_callback, glm_speed_callback)
    end
    callbacks = CallbackSet(cbs...)
    return (; semi, ode, callbacks, summary_callback, history_t, history_n, polydeg,
            base_level, cfl, equations, stage_limiter!)
end

"""
    time_mean(t, n)

Time average of the element count: entry `k` is the mesh used on [t[k], t[k+1]].
"""
time_mean(t, n) = sum(diff(t) .* n[1:(end - 1)]) / (t[end] - t[1])

"""
    ot_solve(ode, callbacks, stage_limiter!)

RDPK3Sp35 (Ranocha, Dalcin, Parsani, Ketcheson, Commun. Appl. Math. Comput. 4 (2022)
1191-1228) with CFL-controlled steps (`adaptive = false`): GlmSpeedCallback derives c_h from
the step, and the step sequence stays deterministic for timing runs.
"""
ot_solve(ode, callbacks, stage_limiter!) =
    solve(ode, RDPK3Sp35(; stage_limiter!, thread = Trixi.Threaded());
          adaptive = false,
          dt = 1, # solve needs some value here but it will be overwritten by the stepsize_callback
          ode_default_options()..., callback = callbacks)

"""
    run_ot(; name, amr = true, level = 3, bfactor = 1.0, tend = 3.1, nsaves = 75,
              resultsdir = RESULTS_DIR, quiet = false, cfl = CFL_DEFAULT, final_only = false,
              dissipation = DISSIPATION_DEFAULT, amr_levels = AMR_LEVELS,
              amr_thresholds = AMR_THRESHOLDS)

Run one case with output to `resultsdir/name/out`: `nsaves` equally spaced snapshots including
t = 0 and t = tend, or only the last with `final_only = true`.
"""
function run_ot(; name, amr = true, level = 3, bfactor = 1.0, tend = 3.1, nsaves = 75,
                   resultsdir = RESULTS_DIR, quiet = false, cfl = CFL_DEFAULT, final_only = false,
                   dissipation = DISSIPATION_DEFAULT, amr_levels = AMR_LEVELS,
                   amr_thresholds = AMR_THRESHOLDS)
    rundir = joinpath(resultsdir, name)
    outdir = joinpath(rundir, "out")
    # invalidate the previous run first, so an interrupted run is never taken as complete
    for f in ("metadata.toml", "element_history.csv")
        rm(joinpath(rundir, f); force = true)
    end
    rm(outdir; force = true, recursive = true)
    mkpath(outdir)
    (; semi, ode, callbacks, summary_callback, history_t, history_n, polydeg, base_level,
     cfl, equations, stage_limiter!) = setup_ot(; amr, level, bfactor, tend, output = true,
                                                   nsaves, outdir, quiet, cfl, final_only,
                                                   dissipation, amr_levels, amr_thresholds)

    walltime = @elapsed sol = ot_solve(ode, callbacks, stage_limiter!)
    quiet || summary_callback()

    # replace the placeholder with the (adapted) mesh used for the first step
    history_n[1] = length(history_n) > 1 ? history_n[2] : Trixi.nelements(semi.solver, semi.cache)

    u = Trixi.wrap_array(sol.u[end], semi)
    nvar = nvariables(equations)
    U = reshape(u, nvar, :)
    rho_min, p_min = Inf, Inf
    for j in axes(U, 2)
        prim = cons2prim(SVector{nvar}(view(U, :, j)), equations)
        rho_min = min(rho_min, prim[1])
        p_min = min(p_min, prim[5])
    end
    nsolfiles = count(f -> startswith(f, "solution_") && endswith(f, ".h5"), readdir(outdir))
    checks = Dict("retcode" => string(sol.retcode),
                  "t_final" => sol.t[end],
                  "reached_tend" => isapprox(sol.t[end], tend; rtol = 1e-12),
                  "all_finite" => all(isfinite, U),
                  "rho_min" => rho_min,
                  "p_min" => p_min,
                  "positive_rho_p" => rho_min > 0 && p_min > 0,
                  "limiter_stage_calls" => stage_limiter!.stage_calls[],
                  "limiter_stage_elements_limited" => stage_limiter!.stage_elements[],
                  "limiter_amr_invocations" => stage_limiter!.amr_calls[],
                  "limiter_amr_inadmissible_elements_scanned" => stage_limiter!.amr_elements[],
                  "limiter_ic_adaptation_inadmissible_elements_scanned" => stage_limiter!.ic_amr_elements[],
                  "n_solution_files" => nsolfiles,
                  "expected_solution_files" => final_only ? 1 : nsaves)
    ok = Trixi.SciMLBase.successful_retcode(sol) && checks["reached_tend"] &&
         checks["all_finite"] && checks["positive_rho_p"] && nsolfiles >= (final_only ? 1 : nsaves)
    checks["passed"] = ok

    open(joinpath(rundir, "element_history.csv"), "w") do io
        println(io, "t,n_elements,n_dofs_per_var")
        for (t, n) in zip(history_t, history_n)
            @printf(io, "%.10e,%d,%d\n", t, n, n * (polydeg + 1)^2)
        end
    end
    nsteps = length(history_t) - 1
    B_case = bfactor * B0
    meta = Dict("run" => Dict("name" => name, "completed" => ok,
                              "date" => string(now()), "walltime_solve_s" => walltime,
                              "accepted_steps" => nsteps,
                              "threads" => Threads.nthreads(),
                              "julia_version" => string(VERSION),
                              "trixi_version" => string(pkgversion(Trixi)),
                              "ordinarydiffeqlowstoragerk_version" => string(pkgversion(OrdinaryDiffEqLowStorageRK))),
                "physics" => Dict("gamma" => GAMMA, "bfactor" => bfactor, "B0_case" => B_case,
                                  "rho0" => RHO0, "p0" => P0, "domain_length" => L_DOMAIN,
                                  # at the field maximum |B| = B0
                                  "beta0" => 2 * P0 / B_case^2,
                                  "tend" => tend),
                "numerics" => Dict("polydeg" => polydeg, "amr" => amr,
                                   "initial_refinement_level" => base_level,
                                   "amr_base_level" => base_level,
                                   "amr_med_level" => amr ? amr_levels.med : base_level,
                                   "amr_max_level" => amr ? amr_levels.max : base_level,
                                   "amr_med_threshold" => amr ? amr_thresholds.med : 0.0,
                                   "amr_max_threshold" => amr ? amr_thresholds.max : 0.0,
                                   "amr_interval" => amr ? AMR_INTERVAL : 0,
                                   "amr_indicator" => amr ? "IndicatorLöhner(density_pressure, f_wave = 0.2)" : "",
                                   "cfl" => cfl, "glm_scale" => 0.5,
                                   "integrator" => "RDPK3Sp35 (adaptive=false, CFL-controlled steps)",
                                   "stage_limiter" => "PositivityPreservingLimiterZhangShu(thresholds=(5e-6, 5e-6), variables=(density, pressure)); also AMR limiter!",
                                   "dissipation" => string(dissipation),
                                   "surface_flux" => "$(fv_surface_flux(dissipation)), flux_nonconservative_powell",
                                   "volume_flux" => "flux_hindenlang_gassner, flux_nonconservative_powell",
                                   "shock_capturing" => "IndicatorHennemannGassner(alpha_max=0.5, alpha_min=0.001, alpha_smooth=true, density_pressure)"),
                "elements" => Dict("final" => history_n[end],
                                   "mean" => time_mean(history_t, history_n),
                                   "peak" => maximum(history_n),
                                   "final_dofs_per_var" => history_n[end] * (polydeg + 1)^2),
                "output" => Dict("nsaves" => nsaves, "save_dt" => tend / (nsaves - 1),
                                 "final_only" => final_only,
                                 "directory" => relpath(outdir, normpath(joinpath(@__DIR__, "..")))),
                "checks" => checks)
    open(io -> TOML.print(io, meta; sorted = true), joinpath(rundir, "metadata.toml"), "w")

    println(ok ? "[$name] PASSED checks" : "[$name] FAILED checks: $checks")
    return (; sol, semi, meta)
end
