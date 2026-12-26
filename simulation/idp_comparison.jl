# SPDX-License-Identifier: GPL-3.0-or-later AND MIT
# Copyright (c) 2026 Michael Millard. The IDP limiter settings are from Trixi.jl v0.18.3
# examples/structured_2d_dgsem/elixir_mhd_orszag_tang_sc_subcell.jl (MIT License, see NOTICE.md).
#
# Hennemann-Gassner blending against subcell IDP limiting on the Orszag-Tang vortex.
#
#   julia --project --threads=8 simulation/idp_comparison.jl             # all cases
#   julia --project --threads=8 simulation/idp_comparison.jl idp_amr     # selected cases
#
# The two methods differ only in the limiter. IDP needs Trixi's own SSPRK33 and the
# local-symmetric Powell term, so both use them; the Hennemann-Gassner runs here are therefore
# slower than the RDPK3Sp35 runs of run_study.jl.

include(joinpath(@__DIR__, "orszag_tang.jl"))

const IDP_CASES = Dict(
    "hg_uniform_l7"  => (limiter = :hg,  amr = false, samples = 1),
    "idp_uniform_l7" => (limiter = :idp, amr = false, samples = 1),
    "hg_amr"         => (limiter = :hg,  amr = true,  samples = 3),
    "idp_amr"        => (limiter = :idp, amr = true,  samples = 3),
)

# The subcell FV scheme keeps rho and p positive in a forward Euler step up to CFL 1/3.
const CFL_IDP = 0.3

"""Zhang-Shu limiter as a stage callback of `SimpleSSPRK33`."""
struct ZhangShuStageCallback{L}
    limiter!::L
end
(c::ZhangShuStageCallback)(u_ode, integrator, stage) =
    c.limiter!(u_ode, integrator, integrator.p, integrator.t)
Trixi.init_callback(::ZhangShuStageCallback, semi) = nothing
Trixi.finalize_callback(::ZhangShuStageCallback, semi) = nothing

"""
    setup_idp(; limiter, amr, tend = 3.1, outdir)

Build the ODE problem and callbacks of one case. The mesh is uniform at the finest AMR level or
adapted as in the baseline run. Only the solution at `tend` is written.
"""
function setup_idp(; limiter, amr, tend = 3.1, outdir)
    equations = IdealGlmMhdEquations2D(GAMMA)
    surface_flux = (fv_surface_flux(DISSIPATION_DEFAULT),
                    flux_nonconservative_powell_local_symmetric)
    volume_flux = (flux_hindenlang_gassner, flux_nonconservative_powell_local_symmetric)
    basis = LobattoLegendreBasis(3)
    zhang_shu! = PositivityPreservingLimiterZhangShu(thresholds = (5.0e-6, 5.0e-6),
                                                     variables = (Trixi.density, pressure))
    if limiter === :idp
        # rho and p stay above 0.9 times their value in the low-order FV update
        limiter_idp = SubcellLimiterIDP(equations, basis;
                                        positivity_variables_cons = ["rho"],
                                        positivity_variables_nonlinear = [pressure],
                                        positivity_correction_factor = 0.9,
                                        max_iterations_newton = 20)
        volume_integral = VolumeIntegralSubcellLimiting(limiter_idp;
                                                        volume_flux_dg = volume_flux,
                                                        volume_flux_fv = surface_flux)
        stage_callbacks = (SubcellLimiterIDPCorrection(),)
    else
        indicator_sc = IndicatorHennemannGassner(equations, basis,
                                                 alpha_max = 0.5,
                                                 alpha_min = 0.001,
                                                 alpha_smooth = true,
                                                 variable = density_pressure)
        volume_integral = VolumeIntegralShockCapturingHG(indicator_sc;
                                                         volume_flux_dg = volume_flux,
                                                         volume_flux_fv = surface_flux)
        stage_callbacks = (ZhangShuStageCallback(zhang_shu!),)
    end
    solver = DGSEM(basis, surface_flux, volume_integral)

    mesh = TreeMesh((0.0, 0.0), (L_DOMAIN, L_DOMAIN),
                    initial_refinement_level = amr ? AMR_LEVELS.base : AMR_LEVELS.max,
                    periodicity = true)
    semi = SemidiscretizationHyperbolic(mesh, equations, initial_condition_orszag_tang, solver;
                                        boundary_conditions = boundary_condition_periodic)
    ode = semidiscretize(semi, (0.0, tend))

    history_t = Float64[0.0]
    history_n = Int[Trixi.nelements(solver, semi.cache)]
    record_elements = DiscreteCallback((u, t, integrator) -> true,
                                       integrator -> begin
                                           push!(history_t, integrator.t)
                                           push!(history_n, Trixi.nelements(solver, semi.cache))
                                           nothing
                                       end,
                                       save_positions = (false, false))
    save_solution = SaveSolutionCallback(dt = tend,
                                         save_initial_solution = false,
                                         save_final_solution = true,
                                         output_directory = outdir,
                                         solution_variables = cons2prim)
    cbs = Any[]
    if amr
        amr_indicator = IndicatorLöhner(semi, variable = density_pressure)
        amr_controller = ControllerThreeLevel(semi, amr_indicator,
                                              base_level = AMR_LEVELS.base,
                                              med_level = AMR_LEVELS.med,
                                              med_threshold = AMR_THRESHOLDS.med,
                                              max_level = AMR_LEVELS.max,
                                              max_threshold = AMR_THRESHOLDS.max)
        push!(cbs, AMRCallback(semi, amr_controller,
                               interval = AMR_INTERVAL,
                               adapt_initial_condition = true,
                               adapt_initial_condition_only_refine = true,
                               limiter! = zhang_shu!))
    end
    push!(cbs, record_elements, save_solution, StepsizeCallback(cfl = CFL_IDP),
          GlmSpeedCallback(glm_scale = 0.5, cfl = CFL_IDP))
    return (; ode, callbacks = CallbackSet(cbs...), stage_callbacks, history_t, history_n)
end

idp_solve(ode, callbacks, stage_callbacks) =
    Trixi.solve(ode, Trixi.SimpleSSPRK33(; stage_callbacks);
                dt = 1, # overwritten by the stepsize_callback
                ode_default_options()..., callback = callbacks)

"""
    run_idp(name; limiter, amr, samples)

Solve one case `samples` times, rebuilding the problem each time because AMR mutates the mesh, and
write the solve times and mesh size to `results/name/metadata.toml`.
"""
function run_idp(name; limiter, amr, samples)
    rundir = joinpath(RESULTS_DIR, name)
    rm(rundir; force = true, recursive = true)
    outdir = mkpath(joinpath(rundir, "out"))

    warmup = setup_idp(; limiter, amr, tend = 0.02, outdir = mktempdir())
    idp_solve(warmup.ode, warmup.callbacks, warmup.stage_callbacks)

    times = Float64[]
    local s
    for _ in 1:samples
        s = setup_idp(; limiter, amr, outdir)
        push!(times, @elapsed idp_solve(s.ode, s.callbacks, s.stage_callbacks))
    end

    meta = Dict("run" => Dict("name" => name, "date" => string(now()),
                              "solve_times_s" => times,
                              "steps" => length(s.history_t) - 1,
                              "threads" => Threads.nthreads(),
                              "cpu" => Sys.cpu_info()[1].model,
                              "julia_version" => string(VERSION),
                              "trixi_version" => string(pkgversion(Trixi))),
                "numerics" => Dict("limiter" => string(limiter), "amr" => amr, "cfl" => CFL_IDP,
                                   "integrator" => "SimpleSSPRK33"),
                "elements" => Dict("mean" => time_mean(s.history_t, s.history_n)))
    open(io -> TOML.print(io, meta; sorted = true), joinpath(rundir, "metadata.toml"), "w")
    println("[$name] $(length(s.history_t) - 1) steps, solve times $(round.(times, digits = 1)) s")
end

function main(args)
    names = isempty(args) ? sort(collect(keys(IDP_CASES))) : args
    for n in names
        haskey(IDP_CASES, n) || error("unknown case $n; cases: $(sort(collect(keys(IDP_CASES))))")
    end
    for n in names
        run_idp(n; IDP_CASES[n]...)
    end
end

main(ARGS)
