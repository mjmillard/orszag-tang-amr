# Orszag–Tang Vortex: Adaptive MHD in Julia

A 2D ideal magnetohydrodynamics (MHD) simulation in Julia based on [Trixi.jl](https://github.com/trixi-framework/Trixi.jl)'s [Orszag–Tang vortex example](https://github.com/trixi-framework/Trixi.jl/blob/v0.18.3/examples/tree_2d_dgsem/elixir_mhd_orszag_tang.jl). This project adds a Julia port of FLUXO's matrix dissipation scheme and uses a Löhner indicator for adaptive mesh refinement (AMR).

**AMR halves solve time** (99.1 s to 49.1 s) using one-third of the mean degrees of freedom (DOFs). Density and pressure errors are about 6% higher than on a uniform mesh at the same finest resolution.

![Orszag–Tang vortex: density, thermal pressure, magnetic field strength and lines, and current density over the adaptive mesh](assets/orszag_tang.webp)

*Density, thermal pressure, magnetic field strength $`\lvert\mathbf{B}\rvert`$ with field lines, and current density $`J_z`$ from $`t = 0`$ to $`t = 3.1`$. Color limits are fixed throughout. Brighter mesh lines mark refinement boundaries. $`J_z`$ is shown on an $`\mathrm{asinh}`$ scale.*

## What I implemented

- Ported [FLUXO's nine-wave GLM-MHD matrix dissipation](https://github.com/project-fluxo/fluxo/blob/c7e0cc9b7fd4569dcab67bbb6e5a25c0a84859f1/src/equation/mhd/riemann.f90#L1287-L1622) from Fortran to Julia for element interfaces and subcell fluxes. I revised the Alfvén eigenvectors and the treatment of a degenerate wave configuration after checking the eigensystem numerically. [Implementation](simulation/matrix_dissipation.jl).
- Switched to Trixi's Löhner refinement indicator on the density-pressure product ($\rho p$) so the mesh refines as the flow steepens, before shocks form.
- Compared Hennemann–Gassner shock capturing with subcell IDP limiting on uniform and adaptive meshes. [Results](#comparison-with-idp-limiting).
- Wrote scripts to benchmark adaptive and uniform meshes, measure errors against a finer numerical solution, compare cell averages with PLUTO example data, and study the effect of initial magnetic field strength.

[Simulation code](simulation/) · [Analysis code](analysis/) · [Run metadata and results](results/)

## Adaptive mesh refinement

| Metric | Adaptive (levels 5–7) | Uniform (level 7) |
| --- | ---: | ---: |
| Mean DOFs per variable | 87k | 262k |
| Solve time | **49.1 s** | 99.1 s |
| Relative $L^2$ density error | 2.21% | 2.08% |
| Relative $L^2$ pressure error | 3.75% | 3.54% |

![Active element count and error against wall time for adaptive and uniform meshes](assets/efficiency.png)

Errors are relative to a uniform level-8 solution at $t = 3.1$, sampled on a $1024^2$ grid. [Solve times](simulation/benchmark.jl) are medians from runs on one machine with 8 threads (5 runs for AMR and 3 for uniform level 7).

<details>
<summary>Full benchmark results and choice of refinement indicator</summary>

| Case | Mean DOFs / variable | Steps | Solve time | Error $\rho$ | Error $p$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| AMR, levels 5/6/7 | 87k | 871 | 49.1 s | 0.0221 | 0.0375 |
| Uniform level 6 | 66k | 496 | 11.7 s | 0.052 | 0.084 |
| Uniform level 7 | 262k | 989 | 99.1 s | 0.0208 | 0.0354 |
| Uniform level 8 (reference) | 1,049k | 1,904 | 704 s | — | — |

**Why Löhner?** Trixi's original example refines using the Hennemann–Gassner indicator, which measures energy in the highest polynomial modes. In my initial runs, the indicator stayed near its floor until shocks formed. The mesh was too coarse while the flow was steepening, and AMR was no more accurate than a uniform mesh one level coarser. The Löhner indicator picks up the steepening earlier.

**AMR settings.** Trixi's three-level controller uses levels 5/6/7 and thresholds of 0.03/0.08, adapting every 10 time steps. I chose the thresholds in an exploratory sweep one mesh level coarser (not included) and did not retune them. The finest adaptive elements are the same size as uniform level 7 elements.

**Measurements.** Errors are computed from exact DG point values. BenchmarkTools replays the production step sequence without I/O. Level 8 was timed only once.

**Why a 2× speedup with 3× fewer DOFs?** An adaptive element-step costs about 1.7× as much as a uniform one because of adaptation, mortars, and greater use of the subcell blend. Without local time stepping, every element also takes the finest level's time step.

</details>

## Numerical method

The solver uses a degree-3 discontinuous Galerkin spectral element method (DGSEM) with GLM divergence cleaning, the Powell term, an entropy-conserving volume flux, and Hennemann–Gassner DG/subcell finite-volume (FV) shock capturing. Matrix dissipation damps each of the nine GLM-MHD waves at its own speed. Across large jumps in $\rho p$, the wave speeds blend toward a common local Lax–Friedrichs (LLF)-like speed.

The full [solver configuration](simulation/orszag_tang.jl) is in the repository. The [recorded semi-discrete entropy rates](results/sanity_summary.csv) were negative at every sampled step, but this does not establish entropy stability of the full adaptive scheme. The positivity limiter never activated.

<details>
<summary>Initial conditions, fluxes, and implementation details</summary>

- **Initial conditions:** Periodic domain $[0, 2\pi]^2$, $\gamma = 5/3$, $\rho = 25/9$, $p = 5/3$, $\mathbf{v} = (-\sin y, \sin x)$, and $\mathbf{B} = B_0(-\sin y, \sin 2x)$ with $B_0 = 1$. The simulation runs to $t = 3.1$. I use PLUTO's normalization so no rescaling is needed for the comparison. Trixi's original example uses $[0, 1]^2$.
- **Numerical fluxes:** `flux_hindenlang_gassner` in the volume and `flux_derigs_etal` with the matrix dissipation term $-\tfrac{1}{2}\hat{R}\lvert\hat{\Lambda}\rvert\hat{T}\hat{R}^{\mathsf{T}}(w_R - w_L)$ at element interfaces and in the subcell FV flux.
- **Hybrid dissipation:** As in FLUXO, $\lvert\lambda_k\rvert\to(1-\phi)\lvert\lambda_k\rvert+\phi(\lvert v_n\rvert+c_f)$, where $\phi=\sqrt{\lvert 1-r\rvert/(1+r)}$ and $r=p_R\rho_R/(p_L\rho_L)$. The target uses the mean-state fast magnetosonic speed $c_f$ and excludes the divergence-cleaning speed $c_h$, so it is not quite LLF.
- **Changes from FLUXO:** The velocity and energy rows of the Alfvén eigenvectors include $\mathrm{sgn}(B_n)$. At the triple-umbilic point, $\alpha_f = 1$ and $\alpha_s = 0$ instead of both being zero. Both changes came out of numerical checks of $A\hat{R}=\hat{R}\Lambda$ and $\hat{R}\hat{T}\hat{R}^{\mathsf{T}}=\partial u/\partial w$ (check scripts not included).
- **Entropy:** The matrix dissipation produces entropy for positive $\hat{T}$ and non-negative wave weights. This result applies to the dissipation term, not the full adaptive discretization.
- **Time integration:** RDPK3Sp35 at CFL 1.25 with a Zhang–Shu positivity limiter as a fallback. Each run's `metadata.toml` records limiter activity.
- **Indicators:** Both indicators use Trixi's existing implementations ([Hennemann–Gassner](https://github.com/trixi-framework/Trixi.jl/blob/v0.18.3/src/solvers/dgsem/indicators.jl#L28-L53) for shock capturing and [Löhner](https://github.com/trixi-framework/Trixi.jl/blob/v0.18.3/src/solvers/dgsem/indicators.jl#L182-L204) for AMR).

</details>

## Comparison with IDP limiting

I compared the Hennemann–Gassner shock capturing with Trixi's subcell invariant domain preserving (IDP) limiting. Both blend the DG scheme with a subcell FV scheme. Hennemann–Gassner blends whole elements, up to 50% FV, where its indicator detects a shock. IDP blends node by node, and only as much as needed to keep density and pressure above 90% of the FV solution. These are the settings of Trixi's [Orszag–Tang IDP example](https://github.com/trixi-framework/Trixi.jl/blob/v0.18.3/examples/structured_2d_dgsem/elixir_mhd_orszag_tang_sc_subcell.jl).

| Case | Error $\rho$ | Difference from PLUTO ($\rho$) | Solve time |
| --- | ---: | ---: | ---: |
| Uniform level 7, Hennemann–Gassner | 2.09% | 1.8% | 204 s |
| Uniform level 7, IDP | 1.77% | 2.6% | 750 s |
| AMR, Hennemann–Gassner | 2.15% | 1.8% | 109 s |
| AMR, IDP | 1.68% | 2.6% | 311 s |

![Density profile at t = 3.1 for both limiters on the adaptive mesh and the level 8 reference](assets/idp_comparison.png)

**IDP keeps finer detail but oscillates behind shocks**, and it takes about 3 times as long with AMR. In the profile, it captures the density peak near $x = 0.45$ that Hennemann–Gassner smooths out, but it oscillates just left of the shock near $x = 4.4$. IDP is closer to the level 8 solution and further from PLUTO.

Both methods use the same fluxes, SSPRK33 at CFL 0.3, and the Powell term that IDP requires, so the times are not comparable with the benchmark above. [Simulation code](simulation/idp_comparison.jl) · [Results](results/idp_comparison.csv)

## Comparison with PLUTO

At $t = 3.1$, the adaptive solution differs from [PLUTO](https://plutocode.ph.unito.it) 4.4 [example data](https://github.com/GiMattia/PyPLUTO/tree/36bfdc5261154a8d7a468ec3480ff2e01bb4a820/Examples/Test_Problems/MHD/Orszag_Tang) by **1.8% in density and 2.8% in pressure** (relative $L^2$ difference). I integrate the DG solution over the same $256^2$ finite-volume cells to compare cell averages.

![PLUTO and Trixi density and pressure, their differences, and profiles at t = 3.1](assets/pluto_comparison.png)

Shock locations and plateaus agree well. Most of the local difference is near shocks. PLUTO's normalization is inferred from the data and checked on loading, but the original solver settings are unknown. This is a comparison at one time, not a formal validation or convergence study.

[Full comparison results](results/pluto_comparison.csv) · [Data provenance](data/README.md)

<details>
<summary>Results by resolution</summary>

| Trixi run vs. PLUTO | Relative $L^2$ difference ($\rho$) | Relative $L^2$ difference ($p$) |
| --- | ---: | ---: |
| AMR, levels 5/6/7 | 1.8% | 2.8% |
| Uniform level 7 | 1.8% | 2.8% |
| Uniform level 8 | 2.2% | 4.1% |

Even a subcell shift in a shock's position can give order-one pointwise differences. Uniform level 8 actually differs more from PLUTO than level 7. One possible explanation is that level 8 resolves features that PLUTO's $256^2$ grid smears out, such as the pressure dip near $x = 0.5$ in the profiles. I have not tested this with a PLUTO resolution study.

The snapshot comes from [PyPLUTO's Orszag–Tang example](https://pypluto.readthedocs.io/en/stable/test02_ot.html) and is pinned by SHA-256. Its Riemann solver, reconstruction method, and divergence control are unknown.

</details>

<details>
<summary>Magnetic field-strength study</summary>

![Density at t = 3.1 for 0.5, 1 and 2 times the reference field, with magnetic and kinetic energy and active elements over time](assets/magnetic_field_study.png)

I reran the AMR case with the initial magnetic field scaled by 0.5 and 2 (initial plasma $\beta$ of 13.3 and 0.83). At $t = 3.1$, magnetic energy is 2.36×, 1.52×, and 0.81× its initial value for the weak, reference, and strong fields, respectively. The stretched field in the weak-field run forms thin sheets, and its magnetic energy amplification has not converged with resolution.

The strong-field run produces smaller, denser structures (maximum density of 8.8 vs. 4.7 in the weak-field run) and uses 1.65× as many active elements on average as the reference run. [Field-strength results](results/field_study_summary.csv).

</details>

<details>
<summary>Limitations</summary>

- Errors are measured against a finer numerical solution, not an exact solution. The PLUTO comparison covers one snapshot.
- The semi-discrete entropy argument does not cover Trixi's $L^2$ mortars, AMR projection, or time integration.
- The Powell formulation conserves total energy only approximately. Divergence cleaning controls $\nabla\cdot\mathbf{B}$ but does not eliminate it.
- The IDP comparison uses one set of limiter settings. Trixi's IDP limiting is not guaranteed to preserve the invariant domain at the hanging nodes of an adaptive mesh.
- The $\rho p$-based dissipation blend also acts across contact discontinuities with a density jump.
- The AMR thresholds were chosen for this problem. Timings are from one machine at one thread count.

</details>

## Reproduce the results

Use Julia 1.13.4 with the pinned `Manifest.toml`. To generate the animation, install `img2webp` and `anim_dump` from libwebp.

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. --threads=8 simulation/run_study.jl \
    smoke baseline uniform_l6 uniform_l7 reference_l8 weak_field strong_field
julia --project=. --threads=8 simulation/benchmark.jl
julia --project=. --threads=8 simulation/idp_comparison.jl
julia --project=. --threads=8 analysis/make_figures.jl
```

On my machine, the simulations take about 20 minutes and benchmarking takes another 40. The IDP comparison takes about 40 more. The analysis script downloads the PLUTO data. Completed simulation cases are skipped unless `--force` is passed. To run just part of the analysis, pass `sanity`, `reference`, `pluto`, `efficiency`, `field`, `idp`, or `anim` to `make_figures.jl`.

## License

[GPL-3.0-or-later](LICENSE). The matrix dissipation code is ported from FLUXO (GPL-3.0-or-later). The simulation setup is adapted from Trixi.jl v0.18.3 (MIT). See [NOTICE.md](NOTICE.md).
