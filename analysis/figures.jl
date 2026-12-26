# Summary CSVs and static figures. Errors vs the level-8 reference use exact DG point values on
# a common cell-centred grid; the PLUTO comparison uses Trixi cell averages over PLUTO's cells.

using DelimitedFiles, TOML, Statistics, Printf, LinearAlgebra

const RESULTS = joinpath(ROOT, "results")
const ASSETS = joinpath(ROOT, "assets")
const N_ERR, N_ERR_CHECK = 1024, 2048  # error grid, and a finer one as a check
const NQ_CELL = 4                     # Gauss-Legendre points per direction for PLUTO cell averages
const T_FINAL = 3.1
const Y_CUT = 0.3125 * 2pi            # profile cut

meta(case) = TOML.parsefile(joinpath(RESULTS, case, "metadata.toml"))

"""Trixi's analysis.dat of a run as name => column."""
function analysis_dat(case)
    path = joinpath(RESULTS, case, "out", "analysis.dat")
    names = split(readline(path))
    data = readdlm(path, Float64; skipstart = 1)
    return Dict(String(n) => data[:, i] for (i, n) in enumerate(names))
end

function element_history(case)
    d = readdlm(joinpath(RESULTS, case, "element_history.csv"), ',', Float64; skipstart = 1)
    return d[:, 1], d[:, 2]
end

"""Time average of a step-wise element count: entry k is the mesh used on [t[k], t[k+1]]."""
time_mean(t, n) = sum(diff(t) .* n[1:(end - 1)]) / (t[end] - t[1])

ndof_per_element(m) = (m["numerics"]["polydeg"] + 1)^2

function rel_l2(a, b)
    m = isfinite.(a) .& isfinite.(b)
    return norm(a[m] .- b[m]) / norm(b[m])
end

"""Write rows (vectors of name => value pairs) as CSV; columns in order of first appearance."""
function write_csv(path, rows)
    keys_ = String[]
    for r in rows, (k, _) in r
        k in keys_ || push!(keys_, k)
    end
    fmt(v) = v isa AbstractString && occursin(r"[,\"]", v) ? "\"$(replace(v, "\"" => "\"\""))\"" :
             v === nothing ? "" : string(v)
    open(path, "w") do io
        println(io, join(keys_, ","))
        for r in rows
            d = Dict(r)
            println(io, join((fmt(get(d, k, nothing)) for k in keys_), ","))
        end
    end
    println("wrote $(relpath(path, ROOT))")
end

function print_rows(rows)
    for r in rows
        println("  ", join((v isa AbstractFloat ? "$k=$(@sprintf("%.4g", v))" : "$k=$v"
                            for (k, v) in r), "  "))
    end
end

final_snapshot(case) = load_snapshot(last(snapshots(case))[2])

rel_l1(a, b) = sum(abs, a .- b) / sum(abs, b)
linf(a, b) = maximum(abs, a .- b)

function check_final(case, s)
    s.t == T_FINAL || error("$case: final time $(s.t), expected $T_FINAL")
    return s
end

"""Trixi cell averages over the cells with edges `xe` x `ye`, as arrays [ix, iy]."""
function cell_average(s::Snapshot, xe, ye, vars)
    xq, wq = Trixi.gauss_nodes_weights(NQ_CELL)
    nx, ny = length(xe) - 1, length(ye) - 1
    X = Array{Float64}(undef, NQ_CELL, NQ_CELL, nx, ny)
    Y = similar(X)
    for j in 1:ny, i in 1:nx, b in 1:NQ_CELL, a in 1:NQ_CELL
        X[a, b, i, j] = xe[i] + (xq[a] + 1) / 2 * (xe[i + 1] - xe[i])
        Y[a, b, i, j] = ye[j] + (xq[b] + 1) / 2 * (ye[j + 1] - ye[j])
    end
    f = evaluate(s, X, Y, vars)
    w = wq * wq' ./ 4
    return Dict(v => [sum(w .* view(f[v], :, :, i, j)) for i in 1:nx, j in 1:ny] for v in vars)
end

function sanity()
    rows = map(["smoke", "baseline", "uniform_l6", "uniform_l7", REF_CASE, "weak_field",
                "strong_field"]) do case
        m, ad = meta(case), analysis_dat(case)
        c = m["checks"]
        ["case" => case, "passed" => c["passed"], "retcode" => c["retcode"],
         "t_final" => c["t_final"], "all_finite" => c["all_finite"],
         "rho_min" => c["rho_min"], "p_min" => c["p_min"],
         "accepted_steps" => m["run"]["accepted_steps"],
         "limiter_stage_elements_limited" => c["limiter_stage_elements_limited"],
         "limiter_amr_inadmissible_elements_scanned" => c["limiter_amr_inadmissible_elements_scanned"],
         "l2_divb_final" => ad["l2_divb"][end], "l2_divb_max" => maximum(ad["l2_divb"]),
         "linf_divb_final" => ad["linf_divb"][end], "linf_divb_max" => maximum(ad["linf_divb"]),
         "mass_conservation_error_max" => maximum(abs, ad["cons_rho"]),
         "energy_conservation_error_max" => maximum(abs, ad["cons_rho_e_total"]),
         # skip t = 0: c_h is set by GlmSpeedCallback only after the first analysis (NaN)
         "entropy_rate_max" => maximum(ad["dsdu_ut"][2:end]),
         "entropy_change" => ad["entropy"][end] - ad["entropy"][1],
         "entropy_monotone" => all(<=(0), diff(ad["entropy"]))]
    end
    write_csv(joinpath(RESULTS, "sanity_summary.csv"), rows)
    print_rows(rows)
end

const PLUTO_RUNS = ["baseline", "uniform_l7", REF_CASE]
const RHO_CMAP, P_CMAP = :magma, :viridis
const DIFF_CMAP = Reverse(:RdBu)

function pluto_comparison(; runs = PLUTO_RUNS)
    fetch_pluto()
    ref = pluto_reference()
    vars = ("rho", "p")
    avg = Dict(r => cell_average(check_final(r, final_snapshot(r)), ref.xe, ref.ye, vars)
               for r in runs)
    println("PLUTO t = $(ref.t), Trixi t = $T_FINAL (exact match); ",
            "Trixi cell averages over the $(length(ref.xc))^2 PLUTO cells")
    pl = Dict("rho" => ref.rho, "p" => ref.p)
    metrics(a, b) = ["rel_l1_rho" => rel_l1(a["rho"], b["rho"]), "rel_l2_rho" => rel_l2(a["rho"], b["rho"]),
                     "linf_rho" => linf(a["rho"], b["rho"]),
                     "rel_l1_p" => rel_l1(a["p"], b["p"]), "rel_l2_p" => rel_l2(a["p"], b["p"]),
                     "linf_p" => linf(a["p"], b["p"])]
    note = "t=3.1; cell averages on PLUTO's 256x256 cells; cross-code differences"
    rows = [["compared" => "$r vs PLUTO", "denominator" => "PLUTO", metrics(avg[r], pl)...,
             "note" => note] for r in runs]
    if REF_CASE in runs
        for r in filter(!=(REF_CASE), runs)
            push!(rows, ["compared" => "$r vs $REF_CASE", "denominator" => REF_CASE,
                         metrics(avg[r], avg[REF_CASE])..., "note" => "t=3.1; same cells"])
        end
    end
    write_csv(joinpath(RESULTS, "pluto_comparison.csv"), rows)
    print_rows(rows)

    main = first(runs)
    fig = Figure(size = (FIG_WIDTH, 880))
    maps = fig[1, 1] = GridLayout()
    prof = fig[2, 1] = GridLayout()
    xe, ye = ref.xe, ref.ye
    for (k, (v, lab, cmap)) in enumerate((("rho", "density ρ", RHO_CMAP), ("p", "pressure p", P_CMAP)))
        lo = min(minimum(pl[v]), minimum(avg[main][v]))
        hi = max(maximum(pl[v]), maximum(avg[main][v]))
        d = avg[main][v] .- pl[v]
        dmax = maximum(abs, d)
        a1 = map_axis(maps[k, 1]; title = k == 1 ? "PLUTO 4.4 · 256²" : "")
        a2 = map_axis(maps[k, 2]; title = k == 1 ? "Trixi.jl · $(CASE_LABEL[main])" : "")
        a3 = map_axis(maps[k, 4]; title = k == 1 ? "Trixi − PLUTO" : "")
        heatmap!(a1, xe, ye, pl[v]; colormap = cmap, colorrange = (lo, hi))
        h = heatmap!(a2, xe, ye, avg[main][v]; colormap = cmap, colorrange = (lo, hi))
        hd = heatmap!(a3, xe, ye, d; colormap = DIFF_CMAP, colorrange = (-dmax, dmax))
        Colorbar(maps[k, 3], h; label = lab)
        Colorbar(maps[k, 5], hd; label = "Δ " * lab)
        hlines!(a1, [Y_CUT]; color = (:white, 0.8), linewidth = 1, linestyle = :dash)
    end
    for k in (1, 2, 4)
        colsize!(maps, k, Aspect(1, 1.0))
    end
    rowsize!(maps, 1, Fixed(238))
    rowsize!(maps, 2, Fixed(238))
    colgap!(maps, 8)
    colgap!(maps, 3, 18)
    rowgap!(maps, 8)

    j = argmin(abs.(ref.yc .- Y_CUT))
    style = Dict("pluto" => (linewidth = 3.2, linestyle = :solid),
                 "baseline" => (linewidth = 2.0, linestyle = :solid),
                 "uniform_l6" => (linewidth = 1.6, linestyle = :dashdot),
                 "uniform_l7" => (linewidth = 1.6, linestyle = :dot),
                 REF_CASE => (linewidth = 1.4, linestyle = :dash))
    shown = ["pluto"; runs]
    for (k, (v, lab)) in enumerate((("rho", "ρ"), ("p", "p")))
        ax = Axis(prof[2, k]; title = @sprintf("%s along y = %.3f", lab, ref.yc[j]),
                  xlabel = "x", ylabel = lab)
        for r in shown
            vals = r == "pluto" ? pl[v][:, j] : avg[r][v][:, j]
            lines!(ax, ref.xc, vals; color = CASE_COLOR[r], style[r]...)
        end
        xlims!(ax, 0, L_DOM)
    end
    Legend(prof[1, 1:2], [LineElement(color = CASE_COLOR[r]; style[r]...) for r in shown],
           [r == "pluto" ? "PLUTO" : "Trixi, " * CASE_LABEL[r] for r in shown];
           orientation = :horizontal, halign = :left, tellwidth = false)
    rowgap!(prof, 1, 8)
    colgap!(prof, 1, 30)
    rowgap!(fig.layout, 1, 24)
    save_figure(joinpath(ASSETS, "pluto_comparison.png"), fig)
end

const EFF_CASES = ["baseline", "uniform_l6", "uniform_l7"]

function efficiency()
    timing = TOML.parsefile(joinpath(RESULTS, "timing.toml"))
    ref = check_final(REF_CASE, final_snapshot(REF_CASE))
    errs = Dict{Tuple{String, Int}, NTuple{2, Float64}}()
    for n in (N_ERR, N_ERR_CHECK)
        fr, _ = sample(ref, n, ("rho", "p"))
        for case in EFF_CASES
            f, _ = sample(check_final(case, final_snapshot(case)), n, ("rho", "p"))
            errs[(case, n)] = (rel_l2(f["rho"], fr["rho"]), rel_l2(f["p"], fr["p"]))
        end
    end
    pluto_csv = joinpath(RESULTS, "pluto_comparison.csv")
    pluto = if !isfile(pluto_csv)
        @warn "$pluto_csv missing: run the 'pluto' part first; PLUTO column left empty"
        nothing
    else
        stale = [c for c in [EFF_CASES; REF_CASE] if mtime(joinpath(RESULTS, c, "metadata.toml")) > mtime(pluto_csv)]
        isempty(stale) || @warn "$pluto_csv is older than the runs $stale: rerun the 'pluto' part"
        readdlm(pluto_csv, ','; header = true)
    end
    pluto_l2(case) = begin
        pluto === nothing && return nothing
        d, h = pluto
        i = findfirst(==("$case vs PLUTO"), d[:, 1])
        i === nothing ? nothing : d[i, findfirst(==("rel_l2_rho"), vec(h))]
    end

    t_amr = timing["cases"]["baseline"]["median_s"]
    rows = map([EFF_CASES; REF_CASE]) do case
        m = meta(case)
        th, nh = element_history(case)
        nd = ndof_per_element(m)
        tc = timing["cases"][case]
        row = Pair{String, Any}["case" => case, "amr" => m["numerics"]["amr"],
                                "mean_elements" => time_mean(th, nh),
                                "peak_elements" => Int(maximum(nh)),
                                "final_elements" => Int(nh[end]),
                                "mean_dofs_per_var" => time_mean(th, nh) * nd,
                                "peak_dofs_per_var" => Int(maximum(nh)) * nd,
                                "accepted_steps" => m["run"]["accepted_steps"],
                                "bench_median_s" => tc["median_s"], "bench_min_s" => tc["min_s"],
                                "bench_max_s" => tc["max_s"], "bench_samples" => tc["samples"],
                                "bench_accepted_steps" => tc["accepted_steps"],
                                "time_over_amr" => tc["median_s"] / t_amr]
        if case in EFF_CASES
            e, e2 = errs[(case, N_ERR)], errs[(case, N_ERR_CHECK)]
            append!(row, ["rel_l2_rho_vs_ref" => e[1], "rel_l2_p_vs_ref" => e[2],
                          "rel_l2_rho_vs_ref_grid$N_ERR_CHECK" => e2[1],
                          "rel_l2_p_vs_ref_grid$N_ERR_CHECK" => e2[2]])
        end
        push!(row, "rel_l2_rho_vs_pluto" => pluto_l2(case))
        row
    end
    write_csv(joinpath(RESULTS, "efficiency_summary.csv"), rows)
    print_rows(rows)
    get_(case, k) = Dict(only(filter(r -> Dict(r)["case"] == case, rows)))[k]

    fig = Figure(size = (FIG_WIDTH, 400))
    a1 = Axis(fig[1, 1]; title = "Active elements", xlabel = "time t", ylabel = "elements",
              yscale = log10, yticks = ([300, 1000, 3000, 10000, 30000, 100000],
                                        ["300", "1k", "3k", "10k", "30k", "100k"]))
    for case in [EFF_CASES; REF_CASE]
        th, nh = element_history(case)
        ref_case = case == REF_CASE
        stairs!(a1, th, nh; step = :post, color = CASE_COLOR[case],
                linewidth = ref_case ? 1.4 : 2.2, linestyle = ref_case ? :dash : :solid)
        amr = case == "baseline"
        text!(a1, amr ? T_FINAL * 0.98 : T_FINAL * 0.02, amr ? 0.8 * minimum(nh[2:end]) : 1.12 * maximum(nh);
              text = CASE_LABEL[case] * (ref_case ? " (reference)" : ""), fontsize = 12,
              color = INK, align = amr ? (:right, :top) : (:left, :bottom))
    end
    xlims!(a1, 0, T_FINAL)
    nmin = minimum(minimum(element_history(c)[2][2:end]) for c in [EFF_CASES; REF_CASE])
    ylims!(a1, 0.55 * nmin, 2.2 * maximum(maximum(element_history(c)[2]) for c in [EFF_CASES; REF_CASE]))

    a2 = Axis(fig[1, 2]; title = "Error vs cost", xlabel = "wall time to t = 3.1 [s]",
              ylabel = "relative L2 error vs $(CASE_LABEL[REF_CASE])", xscale = log10, yscale = log10,
              xticks = [1, 2, 5, 10, 20, 50, 100, 200, 500],
              yticks = [0.005, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2])
    ts = Float64[]
    es = Float64[]
    for case in EFF_CASES
        t = get_(case, "bench_median_s")
        er, ep = get_(case, "rel_l2_rho_vs_ref"), get_(case, "rel_l2_p_vs_ref")
        append!(ts, t)
        append!(es, (er, ep))
        lines!(a2, [t, t], [ep, er]; color = (CASE_COLOR[case], 0.35), linewidth = 1.5)
        scatter!(a2, [t], [er]; color = CASE_COLOR[case], marker = :circle)
        scatter!(a2, [t], [ep]; color = CASE_COLOR[case], marker = :rect)
        amr = case == "baseline"   # nudged left to clear the uniform level 7 label
        text!(a2, t, max(er, ep); text = CASE_LABEL[case], offset = (amr ? -22 : 0, 10),
              align = (:center, :bottom), fontsize = 12, color = INK)
    end
    limits!(a2, minimum(ts) / 2, maximum(ts) * 2, minimum(es) / 1.8, maximum(es) * 2.2)
    axislegend(a2, [MarkerElement(marker = :circle, color = INK2, markersize = 10),
                    MarkerElement(marker = :rect, color = INK2, markersize = 10)],
               ["density ρ", "pressure p"]; position = :lb, labelsize = 12)
    colgap!(fig.layout, 1, 36)
    save_figure(joinpath(ASSETS, "efficiency.png"), fig)
end

function field_study()
    series, rows, fields = Dict{String, Any}(), Vector{Pair{String, Any}}[], Dict{String, Any}()
    nmap = 640
    for case in FIELD_CASES
        s = check_final(case, final_snapshot(case))
        f, c = sample(s, nmap, ("rho", "p", "B1", "B2"))
        fields[case] = (f = f, c = c, a = flux_function(f["B1"], f["B2"], c))
        ad, m = analysis_dat(case), meta(case)
        th, nh = element_history(case)
        series[case] = (ad = ad, th = th, nh = nh)
        push!(rows, ["case" => case, "bfactor" => FIELD_FACTOR[case],
                     "B0_case" => m["physics"]["B0_case"], "beta0" => m["physics"]["beta0"],
                     "emag0" => ad["e_magnetic"][1], "emag_final" => ad["e_magnetic"][end],
                     "emag_max" => maximum(ad["e_magnetic"]),
                     "ekin0" => ad["e_kinetic"][1], "ekin_final" => ad["e_kinetic"][end],
                     "rho_max_final" => maximum(f["rho"]), "rho_min_final" => minimum(f["rho"]),
                     "p_max_final" => maximum(f["p"]), "p_min_final" => minimum(f["p"]),
                     "accepted_steps" => m["run"]["accepted_steps"],
                     "mean_elements" => time_mean(th, nh), "peak_elements" => Int(maximum(nh))])
    end
    write_csv(joinpath(RESULTS, "field_study_summary.csv"), rows)
    print_rows(rows)

    fig = Figure(size = (FIG_WIDTH, 640))
    top = fig[1, 1] = GridLayout()
    bot = fig[3, 1] = GridLayout()
    lo = minimum(minimum(fields[c].f["rho"]) for c in FIELD_CASES)
    hi = maximum(maximum(fields[c].f["rho"]) for c in FIELD_CASES)
    hm = nothing
    for (k, case) in enumerate(FIELD_CASES)
        beta = Dict(rows[k])["beta0"]
        ax = map_axis(top[1, k]; title = @sprintf("%g B₀ · β₀ = %.2f", FIELD_FACTOR[case], beta))
        fl = fields[case]
        hm = heatmap!(ax, fl.c, fl.c, fl.f["rho"]; colormap = RHO_CMAP, colorrange = (lo, hi))
        contour!(ax, fl.c, fl.c, fl.a; levels = field_line_levels(FIELD_FACTOR[case] * 1.5, 14),
                 color = (:white, 0.45), linewidth = 0.6)
    end
    Colorbar(top[1, 4], hm; label = "density ρ at t = 3.1")
    square_maps!(top, 3)
    colgap!(top, 12)
    colgap!(top, 3, 10)

    b1 = Axis(bot[1, 1]; title = "Magnetic energy", ylabel = rich("E", subscript("mag"), "(t) / E", subscript("mag"), "(0)"))
    b2 = Axis(bot[1, 2]; title = "Kinetic energy", ylabel = rich("E", subscript("kin"), "(t) / E", subscript("kin"), "(0)"))
    b3 = Axis(bot[1, 3]; title = "Active elements", ylabel = "elements")
    for case in FIELD_CASES
        s, col, ls = series[case], FIELD_COLOR[case], FIELD_STYLE[case]
        lines!(b1, s.ad["time"], s.ad["e_magnetic"] ./ s.ad["e_magnetic"][1]; color = col, linestyle = ls)
        lines!(b2, s.ad["time"], s.ad["e_kinetic"] ./ s.ad["e_kinetic"][1]; color = col, linestyle = ls)
        stairs!(b3, s.th, s.nh; step = :post, color = col, linestyle = ls)
    end
    for ax in (b1, b2, b3)
        ax.xlabel = "time t"
        ax.xticks = 0:1:3
        xlims!(ax, 0, T_FINAL)
    end
    Legend(fig[2, 1], [LineElement(color = FIELD_COLOR[c], linestyle = FIELD_STYLE[c], linewidth = 3)
                       for c in FIELD_CASES],
           [@sprintf("%g B₀", FIELD_FACTOR[c]) for c in FIELD_CASES], "initial field";
           orientation = :horizontal, halign = :left, titleposition = :left,
           titlefont = :regular, titlecolor = INK2, titlesize = 13, tellwidth = false)
    colgap!(bot, 28)
    rowgap!(fig.layout, 1, 16)
    rowgap!(fig.layout, 2, 10)
    save_figure(joinpath(ASSETS, "magnetic_field_study.png"), fig)
end

function idp_comparison()
    ref, pluto = check_final(REF_CASE, final_snapshot(REF_CASE)), pluto_reference()
    fr, _ = sample(ref, N_ERR, ("rho", "p"))
    rows = map(["hg_uniform_l7", "idp_uniform_l7", "hg_amr", "idp_amr"]) do case
        s, m = check_final(case, final_snapshot(case)), meta(case)
        f, _ = sample(s, N_ERR, ("rho", "p"))
        avg = cell_average(s, pluto.xe, pluto.ye, ("rho", "p"))
        ["case" => case, "mean_elements" => m["elements"]["mean"], "steps" => m["run"]["steps"],
         "solve_median_s" => median(m["run"]["solve_times_s"]),
         "samples" => length(m["run"]["solve_times_s"]),
         "rel_l2_rho_vs_ref" => rel_l2(f["rho"], fr["rho"]),
         "rel_l2_p_vs_ref" => rel_l2(f["p"], fr["p"]),
         "rel_l2_rho_vs_pluto" => rel_l2(avg["rho"], pluto.rho),
         "rel_l2_p_vs_pluto" => rel_l2(avg["p"], pluto.p)]
    end
    write_csv(joinpath(RESULTS, "idp_comparison.csv"), rows)
    print_rows(rows)

    x = range(0, 2pi, 2001)[1:(end - 1)]
    fig = Figure(size = (FIG_WIDTH, 340))
    ax = Axis(fig[1, 1]; title = "Density at y = 0.3125 · 2π, t = 3.1", xlabel = "x", ylabel = "density ρ")
    for (case, label, color) in ((REF_CASE, "uniform level 8", INK),
                                 ("hg_amr", "AMR, Hennemann–Gassner", CASE_COLOR["uniform_l7"]),
                                 ("idp_amr", "AMR, IDP", CASE_COLOR["baseline"]))
        f = evaluate(final_snapshot(case), x, fill(Y_CUT, length(x)), ("rho",))
        lines!(ax, x, f["rho"]; color, label, linewidth = case == REF_CASE ? 1.2 : 1.8,
               linestyle = case == REF_CASE ? :dash : :solid)
    end
    xlims!(ax, 0, 2pi)
    Legend(fig[2, 1], ax; orientation = :horizontal, tellwidth = false)
    save_figure(joinpath(ASSETS, "idp_comparison.png"), fig)
end
