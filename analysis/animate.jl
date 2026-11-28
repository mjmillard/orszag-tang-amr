# README animation of the baseline run (ρ, p, |B| with field lines, J_z with the mesh), encoded
# as animated WebP with libwebp's img2webp. Colour limits are fixed over all snapshots.

using FFTW

const ANIM_RUN = "baseline"
const ANIM_N = 1024                # sampling grid per panel (also the FFT grid)
const PX = 1.5                     # pixels per layout unit
const NLINES = 14
const FRAME_MS = 70
const HOLD_FIRST_MS, HOLD_LAST_MS = 900, 2000
const SZ, GAPX, GAPY, MX = 430, 92, 118, 40   # panel size, gaps, side margin
const W = 2MX + 2SZ + GAPX
const YB, YT = 112, 96              # bottom of the lower panels, space above the upper ones
const H = YB + 2SZ + GAPY + YT
const WEBP_Q = 94
const WEBP_BUDGET_MB = 40

const BG, FG, FG2 = colorant"#0e1117", colorant"#e6e6e6", colorant"#9aa0a6"
const FRAME_RULE = colorant"#30363d"
const BMAG_CMAP = cgrad([colorant"#060d16", colorant"#14283c", colorant"#245f85",
                         colorant"#3a9aa8", colorant"#58c4ba", colorant"#c8f4ec"],
                        [0.0, 0.27, 0.52, 0.70, 0.85, 1.0])
const JZ_CMAP = cgrad([colorant"#A6ACFF", colorant"#646BD1", colorant"#373B77", colorant"#15171D",
                       colorant"#80501F", colorant"#E3A23D", colorant"#FFF0AE"])
const JZ_SCALE = 4.0                  # asinh knee, about the initial max |J_z| = 3 B0
const JZ_TICKS = [-100, -20, -4, 0, 4, 20, 100]
const MESH_COLOR = (colorant"#c9d1d9", 0.16)
const TRANSITION_COLOR = (colorant"#e6edf3", 0.42)  # boundaries between refinement levels
const MESH_LW = 0.35
const LINE_COLOR = (:white, 0.75)
const MONO = "DejaVu Sans Mono"

"""Spectral flux function A_z (B_x = dA/dy, B_y = -dA/dx) on the periodic sample grid, with
the mean field added explicitly and zero-mean gauge."""
function flux_function(bx, by, c)
    n = size(bx, 1)
    L = n * (c[2] - c[1])
    bxm, bym = mean(bx), mean(by)
    k = 2pi / L .* fftfreq(n, n)
    kx = [k[i] for i in 1:n, _ in 1:n]
    ky = [k[j] for _ in 1:n, j in 1:n]
    k2 = kx .^ 2 .+ ky .^ 2
    k2[1, 1] = 1
    ah = @. -(im * ky * $fft(bx - bxm) - im * kx * $fft(by - bym)) / k2
    ah[1, 1] = 0
    a = real.(ifft(ah)) .+ [bxm * y - bym * x for x in c, y in c]
    return a .- mean(a)
end

"""`n` contour levels evenly inside (-amax, amax). The initial A_z = B0 (cos y + cos 2x / 2)
spans [-1.5 B0, 1.5 B0], so `amax = 1.5 bfactor` keeps the same lines for every frame."""
field_line_levels(amax, n) = collect(range(-amax, amax, length = n + 2)[2:(end - 1)])

"""Sign check of `flux_function` on the final snapshot."""
function check_flux_function()
    s = load_snapshot(last(snapshots(ANIM_RUN))[2])
    f, c = sample(s, ANIM_N, ("B1", "B2"))
    a = flux_function(f["B1"], f["B2"], c)
    h = c[2] - c[1]
    in_ = 6:(ANIM_N - 5)
    dady = (a[in_, in_ .+ 1] .- a[in_, in_ .- 1]) ./ 2h
    dadx = (a[in_ .+ 1, in_] .- a[in_ .- 1, in_]) ./ 2h
    rx = cor(vec(dady), vec(f["B1"][in_, in_]))
    ry = cor(vec(-dadx), vec(f["B2"][in_, in_]))
    @printf("flux function check at t=%.3f: corr(dA/dy, Bx) = %.4f, corr(-dA/dx, By) = %.4f\n",
            s.t, rx, ry)
    min(rx, ry) > 0.95 || error("flux function does not reproduce the sampled field")
end

"""Colour limits over the nodal values of all snapshots; J_z is symmetric about zero."""
function global_ranges(snaps)
    lo, hi = fill(Inf, 3), fill(-Inf, 3)
    jmax = 0.0
    for (_, file) in snaps
        s = load_snapshot(file; vars = ("rho", "p", "B1", "B2", "B3"))
        for (k, a) in enumerate((s.u["rho"], s.u["p"], bmag(s.u)))
            lo[k], hi[k] = min(lo[k], minimum(a)), max(hi[k], maximum(a))
        end
        jmax = max(jmax, maximum(abs, current_density(s)))
    end
    r = [(lo[k], hi[k]) for k in 1:3]
    @printf("colour limits over %d snapshots: rho %.3f-%.3f, p %.3f-%.3f, |B| %.3f-%.3f, |Jz| <= %.1f\n",
            length(snaps), r[1]..., r[2]..., r[3]..., jmax)
    return (rho = r[1], p = r[2], b = (0.0, r[3][2]), jz = jmax)
end

jz_scaled(j) = asinh(j / JZ_SCALE)

"""Check J_z of the initial snapshot against the exact B0 (2 cos 2x + cos y)."""
function check_current_density()
    s = load_snapshot(first(snapshots(ANIM_RUN))[2]; vars = ("B1", "B2"))
    if s.t != 0
        @printf("current density check skipped: first snapshot is at t=%.3f, not t=0\n", s.t)
        return
    end
    with_current(s)
    f, c = sample(s, 256, ("Jz",))
    b0 = meta(ANIM_RUN)["physics"]["bfactor"]
    err = maximum(abs(f["Jz"][i, j] - b0 * (2cos(2x) + cos(y))) for (i, x) in enumerate(c), (j, y) in enumerate(c))
    @printf("current density check at t=%.3f: max |Jz - exact| = %.1e\n", s.t, err)
    err < 1e-2 * b0 || error("J_z of the initial state does not match the exact current")
end

"""Element boundaries as (ordinary, level-transition) segment lists. Transitions are drawn from
the finer side. Domain-boundary sides are always ordinary, since their periodic neighbour is
not adjacent on the locator grid."""
function mesh_segments(s::Snapshot)
    nf = size(s.locator, 1)
    plain = Set{NTuple{4, Float64}}()
    trans = NTuple{4, Float64}[]
    for e in 1:nelements(s)
        h = s.width[e] / 2
        a, b, c, d = s.xc[e] - h, s.yc[e] - h, s.xc[e] + h, s.yc[e] + h
        i0 = round(Int, (a - s.x0) / s.L * nf) + 1
        j0 = round(Int, (b - s.y0) / s.L * nf) + 1
        k = round(Int, s.width[e] / s.L * nf)
        sides = (((a, b, c, b), (i0, j0 - 1)), ((a, d, c, d), (i0, j0 + k)),
                 ((a, b, a, d), (i0 - 1, j0)), ((c, b, c, d), (i0 + k, j0)))
        for (seg, (i, j)) in sides
            if !(1 <= i <= nf && 1 <= j <= nf)
                push!(plain, round.(seg, digits = 12))
                continue
            end
            ln = s.level[s.locator[i, j]]
            if ln == s.level[e]
                push!(plain, round.(seg, digits = 12))
            elseif ln < s.level[e]
                push!(trans, seg)
            end
        end
    end
    to_segments(v) = [Point2f(q[1], q[2]) => Point2f(q[3], q[4]) for q in v]
    return to_segments(collect(plain)), to_segments(trans)
end

function frame_axis(fig, x, y, s)
    ax = Axis(fig; bbox = BBox(x, x + s, y, y + s), backgroundcolor = BG, aspect = DataAspect())
    hidedecorations!(ax)
    for side in (:left, :right, :top, :bottom)
        setproperty!(ax, Symbol(side, :spinevisible), true)
        setproperty!(ax, Symbol(side, :spinecolor), FRAME_RULE)
    end
    ax.spinewidth = 0.8
    limits!(ax, 0, L_DOM, 0, L_DOM)
    return ax
end

function frame_colorbar(fig, x, y, s, plt, label; kw...)
    Colorbar(fig, plt; bbox = BBox(x, x + s, y, y + 9), vertical = false, flipaxis = false,
             label, labelcolor = FG, labelsize = 14, ticklabelcolor = FG2,
             ticklabelsize = 12, tickcolor = FG2, ticksize = 3, spinewidth = 0,
             labelpadding = 4, ticklabelpad = 2, kw...)
end

function panel_title(fig, x, y, s, text)
    text!(fig.scene, Point2f(x + s / 2, y + s + 10); text, space = :pixel,
          align = (:center, :bottom), color = FG, fontsize = 16, font = :bold)
end

function render_frame(path, s::Snapshot, rng)
    with_current(s)
    f, c = sample(s, ANIM_N, ("rho", "p", "B1", "B2", "B3", "Jz"))
    a = flux_function(f["B1"], f["B2"], c)
    nel = nelements(s)
    m = meta(ANIM_RUN)
    bfactor = m["physics"]["bfactor"]

    fig = Figure(size = (W, H), backgroundcolor = BG, figure_padding = 0)
    x1, x2 = MX, MX + SZ + GAPX
    y1, y2 = YB + SZ + GAPY, YB          # upper and lower row bottoms
    ybar(y) = y - 22

    a1 = frame_axis(fig, x1, y1, SZ)
    h1 = heatmap!(a1, c, c, f["rho"]; colormap = :magma, colorrange = rng.rho)
    frame_colorbar(fig, x1, ybar(y1), SZ, h1, L"density $\rho$")
    panel_title(fig, x1, y1, SZ, "Density")

    a2 = frame_axis(fig, x2, y1, SZ)
    h2 = heatmap!(a2, c, c, f["p"]; colormap = :viridis, colorrange = rng.p)
    frame_colorbar(fig, x2, ybar(y1), SZ, h2, L"thermal pressure $p$")
    panel_title(fig, x2, y1, SZ, "Thermal pressure")

    a3 = frame_axis(fig, x1, y2, SZ)
    h3 = heatmap!(a3, c, c, bmag(f); colormap = BMAG_CMAP, colorrange = rng.b)
    contour!(a3, c, c, a; levels = field_line_levels(1.5 * bfactor, NLINES), color = LINE_COLOR,
             linewidth = 0.9)
    frame_colorbar(fig, x1, ybar(y2), SZ, h3, L"field strength $\vert\mathbf{B}\vert$ with field lines")
    panel_title(fig, x1, y2, SZ, "Magnetic field lines")

    a4 = frame_axis(fig, x2, y2, SZ)
    jl = jz_scaled(rng.jz)
    h4 = heatmap!(a4, c, c, jz_scaled.(f["Jz"]); colormap = JZ_CMAP, colorrange = (-jl, jl))
    plain, trans = mesh_segments(s)
    linesegments!(a4, plain; color = MESH_COLOR, linewidth = MESH_LW)
    linesegments!(a4, trans; color = TRANSITION_COLOR, linewidth = MESH_LW)
    ticks = filter(t -> abs(t) <= rng.jz, JZ_TICKS)
    frame_colorbar(fig, x2, ybar(y2), SZ, h4,
                   L"current density $J_z$ ($\mathrm{asinh}$ scale) with DG elements";
                   ticks = (jz_scaled.(ticks), replace.(string.(ticks), "-" => "−")))
    panel_title(fig, x2, y2, SZ, "Current density & adaptive mesh")

    sc = fig.scene
    yf = 22
    text!(sc, Point2f(x1, yf); text = Makie.LaTeXStrings.LaTeXString(@sprintf("\$t = %.3f\$", s.t)), space = :pixel,
          align = (:left, :center), color = FG, fontsize = 16)
    text!(sc, Point2f(W / 2, H - 26); text = "Orszag–Tang vortex", space = :pixel,
          align = (:center, :center), color = FG, fontsize = 20, font = :bold)
    scheme = replace(scheme_label(ANIM_RUN), r"p = (\d+)" => s"$p = \1$")
    text!(sc, Point2f(W / 2, H - 50); text = Makie.LaTeXStrings.LaTeXString("Trixi.jl  ·  $scheme  ·  AMR levels $AMR_LEVELS_LABEL"),
          space = :pixel, align = (:center, :center), color = FG2, fontsize = 13)
    text!(sc, Point2f(x2 + SZ, yf); space = :pixel, align = (:right, :center), color = FG,
          fontsize = 14, font = MONO,
          text = "$(format_int(nel)) elements  $(format_int(nel * (s.polydeg + 1)^2)) DOF/var")
    save(path, fig; px_per_unit = PX)
    return nel
end

format_int(n) = replace(string(n), r"(?<=\d)(?=(\d{3})+$)" => ",")

"""Animated WebP with every frame a keyframe: inter-frame coding left a patchwork of stale
blocks in smooth regions. `-sharp_yuv` keeps saturated colour-map edges crisp."""
function encode_webp(paths, dur, out; q = WEBP_Q)
    # -kmax 1, not 0: with libwebp 1.5, kmax 0 still emits blended sub-rectangle frames
    args = String["-loop", "0", "-kmax", "1", "-sharp_yuv", "-lossy", "-q", string(q), "-m", "6"]
    for (p, d) in zip(paths, dur)
        append!(args, ["-d", string(d), p])
    end
    run(pipeline(`img2webp $args -o $out`; stdout = devnull))
end

"""(min, mean) RGB PSNR in dB of every `stride`-th decoded frame against the source PNGs."""
function webp_psnr(webp, paths; stride = 5)
    Sys.which("anim_dump") === nothing && (println("anim_dump not found, PSNR check skipped"); return nothing)
    mktempdir() do dir
    run(pipeline(`anim_dump -folder $dir $webp`; stdout = devnull, stderr = devnull))
    dumped = sort(filter(f -> endswith(f, ".png"), readdir(dir; join = true)))
    length(dumped) == length(paths) || error("decoded $(length(dumped)) frames, expected $(length(paths))")
    psnr = map(collect(zip(paths, dumped))[1:stride:end]) do (a, b)
        x, y = Makie.FileIO.load(a), Makie.FileIO.load(b)
        size(x) == size(y) || error("frame size mismatch")
        se = 0.0
        for (p, q) in zip(x, y)
            p, q = Makie.RGB{Float64}(p), Makie.RGB{Float64}(q)
            se += (p.r - q.r)^2 + (p.g - q.g)^2 + (p.b - q.b)^2
        end
        10log10(1 / (se / (3length(x))))
    end
    return minimum(psnr), mean(psnr)
    end
end

function animate(; preview = false, frame = 0)
    # LaTeX labels in TeX Gyre Heros, Makie's default text font, rather than Computer Modern
    Makie.MathTeXEngine.set_texfont_family!(Makie.MathTeXEngine.FontFamily("TeXGyreHeros"))
    snaps = snapshots(ANIM_RUN)
    check_flux_function()
    check_current_density()
    rng = global_ranges(snaps)
    if preview
        out = joinpath(ASSETS, "preview.png")
        render_frame(out, load_snapshot(snaps[frame == 0 ? end : frame][2]), rng)
        println("wrote $(relpath(out, ROOT))")
        return
    end
    Sys.which("img2webp") === nothing && error("img2webp (libwebp tools) is required to encode the animation")
    framedir = joinpath(results_dir(ANIM_RUN), "frames")
    rm(framedir; force = true, recursive = true)
    mkpath(framedir)
    paths = String[]
    for (k, (_, file)) in enumerate(snaps)
        p = joinpath(framedir, @sprintf("frame_%03d.png", k - 1))
        nel = render_frame(p, load_snapshot(file), rng)
        push!(paths, p)
        print("\r  frame $k/$(length(snaps))  ($nel elements)   ")
    end
    println()
    dur = fill(FRAME_MS, length(paths))
    dur[1], dur[end] = HOLD_FIRST_MS, HOLD_LAST_MS
    out = joinpath(ASSETS, "orszag_tang.webp")
    encode_webp(paths, dur, out)
    mb = filesize(out) / 1e6
    @printf("wrote %s: %d frames, %d x %d px, %.2f MB\n", relpath(out, ROOT), length(paths),
            round(Int, PX * W), round(Int, PX * H), mb)
    mb <= WEBP_BUDGET_MB || @warn "animation exceeds the $(WEBP_BUDGET_MB) MB budget"
    q = webp_psnr(out, paths)
    q === nothing || @printf("decoded PSNR vs source (every 5th frame): min %.1f dB, mean %.1f dB\n", q...)
end
