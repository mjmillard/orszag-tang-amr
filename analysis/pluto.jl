# PLUTO Orszag-Tang snapshot from PyPLUTO's example data at a pinned commit (data/README.md).
#
# .dbl single-file format: raw Float64 arrays, one per variable in dbl.out order, x1 fastest.
# grid.out: per direction, the cell count followed by rows "index left_edge right_edge".

using Downloads, SHA, TOML, Dates, Printf

const PLUTO_REPO = "GiMattia/PyPLUTO"
const PLUTO_COMMIT = "36bfdc5261154a8d7a468ec3480ff2e01bb4a820"  # tag v1.2.6
const PLUTO_SUBDIR = "Examples/Test_Problems/MHD/Orszag_Tang"
const PLUTO_FILES = ("data.0001.dbl", "dbl.out", "grid.out")
const PLUTO_RAW = joinpath(@__DIR__, "..", "data", "raw", "pluto_ot")
const PLUTO_MANIFEST = joinpath(@__DIR__, "..", "data", "reference_manifest.toml")
const PLUTO_GAMMA = 5 / 3
const PLUTO_T = 3.1

pluto_url(name) = "https://raw.githubusercontent.com/$PLUTO_REPO/$PLUTO_COMMIT/$PLUTO_SUBDIR/$name"

file_sha256(path) = bytes2hex(open(sha256, path))

"""Download any missing PLUTO file, then check all against the pinned manifest."""
function fetch_pluto(; verify = true)
    mkpath(PLUTO_RAW)
    for name in PLUTO_FILES
        dst = joinpath(PLUTO_RAW, name)
        if !isfile(dst)
            println("downloading $(pluto_url(name))")
            tmp = dst * ".part"
            try
                Downloads.download(pluto_url(name), tmp)
                mv(tmp, dst; force = true)
            finally
                rm(tmp; force = true)
            end
        end
    end
    verify && verify_pluto()
end

function verify_pluto()
    isfile(PLUTO_MANIFEST) ||
        error("$(PLUTO_MANIFEST) missing: run the 'manifest' part once to pin the files")
    pinned = TOML.parsefile(PLUTO_MANIFEST)
    source = get(pinned, "source", "<none>")
    get(pinned, "commit", "") == PLUTO_COMMIT && source == "https://github.com/$PLUTO_REPO/tree/$PLUTO_COMMIT/$PLUTO_SUBDIR" ||
        error("manifest pins $source, code expects $PLUTO_SUBDIR at $PLUTO_COMMIT")
    for name in PLUTO_FILES
        path, want = joinpath(PLUTO_RAW, name), pinned["files"][name]
        got_bytes, got_sha = filesize(path), file_sha256(path)
        if got_bytes != want["bytes"] || got_sha != want["sha256"]
            error("$path does not match the pinned manifest " *
                  "($got_bytes bytes, sha256 $got_sha; expected $(want["bytes"]) bytes, " *
                  "sha256 $(want["sha256"])). Delete it and rerun to download it again.")
        end
    end
    println("PLUTO files match the pinned manifest (commit $(PLUTO_COMMIT[1:7]))")
end

"""Cell edges per direction from grid.out: vector of (left_edges, right_edges)."""
function read_grid(path)
    lines = filter(l -> !startswith(l, "#"), readlines(path))
    dirs, k = Tuple{Vector{Float64}, Vector{Float64}}[], 1
    while k <= length(lines) && !isempty(strip(lines[k]))
        n = parse(Int, split(lines[k])[1])
        rows = [parse.(Float64, split(lines[k + j])) for j in 1:n]
        push!(dirs, (getindex.(rows, 2), getindex.(rows, 3)))
        k += n + 1
    end
    return dirs
end

"""Rows of dbl.out: index, time, dt, step, single_file, endianness, variable names."""
function read_dblout(path)
    map(filter(!isempty ∘ strip, readlines(path))) do line
        tok = split(line)
        (index = parse(Int, tok[1]), t = parse(Float64, tok[2]), dt = parse(Float64, tok[3]),
         step = parse(Int, tok[4]), mode = tok[5], endian = tok[6], vars = String.(tok[7:end]))
    end
end

"""Snapshot `index`: (t, step, dt, cell centres xc/yc, edges xe/ye, data var => [ix, iy])."""
function load_pluto(index = 1)
    grid = read_grid(joinpath(PLUTO_RAW, "grid.out"))
    (x_l, x_r), (y_l, y_r) = grid[1], grid[2]
    row = only(filter(r -> r.index == index, read_dblout(joinpath(PLUTO_RAW, "dbl.out"))))
    row.mode == "single_file" || error("unsupported dbl mode $(row.mode)")
    nx, ny = length(x_l), length(y_l)
    raw = reinterpret(Float64, read(joinpath(PLUTO_RAW, "data.$(lpad(index, 4, '0')).dbl")))
    raw = row.endian == "little" ? ltoh.(raw) : ntoh.(raw)
    length(raw) == nx * ny * length(row.vars) ||
        error("size mismatch: $(length(raw)) values for $(row.vars) on $nx x $ny")
    data = Dict(v => reshape(raw[((k - 1) * nx * ny + 1):(k * nx * ny)], nx, ny)
                for (k, v) in enumerate(row.vars))
    return (t = row.t, step = row.step, dt = row.dt, xc = (x_l .+ x_r) ./ 2,
            yc = (y_l .+ y_r) ./ 2, xe = [x_l; x_r[end]], ye = [y_l; y_r[end]], data = data)
end

"""
Infer the normalisation from conserved means: mean rho = 25/9 and mean total energy (with
|B|^2/2 magnetic pressure) equal to that of the initial condition, 5/2 + 25/18 + 1/2. Also
checks the time, domain and uniform grid.
"""
function check_normalisation(p = load_pluto())
    d = p.data
    mean_(a) = sum(a) / length(a)
    e = @. d["prs"] / (PLUTO_GAMMA - 1) +
           0.5 * d["rho"] * (d["vx1"]^2 + d["vx2"]^2 + d["vx3"]^2) +
           0.5 * (d["Bx1"]^2 + d["Bx2"]^2 + d["Bx3"]^2)
    rho_m, e_m, e_ic = mean_(d["rho"]), mean_(e), 5 / 2 + 25 / 18 + 1 / 2
    uniform(e) = all(isapprox.(diff(e), e[2] - e[1]; rtol = 1e-8))
    checks = ["t = 3.1" => p.t == PLUTO_T,
              "domain [0, 2pi]^2" => isapprox(p.xe[1], 0; atol = 1e-12) &&
                                     isapprox(p.ye[1], 0; atol = 1e-12) &&
                                     isapprox(p.xe[end], 2pi; rtol = 1e-9) &&
                                     isapprox(p.ye[end], 2pi; rtol = 1e-9),
              "uniform grid" => uniform(p.xe) && uniform(p.ye),
              "mean rho = 25/9" => isapprox(rho_m, 25 / 9; rtol = 1e-10),
              "mean E = IC value (1e-3)" => isapprox(e_m, e_ic; rtol = 1e-3)]
    @printf("PLUTO normalisation: mean rho = %.12f (25/9 = %.12f), mean E = %.6f (IC %.6f, rel. dev %.1e)\n",
            rho_m, 25 / 9, e_m, e_ic, e_m / e_ic - 1)
    bad = [k for (k, ok) in checks if !ok]
    isempty(bad) || error("PLUTO snapshot fails normalisation checks: $bad")
    return (; rho_mean = rho_m, e_mean = e_m, e_ic)
end

"""PLUTO rho, p and B, indexed [ix, iy] on the cell centres."""
function pluto_reference()
    p = load_pluto()
    check_normalisation(p)
    d = p.data
    return (; p.t, p.xc, p.yc, p.xe, p.ye, rho = d["rho"], p = d["prs"], B1 = d["Bx1"],
            B2 = d["Bx2"])
end

"""Rewrite the manifest from the local files; only for deliberately pinning a new source."""
function write_pluto_manifest()
    fetch_pluto(verify = false)
    p = load_pluto()
    nrm = check_normalisation(p)
    info = Dict(
        "source" => "https://github.com/$PLUTO_REPO/tree/$PLUTO_COMMIT/$PLUTO_SUBDIR",
        "repository" => PLUTO_REPO, "commit" => PLUTO_COMMIT, "tag" => "v1.2.6",
        "files" => Dict(n => Dict("url" => pluto_url(n),
                                  "bytes" => filesize(joinpath(PLUTO_RAW, n)),
                                  "sha256" => file_sha256(joinpath(PLUTO_RAW, n)))
                        for n in PLUTO_FILES),
        "snapshot" => Dict("index" => 1, "time" => p.t, "step" => p.step,
                           "variables" => sort(collect(keys(p.data))),
                           "nx" => length(p.xc), "ny" => length(p.yc),
                           "x_range" => [p.xe[1], p.xe[end]], "y_range" => [p.ye[1], p.ye[end]],
                           "mean_rho" => nrm.rho_mean, "mean_total_energy" => nrm.e_mean,
                           "mean_total_energy_initial_condition" => nrm.e_ic))
    open(io -> TOML.print(io, info; sorted = true), PLUTO_MANIFEST, "w")
    println("wrote $(relpath(normpath(PLUTO_MANIFEST), normpath(joinpath(@__DIR__, ".."))))")
    describe_pluto(p)
end

function describe_pluto(p = load_pluto())
    println("PLUTO snapshot t = $(p.t), step $(p.step), $(length(p.xc)) x $(length(p.yc)) cells")
    for (v, a) in sort(collect(p.data), by = first)
        println("  ", rpad(v, 6), " min ", minimum(a), "  max ", maximum(a))
    end
end
