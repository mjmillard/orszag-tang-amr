# Reader for Trixi TreeMesh/DGSEM snapshots (primitive variables, see SaveSolutionCallback) with
# exact pointwise evaluation of the DG polynomial. Elements follow Trixi's `local_leaf_cells`
# order, so `u[:, :, e]` belongs to leaf `e`. A point on a face belongs to the element above/right.

using HDF5
using Trixi

const ROOT = normpath(joinpath(@__DIR__, ".."))
results_dir(run) = joinpath(ROOT, "results", run)

struct Snapshot
    file::String
    t::Float64
    polydeg::Int
    u::Dict{String, Array{Float64, 3}}   # (nnodes, nnodes, nelements), x index first
    xc::Vector{Float64}                  # element centres and widths
    yc::Vector{Float64}
    width::Vector{Float64}
    level::Vector{Int}
    x0::Float64                          # lower-left corner and side length of the domain
    y0::Float64
    L::Float64
    locator::Matrix{Int32}               # finest-level cell (ix, iy) -> element
    nodes::Vector{Float64}
    wbary::Vector{Float64}
end

nelements(s::Snapshot) = length(s.xc)

"""(time, path) of every solution file of a run, sorted by time."""
snapshots(run) = snapshots_in(joinpath(results_dir(run), "out"))
function snapshots_in(dir)
    files = filter(f -> startswith(f, "solution_") && endswith(f, ".h5"), readdir(dir))
    snaps = [(h5open(f -> read(HDF5.attributes(f)["time"]), joinpath(dir, f)), joinpath(dir, f))
             for f in files]
    return sort!(snaps, by = first)
end

function load_snapshot(file; vars = ("rho", "v1", "v2", "v3", "p", "B1", "B2", "B3"))
    t, polydeg, nel, meshname, u = h5open(file) do f
        a = HDF5.attributes(f)
        polydeg = read(a["polydeg"])
        nel = read(a["n_elements"])
        n = polydeg + 1
        u = Dict{String, Array{Float64, 3}}()
        for k in 1:read(a["n_vars"])
            d = f["variables_$k"]
            name = read(HDF5.attributes(d)["name"])
            name in vars && (u[name] = reshape(read(d), n, n, nel))
        end
        missing_vars = setdiff(vars, keys(u))
        isempty(missing_vars) || error("variables $missing_vars not in $file")
        read(a["time"]), polydeg, nel, read(a["mesh_file"]), u
    end

    mesh = Trixi.load_mesh_serial(joinpath(dirname(file), meshname); RealT = Float64)
    tree = mesh.tree
    leaves = Trixi.local_leaf_cells(tree)
    length(leaves) == nel || error("mesh has $(length(leaves)) leaves, solution $nel elements")
    L = tree.length_level_0
    x0, y0 = tree.center_level_0 .- L / 2
    xc = [tree.coordinates[1, c] for c in leaves]
    yc = [tree.coordinates[2, c] for c in leaves]
    level = [tree.levels[c] for c in leaves]
    width = L ./ 2.0 .^ level

    nf = 2^maximum(level)
    locator = zeros(Int32, nf, nf)
    for e in eachindex(leaves)
        k = 2^(maximum(level) - level[e])
        i0 = round(Int, (xc[e] - width[e] / 2 - x0) / L * nf)
        j0 = round(Int, (yc[e] - width[e] / 2 - y0) / L * nf)
        locator[(i0 + 1):(i0 + k), (j0 + 1):(j0 + k)] .= e
    end
    any(iszero, locator) && error("leaves of $file do not tile the domain")

    nodes, _ = Trixi.gauss_lobatto_nodes_weights(polydeg + 1)
    nodes = collect(nodes)
    return Snapshot(file, t, polydeg, u, xc, yc, width, level, x0, y0, L, locator, nodes,
                    collect(Trixi.barycentric_weights(nodes)))
end

@inline function locate(s::Snapshot, x, y)
    nf = size(s.locator, 1)
    i = clamp(floor(Int, (x - s.x0) / s.L * nf) + 1, 1, nf)
    j = clamp(floor(Int, (y - s.y0) / s.L * nf) + 1, 1, nf)
    return s.locator[i, j]
end

"""
    evaluate(s, xs, ys, vars) -> Dict(var => values)

Exact DG polynomial values at the points (xs[k], ys[k]) (any equal-shaped arrays).
"""
function evaluate(s::Snapshot, xs::AbstractArray, ys::AbstractArray, vars)
    size(xs) == size(ys) || throw(DimensionMismatch("xs and ys differ in shape"))
    out = Dict(v => similar(xs, Float64) for v in vars)
    fields = [s.u[v] for v in vars]
    dst = [out[v] for v in vars]
    n = s.polydeg + 1
    Threads.@threads for k in eachindex(xs)
        x, y = xs[k], ys[k]
        e = locate(s, x, y)
        xi = 2 * (x - s.xc[e]) / s.width[e]
        eta = 2 * (y - s.yc[e]) / s.width[e]
        lx = Trixi.lagrange_interpolating_polynomials(xi, s.nodes, s.wbary)
        ly = Trixi.lagrange_interpolating_polynomials(eta, s.nodes, s.wbary)
        for (f, d) in zip(fields, dst)
            acc = 0.0
            for j in 1:n, i in 1:n
                acc += lx[i] * ly[j] * f[i, j, e]
            end
            d[k] = acc
        end
    end
    return out
end

"""Cell-centred n x n sample grid on the domain: (coordinates, X, Y) with X[i, j] = c[i]."""
function sample_grid(s::Snapshot, n)
    c = s.x0 .+ s.L .* ((1:n) .- 0.5) ./ n
    return c, [x for x in c, _ in c], [y for _ in c, y in c]
end

"""Values on an n x n cell-centred grid, arrays indexed [ix, iy]."""
function sample(s::Snapshot, n, vars)
    c, X, Y = sample_grid(s, n)
    return evaluate(s, X, Y, vars), c
end

bmag(f) = sqrt.(f["B1"] .^ 2 .+ f["B2"] .^ 2 .+ f["B3"] .^ 2)

"""
    current_density(s) -> (nnodes, nnodes, nelements) array

J_z = ∂B_y/∂x - ∂B_x/∂y at the nodes, differentiating each element's polynomial locally.
"""
function current_density(s::Snapshot)
    D = Trixi.polynomial_derivative_matrix(s.nodes)
    bx, by = s.u["B1"], s.u["B2"]
    n = s.polydeg + 1
    jz = similar(bx)
    Threads.@threads for e in 1:nelements(s)
        g = 2 / s.width[e]
        for j in 1:n, i in 1:n
            dby_dx = 0.0
            dbx_dy = 0.0
            for k in 1:n
                dby_dx += D[i, k] * by[k, j, e]
                dbx_dy += D[j, k] * bx[i, k, e]
            end
            jz[i, j, e] = g * (dby_dx - dbx_dy)
        end
    end
    return jz
end

"""Snapshot with J_z added as the nodal variable "Jz", so `evaluate`/`sample` can use it."""
function with_current(s::Snapshot)
    s.u["Jz"] = current_density(s)
    return s
end
