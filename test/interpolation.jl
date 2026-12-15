# Tests for Sibson (natural-neighbor) interpolation.

function __sibson_test_setup(; n=120, seed=20261205, periodic=(true, true, true), ids=true)
    rng = MersenneTwister(seed)
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    pos = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:n]
    uids = ids ? Int32.(500 .+ randperm(rng, n)) : Int32.(1:n)
    tess = voronoi_tessellation(pos; bounds=bounds, periodic=periodic, id=uids)
    return rng, bounds, pos, uids, tess
end

"""Map user IDs of a test tessellation to internal/insertion indices."""
function __internal_of(uids, uid)
    return findfirst(==(uid), uids)
end

"""
    __allocated_interpolate(ip, values, xq) -> bytes

`@allocated` measures the expression in the scope where the macro is expanded. At
`@testset` (global) scope Julia < 1.12 cannot type the globals `ip`, `values`, `xq`, so
the harness wrapper's dynamically dispatched call itself allocates ~16 bytes of artifact
on Julia 1.10 (and `Chairmarks.@be` has the same behavior). Routing the call through
this helper gives it typed function arguments, so only the allocations of `interpolate`
itself are measured (verified 0 on Julia 1.10 and 1.13).
"""
function __allocated_interpolate(ip, values, xq)
    return @allocated interpolate(ip, values, xq)
end

@testset "Sibson: constant field, partition of unity and IDs" begin
    rng, bounds, pos, uids, tess = __sibson_test_setup()
    n = length(pos)
    ip = SibsonInterpolator(tess)
    @test VoroPlusPlus.__get_index!(tess) isa VoroPlusPlus.ParticleIndex
    @test VoroPlusPlus.__get_index!(tess) === tess.index

    values = fill(2.5, n)
    dvalues = Dict(uid => 2.5 for uid in uids)
    for _ in 1:20
        xq = SVector(rand(rng), rand(rng), rand(rng))
        ids, w = sibson_weights(ip, xq)
        @test !isempty(ids)
        @test all(id -> id in uids, ids)
        @test all(>=(0.0), w)
        @test isapprox(sum(w), 1.0; atol=1e-10)
        @test isapprox(interpolate(ip, values, xq), 2.5; atol=1e-10)
        @test isapprox(interpolate(ip, dvalues, xq), 2.5; atol=1e-10)
        @test isapprox(interpolate(tess, values, xq), 2.5; atol=1e-10)

        # The index is also exercised by the stateless entry point; results agree.
        ids2, w2 = sibson_weights(tess, xq)
        @test ids2 == ids
        @test isapprox(w2, w; atol=1e-12)

        # `normalize=false` still sums to 1 for an interior query with all neighbor
        # cells available.
        _, wraw = sibson_weights(ip, xq; normalize=false)
        @test isapprox(sum(wraw), 1.0; atol=1e-9)
    end
end

@testset "Sibson: convexity and manual consistency" begin
    rng, bounds, pos, uids, tess = __sibson_test_setup(seed=20261206)
    n = length(pos)
    ip = SibsonInterpolator(tess)
    values = rand(rng, n) .* 10 .- 5
    for _ in 1:25
        xq = SVector(rand(rng), rand(rng), rand(rng))
        v = interpolate(ip, values, xq)
        @test minimum(values) - 1e-9 <= v <= maximum(values) + 1e-9

        ids, w = sibson_weights(ip, xq)
        manual = sum(
            w[k] * values[__internal_of(uids, ids[k])] for k in eachindex(ids);
            init=0.0,
        )
        @test isapprox(v, manual; atol=1e-12)

        # Dict-based interpolation agrees when user IDs are unique.
        dvalues = Dict(uids[i] => values[i] for i in 1:n)
        @test isapprox(interpolate(ip, dvalues, xq), v; atol=1e-12)
    end
end

@testset "Sibson: coincident and near-coincident queries" begin
    rng, bounds, pos, uids, tess = __sibson_test_setup(seed=20261207)
    ip = SibsonInterpolator(tess)
    p = first(eachparticle(tess))

    ids, w = sibson_weights(ip, p.pos)
    @test ids == Int32[p.id]
    @test w == [1.0]

    for dx in (1e-12, 1e-10, 1e-8)
        xq = p.pos + SVector(dx, 0.0, 0.0)
        ids, w = sibson_weights(ip, xq)
        @test isapprox(sum(w), 1.0; atol=1e-9)
        @test ids[argmax(w)] == p.id
        @test maximum(w) > 0.9
    end
end

@testset "Sibson: periodic min-face and non-periodic boundary" begin
    rng, bounds, pos, uids, tess = __sibson_test_setup(seed=20261208)
    n = length(pos)
    ip = SibsonInterpolator(tess)
    for xq in [
        SVector(0.02, 0.5, 0.5),
        SVector(0.5, 0.03, 0.5),
        SVector(0.02, 0.02, 0.98),
        SVector(0.98, 0.97, 0.99),
    ]
        ids, w = sibson_weights(ip, xq)
        @test isapprox(sum(w), 1.0; atol=1e-9)
        @test all(id -> id in uids, ids)
    end

    tess_np = voronoi_tessellation(
        pos; bounds=bounds, periodic=(false, false, false), id=uids
    )
    ip_np = SibsonInterpolator(tess_np)
    for xq in [SVector(0.5, 0.5, 0.5), SVector(0.01, 0.5, 0.5), SVector(0.01, 0.01, 0.99)]
        ids, w = sibson_weights(ip_np, xq)
        @test isapprox(sum(w), 1.0; atol=1e-9)
        _, wraw = sibson_weights(ip_np, xq; normalize=false)
        @test isapprox(sum(wraw), 1.0; atol=1e-9)
    end

    # Out-of-bounds non-periodic queries have no natural neighbors.
    ids, w = sibson_weights(ip_np, SVector(-0.5, 0.5, 0.5))
    @test isempty(ids) && isempty(w)
    @test interpolate(ip_np, fill(1.0, n), SVector(-0.5, 0.5, 0.5)) == 0.0
    # The OOB return uses the promoted accumulator type, not eltype(values).
    @test interpolate(ip_np, collect(1:n), SVector(-0.5, 0.5, 0.5)) === 0.0
    @test @inferred(interpolate(ip_np, collect(1:n), SVector(-0.5, 0.5, 0.5))) isa Float64
end

@testset "Sibson: polydisperse queries" begin
    rng, bounds, pos, uids, tess = __sibson_test_setup(seed=20261209)
    n = length(pos)
    radii = 0.02 .+ 0.03 .* rand(rng, n)
    poly = polydisperse_container(;
        bounds=bounds, nblocks=(8, 8, 8), periodic=(true, true, true)
    )
    for i in 1:n
        add_point!(poly, uids[i], pos[i], radii[i])
    end
    ipp = SibsonInterpolator(poly)
    values = fill(4.0, n)

    for _ in 1:10
        xq = SVector(rand(rng), rand(rng), rand(rng))
        ids, w = sibson_weights(ipp, xq)
        @test isapprox(sum(w), 1.0; atol=1e-9)
        @test all(id -> id in uids, ids)
        @test isapprox(interpolate(ipp, values, xq), 4.0; atol=1e-10)

        ids4, w4 = sibson_weights(ipp, (xq[1], xq[2], xq[3], 0.0))
        @test ids4 == ids
        @test isapprox(w4, w; atol=1e-12)

        idsr, wr = sibson_weights(ipp, xq; rq=0.03)
        @test isapprox(sum(wr), 1.0; atol=1e-9)
        @test all(id -> id in uids, idsr)
    end

    # Equal radii and rq == r reduce the radical construction to the ordinary one.
    poly_eq = polydisperse_container(;
        bounds=bounds, nblocks=(8, 8, 8), periodic=(true, true, true)
    )
    for i in 1:n
        add_point!(poly_eq, uids[i], pos[i], 0.05)
    end
    ip_eq = SibsonInterpolator(poly_eq)
    ip_mono = SibsonInterpolator(tess)
    for _ in 1:10
        xq = SVector(rand(rng), rand(rng), rand(rng))
        ids_e, w_e = sibson_weights(ip_eq, xq; rq=0.05)
        ids_m, w_m = sibson_weights(ip_mono, xq)
        @test sort(ids_e) == sort(ids_m)
        de = Dict(zip(ids_e, w_e))
        dm = Dict(zip(ids_m, w_m))
        for id in keys(dm)
            @test isapprox(de[id], dm[id]; atol=1e-8)
        end
    end

    @test_throws ArgumentError sibson_weights(
        SibsonInterpolator(tess), (0.5, 0.5, 0.5, 0.1)
    )
    @test_throws ArgumentError sibson_weights(ipp, (0.5, 0.5, 0.5); rq=-0.1)
    @test_throws ArgumentError sibson_weights(ipp, (0.5, 0.5, 0.5, 0.1); rq=0.1)
end

@testset "Sibson: invalidation, ordering and duplicate user IDs" begin
    rng, bounds, pos, uids, tess = __sibson_test_setup(seed=20261210)
    n = length(pos)
    ip = SibsonInterpolator(tess)
    xq = SVector(0.5, 0.5, 0.5)
    ids0, w0 = sibson_weights(ip, xq)
    @test isapprox(sum(w0), 1.0; atol=1e-10)

    add_point!(tess, (0.25, 0.25, 0.25))
    @test tess.index.n == 0                 # invalidated eagerly, rebuilt on next query
    @test length(id_tags(tess)) == n + 1
    ids1, w1 = sibson_weights(ip, xq)
    @test isapprox(sum(w1), 1.0; atol=1e-10)
    @test id_tags(tess)[end] == n + 1

    # InsertionOrder tessellations use the same internal IDs.
    tess_ins = voronoi_tessellation(
        pos; bounds=bounds, periodic=(true, true, true), id=uids,
        ordering=VoroPlusPlus.InsertionOrder(),
    )
    @test [p.id for p in eachparticle(tess_ins)] == uids
    ip_ins = SibsonInterpolator(tess_ins)
    ids_ins, w_ins = sibson_weights(ip_ins, xq)
    @test isapprox(sum(w_ins), 1.0; atol=1e-10)
    @test sort(ids_ins) == sort(ids0)

    # Duplicate user IDs are fine for the internal-ID machinery; the vector form of
    # `interpolate` remains unambiguous, while a Dict collapses them (documented).
    dup_ids = fill(Int32(7), n)
    tess_dup = voronoi_tessellation(
        pos; bounds=bounds, periodic=(true, true, true), id=dup_ids
    )
    ip_dup = SibsonInterpolator(tess_dup)
    ids_dup, w_dup = sibson_weights(ip_dup, xq)
    @test all(==(7), ids_dup)
    @test isapprox(sum(w_dup), 1.0; atol=1e-10)
    @test isfinite(interpolate(ip_dup, collect(1.0:n), xq))
end

@testset "Sibson: query validation" begin
    _, bounds, pos, uids, tess = __sibson_test_setup(seed=20261211)
    ip = SibsonInterpolator(tess)
    @test_throws ArgumentError sibson_weights(ip, (NaN, 0.5, 0.5))
    @test_throws ArgumentError sibson_weights(ip, (0.5, Inf, 0.5))
    @test_throws ArgumentError sibson_weights(ip, (0.5, 0.5))
    @test_throws ArgumentError sibson_weights(ip, (0.5, 0.5, 0.5); rq=0.1)
    @test_throws ArgumentError interpolate(ip, fill(1.0, length(pos)), (0.5, 0.5, 0.5); rq=0.1)
    @test_throws DimensionMismatch interpolate(ip, fill(1.0, length(pos) - 1), (0.5, 0.5, 0.5))

    # An empty tessellation has no natural neighbors.
    empty_tess = VoroPlusPlus.Tessellation(
        VoroPlusPlus.container(bounds=bounds, nblocks=(2, 2, 2))
    )
    ip_empty = SibsonInterpolator(empty_tess)
    ids, w = sibson_weights(ip_empty, (0.5, 0.5, 0.5))
    @test isempty(ids) && isempty(w)

    # Interpolation on an empty tessellation is meaningless and throws.
    @test_throws ArgumentError interpolate(ip_empty, Float64[], (0.5, 0.5, 0.5))
    @test_throws ArgumentError interpolate(ip_empty, fill(1.0, 3), (0.5, 0.5, 0.5))
    @test_throws ArgumentError interpolate(
        ip_empty, Dict{Int32,Float64}(), (0.5, 0.5, 0.5)
    )

    # Empty values are rejected for non-empty tessellations too.
    @test_throws DimensionMismatch interpolate(ip, Float64[], (0.5, 0.5, 0.5))
    @test_throws ArgumentError interpolate(ip, Dict{Int32,Float64}(), (0.5, 0.5, 0.5))
end

@testset "Sibson: walls are excluded from natural neighbors" begin
    rng = MersenneTwister(20261212)
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    pos = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:200]
    filter!(p -> p[1] < 0.85, pos)
    uids = Int32.(1:length(pos))
    tess = voronoi_tessellation(pos; bounds=bounds, id=uids)

    # Build the index first, then add the wall: adding a wall changes cell volumes and
    # must invalidate the cached index.
    ip = SibsonInterpolator(tess)
    @test tess.index.n == length(pos)
    add_wall!(tess, VoroPlusPlus.Plane((1.0, 0.0, 0.0), 0.9))
    @test length(tess.walls) == 1
    @test tess.index.n == 0
    sibson_weights(ip, (0.5, 0.5, 0.5))  # rebuilds the index with the wall
    @test tess.index.n == length(pos)
    for xq in [SVector(0.5, 0.5, 0.5), SVector(0.84, 0.5, 0.5), SVector(0.89, 0.5, 0.5)]
        ids, w = sibson_weights(ip, xq)
        @test isapprox(sum(w), 1.0; atol=1e-9)
        @test all(id -> id in uids, ids)
    end
    @test isapprox(interpolate(ip, fill(2.0, length(pos)), (0.84, 0.5, 0.5)), 2.0; atol=1e-10)

    # The ghost cell records the wall face, and the public translated neighbor list
    # keeps it (boundary/wall IDs pass through unchanged), preserving face alignment.
    sibson_weights(ip, SVector(0.89, 0.5, 0.5))
    raw = neighbors(ip.ghost)
    # `raw` neighbors a wall
    @test any(<(0), raw)
    @test neighbors(ip.ghost, tess) == [i > 0 ? id_tags(tess)[i] : i for i in raw]
    @test any(<(0), neighbors(ip.ghost, tess))

    # `empty!` removes particles but keeps the wall and its Julia-side reference.
    empty!(tess)
    @test length(tess.walls) == 1
    @test isempty(id_tags(tess))
    @test tess.index.n == 0
end

@testset "Sibson: two-particle midpoint and user-ID interpolation" begin
    pos = [SVector(0.25, 0.5, 0.5), SVector(0.75, 0.5, 0.5)]
    tess = voronoi_tessellation(
        pos;
        bounds=((0.0, 0.0, 0.0), (1.0, 1.0, 1.0)),
        periodic=(true, true, true),
        id=Int32[10, 20],
    )
    ip = SibsonInterpolator(tess)

    ids, w = sibson_weights(ip, SVector(0.5, 0.5, 0.5))
    @test sort(ids) == Int32[10, 20]
    @test all(isapprox.(w, 0.5; atol=1e-12))
    @test isapprox(interpolate(ip, [3.0, 7.0], SVector(0.5, 0.5, 0.5)), 5.0; atol=1e-12)
    @test isapprox(
        interpolate(ip, Dict(10 => 3.0, 20 => 7.0), SVector(0.5, 0.5, 0.5)),
        5.0;
        atol=1e-12,
    )

    ids, w = sibson_weights(ip, SVector(0.4, 0.5, 0.5))
    @test sort(ids) == Int32[10, 20]
    @test isapprox(sum(w), 1.0; atol=1e-12)
    w_by_id = Dict(zip(ids, w))
    @test w_by_id[10] ≈ 0.7 atol=1e-12
    @test w_by_id[20] ≈ 0.3 atol=1e-12
end

@testset "Sibson: interpolate is allocation-free" begin
    rng, bounds, pos, uids, tess = __sibson_test_setup(seed=20261213)
    n = length(pos)
    ip = SibsonInterpolator(tess)
    xq = SVector(0.4, 0.5, 0.6)
    values = rand(rng, n)
    dvalues = Dict(uids[i] => values[i] for i in 1:n)

    # Warm up compilation and buffer growth.
    interpolate(ip, values, xq)
    interpolate(ip, dvalues, xq)
    @test __allocated_interpolate(ip, values, xq) == 0
    @test __allocated_interpolate(ip, dvalues, xq) == 0

    # Vector queries are converted without allocating either.
    qv = [0.4, 0.5, 0.6]
    interpolate(ip, values, qv)
    @test __allocated_interpolate(ip, values, qv) == 0

    # The coincident-query fallback also reuses the buffers.
    p = first(eachparticle(tess))
    interpolate(ip, values, p.pos)
    @test __allocated_interpolate(ip, values, p.pos) == 0

    # `sibson_weights` builds independent arrays, so returned values stay valid.
    ids1, w1 = sibson_weights(ip, xq)
    ids2, w2 = sibson_weights(ip, xq)
    @test ids1 == ids2
    @test w1 == w2
    @test ids1 !== ids2
    @test w1 !== w2
end

@testset "Sibson: mutating weights API" begin
    rng, bounds, pos, uids, tess = __sibson_test_setup(seed=20261214)
    ip = SibsonInterpolator(tess)
    xq = SVector(0.4, 0.5, 0.6)
    ids_ref, w_ref = sibson_weights(ip, xq)
    n = length(w_ref)

    # weights only
    w = Float64[]
    @test sibson_weights!(w, ip, xq) == n
    @test length(w) == n
    @test w ≈ w_ref

    # non-bang mutating convenience overload
    w_alias = Float64[]
    @test sibson_weights(w_alias, ip, xq) == n
    @test w_alias ≈ w_ref

    # ids + weights
    ids = Int32[]
    w2 = Float64[]
    @test sibson_weights!(ids, w2, ip, xq) == n
    @test ids == ids_ref
    @test w2 ≈ w_ref

    # unnormalized geometric coordinates
    ids_raw_ref, w_raw_ref = sibson_weights(ip, xq; normalize=false)
    ids_raw = Int32[]
    w_raw = Float64[]
    @test sibson_weights!(ids_raw, w_raw, ip, xq; normalize=false) == n
    @test ids_raw == ids_raw_ref
    @test w_raw ≈ w_raw_ref

    # preallocated view: writes the first n entries, leaves the rest untouched
    buf = fill(-1.0, 100)
    v = view(buf, 1:100)
    nv = sibson_weights!(v, ip, xq)
    @test nv == n
    @test v[1:nv] ≈ w_ref
    @test all(==(-1.0), buf[nv+1:end])
    @test_throws DimensionMismatch sibson_weights!(view(zeros(1), 1:1), ip, xq)

    # Vector outputs are reused and the mutating paths are allocation-free after warm-up.
    sibson_weights!(ids, w2, ip, xq)
    @test (@allocated sibson_weights!(ids, w2, ip, xq)) == 0
    @test (@allocated sibson_weights!(w2, ip, xq)) == 0

    # coincident fallback
    p = first(eachparticle(tess))
    ids_fb = Int32[]
    w_fb = Float64[]
    @test sibson_weights!(ids_fb, w_fb, ip, p.pos) == 1
    @test ids_fb == Int32[p.id]
    @test w_fb == [1.0]

    # out-of-bounds on a non-periodic container: zero entries, outputs emptied
    tess_np = voronoi_tessellation(
        pos; bounds=bounds, periodic=(false, false, false), id=uids
    )
    ip_np = SibsonInterpolator(tess_np)
    ids_oob = Int32[99]
    w_oob = Float64[99.0]
    @test sibson_weights!(ids_oob, w_oob, ip_np, SVector(-1.0, 0.5, 0.5)) == 0
    @test isempty(ids_oob)
    @test isempty(w_oob)
end

@testset "Sibson: vector-valued interpolation" begin
    rng, bounds, pos, uids, tess = __sibson_test_setup(seed=20261215)
    n = length(pos)
    ip = SibsonInterpolator(tess)
    values = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:n]
    dvalues = Dict(uids[i] => values[i] for i in 1:n)

    for _ in 1:10
        xq = SVector(rand(rng), rand(rng), rand(rng))
        v = interpolate(ip, values, xq)
        @test v isa SVector{3,Float64}
        @test v ≈ interpolate(ip, dvalues, xq) atol=1e-12

        ids, w = sibson_weights(ip, xq)
        manual = sum(
            w[k] * values[__internal_of(uids, ids[k])] for k in eachindex(ids);
            init=zero(SVector{3,Float64}),
        )
        @test v ≈ manual atol=1e-12
    end

    # Integer data promotes to floating point through the accumulator type.
    @test interpolate(ip, collect(1:n), SVector(0.4, 0.5, 0.6)) isa Float64

    # The non-scalar path remains allocation-free and type-stable after warm-up.
    xq = SVector(0.4, 0.5, 0.6)
    interpolate(ip, values, xq)
    @test __allocated_interpolate(ip, values, xq) == 0
    @test @inferred(interpolate(ip, values, xq)) isa SVector{3,Float64}
    @test @inferred(interpolate(ip, dvalues, xq)) isa SVector{3,Float64}
    @test @inferred(interpolate(ip, collect(1:n), xq)) isa Float64
end

@testset "Sibson: array-valued data and batch interpolation" begin
    rng, bounds, pos, uids, tess = __sibson_test_setup(seed=20261216)
    n = length(pos)
    ip = SibsonInterpolator(tess)
    xq = SVector(0.4, 0.5, 0.6)

    # Matrix values: the last dimension indexes particles.
    vals = rand(rng, 3, n)
    v = interpolate(ip, vals, xq)
    @test v isa Vector{Float64}
    @test length(v) == 3
    for k in 1:3
        @test v[k] ≈ interpolate(ip, view(vals, k, :), xq)
    end
    @test @inferred(interpolate(ip, vals, xq)) isa Vector{Float64}

    # 3D values: slices are particle values, result has the slice shape.
    vals3 = rand(rng, 2, 3, n)
    v3 = interpolate(ip, vals3, xq)
    @test size(v3) == (2, 3)
    for i in 1:2, j in 1:3
        @test v3[i, j] ≈ interpolate(ip, view(vals3, i, j, :), xq)
    end

    # Integer array values promote to Float64.
    ivals = rand(rng, 1:10, 2, n)
    @test interpolate(ip, ivals, xq) isa Vector{Float64}

    # Array-valued fallback and out-of-bounds paths.
    p = first(eachparticle(tess))
    i_p = findfirst(==(p.id), uids)
    @test interpolate(ip, vals, p.pos) ≈ vals[:, i_p]
    tess_np = voronoi_tessellation(
        pos; bounds=bounds, periodic=(false, false, false), id=uids
    )
    ip_np = SibsonInterpolator(tess_np)
    @test all(iszero, interpolate(ip_np, vals, SVector(-0.5, 0.5, 0.5)))

    # Batch scalar results.
    xs = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:7]
    pvals = rand(rng, n)
    sres = fill(NaN, length(xs))
    @test interpolate!(sres, ip, pvals, xs) === sres
    @test sres ≈ [interpolate(ip, pvals, q) for q in xs]
    @test @inferred(interpolate!(sres, ip, pvals, xs)) === sres

    # Batch array-valued results.
    ares = Matrix{Float64}(undef, 3, length(xs))
    @test interpolate!(ares, ip, vals, xs) === ares
    for (i, q) in enumerate(xs)
        @test ares[:, i] ≈ interpolate(ip, vals, q)
    end
    @test @inferred(interpolate!(ares, ip, vals, xs)) === ares

    # Batch 3D results.
    a3 = Array{Float64}(undef, 2, 3, length(xs))
    @test interpolate!(a3, ip, vals3, xs) === a3
    for (i, q) in enumerate(xs)
        @test a3[:, :, i] ≈ interpolate(ip, vals3, q)
    end

    # Batch writes are allocation-free after warm-up.
    interpolate!(ares, ip, vals, xs)
    @test (@allocated interpolate!(ares, ip, vals, xs)) == 0
    interpolate!(sres, ip, pvals, xs)
    @test (@allocated interpolate!(sres, ip, pvals, xs)) == 0

    # Single-query preallocated buffer: M == N - 1.
    sbuf = zeros(3)
    @test interpolate!(sbuf, ip, vals, xq) === sbuf
    @test sbuf ≈ interpolate(ip, vals, xq)
    @test @inferred(interpolate!(sbuf, ip, vals, xq)) === sbuf
    sbuf3 = zeros(2, 3)
    @test interpolate!(sbuf3, ip, vals3, xq) === sbuf3
    @test sbuf3 ≈ interpolate(ip, vals3, xq)

    # Single-query buffer accepts tuple, SVector and Vector query points.
    for qt in (xq, Tuple(xq), collect(xq))
        b = zeros(3)
        @test interpolate!(b, ip, vals, qt) === b
        @test b ≈ interpolate(ip, vals, xq)
    end

    # Fallback and out-of-bounds single-query buffers.
    fb = zeros(3)
    @test interpolate!(fb, ip, vals, p.pos) === fb
    @test fb ≈ vals[:, i_p]
    ob = zeros(3)
    @test interpolate!(ob, ip_np, vals, SVector(-0.5, 0.5, 0.5)) === ob
    @test all(iszero, ob)

    # Single-query buffer validation and allocation-free hot path.
    @test_throws ArgumentError interpolate!(fill(0.0), ip, pvals, xq)  # N == 1
    @test_throws DimensionMismatch interpolate!(zeros(4), ip, vals, xq)
    @test_throws DimensionMismatch interpolate!(zeros(3, 1), ip, vals, Tuple(xq))
    @test_throws DimensionMismatch interpolate!(zeros(3, 2), ip, vals3, xq)
    interpolate!(sbuf, ip, vals, xq)
    @test (@allocated interpolate!(sbuf, ip, vals, xq)) == 0

    # Empty query lists are valid and leave the result empty.
    empty_sres = Float64[]
    @test interpolate!(empty_sres, ip, pvals, SVector{3,Float64}[]) === empty_sres
    empty_ares = Matrix{Float64}(undef, 3, 0)
    @test interpolate!(empty_ares, ip, vals, SVector{3,Float64}[]) === empty_ares

    # Dimension and empty-tessellation validation.
    empty_tess = VoroPlusPlus.Tessellation(
        VoroPlusPlus.container(bounds=bounds, nblocks=(2, 2, 2))
    )
    ip_empty = SibsonInterpolator(empty_tess)
    @test_throws ArgumentError interpolate!(zeros(3), ip_empty, vals, xq)
    @test_throws DimensionMismatch interpolate!(zeros(3), ip, pvals, xs)
    @test_throws DimensionMismatch interpolate!(zeros(3, length(xs)), ip, vals[:, 1:n-1], xs)
    @test_throws DimensionMismatch interpolate!(zeros(3, length(xs), 1), ip, vals, xs)
    @test_throws DimensionMismatch interpolate!(zeros(4, length(xs)), ip, vals, xs)
    # The leading-shape check must also apply when there are no queries at all.
    @test_throws DimensionMismatch interpolate!(
        zeros(4, 0), ip, vals, SVector{3,Float64}[]
    )
    @test_throws DimensionMismatch interpolate!(zeros(3, length(xs) + 1), ip, vals, xs)
    @test_throws ArgumentError interpolate!(zeros(3, length(xs)), ip_empty, vals, xs)
    @test_throws DimensionMismatch interpolate(ip, vals[:, 1:n-1], xq)
    @test_throws ArgumentError interpolate(ip_empty, vals, xq)
end
