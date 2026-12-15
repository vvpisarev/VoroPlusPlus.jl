# Tests for parallel batch Sibson interpolation on `Parallel.Tessellation`.

function __parallel_interp_setup(; n=120, seed=20261218, periodic=(true, true, true))
    rng = MersenneTwister(seed)
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    pos = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:n]
    seq_tess = voronoi_tessellation(pos; bounds=bounds, periodic=periodic)
    seq_ip = SibsonInterpolator(seq_tess)
    ptess = VoroPlusPlus.Parallel.voronoi_tessellation(
        pos; bounds=bounds, periodic=periodic, ntasks=2
    )
    return rng, bounds, pos, seq_ip, ptess
end

@testset "Parallel interpolation: scalar batch" begin
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    rng = MersenneTwister(20261218)
    n = 120
    pos = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:n]
    values = rand(rng, n)

    for periodic in ((false, false, false), (true, true, true))
        seq_ip = SibsonInterpolator(
            voronoi_tessellation(pos; bounds=bounds, periodic=periodic)
        )
        xs = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:20]
        if periodic == (true, true, true)
            append!(xs, [SVector(0.002, 0.5, 0.5), SVector(0.998, 0.998, 0.998)])
        else
            append!(xs, [SVector(-0.2, 0.4, 0.4), SVector(1.2, 0.4, 0.4)])
        end
        ref = fill(0.0, length(xs))
        interpolate!(ref, seq_ip, values, xs)

        for ntasks in (1, 2, 3, 4)
            ptess = VoroPlusPlus.Parallel.voronoi_tessellation(
                pos; bounds=bounds, periodic=periodic, ntasks=ntasks
            )
            ip = SibsonInterpolator(ptess)
            @test ip isa VoroPlusPlus.Parallel.Interpolator

            results = fill(NaN, length(xs))
            @test interpolate!(results, ip, values, xs) === results
            @test all(isfinite, results)
            @test isapprox(results, ref; atol=1e-10)

            # `normalize=false` matches the sequential geometric coordinates.
            ref_raw = fill(0.0, length(xs))
            interpolate!(ref_raw, seq_ip, values, xs; normalize=false)
            results_raw = fill(NaN, length(xs))
            interpolate!(results_raw, ip, values, xs; normalize=false)
            @test isapprox(results_raw, ref_raw; atol=1e-10)

            # Coincident query uses the local fallback ID translated through the map.
            pidx = 17
            xh = pos[pidx]
            hit = fill(NaN, 1)
            interpolate!(hit, ip, values, [xh])
            @test isapprox(hit[1], values[pidx]; atol=1e-12)

            # Per-particle static-array values.
            svalues = [SVector(values[i], 2values[i], -values[i]) for i in 1:n]
            sref = fill(zero(SVector{3,Float64}), length(xs))
            interpolate!(sref, seq_ip, svalues, xs)
            sres = fill(SVector(NaN, NaN, NaN), length(xs))
            interpolate!(sres, ip, svalues, xs)
            @test isapprox(sres, sref; atol=1e-10)
        end

        if periodic == (false, false, false)
            # Out-of-bounds non-periodic queries are zero even with a NaN buffer.
            ptess = VoroPlusPlus.Parallel.voronoi_tessellation(
                pos; bounds=bounds, periodic=periodic, ntasks=2
            )
            ip = SibsonInterpolator(ptess)
            oob = [SVector(0.5, 0.5, 0.5), SVector(-0.1, 0.5, 0.5)]
            res = fill(NaN, length(oob))
            interpolate!(res, ip, values, oob)
            @test isfinite(res[1]) && res[2] == 0.0
        end
    end
end

@testset "Parallel interpolation: array batch" begin
    rng = MersenneTwister(20261219)
    n = 100
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    pos = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:n]
    values2 = rand(rng, 3, n)
    values3 = rand(rng, 2, 3, n)

    seq_ip = SibsonInterpolator(
        voronoi_tessellation(pos; bounds=bounds, periodic=(true, true, true))
    )
    ptess = VoroPlusPlus.Parallel.voronoi_tessellation(
        pos; bounds=bounds, periodic=(true, true, true), ntasks=3
    )
    ip = SibsonInterpolator(ptess)
    xs = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:12]

    ref2 = zeros(3, length(xs))
    interpolate!(ref2, seq_ip, values2, xs)
    res2 = fill(NaN, 3, length(xs))
    @test interpolate!(res2, ip, values2, xs) === res2
    @test isapprox(res2, ref2; atol=1e-10)

    ref3 = zeros(2, 3, length(xs))
    interpolate!(ref3, seq_ip, values3, xs)
    res3 = fill(NaN, 2, 3, length(xs))
    @test interpolate!(res3, ip, values3, xs) === res3
    @test isapprox(res3, ref3; atol=1e-10)

    # Non-periodic out-of-bounds array slices are zeroed.
    seq_np = SibsonInterpolator(
        voronoi_tessellation(pos; bounds=bounds, periodic=(false, false, false))
    )
    ptess_np = VoroPlusPlus.Parallel.voronoi_tessellation(
        pos; bounds=bounds, periodic=(false, false, false), ntasks=2
    )
    ip_np = SibsonInterpolator(ptess_np)
    oob = [SVector(0.4, 0.5, 0.6), SVector(-1.0, 0.5, 0.5)]
    ref_oob = fill(NaN, 3, 2)
    interpolate!(ref_oob, seq_np, values2, oob)
    res_oob = fill(NaN, 3, 2)
    interpolate!(res_oob, ip_np, values2, oob)
    @test isapprox(res_oob, ref_oob; atol=1e-10)
    @test all(iszero, res_oob[:, 2])
end

@testset "Parallel interpolation: validation" begin
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    rng = MersenneTwister(20261220)
    n = 40
    pos = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:n]
    ptess = VoroPlusPlus.Parallel.voronoi_tessellation(
        pos; bounds=bounds, periodic=(true, true, true), ntasks=2
    )
    ip = SibsonInterpolator(ptess)
    values = rand(rng, n)
    q = SVector(0.4, 0.5, 0.6)

    @test_throws DimensionMismatch interpolate!(zeros(2), ip, values, [q])
    @test_throws DimensionMismatch interpolate!(zeros(1), ip, values[1:end-1], [q])
    @test_throws ArgumentError interpolate!(zeros(1), ip, values, [(0.5, 0.5)])
    @test_throws ArgumentError interpolate!(zeros(1), ip, values, [(NaN, 0.5, 0.5)])
    @test_throws ArgumentError interpolate!(zeros(1), ip, values, [q]; rq=0.1)
    @test_throws ArgumentError interpolate!(zeros(1), ip, values, [(0.5, 0.5, 0.5, 0.0)])

    @test_throws DimensionMismatch interpolate!(zeros(2, 1), ip, rand(3, n), [q])
    @test_throws DimensionMismatch interpolate!(zeros(3, 1), ip, rand(3, n - 1), [q])

    # Empty query lists are accepted after validation.
    empty_res = Float64[]
    @test interpolate!(empty_res, ip, values, SVector{3,Float64}[]) === empty_res
    empty_arr = zeros(3, 0)
    @test interpolate!(empty_arr, ip, rand(3, n), SVector{3,Float64}[]) === empty_arr

    # An empty parallel tessellation (all positions outside a non-periodic box).
    pempty = VoroPlusPlus.Parallel.voronoi_tessellation(
        [SVector(-1.0, -1.0, -1.0)];
        bounds=bounds,
        periodic=(false, false, false),
        ntasks=1,
    )
    ip_empty = SibsonInterpolator(pempty)
    @test_throws ArgumentError interpolate!(zeros(1), ip_empty, [1.0], [q])
    @test_throws ArgumentError interpolate!(zeros(1, 1), ip_empty, ones(1, 1), [q])
end
