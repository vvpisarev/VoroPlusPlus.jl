@testset "Parallel module surface" begin
    @test VoroPlusPlus.Parallel isa Module
    # The submodule exports nothing; all access is qualified.
    exported = filter(!=(:Parallel), names(VoroPlusPlus.Parallel))
    @test isempty(exported)
    @test !(:Tessellation in exported)
    @test !(:voronoi_tessellation in exported)
    @test !isdefined(VoroPlusPlus, :ParallelTessellation)
    @test !isdefined(VoroPlusPlus, :parallel_voronoi_tessellation)
    @test VoroPlusPlus.Parallel.Tessellation !== VoroPlusPlus.Tessellation
    @test VoroPlusPlus.Parallel.Tessellation <: VoroPlusPlus.AbstractTessellation
end

@testset "Parallel tessellation: non-periodic" begin
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    rng = MersenneTwister(20261215)
    pos = [(rand(rng), rand(rng), rand(rng)) for _ in 1:64]

    for ntasks in (1, 2, 3, 4)
        tess = VoroPlusPlus.Parallel.voronoi_tessellation(
            pos; bounds=bounds, ntasks=ntasks
        )
        @test tess isa VoroPlusPlus.Parallel.Tessellation
        @test length(tess.domain) == ntasks
        @test isapprox(VoroPlusPlus.Parallel.voronoi_volume(tess), 1.0; atol=1e-8)
        @test isapprox(
            sum(tess; init=0.0) do (part, cell)
                volume(cell)
            end,
            1.0;
            atol=1e-8,
        )
        @test isapprox(
            mapreduce(((part, cell),) -> volume(cell), +, tess; init=0.0),
            1.0;
            atol=1e-8,
        )

        count = Threads.Atomic{Int}(0)
        foreach(tess) do (part, cell)
            Threads.atomic_add!(count, 1)
            return nothing
        end
        @test count[] == length(pos)

        ids = zeros(Int, length(pos))
        map!(((part, cell),) -> part.id, ids, tess)
        @test sort(ids) == collect(1:length(pos))

        vols = zeros(length(pos))
        map!(((part, cell),) -> volume(cell), vols, tess)
        @test all(>(0), vols)
        @test isapprox(sum(vols), 1.0; atol=1e-8)
    end
end

@testset "Parallel tessellation: periodic" begin
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    rng = MersenneTwister(20261216)
    # Include particles close to the periodic faces to exercise ghost insertion.
    pos = [
        (0.999, 0.999, 0.999),
        (0.001, 0.001, 0.001),
        (0.5, 0.5, 0.5),
        [(rand(rng), rand(rng), rand(rng)) for _ in 1:61]...,
    ]

    tess = VoroPlusPlus.Parallel.voronoi_tessellation(
        pos; bounds=bounds, periodic=(true, true, true), ntasks=2
    )
    @test isapprox(VoroPlusPlus.Parallel.voronoi_volume(tess), 1.0; atol=1e-8)
    count = Threads.Atomic{Int}(0)
    foreach(tess) do (part, cell)
        Threads.atomic_add!(count, 1)
        return nothing
    end
    @test count[] == length(pos)
end
