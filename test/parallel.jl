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

        pair_ids = [Int(part.id) for (part, cell) in tess]
        @test sort(pair_ids) == collect(1:length(pos))
        @test isapprox(
            sum(volume(cell) for (part, cell) in tess), 1.0; atol=1e-8
        )
        @test all(((part, cell),) -> isvalid(cell), tess)

        parts = eachparticle(tess)
        @test parts isa VoroPlusPlus.EachParticle{typeof(tess)}
        @test eltype(parts) == VoroPlusPlus.Particle{Nothing}
        @test sort([Int(p.id) for p in parts]) == collect(1:length(pos))
        @test all(p -> p.pos == SVector(pos[Int(p.id)]...), parts)

        cells = eachcell(tess)
        @test cells isa VoroPlusPlus.EachCell{typeof(tess)}
        @test eltype(cells) == VoroPlusPlus.CheckedVoronoiCell
        @test all(isvalid, cells)
        @test isapprox(sum(volume(c) for c in cells), 1.0; atol=1e-8)

        @test isapprox(sum(volume, eachcell(tess); init=0.0), 1.0; atol=1e-8)
        @test isapprox(
            mapreduce(volume, +, eachcell(tess); init=0.0), 1.0; atol=1e-8
        )
        @test sum(p -> Int(p.id), eachparticle(tess); init=0) ==
            sum(1:length(pos))
        @test mapreduce(_ -> 1, +, eachparticle(tess); init=0) == length(pos)

        part_count = Threads.Atomic{Int}(0)
        foreach(eachparticle(tess)) do part
            Threads.atomic_add!(part_count, 1)
            return nothing
        end
        @test part_count[] == length(pos)

        cell_count = Threads.Atomic{Int}(0)
        foreach(eachcell(tess)) do cell
            Threads.atomic_add!(cell_count, 1)
            return nothing
        end
        @test cell_count[] == length(pos)

        part_ids = zeros(Int, length(pos))
        map!(part -> Int(part.id), part_ids, eachparticle(tess))
        @test sort(part_ids) == collect(1:length(pos))

        cell_vols = zeros(length(pos))
        map!(cell -> volume(cell), cell_vols, eachcell(tess))
        @test all(>(0), cell_vols)
        @test isapprox(sum(cell_vols), 1.0; atol=1e-8)
    end
end

@testset "Parallel reductions do not share task-local accumulators" begin
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    rng = MersenneTwister(20261221)
    pos = [(rand(rng), rand(rng), rand(rng)) for _ in 1:128]
    tess = VoroPlusPlus.Parallel.voronoi_tessellation(
        pos; bounds=bounds, ntasks=4
    )

    # `__parallel_reduce` previously reused the outer `val` binding inside its
    # `do` block, boxing the accumulator and sharing it across tasks.
    for _ in 1:10
        @test sum(tess; init=0.0) do (part, cell)
            volume(cell)
        end ≈ 1.0 atol=1e-8
        @test mapreduce(((part, cell),) -> volume(cell), +, tess; init=0.0) ≈ 1.0 atol=1e-8
        @test sum(_ -> 1, eachcell(tess); init=0) == length(pos)
        @test mapreduce(_ -> 1, +, eachparticle(tess); init=0) == length(pos)
    end

    # `init` does not necessarily have the same type as the reduced values.
    @test sum(volume, eachcell(tess); init=0) ≈ 1.0 atol=1e-8
    @test mapreduce(volume, +, eachcell(tess); init=0) ≈ 1.0 atol=1e-8

    # Empty example: all subdomains are empty and the result is `init`.
    empty_tess = VoroPlusPlus.Parallel.voronoi_tessellation(
        [(SVector(-1.0, -1.0, -1.0))];
        bounds=bounds,
        periodic=(false, false, false),
        ntasks=4,
    )
    @test sum(_ -> 1.0, eachcell(empty_tess); init=0.0) == 0.0
    @test mapreduce(_ -> 1, +, eachparticle(empty_tess); init=0) == 0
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
    @test sort([Int(part.id) for (part, cell) in tess]) == collect(1:length(pos))
    @test sort([Int(p.id) for p in eachparticle(tess)]) == collect(1:length(pos))
    @test isapprox(sum(volume(c) for c in eachcell(tess)), 1.0; atol=1e-8)
end

@testset "Subdomain iteration" begin
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    rng = MersenneTwister(20261217)
    pos = [(rand(rng), rand(rng), rand(rng)) for _ in 1:64]
    tess = VoroPlusPlus.Parallel.voronoi_tessellation(
        pos; bounds=bounds, ntasks=2
    )
    @test tess.domain === tess.subdomains.domain

    all_ids = Int[]
    total_volume = 0.0
    for sub in tess.domain
        cells = eachcell(sub)
        @test cells isa VoroPlusPlus.EachCell{<:VoroPlusPlus.Subset}
        @test eltype(cells) == VoroPlusPlus.CheckedVoronoiCell
        @test all(isvalid, cells)
        cell_vols = [volume(c) for c in cells]
        @test isapprox(sum(cell_vols), sum(volume(c) for (p, c) in sub); atol=1e-10)
        total_volume += sum(cell_vols)

        parts = eachparticle(sub)
        @test parts isa VoroPlusPlus.EachParticle{<:VoroPlusPlus.Subset}
        @test eltype(parts) == VoroPlusPlus.Particle{Nothing}
        ids = sort([Int(p.id) for p in parts])
        @test ids == sort([Int(p.id) for (p, c) in sub])
        @test length(ids) == length(cell_vols)
        append!(all_ids, ids)
    end
    @test sort(all_ids) == collect(1:length(pos))
    @test isapprox(total_volume, 1.0; atol=1e-8)
end
