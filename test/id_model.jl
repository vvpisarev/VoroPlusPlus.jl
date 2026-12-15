# Tests for the internal-ID `Tessellation` model and user-ID translation (0.3.0).

@testset "ID model: storage and translation" begin
    rng = MersenneTwister(20261202)
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    n = 64
    pos = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:n]
    uids = Int32.(1000 .+ randperm(rng, n))
    tess = voronoi_tessellation(pos; bounds=bounds, id=uids)

    @test id_tags(tess) isa Vector{Int32}
    @test length(id_tags(tess)) == n
    @test sort(id_tags(tess)) == sort(uids)

    # All Particle-producing surfaces report user IDs.
    @test all(p -> p.id in uids, eachparticle(tess))
    @test all(pair -> pair.first.id in uids, tess)
    p0 = first(eachparticle(tess))
    @test nearest_particle(tess, p0.pos).id == p0.id

    s = sphere_region(tess, (0.5, 0.5, 0.5), 0.3)
    @test all(p -> p.id in uids, eachparticle(s))

    # Cell-level neighbor APIs stay internal; the tessellation-aware overloads translate
    # particle faces to user IDs and pass non-positive boundary/wall IDs through
    # unchanged, keeping one entry per face (the six initial box faces are -1..-6, walls
    # use their wall ID, default -99).
    for (_, cell) in tess
        internal = neighbors(cell)
        @test any(>(0), internal)
        @test all(i -> i != 0, internal)
        translated = [i > 0 ? id_tags(tess)[i] : i for i in internal]
        @test neighbors(cell, tess) == translated
        @test get_neighbors!(Int32[], cell, tess) == translated
        @test append_neighbors!(Int32[], cell, tess) == translated
        @test length(neighbors(cell, tess)) == length(internal)
        @test all(id -> id > 0 ? id in uids : id < 0, translated)
    end
end

@testset "ID model: insertion order and add_point!" begin
    rng = MersenneTwister(20261203)
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    n = 32
    pos = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:n]
    uids = Int32.(700 .+ randperm(rng, n))

    tess = voronoi_tessellation(
        pos; bounds=bounds, id=uids, ordering=VoroPlusPlus.InsertionOrder()
    )
    @test [p.id for p in eachparticle(tess)] == uids
    @test [pair.first.id for pair in tess] == uids

    raw = VoroPlusPlus.container(bounds=bounds, nblocks=(4, 4, 4))
    tess2 = VoroPlusPlus.Tessellation(raw)
    @test isempty(id_tags(tess2))
    add_point!(tess2, (0.1, 0.1, 0.1))
    add_point!(tess2, Int32(42), (0.9, 0.9, 0.9))
    @test id_tags(tess2) == Int32[1, 42]
    @test sort(Int32[p.id for p in eachparticle(tess2)]) == Int32[1, 42]

    # `empty!` clears the user-ID vector in place, so aliases stay valid.
    buf = id_tags(tess2)
    empty!(tess2)
    @test id_tags(tess2) === buf
    @test isempty(buf)
    add_point!(tess2, Int32(7), (0.5, 0.5, 0.5))
    @test id_tags(tess2) == Int32[7]

    # A Subset created before empty! sees the updated alias.
    s = sphere_region(tess2, (0.5, 0.5, 0.5), 0.4)
    empty!(tess2)
    add_point!(tess2, Int32(11), (0.5, 0.5, 0.5))
    @test [p.id for p in eachparticle(s)] == Int32[11]

    # Polydisperse convenience overloads.
    poly = polydisperse_container(; bounds=bounds, nblocks=(4, 4, 4))
    add_point!(poly, (0.1, 0.1, 0.1), 0.05)
    add_point!(poly, Int32(99), (0.9, 0.9, 0.9), 0.05)
    @test id_tags(poly) == Int32[1, 99]
    @test all(p -> p.id in (1, 99) && p.radius == 0.05, eachparticle(poly))
end

@testset "ID model: drawing helpers keep user IDs" begin
    rng = MersenneTwister(20261204)
    bounds = ((-3.0, -3.0, 0.0), (3.0, 3.0, 6.0))
    pos = [SVector(-3.0 + 6.0 * rand(rng), -3.0 + 6.0 * rand(rng), 6.0 * rand(rng)) for _ in 1:20]
    uids = Int32.(500 .+ randperm(rng, length(pos)))
    tess = voronoi_tessellation(pos; bounds=bounds, id=uids)

    path = tempname()
    draw_particles(path, tess)
    written = Int32[parse(Int32, first(split(ln))) for ln in eachline(path)]
    @test sort(written) == sort(uids)
    rm(path)

    path = tempname()
    draw_particles_pov(path, tess)
    written = Int32[
        parse(Int32, split(ln)[3]) for ln in eachline(path) if startswith(ln, "// id ")
    ]
    @test sort(written) == sort(uids)
    rm(path)

    mask = tempname()
    draw_gnuplot(mask, tess; cells=false, particles=true)
    written = Int32[parse(Int32, first(split(ln))) for ln in eachline(mask * "_pts.gnu")]
    @test sort(written) == sort(uids)
    rm(mask * "_pts.gnu")

    # Polydisperse text output includes the radius.
    poly = polydisperse_container(; bounds=bounds, nblocks=(4, 4, 4))
    add_point!(poly, Int32(123), (0.1, 0.1, 0.1), 0.25)
    path = tempname()
    draw_particles(path, poly)
    fields = split(first(eachline(path)))
    @test parse(Int32, fields[1]) == 123
    @test parse(Float64, fields[5]) == 0.25
    rm(path)
end

@testset "ID model: file import keeps user IDs" begin
    tess = VoroPlusPlus.read_particles(
        "data/pack_six_cube"
        ;
        bounds=((-3.0, -3.0, 0.0), (3.0, 3.0, 6.0)),
        ordering=VoroPlusPlus.InsertionOrder(),
    )
    @test [p.id for p in eachparticle(tess)] == Int32.(1:216)
end
