# Tests for the pure-Julia wall API (0.3.0): WallShape data types, auto-assigned IDs,
# Julia/C++ point_inside consistency, and wall cuts.

@testset "Walls: ID allocation and retention" begin
    rng = MersenneTwister(20261210)
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    pos = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:64]
    tess = voronoi_tessellation(pos; bounds=bounds)

    @test isempty(tess.walls)
    @test tess._next_wall_id == Int32(-7)

    add_wall!(tess, VoroPlusPlus.Plane((1.0, 0.0, 0.0), 0.9))
    add_wall!(tess, VoroPlusPlus.Sphere((0.5, 0.5, 0.5), 0.6))
    add_wall!(tess, VoroPlusPlus.Cylinder((0.5, 0.5, 0.0), (0.0, 0.0, 1.0), 0.5))
    add_wall!(tess, VoroPlusPlus.Cone((0.5, 0.5, 0.0), (0.0, 0.0, 1.0), 0.6))

    @test length(tess.walls) == 4
    @test [w._id for w in tess.walls] == Int32[-7, -8, -9, -10]
    @test tess._next_wall_id == Int32(-11)

    # `id_tag` reports the wall ID.
    for (i, w) in enumerate(tess.walls)
        @test id_tag(w) == w._id == Int32(-6 - i)
    end

    # `shape` returns the shape that was passed to `add_wall!`.
    added = (
        VoroPlusPlus.Plane((1.0, 0.0, 0.0), 0.9),
        VoroPlusPlus.Sphere((0.5, 0.5, 0.5), 0.6),
        VoroPlusPlus.Cylinder((0.5, 0.5, 0.0), (0.0, 0.0, 1.0), 0.5),
        VoroPlusPlus.Cone((0.5, 0.5, 0.0), (0.0, 0.0, 1.0), 0.6),
    )
    for (w, s) in zip(tess.walls, added)
        @test VoroPlusPlus.shape(w) isa VoroPlusPlus.WallShape
        @test VoroPlusPlus.shape(w) == s
    end

    # `empty!` keeps the walls; the next wall gets a fresh ID and the refilled
    # tessellation works.
    empty!(tess)
    @test length(tess.walls) == 4
    @test isempty(id_tags(tess))
    add_wall!(tess, VoroPlusPlus.Plane((0.0, 0.0, 1.0), 0.95))
    @test id_tag(tess.walls[end]) == Int32(-11)
    @test tess._next_wall_id == Int32(-12)

    add_point!.(Ref(tess), pos)
    @test total_particles(tess) == length(pos)
    # Iteration works with the retained walls; they clip the box, but the intersection is
    # non-empty, so some cell volume remains (see "wall cuts cells" for the quantitative
    # check).
    @test 0 < sum(volume(cell) for (_, cell) in tess) < 1.0
end

@testset "Walls: Julia/C++ point_inside consistency" begin
    rng = MersenneTwister(20261211)
    npts = 500

    shapes = (
        (VoroPlusPlus.Plane((1.0, -2.0, 0.5), 0.3), VoroPlusPlus.__wall_plane((1.0, -2.0, 0.5), 0.3, -7)),
        (VoroPlusPlus.Sphere((0.5, 0.4, 0.6), 0.25), VoroPlusPlus.__wall_sphere((0.5, 0.4, 0.6), 0.25, -7)),
        (
            VoroPlusPlus.Cylinder((0.3, 0.2, 0.1), (0.5, 1.0, -0.25), 0.2),
            VoroPlusPlus.__wall_cylinder((0.3, 0.2, 0.1), (0.5, 1.0, -0.25), 0.2, -7),
        ),
        (
            VoroPlusPlus.Cone((0.5, 0.5, 0.3), (0.1, -0.2, 1.0), 0.35),
            VoroPlusPlus.__wall_cone((0.5, 0.5, 0.3), (0.1, -0.2, 1.0), 0.35, -7),
        ),
    )

    for (shape, wall) in shapes
        handle = wall._handle
        @test VoroPlusPlus.shape(wall) == shape
        inside = 0
        for _ in 1:npts
            pt = (rand(rng), rand(rng), rand(rng))
            jl = point_inside(pt, shape)
            @test jl isa Bool
            @test jl == point_inside(pt, handle)
            inside += jl
        end
        # Sanity: the random cloud must exercise both sides of each wall.
        @test 0 < inside < npts
    end
end

@testset "Walls: boundary edge cases" begin
    # Plane: x + 2y = 1 with normal (1, 2, 0), offset 1; (0.5, 0.25, z) is exactly on it.
    plane = VoroPlusPlus.Plane((1.0, 2.0, 0.0), 1.0)
    @test !point_inside((0.5, 0.25, 0.3), plane)
    @test point_inside((0.4, 0.2, 0.3), plane)
    @test !point_inside((0.6, 0.25, 0.3), plane)

    # Sphere: point exactly on the surface is outside.
    sphere = VoroPlusPlus.Sphere((0.5, 0.5, 0.5), 0.25)
    @test !point_inside((0.75, 0.5, 0.5), sphere)
    @test point_inside((0.6, 0.5, 0.5), sphere)

    # Cylinder: point exactly at radius r from the axis is outside.
    cyl = VoroPlusPlus.Cylinder((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), 0.3)
    @test !point_inside((0.3, 0.0, 0.7), cyl)
    @test point_inside((0.29, 0.0, 0.7), cyl)

    # Cone: the boundary ray and the region behind the apex are both outside.
    cone = VoroPlusPlus.Cone((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), pi / 4)
    # At z = 0.5 the radius is tan(pi/4) * 0.5 = 0.5: exactly on the surface.
    @test !point_inside((0.5, 0.0, 0.5), cone)
    @test point_inside((0.49, 0.0, 0.5), cone)
    # Behind the apex: outside, whatever the perpendicular distance.
    @test !point_inside((0.0, 0.0, -0.1), cone)
    @test !point_inside((0.5, 0.5, -1.0), cone)

    # The C++ handles agree on all of the above edge cases.
    pairs = (
        (plane, VoroPlusPlus.__wall_plane((1.0, 2.0, 0.0), 1.0, -7)),
        (sphere, VoroPlusPlus.__wall_sphere((0.5, 0.5, 0.5), 0.25, -7)),
        (cyl, VoroPlusPlus.__wall_cylinder((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), 0.3, -7)),
        (cone, VoroPlusPlus.__wall_cone((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), pi / 4, -7)),
    )
    edge_points = (
        (0.5, 0.25, 0.3), (0.4, 0.2, 0.3), (0.6, 0.25, 0.3),
        (0.75, 0.5, 0.5), (0.6, 0.5, 0.5),
        (0.3, 0.0, 0.7), (0.29, 0.0, 0.7),
        (0.5, 0.0, 0.5), (0.49, 0.0, 0.5), (0.0, 0.0, -0.1), (0.5, 0.5, -1.0),
    )
    for (shape, wall) in pairs, pt in edge_points
        @test point_inside(pt, shape) == point_inside(pt, wall._handle)
    end
end

@testset "Walls: unknown WallShape subtype" begin
    struct MyShape <: VoroPlusPlus.WallShape end
    @test_throws ArgumentError point_inside((0.0, 0.0, 0.0), MyShape())
    cell = VoroPlusPlus.CheckedVoronoiCell(voronoicell_box((-0.4, -0.4, -0.4), (0.4, 0.4, 0.4)), true)
    @test_throws ArgumentError cut_cell!(cell, MyShape(), (0.5, 0.5, 0.5))
end

@testset "Walls: wall cuts cells" begin
    rng = MersenneTwister(20261212)
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    pos = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:128]

    ref = voronoi_tessellation(pos; bounds=bounds)
    cut = voronoi_tessellation(pos; bounds=bounds)
    add_wall!(cut, VoroPlusPlus.Plane((1.0, 0.0, 0.0), 0.5))

    vol(t) = sum(volume(cell) for (_, cell) in t)
    v_ref = vol(ref)
    v_cut = vol(cut)

    # The uncut tessellation fills the box; the plane x < 0.5 halves it.
    @test isapprox(v_ref, 1.0; atol=1e-8)
    @test v_cut < v_ref
    @test isapprox(v_cut, 0.5; atol=0.05)

    # A cell near the wall shrinks; `isinside` respects the wall.
    @test isinside((0.4, 0.5, 0.5), cut)
    @test !isinside((0.6, 0.5, 0.5), cut)
    @test isinside((0.6, 0.5, 0.5), ref)
end

@testset "Walls: cut_cell! mirrors the C++ wall cut" begin
    # For each shape, apply the C++ wall cut through `apply_walls` and the Julia-side
    # `cut_cell!` to identical cells, and require bit-identical results.
    shapes = (
        (VoroPlusPlus.Plane((1.0, -2.0, 0.5), 0.9), VoroPlusPlus.__wall_plane((1.0, -2.0, 0.5), 0.9, -77)),
        (VoroPlusPlus.Sphere((0.55, 0.4, 0.6), 0.5), VoroPlusPlus.__wall_sphere((0.55, 0.4, 0.6), 0.5, -77)),
        (
            VoroPlusPlus.Cylinder((0.4, 0.3, 0.2), (0.5, 1.0, -0.25), 0.45),
            VoroPlusPlus.__wall_cylinder((0.4, 0.3, 0.2), (0.5, 1.0, -0.25), 0.45, -77),
        ),
        (
            VoroPlusPlus.Cone((0.5, 0.5, 0.2), (0.1, -0.2, 1.0), 0.45),
            VoroPlusPlus.__wall_cone((0.5, 0.5, 0.2), (0.1, -0.2, 1.0), 0.45, -77),
        ),
    )
    centers = ((0.5, 0.5, 0.5), (0.3, 0.6, 0.45), (0.62, 0.41, 0.55))
    for (shape, wall) in shapes, pos in centers
        con = VoroPlusPlus.container(; bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0)), nblocks = (2, 2, 2))
        VoroPlusPlus.__add_wall!(con, wall._handle)

        cpp_cell = VoroPlusPlus.CheckedVoronoiCell(voronoicell_box((-0.4, -0.4, -0.4), (0.4, 0.4, 0.4)), true)
        jl_cell = VoroPlusPlus.CheckedVoronoiCell(voronoicell_box((-0.4, -0.4, -0.4), (0.4, 0.4, 0.4)), true)

        cpp_alive = Bool(VoroPlusPlus.__cxxwrap_apply_walls!(VoroPlusPlus.__raw(cpp_cell), con, pos...))
        @test cut_cell!(jl_cell, shape, pos; wall_id=Int32(-77)) === jl_cell

        @test isvalid(jl_cell) == cpp_alive == isvalid(cpp_cell)
        @test volume(jl_cell) == volume(cpp_cell)
        @test vertex_positions(Vector, jl_cell) == vertex_positions(Vector, cpp_cell)
        @test neighbors(jl_cell) == neighbors(cpp_cell)

        # The `Wall` method delegates to the shape with `id_tag(w)` and matches as well.
        wall_cell = VoroPlusPlus.CheckedVoronoiCell(voronoicell_box((-0.4, -0.4, -0.4), (0.4, 0.4, 0.4)), true)
        @test cut_cell!(wall_cell, wall, pos) === wall_cell
        @test isvalid(wall_cell) == cpp_alive
        @test neighbors(wall_cell) == neighbors(cpp_cell)
    end

    # Wall faces are tagged with the wall ID (default -99 matches the C++ default).
    cell = VoroPlusPlus.CheckedVoronoiCell(voronoicell_box((-0.4, -0.4, -0.4), (0.4, 0.4, 0.4)), true)
    cut_cell!(cell, VoroPlusPlus.Plane((1.0, 0.0, 0.0), 0.3), (0.5, 0.5, 0.5))
    @test isvalid(cell)
    @test -99 in neighbors(cell)

    # A destroying cut invalidates the cell; further cuts are no-ops.
    doomed = VoroPlusPlus.CheckedVoronoiCell(voronoicell_box((-0.4, -0.4, -0.4), (0.4, 0.4, 0.4)), true)
    @test cut_cell!(doomed, VoroPlusPlus.Plane((1.0, 0.0, 0.0), -10.0), (0.5, 0.5, 0.5)) === doomed
    @test !isvalid(doomed)
    @test volume(doomed) == 0.0
    @test cut_cell!(doomed, VoroPlusPlus.Plane((1.0, 0.0, 0.0), 10.0), (0.5, 0.5, 0.5)) === doomed
    @test !isvalid(doomed)

    # Cut/consistency check against the tessellation path: cutting a computed cell by a
    # sphere agrees with the wall-clipped tessellation for the closest cells.
    rng = MersenneTwister(20261213)
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))
    pos = [SVector(rand(rng), rand(rng), rand(rng)) for _ in 1:64]
    ref = voronoi_tessellation(pos; bounds=bounds)
    cut = voronoi_tessellation(pos; bounds=bounds)
    sphere = VoroPlusPlus.Sphere((0.5, 0.5, 0.5), 0.35)
    add_wall!(cut, sphere)

    ref_cells = Dict(p => copy(c) for (p, c) in ref)
    for (p, cell) in cut
        manual = ref_cells[p]
        cut_cell!(manual, sphere, p.pos)
        @test isvalid(manual) == isvalid(cell)
        @test isapprox(volume(manual), volume(cell); atol=1e-12)
    end
end

@testset "Walls: raw container path (developer API)" begin
    con = VoroPlusPlus.container(; bounds = ((0.0, 0.0, 0.0), (1.0, 0.5, 1.0)), nblocks = (2, 2, 2))
    w = VoroPlusPlus.WallPlane(0.0, 0.0, 1.0, 0.5, -77)
    VoroPlusPlus.__add_wall!(con, w)

    @test point_inside((0.5, 0.25, 0.25), w)
    @test !point_inside((0.5, 0.25, 0.75), w)
    @test point_inside_walls((0.5, 0.25, 0.25), con)
    @test !point_inside_walls((0.5, 0.25, 0.75), con)

    # The same handle works through the Julia-side `Wall` wrapper.
    wall = VoroPlusPlus.__wall_plane((0.0, 0.0, 1.0), 0.5, -77)
    @test point_inside((0.5, 0.25, 0.25), wall)
    @test !point_inside((0.5, 0.25, 0.75), wall)
    @test id_tag(wall) == Int32(-77)
end
