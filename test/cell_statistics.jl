# Voro++'s face_vertices uses 0-based vertex indices; shift the indices of the
# flat encoding, leaving each face's leading count untouched.
function shift_face_vertex_indices(v, by)
    w = Int.(v)
    i = 1
    while i <= length(w)
        n = w[i]
        w[i+1:i+n] .+= by
        i += n + 1
    end
    return w
end

@testset "Cell Statistics" begin
    # Initialize the Voronoi cell to be a cube of side length 2, centered
    # on the origin
    vc = voronoicell_box((-1, -1, -1), (1, 1, 1))

    # Remove one edge of the cell with a single plane cut
    cut_by_particle_position!(vc, (1.0, 1.0, 0.0, 2.0))

    @test number_of_vertices(vc) == 10

    vertices_matrix = vertex_positions(Matrix, vc)
    vertices_vec = vertex_positions(vc)
    vertices_stdvec = vertex_positions!(StdVector{Float64}(), vc)

    for vert in vertices_vec
        @test hypot(vert...) <= hypot((vert .- (1.0, 1.0, 0.0))...)
    end

    @test reinterpret(Float64, normals(vc)) == get_normals!(Float64[], vc)
    @test isapprox(
        normals(vc),
        SVector{3,Float64}[
            (0,0,-1), (1,-0,0), (0,-1,0), (-1,-0,-0), (0,1,-0), (sqrt(0.5),sqrt(0.5),-0), (0,0,1)
        ];
        rtol=1e-4
    )
    @test eachcol(vertices_matrix) == vertices_vec
    @test reinterpret(Float64, vertices_vec) == vertices_stdvec
    @test reinterpret(Float64, vertices_vec) == vertex_positions!(Float64[], vc)
    @test vertices_vec == vertex_positions!(SVector{3,Float64}[], vc, (1, 1, 1)) .- Ref(SVector(1, 1, 1))
    @test vertices_vec == vertex_positions(vc, (1, 1, 1)) .- Ref(SVector(1, 1, 1))
    @test vertices_stdvec == vertex_positions!(StdVector{Float64}(), vc, (0, 0, 0))
    @test vertices_matrix == vertex_positions!(zero(vertices_matrix), vc, (1, 1, 1)) .- 1

    @test get_face_perimeters!(Float64[], vc) == get_face_perimeters!(StdVector{Float64}(), vc)

    fv = get_face_vertices!(Int[], vc)
    @test get_face_vertices!(StdVector{Int32}(), vc) == fv

    # The Julia traversal must match Voro++'s face_vertices, which is 0-based.
    raw = StdVector{Int32}()
    VoroPlusPlus.__cxxwrap_face_vertices!(raw, vc)
    @test shift_face_vertex_indices(raw, 1) == fv

    # The 1-based indices are directly usable to index vertex positions.
    pos = vertex_positions(vc)
    i = 1
    for n in face_orders(vc)
        @test fv[i] == n
        idx = fv[i+1:i+n]
        @test all(k -> 1 <= k <= length(pos), idx)
        face = pos[idx]
        nrm = cross(face[2] - face[1], face[3] - face[1])
        @test all(abs(dot(nrm, q - face[1])) <= 1e-9 for q in face)
        i += n + 1
    end
    @test i - 1 == length(fv)

    @test get_face_orders!(Int[], vc) == get_face_orders!(StdVector{Int32}(), vc)

    @test face_orders(vc) == [5, 4, 4, 4, 4, 4, 5]
    @test isapprox(face_areas(vc), [3.5, 2, 4, 4, 2, 2.82843, 3.5]; atol=1e-5)

    @test isapprox(centroid(vc), [-2/21, -2/21, 0])

    # .known_issues #16 regression: a manually cut face must be oriented outward
    # even when the cell does not contain the origin.
    vc16 = voronoicell_box((-1, -1, -1), (1, 1, 1))
    cut_by_particle_position!(vc16, (0, 0, 1, -0.8))
    @test isapprox(centroid(vc16), SVector(0.0, 0.0, -0.7); atol=1e-12)
    n16 = normals(vc16)
    # The new face (centroid z = -0.4) must point toward +z, away from the cell.
    @test any(n -> n ≈ SVector(0.0, 0.0, 1.0), n16)
    @test any(n -> n ≈ SVector(0.0, 0.0, -1.0), n16)
    @test length(n16) == 6

    # The orientation reference is the cell interior, not the origin: a cell far
    # from the origin must still get outward normals on all faces.
    vc16b = voronoicell_box((100, 0, 0), (102, 2, 2))
    c16b = centroid(vc16b)
    for (n, p) in zip(normals(vc16b), VoroPlusPlus.VoronoiFaces(vc16b))
        @test dot(n, centroid(p) - c16b) > 0
    end
end
