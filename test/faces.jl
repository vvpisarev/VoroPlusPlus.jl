@testset "Voronoi faces" begin
    vc = voronoicell_box((-1.0, -1.0, -1.0), (1.0, 1.0, 1.0))
    cut_by_particle_position!(vc, (1.0, 1.0, 0.0, 2.0))

    # Types are documented but not exported.
    @test !(:VoronoiFaces in names(VoroPlusPlus))
    @test !(:Polygon in names(VoroPlusPlus))

    vf = VoroPlusPlus.VoronoiFaces(vc)
    @test vf isa AbstractVector{VoroPlusPlus.Polygon}
    @test eltype(vf) == VoroPlusPlus.Polygon
    @test length(vf) == number_of_faces(vc) == 7
    @test size(vf) == (7,)
    @test vertex_positions(vf) == vertex_positions(vc)
    @test face_neighbors(vf) == neighbors(vc)
    @test length(face_neighbors(vf)) == length(vf)

    # Each face exposes the same vertices as the flat encoding, in face order.
    pos = vertex_positions(vc)
    fv = face_vertices(vc)
    @test [length(p) for p in vf] == face_orders(vc)
    i = 1
    k = 0
    for p in vf
        k += 1
        n = fv[i]
        @test n == length(p)
        @test collect(p) == pos[fv[i+1:i+n]]
        @test face_neighbor(p) == face_neighbors(vf)[k]
        i += n + 1
    end
    @test i - 1 == length(fv)

    # Indexing and iteration agree.
    @test vf[begin] isa VoroPlusPlus.Polygon
    @test vf[end] isa VoroPlusPlus.Polygon
    for k in 1:length(vf)
        @test collect(vf[k]) == collect(collect(vf)[k])
    end
    @test_throws BoundsError vf[0]
    @test_throws BoundsError vf[length(vf)+1]

    # Normals, areas, and the split face accessor agree with the cell interface.
    @test all(isapprox(normal(p), nr; atol=1e-10) for (p, nr) in zip(vf, normals(vc)))
    @test isapprox([area(p) for p in vf], face_areas(vc); atol=1e-10)

    indices = Int32[]
    offsets = Int32[]
    @test VoroPlusPlus.get_face_vertices!(indices, offsets, vc) === indices
    @test offsets[1] == 1
    @test length(offsets) == number_of_faces(vc) + 1
    @test offsets[end] == length(indices) + 1
    rebuilt = Int32[]
    for k in 1:(length(offsets)-1)
        push!(rebuilt, offsets[k+1] - offsets[k], indices[offsets[k]:offsets[k+1]-1]...)
    end
    @test rebuilt == face_vertices(vc)

    # Standalone polygons: vector interface, geometry, and tolerance handling.
    sq = VoroPlusPlus.Polygon(
        SVector{3,Float64}[
            (-1.0, -1.0, 1.0),
            (1.0, -1.0, 1.0),
            (1.0, 1.0, 1.0),
            (-1.0, 1.0, 1.0),
        ],
        Int32(-1),
    )
    @test length(sq) == 4
    @test sq[2] == SVector(1.0, -1.0, 1.0)
    @test collect(sq) == SVector{3,Float64}[
        (-1.0, -1.0, 1.0),
        (1.0, -1.0, 1.0),
        (1.0, 1.0, 1.0),
        (-1.0, 1.0, 1.0),
    ]
    @test area(sq) ≈ 4.0
    @test centroid(sq) ≈ SVector(0.0, 0.0, 1.0)
    @test normal(sq) ≈ SVector(0.0, 0.0, 1.0)
    @test face_neighbor(sq) == -1
    @test_throws BoundsError sq[0]
    @test_throws BoundsError sq[5]

    reversed = VoroPlusPlus.Polygon(reverse(collect(sq)), Int32(-2))
    @test normal(reversed) ≈ SVector(0.0, 0.0, 1.0)
    @test centroid(reversed) ≈ SVector(0.0, 0.0, 1.0)

    bad = VoroPlusPlus.Polygon(
        SVector{3,Float64}[
            (-1.0, -1.0, 1.0),
            (1.0, -1.0, 1.0),
            (1.0, 1.0, 1.1),
            (-1.0, 1.0, 1.0),
        ],
        Int32(-1),
    )
    slight = VoroPlusPlus.Polygon(
        SVector{3,Float64}[
            (-1.0, -1.0, 1.0),
            (1.0, -1.0, 1.0),
            (1.0, 1.0, 1.001),
            (-1.0, 1.0, 1.0),
        ],
        Int32(-1),
    )
    @test all(iszero, normal(bad))
    @test all(iszero, normal(slight))
    @test !all(iszero, normal(slight; tol=0.1))

    # Empty objects, refilling, and invalidation handling.
    vf0 = VoroPlusPlus.VoronoiFaces()
    @test isempty(vf0)
    @test length(vf0) == 0
    @test eltype(vf0) == VoroPlusPlus.Polygon
    @test vertex_positions(vf0) == SVector{3,Float64}[]
    @test face_neighbors(vf0) == Int32[]
    @test_throws BoundsError vf0[1]
    @test get_faces!(vf0, vc) === vf0
    @test length(vf0) == number_of_faces(vc)
    @test empty!(vf0) === vf0
    @test length(vf0) == 0
    @test get_faces!(vf0, vc) === vf0
    @test length(vf0) == number_of_faces(vc)

    invalid = VoroPlusPlus.CheckedVoronoiCell(vc, false)
    vfi = get_faces!(VoroPlusPlus.VoronoiFaces(), invalid)
    @test isempty(vfi)
    @test isempty(vertex_positions(vfi))
    @test isempty(face_neighbors(vfi))
    empty_indices = Int32[]
    empty_offsets = Int32[]
    VoroPlusPlus.get_face_vertices!(empty_indices, empty_offsets, invalid)
    @test isempty(empty_indices)
    @test empty_offsets == Int32[1]

    # Face/neighbor order is aligned: normals point toward the respective neighbor.
    rng = MersenneTwister(1)
    pts = [rand(rng, 3) for _ in 1:30]
    tess = voronoi_tessellation(pts; bounds=((0.0, 0.0, 0.0), (1.0, 1.0, 1.0)))
    pos_by_id = Dict(p.id => p.pos for p in eachparticle(tess))
    checked_faces = 0
    for pair in tess
        part, cell = pair
        VoroPlusPlus.isvalid(cell) || continue
        for p in VoroPlusPlus.VoronoiFaces(cell)
            id = face_neighbor(p)
            haskey(pos_by_id, id) || continue
            @test dot(normal(p), pos_by_id[id] - part.pos) > 0
            checked_faces += 1
        end
    end
    @test checked_faces > 0

    # Type stability of the hot paths.
    @test @inferred(vf[1]) isa VoroPlusPlus.Polygon
    p1 = vf[1]
    @test @inferred(normal(p1)) isa SVector{3,Float64}
    @test @inferred(area(p1)) isa Float64
    @test @inferred(centroid(p1)) isa SVector{3,Float64}

    # .known_issues #16 regression: `normal` must orient outward for a cell that
    # does not contain the origin (orientation reference is the cell interior).
    vc_far = voronoicell_box((100.0, 0.0, 0.0), (102.0, 2.0, 2.0))
    c_far = centroid(vc_far)
    vf_far = VoroPlusPlus.VoronoiFaces(vc_far)
    @test all(dot(normal(p), centroid(p) - c_far) > 0 for p in vf_far)
    @test all(isapprox(normal(p), n; atol=1e-10) for (p, n) in zip(vf_far, normals(vc_far)))

    # A manually cut (neighbor-0) face far from the origin must also orient outward.
    vc_shift = voronoicell_box((-1.0, -1.0, -1.0), (1.0, 1.0, 1.0))
    cut_by_particle_position!(vc_shift, (0.0, 0.0, 1.0, -0.8))
    for p in VoroPlusPlus.VoronoiFaces(vc_shift)
        face_neighbor(p) == 0 && @test isapprox(normal(p), SVector(0.0, 0.0, 1.0))
    end
end
