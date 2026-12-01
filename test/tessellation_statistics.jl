@testset "Tessellation statistics" begin
    bounds = ((0.0, 0.0, 0.0), (1.0, 1.0, 1.0))

    # Monodisperse particles carry no radius: the wrapper reports the fixed 0.5
    mono = voronoi_tessellation([(0.2, 0.2, 0.2), (0.8, 0.8, 0.8)]; bounds=bounds)
    @test max_radius(mono) == 0.5
    @test max_radius(mono.con) == 0.5

    # A polydisperse container reports the largest radius inserted so far
    poly = polydisperse_container(; bounds=bounds, nblocks=(4, 4, 4))
    @test max_radius(poly) == 0.0

    add_point!(poly, 1, (0.3, 0.3, 0.3, 0.1))
    @test max_radius(poly) == 0.1

    add_point!(poly, 2, (0.7, 0.7, 0.7, 0.25))
    @test max_radius(poly) == 0.25
    @test max_radius(poly.con) == 0.25

    # Periodic flags do not change the reported value
    mono_pbc = voronoi_tessellation(
        [(0.2, 0.2, 0.2)]; bounds=bounds, periodic=(true, true, true)
    )
    @test max_radius(mono_pbc) == 0.5

    poly_pbc = polydisperse_container(
        ; bounds=bounds, nblocks=(4, 4, 4), periodic=(true, true, true)
    )
    add_point!(poly_pbc, 1, (0.5, 0.5, 0.5, 0.3))
    @test max_radius(poly_pbc) == 0.3
end
