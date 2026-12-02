module VoroPlusPlus
    using Base: OneTo, @propagate_inbounds
    using Base.Threads: @spawn
    using CxxWrap
    using LinearAlgebra: Hermitian, cross, dot, eigen, norm
    using Preferences
    using Printf: Format, format
    using StaticArrays
    using voropp_wrapper_jll

    # Functions for Wall Class
    export AbstractWall
    export wall_plane, wall_cylinder, wall_cone, wall_sphere
    export add_wall!
    export point_inside, point_inside_walls

    # Functions for Container Class
    export AbstractContainer
    export Container
    export container, polydisperse_container

    export voronoi_tessellation
    export bounding_box, periodicity, ordering
    export max_radius
    export add_point!, user_ids
    export isinside
    export nearest_particle
    export compute_ghost_cell!
    export read_particles, read_polydisperse_particles, read_particles!
    export draw_particles, draw_cells_gnuplot
    export draw_particles_pov
    export eachparticle, eachcell
    #export print_custom!, draw_cells_pov!
    #export find_voronoi_cell
    #export clear, compute_all_cells
    #export sum_cell_volumes, point_inside!
    #export region_count
    #export initialize_search, frac_pos
    #export region_index, draw_domain_gnuplot
    export total_particles
    export sphere_region, box_region, reset_to_sphere!

    # Low-level C++ loop object (`voro::c_loop_subset`) backing `VoroPlusPlus.Subset`.
    # Exported for backwards compatibility and as an escape hatch; prefer
    # `sphere_region`/`box_region` — raw use is unsafe on periodic containers
    # (see docs/src/iteration.md and .known_issues #18).
    export ContainerSubsetIterator

    # Functions for VoronoiCell Class
    export VoronoiCell
    export voronoicell_box, voronoicell_tetrahedron, voronoicell_octahedron
    export reset_to_box!, reset_to_tetrahedron!, reset_to_octahedron!
    export cut_by_particle_position!
    export translate!
    export max_radius_squared
    export total_edge_distance, surface_area, volume, centroid
    export number_of_vertices, number_of_edges, number_of_faces
    export vertex_orders!
    export vertex_positions, vertex_positions!
    export get_neighbors!, append_neighbors!, neighbors
    export normals, get_normals!
    export get_face_perimeters!, face_perimeters
    export get_face_areas!, face_areas
    export get_face_vertices!, face_vertices
    export get_face_orders!, face_orders
    export get_faces!, face_neighbors, face_neighbor
    export normal, area
    export draw_pov, draw_pov_mesh
    export plane_intersects
    export draw_gnuplot
    export if_valid

    # Sibson (natural-neighbor) interpolation
    export SibsonInterpolator, sibson_weights, sibson_weights!, interpolate, interpolate!

    # Functions for Container Periodic Poly (conprdply) Class
    # export Container_Periodic_Poly
    # export conprdply_add_point!
    # export conprdply_compute_ghost_cell
    # export conprdply_draw_particles
    # export conprdply_draw_cells_gnuplot
    # export conprdply_draw_domain_gnuplot


    ####################################################3

    function set_wrapper_path(path::AbstractString=voropp_wrapper_jll.libvoropp_wrap_path)
        lib_suffix = Sys.iswindows() ? ".dll" : Sys.isapple() ? ".dylib" : ".so"
        libfile = "libvoro++wrap" * lib_suffix
        # Set it in our runtime values, as well as saving it to disk
        if isfile(path)
            @set_preferences!("VORO_JL_WRAPPER_PATH" => path)
            @info("Voro++ wrapper path set to $(path); restart your Julia session for this change to take effect!")
        elseif isfile(joinpath(path, libfile))
            @set_preferences!("VORO_JL_WRAPPER_PATH" => joinpath(path, libfile))
            @info("Voro++ wrapper path set to $(joinpath(path, libfile)); restart your Julia session for this change to take effect!")
        elseif isfile(joinpath(path, "lib", libfile))
            @set_preferences!("VORO_JL_WRAPPER_PATH" => joinpath(path, "lib", libfile))
            @info("Voro++ wrapper path set to $(joinpath(path, "lib", libfile)); restart your Julia session for this change to take effect!")
        else
            mesg = "Could not find valid wrapper library at " *
                    "$(joinpath(path, libfile)) or " *
                    "$(joinpath(path, "lib", libfile)). " *
                    "The setting has no effect."
            @warn mesg
        end
    end

    @static if @load_preference("VORO_JL_WRAPPER_PATH") !== nothing
        const VORO_JL_WRAPPER_PATH = @load_preference("VORO_JL_WRAPPER_PATH")
    else
        const VORO_JL_WRAPPER_PATH = voropp_wrapper_jll.libvoropp_wrap_path
    end

    @static if VORO_JL_WRAPPER_PATH !== nothing
        include("typedefs.jl")
        @wrapmodule(() -> VORO_JL_WRAPPER_PATH)

        include("config.jl")
        include("nested_ptr.jl")
        include("particle_index.jl")
        include("tessellation.jl")
        include("particle_info.jl")
        include("file_import.jl")
        include("cell.jl")
        include("faces.jl")
        include("iteration.jl")
        include("subset.jl")
        include("walls.jl")
        include("interpolation.jl")
        include("parallel/tessellation.jl")

        function __init__()
            @initcxx
        end
    end

end # module VoroPlusPlus
