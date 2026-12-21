"""
    VoronoiCell

A wrapper for the `voronoicell_neighbor` class representing Voronoi cells with neighbor
    tracking.
"""
VoronoiCell

"""
    VoronoiCell(max_r_sq)

Create a new Voronoi cell with `max_r_sq` as maximum squared radius.
"""
VoronoiCell(::Float64)

"""
    VoronoiCell(con::Union{Tessellation,AbstractContainer})

Create a new Voronoi cell based on the box size of `con`.
"""
VoronoiCell(con::Union{Tessellation,AbstractContainer}) = VoronoiCell(__raw(con))

function Base.copyto!(dest::VoronoiCell, src::VoronoiCell)
    __cxxwrap_copyto!(dest, src)
    return dest
end

"""
    copy(vc::AbstractVoronoiCell)

Return an independent copy of `vc`.
"""
Base.copy(::AbstractVoronoiCell)

function Base.copy(vc::VoronoiCell)
    tol = __cxxwrap_tol(vc)
    max_len_sq = tol / (10.0 * eps(Float64))
    dest = VoronoiCell(max_len_sq)
    copyto!(dest, vc)
    return dest
end

"""
    CheckedVoronoiCell

Voronoi cell with added validity flag.
"""
mutable struct CheckedVoronoiCell<:AbstractVoronoiCell
    _cell::VoronoiCellAllocated
    _valid::Bool
end

function CheckedVoronoiCell(con::AbstractContainer, itor)
    vc = VoronoiCell(con)
    valid = __cxxwrap_compute_cell!(vc, con, itor)
    return CheckedVoronoiCell(vc, valid)
end

CheckedVoronoiCell(con::Tessellation, itor) = CheckedVoronoiCell(__raw(con), itor)

Base.copy(vc::CheckedVoronoiCell) = CheckedVoronoiCell(copy(vc._cell), vc._valid)

function Base.copyto!(dest::CheckedVoronoiCell, src::CheckedVoronoiCell)
    _dest = dest._cell
    _src = src._cell
    __cxxwrap_copyto!(_dest, _src)
    dest._valid = src._valid
    return dest
end

__raw(vc::CheckedVoronoiCell) = vc._cell
__raw(vc::VoronoiCell) = vc

"""
    isvalid(vc::CheckedVoronoiCell)

Check if Voronoi cell is computed properly.
"""
Base.isvalid(vc::CheckedVoronoiCell) = vc._valid
Base.isvalid(::VoronoiCell) = true

"""
    if_valid(fn, vc::CheckedVoronoiCell, default=nothing)

If `vc` valid flag is `true`, apply function `fn` to `vc`, else return `default`.

# Examples

    if_valid(vc, 0.0) do cell
        volume(cell)
    end
"""
function if_valid(fn, vc::CheckedVoronoiCell, default=nothing)
    if isvalid(vc)
        return fn(__raw(vc))
    else
        return default
    end
end

"""
    if_valid(fn, vc::CheckedVoronoiCell, handler::Function)

If `vc` valid flag is `true`, apply function `fn` to `vc`, else call `handler()` which must
    be a zero-argument function.

# Examples

    if_valid(cell, ()->error("Cannot perform operation on a non-valid Voronoi cell")) do vc
        volume(vc)
    end
"""
function if_valid(fn, vc::CheckedVoronoiCell, handler::Function)
    if isvalid(vc)
        return fn(__raw(vc))
    else
        return handler()
    end
end

"""
    if_valid(fn, vc::VoronoiCell, default)

Apply function `fn` to `vc`. `default` is ignored, it is there only to unify the interface
    with `CheckedVoronoiCell`.
"""
function if_valid(fn, vc::VoronoiCell, default=nothing)
    return fn(vc)
end

"""
    getindex(vc::CheckedVoronoiCell)

Retrieve the cell object from `vc`.

**Warning**: `vc` keeps the ownership of the object, so that the returned object may be
    implicitly mutated during operations on `vc`.

# Returns
- `VoronoiCell`: the object held in `vc`

# Throws
- `ArgumentError`: if `vc` does not hold a valid `VoronoiCell` object
"""
function Base.getindex(vc::CheckedVoronoiCell)
    if isvalid(vc)
        return vc._cell
    else
        throw(ArgumentError("Cannot dereference an invalidated Voronoi cell"))
    end
end

"""
    take!(vc::CheckedVoronoiCell)

Retrieve the cell object from `vc` and take ownership. `vc` is invalidated after this
    operation.

# Returns
- `VoronoiCell`: the object held in `vc`

# Throws
- `ArgumentError`: if `vc` does not hold a valid `VoronoiCell` object
"""
function Base.take!(vc::CheckedVoronoiCell)
    if vc._valid
        cell = vc._cell
        vc._valid = false
        tol = __cxxwrap_tol(cell)
        max_len_sq = tol / (10.0 * eps(Float64))
        vc._cell = VoronoiCell(max_len_sq)
        return cell
    else
        throw(ArgumentError("Cannot take a value from an invalidated Voronoi cell"))
    end
end

function Base.convert(::Type{<:VoronoiCell}, vc::CheckedVoronoiCell)
    if vc._valid
        return copy(vc._cell)
    else
        throw(ArgumentError("Cannot take a value from an invalidated Voronoi cell"))
    end
end

"""
    volume(vc::AbstractVoronoiCell)

Return the volume of the Voronoi cell. For invalid cells, return 0.0.
"""
function volume(vc::AbstractVoronoiCell)
    return if_valid(vc, 0.0) do cell
        __cxxwrap_volume(cell)
    end
end

"""
    number_of_faces(vc::AbstractVoronoiCell)

Return the number of faces of the Voronoi cell. For invalid cells, return zero.
"""
function number_of_faces(vc::AbstractVoronoiCell)
    return if_valid(vc, zero(Int32)) do cell
        __cxxwrap_number_of_faces(cell)
    end
end

"""
    number_of_edges(vc::AbstractVoronoiCell)

Return the number of edges of the Voronoi cell. For invalid cells, return zero.
"""
function number_of_edges(vc::AbstractVoronoiCell)
    return if_valid(vc, zero(Int32)) do cell
        __cxxwrap_number_of_edges(cell)
    end
end

"""
    centroid(vc::AbstractVoronoiCell)

Return the centroid vector of a valid Voronoi cell or a zero vector if the cell is invalid.
"""
function centroid(vc::AbstractVoronoiCell)
    if_valid(vc, SVector(0.0, 0.0, 0.0)) do cell
        (; x, y, z) = __cxxwrap_centroid(cell)
        return SVector{3,Float64}(x, y, z)
    end
end

"""
    voronoicell_box((xmin, ymin, zmin), (xmax, ymax, zmax))

Create a Voronoi cell initialized as rectangular cuboid with provided lower and higher
    bounds.
"""
function voronoicell_box((xlo, ylo, zlo), (xhi, yhi, zhi))
    xmin, xmax, ymin, ymax, zmin, zmax = Float64.((xlo, xhi, ylo, yhi, zlo, zhi))
    v = VoronoiCell((xmax - xmin)^2 + (ymax - ymin)^2 + (zmax - zmin)^2)
    __cxxwrap_init!(v, xmin, xmax, ymin, ymax, zmin, zmax)
    return v
end

"""
    voronoicell_tetrahedron(v1, v2, v3, v4)

Create a Voronoi cell initialized as tetrahedron with given vertices.
"""
function voronoicell_tetrahedron((u1, v1, w1), (u2, v2, w2), (u3, v3, w3), (u4, v4, w4))
    x1, y1, z1 = Float64.((u1, v1, w1))
    x2, y2, z2 = Float64.((u2, v2, w2))
    x3, y3, z3 = Float64.((u3, v3, w3))
    x4, y4, z4 = Float64.((u4, v4, w4))
    xmax, xmin = extrema((x1, x2, x3, x4))
    ymax, ymin = extrema((y1, y2, y3, y4))
    zmax, zmin = extrema((z1, z2, z3, z4))
    v = VoronoiCell((xmax - xmin)^2 + (ymax - ymin)^2 + (zmax - zmin)^2)
    __cxxwrap_init_tetrahedron!(v, x1, y1, z1, x2, y2, z2, x3, y3, z3, x4, y4, z4)
    return v
end

"""
    voronoicell_octahedron(r::Real)

Create a Voronoi cell shaped as octahedron with vertices at `(r, 0, 0)`, `(-r, 0, 0)`,
    `(0, r, 0)`, `(0, -r, 0)`, `(0, 0, r)`, and `(0, 0, -r)`.
"""
function voronoicell_octahedron(r::Real)
    d = Float64(r)
    v = VoronoiCell(4*d*d)
    __cxxwrap_init_octahedron!(v, d)
    return v
end

"""
    reset_to_box!(vc::AbstractVoronoiCell, (u1, v1, w1), (u2, v2, w2))

Reshape a Voronoi cell into a rectangular cuboid with provided lower and higher bounds.
"""
function reset_to_box!(vc::VoronoiCell, (u1, v1, w1), (u2, v2, w2))
    xmin, xmax, ymin, ymax, zmin, zmax = Float64.((u1, u2, v1, v2, w1, w2))
    __cxxwrap_init!(vc, xmin, xmax, ymin, ymax, zmin, zmax)
    return vc
end

function reset_to_box!(vc::CheckedVoronoiCell, (u1, v1, w1), (u2, v2, w2))
    reset_to_box!(vc._cell, (u1, v1, w1), (u2, v2, w2))
    return vc
end

"""
    reset_to_tetrahedron!(vc::AbstractVoronoiCell, v1, v2, v3, v4)

Reshape a Voronoi cell into a tetrahedron with given vertices.
"""
function reset_to_tetrahedron!(
    vc::VoronoiCell,
    (u1, v1, w1),
    (u2, v2, w2),
    (u3, v3, w3),
    (u4, v4, w4)
)
    x1, y1, z1 = Float64.((u1, v1, w1))
    x2, y2, z2 = Float64.((u2, v2, w2))
    x3, y3, z3 = Float64.((u3, v3, w3))
    x4, y4, z4 = Float64.((u4, v4, w4))
    __cxxwrap_init_tetrahedron!(vc, x1, y1, z1, x2, y2, z2, x3, y3, z3, x4, y4, z4)
    return vc
end

function reset_to_tetrahedron!(
    vc::CheckedVoronoiCell,
    (u1, v1, w1),
    (u2, v2, w2),
    (u3, v3, w3),
    (u4, v4, w4)
)
    reset_to_tetrahedron!(vc._cell, (u1, v1, w1), (u2, v2, w2), (u3, v3, w3), (u4, v4, w4))
    return vc
end

"""
    reset_to_octahedron!(vc::AbstractVoronoiCell, r::Real)

Reshape a Voronoi cell into an octahedron with vertices at `(r, 0, 0)`, `(-r, 0, 0)`,
    `(0, r, 0)`, `(0, -r, 0)`, `(0, 0, r)`, and `(0, 0, -r)`.
"""
function reset_to_octahedron!(vc::VoronoiCell, r::Real)
    d = Float64(r)
    __cxxwrap_init_octahedron!(vc, d)
    return vc
end

function reset_to_octahedron!(vc::CheckedVoronoiCell, r::Real)
    reset_to_octahedron!(vc._cell, r)
    return vc
end

"""
    cut_by_particle_position!(vc::AbstractVoronoiCell, pos)

Cut cell `vc` by a particle located at `pos` relative to the cell center.
"""
function cut_by_particle_position!(vc::VoronoiCell, pos)
    if length(pos) == 3
        x, y, z = pos
        u, v, w = Float64.((x, y, z))
        __cxxwrap_nplane!(vc, u, v, w, zero(Int32))
    elseif length(pos) == 4
        x, y, z, rsq = pos
        u, v, w, dsq = Float64.((x, y, z, rsq))
        __cxxwrap_nplane!(vc, u, v, w, dsq, zero(Int32))
    end
    return vc
end

function cut_by_particle_position!(vc::CheckedVoronoiCell, pos)
    vc._valid = if length(pos) == 3
        x, y, z = pos
        u, v, w = Float64.((x, y, z))
        __cxxwrap_nplane!(vc._cell, u, v, w, zero(Int32))
    elseif length(pos) == 4
        x, y, z, rsq = pos
        u, v, w, dsq = Float64.((x, y, z, rsq))
        __cxxwrap_nplane!(vc._cell, u, v, w, dsq, zero(Int32))
    end
    return vc
end

"""
    plane_intersects(vc::AbstractVoronoiCell, normal, rsq) -> Bool

Return `true` if the plane with normal vector `normal` and squared distance `rsq` from the
    origin intersects the cell `vc`.

For a `CheckedVoronoiCell` with an invalid validity flag, return `false`.
"""
function plane_intersects(vc::AbstractVoronoiCell, normal, rsq::Real)
    if length(normal) != 3
        throw(ArgumentError("Plane normal must be a 3-element vector"))
    end
    x, y, z = normal
    u, v, w = Float64.((x, y, z))
    return if_valid(vc, false) do cell
        Bool(__cxxwrap_plane_intersects(cell, u, v, w, Float64(rsq)))
    end
end

function compute_cell!(
    vc::VoronoiCell, con::AbstractContainer, itr
)
    cell_is_valid = __cxxwrap_compute_cell!(vc, con, itr)
    return CheckedVoronoiCell(vc, cell_is_valid)
end

function compute_cell!(vc::CheckedVoronoiCell, con::AbstractContainer, itr)
    cell_is_valid = __cxxwrap_compute_cell!(vc._cell, __raw(con), itr)
    vc._valid = cell_is_valid
    return vc
end

function compute_cell!(vc::AbstractVoronoiCell, con::Tessellation, itr)
    return compute_cell!(vc, __raw(con), itr)
end

"""
    compute_ghost_cell!(vc::CheckedVoronoiCell, con::Tessellation{<:Container}, (x, y, z))

Compute the ghost cell for a particle located at position `(x, y, z)`.

# Limitations

The position must be strictly inside the tessellation bounds, even for periodic boundaries.
    If any of the coordinates is outside bounds or `NaN`, the cell is marked as invalid.
"""
function compute_ghost_cell!(
    vc::CheckedVoronoiCell,
    con::Tessellation{<:Container},
    (x, y, z)
)
    cell = __raw(vc)
    raw_con = __raw(con)
    xx, yy, zz = Float64.((x, y, z))
    if isinside((xx, yy, zz), con)
        vc._valid = __cxxwrap_compute_ghost_cell!(cell, raw_con, xx, yy, zz)
    else
        vc._valid = false
    end
    return vc
end

"""
    compute_ghost_cell!(vc::CheckedVoronoiCell, con::Tessellation{<:Container}, (x, y, z, r))

Compute the ghost cell for a particle of radius `r` located at position `(x, y, z)`.

# Limitations

The position must be strictly inside the tessellation bounds, even for periodic boundaries.
    If any of the coordinates is outside bounds or `NaN`, the cell is marked as invalid.
"""
function compute_ghost_cell!(
    vc::CheckedVoronoiCell,
    con::Tessellation{<:ContainerPoly},
    (x, y, z, r)
)
    cell = __raw(vc)
    raw_con = __raw(con)
    xx, yy, zz, rr = Float64.((x, y, z, r))
    if isinside((xx, yy, zz), con)
        vc._valid = __cxxwrap_compute_ghost_cell!(cell, raw_con, xx, yy, zz, rr)
    else
        vc._valid = false
    end
    return vc
end

function compute_ghost_cell!(
    cell::VoronoiCell,
    con::Tessellation{<:Container},
    (x, y, z)
)
    raw_con = __raw(con)
    xx, yy, zz = Float64.((x, y, z))
    if isinside((xx, yy, zz), con)
        valid = Bool(__cxxwrap_compute_ghost_cell!(cell, raw_con, xx, yy, zz))
    else
        valid = false
    end
    return CheckedVoronoiCell(cell, valid)
end

function compute_ghost_cell!(
    cell::VoronoiCell,
    con::Tessellation{<:ContainerPoly},
    (x, y, z, r)
)
    raw_con = __raw(con)
    xx, yy, zz, rr = Float64.((x, y, z, r))
    if isinside((xx, yy, zz), con)
        valid = Bool(__cxxwrap_compute_ghost_cell!(cell, raw_con, xx, yy, zz, rr))
    else
        valid = false
    end
    return CheckedVoronoiCell(cell, valid)
end

#############################

__get_nu(vc::VoronoiCell) = reinterpret(Ptr{Int32}, __cxxwrap_nu(vc))
__get_pts(vc::VoronoiCell) = reinterpret(Ptr{Float64}, __cxxwrap_pts(vc))
__get_ed(vc::VoronoiCell) = reinterpret(Ptr{Ptr{Int32}}, __cxxwrap_ed(vc))
__get_ne(vc::VoronoiCell) = reinterpret(Ptr{Ptr{Int32}}, __cxxwrap_ne(vc))

function __vertex_ordering(vc::VoronoiCell)
    nu = __get_nu(vc)
    total_vertices = __cxxwrap_p(vc)
    return unsafe_wrap(Array, nu, (total_vertices,); own=false)
end

function __vertex_positions(vc::VoronoiCell)
    pts = __get_pts(vc)
    total_vertices = __cxxwrap_p(vc)
    return unsafe_wrap(Array, pts, (4*total_vertices,); own=false)
end

"""
    __cycle_up(nu::UnsafeIndexable, a::Integer, p::Integer)

Return `vc.cycle_up(a-1, p-1) + 1` if `nu` is `UnsafeIndexable(__get_nu(vc))`.
"""
function __cycle_up(nu::UnsafeIndexable, a::Integer, p::Integer)
    return a == nu[p] ? one(a) : a+one(a)
end

function __reset_edges!(
    vc::VoronoiCell,
    p=__cxxwrap_p(vc),
    nu=UnsafeIndexable(__get_nu(vc)),
    ed=UnsafeIndexable(__get_ed(vc))
)
    for i in OneTo(p), j in OneTo(nu[i])
        ed_ij = ed[i, j]
        if ed_ij >= zero(ed_ij)
            error("Edge reset routine found a previously untested edge")
        else
            ed[i, j] = -ed_ij - true
        end
    end
    return vc
end

"""
    translate!(vc::AbstractVoronoiCell, d)

Translate the vertices of the Voronoi cell by a given vector.
"""
@propagate_inbounds function translate!(vc::AbstractVoronoiCell, d)
    @boundscheck if eachindex(d) != OneTo(3)
        throw(DimensionMismatch("Translation vector must be a length-3 array or tuple."))
    end
    if_valid(vc, vc) do cell
        @inbounds x, y, z = d[1], d[2], d[3]
        __cxxwrap_translate!(cell, x, y, z)
        return vc
    end
end

"""
    max_radius_squared(vc::AbstractVoronoiCell)

Compute the maximum radius squared of a vertex from the center of the cell.
"""
function max_radius_squared(vc::AbstractVoronoiCell)
    if_valid(vc, 0.0) do cell
        return __cxxwrap_max_radius_squared(cell)
    end
end

"""
    total_edge_distance(vc::AbstractVoronoiCell)

Compute the sum of edge lengths for the cell.
"""
function total_edge_distance(vc::AbstractVoronoiCell)
    if_valid(vc, 0.0) do cell
        return __cxxwrap_total_edge_distance(cell)
    end
end

"""
    surface_area(vc::AbstractVoronoiCell)

Compute the total surface area of the cell.
"""
function surface_area(vc::AbstractVoronoiCell)
    if_valid(vc, 0.0) do cell
        return __cxxwrap_surface_area(cell)
    end
end

"""
    number_of_vertices(vc::AbstractVoronoiCell)

Return the number of vertices of the cell.
"""
function number_of_vertices(vc::AbstractVoronoiCell)
    if_valid(vc, zero(Int32)) do cell
        return __cxxwrap_p(cell)
    end
end

"""
    vertex_orders!(ords::AbstractArray, vc::AbstractVoronoiCell)

Fill `ords` with vertex orders of the cell.
"""
function vertex_orders!(ords::StdVector{Int32}, vc::AbstractVoronoiCell)
    if_valid(vc, empty!(ords)) do cell
        __cxxwrap_vertex_orders!(ords, cell)
        return ords
    end
end

function vertex_orders!(ords::Vector{<:Integer}, vc::AbstractVoronoiCell)
    if_valid(vc, empty!(ords)) do cell
        p = __cxxwrap_p(cell)
        nu = UnsafeIndexable(__get_nu(cell))
        resize!(ords, p)
        @inbounds for i in 1:p
            ords[i] = nu[i]
        end
        return ords
    end
end

function vertex_orders!(ords::AbstractArray{<:Integer}, vc::AbstractVoronoiCell)
    if_valid(vc, empty!(ords)) do cell
        p = __cxxwrap_p(cell)
        nu = UnsafeIndexable(__get_nu(cell))
        if length(ords) != p
            throw(DimensionMismatch("Destination array length does not match number of vertices"))
        end
        @inbounds for i in 0:p-1
            ords[begin+i] = nu[i+true]
        end
        return ords
    end
end

function vertex_positions!(pos::StdVector{Float64}, vc::VoronoiCell)
    __cxxwrap_vertices!(pos, vc)
    return pos
end

@propagate_inbounds function vertex_positions!(
    pos::StdVector{Float64}, vc::VoronoiCell, offset
)
    @boundscheck if eachindex(offset) != OneTo(3)
        throw(DimensionMismatch("Offset for vertex positions must be a length-3 array or tuple"))
    end
    dr = offset[1], offset[2], offset[3]
    __cxxwrap_vertices!(pos, vc, Float64.(dr)...)
    return pos
end

function vertex_positions!(pos::Vector{<:Number}, vc::VoronoiCell)
    vp_raw = __vertex_positions(vc)
    len = __cxxwrap_p(vc)
    if length(pos) != 3 * len
        resize!(pos, 3 * len)
    end
    @inbounds for k in 0:len-1
        p = k << 2
        @views pos[begin+3*k:begin+3*k+2] .= 0.5 .* vp_raw[p+1:p+3]
    end
    return pos
end

"""
    vertex_positions!(pos::AbstractVector, vc::AbstractVoronoiCell[, offset])

Fill vector `pos` with the positions of cell vertices, optionally shifted by `offset`.

If `eltype(pos)` is numeric, then 3 vector elements are stored per vertex. Otherwise, 1
    vector is stored per vertex.

`offset` must be a length-3 array or tuple.
"""
@propagate_inbounds function vertex_positions!(
    pos::AbstractVector{<:Number}, vc::VoronoiCell, offset
)
    @boundscheck if eachindex(offset) != OneTo(3)
        throw(DimensionMismatch("Offset for vertex positions must be a length-3 array or tuple"))
    end
    dr = offset[1], offset[2], offset[3]
    vp_raw = __vertex_positions(vc)
    len = __cxxwrap_p(vc)
    if length(pos) != 3 * len
        resize!(pos, 3 * len)
    end
    @inbounds for k in 0:len-1
        p = k << 2
        @views pos[begin+3*k:begin+3*k+2] .= 0.5 .* vp_raw[p+1:p+3] .+ dr
    end
    return pos
end

function vertex_positions!(pos::AbstractVector, vc::VoronoiCell)
    vp_raw = __vertex_positions(vc)
    len = __cxxwrap_p(vc)
    if length(pos) != len
        resize!(pos, len)
    end
    @inbounds for k in 0:len-1
        p = k << 2
        pos[begin+k] = 0.5 .* (vp_raw[p+1], vp_raw[p+2], vp_raw[p+3])
    end
    return pos
end

@propagate_inbounds function vertex_positions!(pos::AbstractVector, vc::VoronoiCell, offset)
    @boundscheck if eachindex(offset) != OneTo(3)
        throw(DimensionMismatch("Offset for vertex positions must be a length-3 array or tuple"))
    end
    vp_raw = __vertex_positions(vc)
    len = __cxxwrap_p(vc)
    if length(pos) != len
        resize!(pos, len)
    end
    @inbounds for k in 0:len-1
        p = k << 2
        pos[begin+k] = 0.5 .* (vp_raw[p+1], vp_raw[p+2], vp_raw[p+3]) .+ offset
    end
    return pos
end

@propagate_inbounds function vertex_positions!(
    pos::AbstractArray{<:Number}, vc::VoronoiCell
)
    vp_raw = __vertex_positions(vc)
    len = __cxxwrap_p(vc)
    @boundscheck if length(pos) != 3 * len
        throw(DimensionMismatch("The length of the output array does not match the size of vertex array"))
    end
    for k in 0:len-1
        @views pos[begin+3*k:begin+3*k+2] .= 0.5 .* vp_raw[4*k+1:4*k+3]
    end
    return pos
end

@propagate_inbounds function vertex_positions!(
    pos::AbstractArray{<:Number}, vc::VoronoiCell, offset
)
    @boundscheck if eachindex(offset) != OneTo(3)
        throw(DimensionMismatch("Offset for vertex positions must be a length-3 array or tuple"))
    end
    dr = SVector{3,Float64}(offset[1], offset[2], offset[3])
    vp_raw = __vertex_positions(vc)
    len = __cxxwrap_p(vc)
    @boundscheck if length(pos) != 3 * len
        throw(DimensionMismatch("The length of the output array does not match the size of vertex array"))
    end
    for k in 0:len-1
        @views pos[begin+3*k:begin+3*k+2] .= 0.5 .* vp_raw[4*k+1:4*k+3] .+ dr
    end
    return pos
end

@propagate_inbounds function vertex_positions!(
    pos::AbstractArray, vc::CheckedVoronoiCell, offset...
)
    if_valid(vc, isempty(pos) ? pos : empty!(pos)) do cell
        vertex_positions!(pos, cell, offset...)
    end
end

@propagate_inbounds function vertex_positions(
    ::Type{Vector{T}}, vc::AbstractVoronoiCell, offset...
) where {T}
    pos = T[]
    if_valid(vc, pos) do cell
        vertex_positions!(pos, cell, offset...)
    end
end

@propagate_inbounds function vertex_positions(
    ::Type{Vector}, vc::AbstractVoronoiCell, offset...
)
    pos = SVector{3,Float64}[]
    if_valid(vc, pos) do cell
        vertex_positions!(pos, cell, offset...)
    end
end

"""
    vertex_positions(vc::AbstractVoronoiCell[, offset])

Return the positions of cell vertices, optionally shifted by `offset`.

The returned object is a `Vector{SVector{3,Float64}}`.

`offset` must be a length-3 array or tuple.
"""
@propagate_inbounds function vertex_positions(vc::AbstractVoronoiCell, offset...)
    pos = SVector{3,Float64}[]
    if_valid(vc, pos) do cell
        vertex_positions!(pos, cell, offset...)
    end
end

"""
    vertex_positions(::Type{<:Matrix}, vc::AbstractVoronoiCell[, offset])

Return the positions of cell vertices, optionally shifted by `offset`, as a 3xN numeric
    matrix.

`offset` must be a length-3 array or tuple.
"""
@propagate_inbounds function vertex_positions(
    ::Type{Matrix{T}}, vc::AbstractVoronoiCell, offset...
) where {T}
    len = isvalid(vc) ? __cxxwrap_p(vc) : zero(Int32)
    pos = Matrix{T}(undef, 3, len)
    if_valid(vc, pos) do cell
        vertex_positions!(pos, cell, offset...)
        return pos
    end
end

@propagate_inbounds function vertex_positions(
    ::Type{Matrix}, vc::AbstractVoronoiCell, offset...
)
    pos = Float64[]
    if_valid(vc, pos) do cell
        vertex_positions!(pos, cell, offset...)
    end
    return reshape(pos, 3, :)
end

"""
    vertex_barycenter(vc::AbstractVoronoiCell[, offset])

Return the arithmetic mean of vertex positions of `vc` displaced by `offset` as
    `SVector{3,Float64}`. For an invalid `CheckedVoronoiCell` return `offset`.
"""
function vertex_barycenter(vc::AbstractVoronoiCell, offset=SVector(0.0, 0.0, 0.0))
    if eachindex(offset) != OneTo(3)
        throw(DimensionMismatch("Offset for vertex positions must be a length-3 array or tuple"))
    end
    dr = SVector{3,Float64}(offset[1], offset[2], offset[3])
    if_valid(vc, dr) do cell
        vp_raw = __vertex_positions(cell)
        len = __cxxwrap_p(cell)
        com = SVector(0.0, 0.0, 0.0)
        for k in 0:len-1
            @views com += SVector{3,Float64}(vp_raw[4*k+1:4*k+3])
        end
        return 0.5 * com / len + dr
    end
end

"""
    __get_neighbors_raw!(v, cell::VoronoiCell)

Non-closure implementation of the face-neighbor extraction. Empties `v`, walks the
    cell's edge table, and restores it afterwards. The caller is responsible for checking
    cell validity.
"""
function __get_neighbors_raw!(v::AbstractVector{<:Integer}, cell::VoronoiCell)
    empty!(v)
    p = __cxxwrap_p(cell)
    nu = UnsafeIndexable(__get_nu(cell))
    ed = UnsafeIndexable(__get_ed(cell))
    ne = UnsafeIndexable(__get_ne(cell))
    for i in one(p)+true:p
        nu_i = nu[i]
        for j in OneTo(nu_i)
            k = ed[i,j] + true
            if k > zero(k)
                push!(v, ne[i,j])
                ed[i,j] = -k
                l = __cycle_up(nu, ed[i,j + nu_i]+true, k)
                while true
                    m = ed[k,l] + true
                    ed[k,l] = -m
                    l = __cycle_up(nu, ed[k,l+nu[k]]+true, m)
                    k = m
                    k == i && break
                end
            end
        end
    end
    __reset_edges!(cell, p, nu, ed)
    return v
end

"""
    get_neighbors!(v::AbstractVector, vc::AbstractVoronoiCell)

Fill `v` with the neighbor **internal indices** stored in the cell `vc` (one per face).
    Positive values denote particle faces and carry the internal particle ID `1..N`;
    negative values denote wall faces (container-boundary faces use the reserved IDs
    `-1..-6`); zero denotes an uncut face created on cell construction or shape reset.
    Use [`id_tags`](@ref)`(tess)[id]` or the translated overload
    `get_neighbors!(v, vc, tess)` to obtain user IDs for particle faces.
"""
function get_neighbors!(v::AbstractVector{<:Integer}, vc::AbstractVoronoiCell)
    if_valid(vc, empty!(v)) do cell
        return __get_neighbors_raw!(v, cell)
    end
end

"""
    neighbors(vc::AbstractVoronoiCell) -> Vector{Int32}
    neighbors(vc::AbstractVoronoiCell, tess::Tessellation) -> Vector{Int32}

Return the neighbor IDs of the cell `vc`. Without a tessellation the values are the
    **internal indices** stored in the cell: positive values denote particle faces,
    negative values denote wall faces (container-boundary faces use the reserved IDs
    `-1..-6`), and zero denotes an uncut face created on cell construction or shape reset.
    With a tessellation the particle faces are translated to **user IDs** through
    [`id_tags`](@ref)`(tess)`; wall and uncut-face IDs are passed through unchanged (they
    have no user-ID counterpart). In both cases the result has exactly one entry per face,
    in face order, so it stays aligned with `face_orders`, `normals`, `get_face_areas!`
    and `face_neighbors`. `vc` must come from `tess` (or a region/subset of it) for the
    translation to be meaningful.
"""
function neighbors(vc::AbstractVoronoiCell)
    return get_neighbors!(Int32[], vc)
end

function neighbors(vc::AbstractVoronoiCell, tess::Tessellation)
    return get_neighbors!(Int32[], vc, tess)
end

"""
    append_neighbors!(v::AbstractVector{<:Integer}, vc::AbstractVoronoiCell)
    append_neighbors!(v::AbstractVector{<:Integer}, vc::AbstractVoronoiCell, tess::Tessellation)

Append the neighbor IDs of the cell `vc` to the array `v`. Without a tessellation the
    appended values are the **internal indices** stored in the cell: positive values
    denote particle faces, negative values denote wall faces (container-boundary faces use
    the reserved IDs `-1..-6`), and zero denotes an uncut face created on cell
    construction or shape reset. With a tessellation the particle faces are translated
    to **user IDs** and wall/uncut-face IDs are passed through unchanged, keeping one
    entry per face.
"""
function append_neighbors!(v::AbstractVector{<:Integer}, vc::AbstractVoronoiCell)
    if_valid(vc, v) do cell
        p = __cxxwrap_p(cell)
        nu = UnsafeIndexable(__get_nu(cell))
        ed = UnsafeIndexable(__get_ed(cell))
        ne = UnsafeIndexable(__get_ne(cell))
        for i in one(p)+true:p
            nu_i = nu[i]
            for j in OneTo(nu_i)
                k = ed[i,j] + true
                if k > zero(k)
                    push!(v, ne[i,j])
                    ed[i,j] = -k
                    l = __cycle_up(nu, ed[i,j + nu_i]+true, k)
                    while true
                        m = ed[k,l] + true
                        ed[k,l] = -m
                        l = __cycle_up(nu, ed[k,l+nu[k]]+true, m)
                        k = m
                        k == i && break
                    end
                end
            end
        end
        __reset_edges!(cell, p, nu, ed)
        return v
    end
end

function get_neighbors!(v::StdVector{Int32}, vc::AbstractVoronoiCell)
    if_valid(vc, empty!(v)) do cell
        __cxxwrap_neighbors!(v, cell)
    end
    return v
end

"""
    get_neighbors!(v::AbstractVector{<:Integer}, vc::AbstractVoronoiCell, tess::Tessellation)

Fill `v` with the neighbor IDs of `vc`, translating the internal indices of particle
    faces to **user IDs** through [`id_tags`](@ref)`(tess)`. Wall and uncut-face IDs
    (negative and zero, respectively) have no user-ID counterpart and are passed through
    unchanged, so `v` has exactly one entry per face, in face order, and `length(v)`
    matches `face_orders`, `normals` and `get_face_areas!`.
"""
function get_neighbors!(
    v::AbstractVector{<:Integer}, vc::AbstractVoronoiCell, tess::Tessellation,
)
    get_neighbors!(v, vc)
    for (i, id) in pairs(v)
        if id > 0
            v[i] = __id_tag(tess, id)
        end
    end
    return v
end

"""
    append_neighbors!(v::AbstractVector{<:Integer}, vc::AbstractVoronoiCell, tess::Tessellation)

Append the neighbor IDs of `vc` to `v`, translating the internal indices of particle
    faces to **user IDs** through [`id_tags`](@ref)`(tess)`. Wall and uncut-face IDs
    (negative and zero, respectively) are passed through unchanged, keeping one entry per
    face in face order.
"""
function append_neighbors!(
    v::AbstractVector{<:Integer}, vc::AbstractVoronoiCell, tess::Tessellation,
)
    len_orig = lastindex(v)
    append_neighbors!(v, vc)
    for i in (len_orig+1):lastindex(v)
        if v[i] > 0
            v[i] = __id_tag(tess, v[i])
        end
    end
    return v
end

"""
    get_normals!(v::AbstractVector, vc::AbstractVoronoiCell)

Fill `v` with the normals to the faces of `vc`.

If `v` is a numeric vector, then normals are stored as 3 consecutive items. Otherwise,
    normals are stored as `SVector{3,Float64}`.
"""
get_normals!

function get_normals!(v::AbstractVector, vc::VoronoiCell)
    empty!(v)
    tol = __cxxwrap_tol(vc)
    p = __cxxwrap_p(vc)
    nu = UnsafeIndexable(__get_nu(vc))
    ed = UnsafeIndexable(__get_ed(vc))
    pts = UnsafeIndexable(__cxxwrap_pts(vc))
    # `__compute_normal!` builds its face centroid from the raw (doubled) vertex
    # storage, so the reference point must be doubled to the same scale.
    ref = 2 .* vertex_barycenter(vc)
    for i in one(p)+true:p, j in OneTo(nu[i])
        k = ed[i, j] + true
        if k > zero(k)
            nrm = __compute_normal!(ed, nu, pts, i, j, k, ref, tol)
            __append_normal!(v, nrm)
        end
    end
    __reset_edges!(vc, p, nu, ed)
    return v
end

function __compute_normal!(ed, nu, pts, i, j, k, ref, tol)
    ed[i, j] = -k
    l = __cycle_up(nu, ed[i, nu[i]+j]+true, k)
    n_ed = one(k)
    S = Hermitian(zero(SMatrix{3, 3, Float64, 9}))
    com = SVector{3,Float64}(pts[k<<2 - 3], pts[k<<2 - 2], pts[k<<2 - 1])
    while true
        n_ed += true
        m = ed[k, l] + true
        ed[k, l] = -m
        u = SVector{3,Float64}(pts[m<<2 - 3], pts[m<<2 - 2], pts[m<<2 - 1])
        du = u - com
        com += du / n_ed
        dv = u - com
        dS = du * dv'
        S += Hermitian(dS + dS')
        l = __cycle_up(nu, ed[k, nu[k]+l]+true, m)
        k = m
        k == i && break
    end
    return __finish_normal(S, com, ref, tol)
end

# `ref` is the interior reference point used to orient the normal outward. It must
# be expressed in the same coordinate scale as `com` (raw/doubled for the cell.jl
# path built from `pts`; true coordinates for the `Polygon` path in faces.jl).
function __finish_normal(
    S::Hermitian,
    com::SVector{3,Float64},
    ref::SVector{3,Float64},
    tol::Real
)
    vals, vecs = eigen(S)

    # Check threshold for numerical planarity
    if vals[1] < tol && 1.0 - vals[1] / vals[2] > tol
        nrm = vecs[:, 1]
        if dot(nrm, com - ref) < 0
            nrm = -nrm
        end
        return SVector{3,Float64}(nrm)
    end
    return zero(SVector{3,Float64})
end

function __append_normal!(v::AbstractVector{<:AbstractFloat}, nrm)
    push!(v, nrm...)
end

function __append_normal!(v::AbstractVector{<:AbstractVector}, nrm)
    push!(v, nrm)
end

function __append_normal!(v::AbstractVector{NTuple{3,Float64}}, nrm)
    push!(v, (nrm...,))
end

function get_normals!(v::AbstractVector, vc::CheckedVoronoiCell)
    if_valid(vc, empty!(v)) do cell
        get_normals!(v, cell)
    end
end

"""
    normals(vc::AbstractVoronoiCell)

Return the normals to the faces of `vc` as `Vector{SVector{3,Float64}}`.
"""
normals(vc::AbstractVoronoiCell) = get_normals!(SVector{3,Float64}[], vc)

"""
    get_face_perimeters!(v::AbstractVector{<:Number}, vc::AbstractVoronoiCell)

Fill `v` with face perimeters of cell `vc`.
"""
function get_face_perimeters!(v::AbstractVector{<:Number}, vc::AbstractVoronoiCell)
    if_valid(vc, empty!(v)) do cell
        p = __cxxwrap_p(cell)
        nu = UnsafeIndexable(__get_nu(cell))
        ed = UnsafeIndexable(__get_ed(cell))
        pts = UnsafeIndexable(__cxxwrap_pts(cell))
        for i in one(p)+true:p, j in OneTo(nu[i])
            k = ed[i, j] + true
            if k > zero(k)
                dx = pts[(k<<2)-3] - pts[(i<<2)-3]
                dy = pts[(k<<2)-2] - pts[(i<<2)-2]
                dz = pts[(k<<2)-1] - pts[(i<<2)-1]
                perim = hypot(dx, dy, dz)
                ed[i, j] = -k
                l = __cycle_up(nu, ed[i, nu[i]+j]+true, k)
                while true
                    m = ed[k, l] + true
                    dx = pts[(m<<2)-3] - pts[(k<<2)-3]
                    dy = pts[(m<<2)-2] - pts[(k<<2)-2]
                    dz = pts[(m<<2)-1] - pts[(k<<2)-1]
                    perim += hypot(dx, dy, dz)
                    ed[k, l] = -m
                    l = __cycle_up(nu, ed[k, nu[k]+l]+true, m)
                    k = m
                    k == i && break
                end
                push!(v, 0.5 * perim)
            end
        end
        __reset_edges!(cell, p, nu, ed)
        return v
    end
end

function get_face_perimeters!(v::StdVector{Float64}, vc::AbstractVoronoiCell)
    if_valid(vc, empty!(v)) do cell
        __cxxwrap_face_perimeters!(v, cell)
        return v
    end
end

"""
    face_perimeters(vc::AbstractVoronoiCell)

Return a vector storing face perimeters of cell `vc`.
"""
function face_perimeters(vc::AbstractVoronoiCell)
    v = Float64[]
    if_valid(vc, v) do cell
        get_face_perimeters!(v, cell)
    end
end

function get_face_areas!(v::StdVector{Float64}, vc::AbstractVoronoiCell)
    if_valid(vc, empty!(v)) do cell
        __cxxwrap_face_areas!(v, cell)
    end
    return v
end

"""
    get_face_areas!(v::AbstractVector{<:Number}, vc::AbstractVoronoiCell)

Fill `v` with face areas of cell `vc`.
"""
function get_face_areas!(v::AbstractVector{<:Number}, vc::AbstractVoronoiCell)
    if_valid(vc, empty!(v)) do cell
        p = __cxxwrap_p(cell)
        nu = UnsafeIndexable(__get_nu(cell))
        ed = UnsafeIndexable(__get_ed(cell))
        pts = UnsafeIndexable(__cxxwrap_pts(cell))
        for i in one(p)+true:p, j in OneTo(nu[i])
            k = ed[i, j] + true
            if k > zero(k)
                area = 0.0
                ed[i, j] = -k
                l = __cycle_up(nu, ed[i, nu[i]+j]+true, k)
                m = ed[k, l] + true
                ed[k, l] = -m
                while m != i
                    n = __cycle_up(nu, ed[k, nu[k]+l]+true, m)
                    ux = pts[(k<<2)-3] - pts[(i<<2)-3]
                    uy = pts[(k<<2)-2] - pts[(i<<2)-2]
                    uz = pts[(k<<2)-1] - pts[(i<<2)-1]

                    vx = pts[(m<<2)-3] - pts[(i<<2)-3]
                    vy = pts[(m<<2)-2] - pts[(i<<2)-2]
                    vz = pts[(m<<2)-1] - pts[(i<<2)-1]

                    wx=uy*vz - uz*vy
                    wy=uz*vx - ux*vz
                    wz=ux*vy - uy*vx
                    area += hypot(wx, wy, wz)

                    k, l = m, n
                    m = ed[k, l] + true
                    ed[k, l] = -m
                end
                push!(v, 0.125 * area)
            end
        end

        __reset_edges!(cell, p, nu, ed)
        return v
    end
end

"""
    face_areas(vc::AbstractVoronoiCell)

Return a vector storing face areas of cell `vc`.
"""
function face_areas(vc::AbstractVoronoiCell)
    v = Float64[]
    if_valid(vc, v) do cell
        get_face_areas!(v, cell)
    end
end

"""
    get_face_vertices!(v::AbstractVector{<:Integer}, vc::AbstractVoronoiCell)

Fill `v` with vertex indices for each face of cell `vc`, using 1-based indexing.

The result is a flat, face-count-prefixed encoding: for every face, the face order
`n` followed by the `n` vertex indices (`n, i₁, …, iₙ, n, i₁, …, iₙ, …`). Every
stored index can be used directly to index the vector returned by
[`vertex_positions`](@ref).
"""
function get_face_vertices!(v::AbstractVector{<:Integer}, vc::AbstractVoronoiCell)
    if_valid(vc, empty!(v)) do cell
        vp = 1
        p = __cxxwrap_p(cell)
        nu = UnsafeIndexable(__get_nu(cell))
        ed = UnsafeIndexable(__get_ed(cell))

        for i in one(p)+true:p, j in OneTo(nu[i])
            k = ed[i, j] + true
            if k > zero(k)
                push!(v, false)
                push!(v, i)
                ed[i, j] = -k
                l = __cycle_up(nu, ed[i, nu[i]+j]+true, k)
                while true
                    push!(v, k)
                    m = ed[k, l] + true
                    ed[k, l] = -m
                    l = __cycle_up(nu, ed[k, nu[k]+l]+true, m)
                    k = m
                    k == i && break
                end
                vn = length(v)
                v[vp] = vn - vp
                vp = vn + true
            end
        end
        __reset_edges!(cell, p, nu, ed)
        return v
    end
end

"""
    get_face_vertices!(vertices::AbstractVector{<:Integer},
                       offsets::AbstractVector{<:Integer},
                       vc::AbstractVoronoiCell)

Fill `vertices` with the vertex indices of all faces of cell `vc` concatenated in
face order, and `offsets` with the face offsets, so that the vertices of face `k` are
`vertices[offsets[k]:offsets[k+1]-1]`.

`offsets` has `number_of_faces(vc) + 1` entries, starts with `1`, and ends with
`length(vertices) + 1`. Indices are 1-based, as in [`get_face_vertices!`](@ref).
"""
function get_face_vertices!(
    vertices::AbstractVector{<:Integer},
    offsets::AbstractVector{<:Integer},
    vc::AbstractVoronoiCell,
)
    empty!(vertices)
    empty!(offsets)
    push!(offsets, one(eltype(offsets)))
    return if_valid(vc, vertices) do cell
        p = __cxxwrap_p(cell)
        nu = UnsafeIndexable(__get_nu(cell))
        ed = UnsafeIndexable(__get_ed(cell))

        for i in one(p)+true:p, j in OneTo(nu[i])
            k = ed[i, j] + true
            if k > zero(k)
                push!(vertices, i)
                ed[i, j] = -k
                l = __cycle_up(nu, ed[i, nu[i]+j]+true, k)
                while true
                    push!(vertices, k)
                    m = ed[k, l] + true
                    ed[k, l] = -m
                    l = __cycle_up(nu, ed[k, nu[k]+l]+true, m)
                    k = m
                    k == i && break
                end
                push!(offsets, length(vertices) + 1)
            end
        end
        __reset_edges!(cell, p, nu, ed)
        return vertices
    end
end

"""
    face_vertices(vc::AbstractVoronoiCell)

Return a vector storing indices of vertices for each face of cell `vc`, using
1-based indexing. See [`get_face_vertices!`](@ref) for the format of the result.
"""
function face_vertices(vc::AbstractVoronoiCell)
    v = Int32[]
    if_valid(vc, v) do cell
        get_face_vertices!(v, cell)
    end
end

"""
    get_face_orders!(v::AbstractVector{<:Integer}, vc::AbstractVoronoiCell)

Fill `v` with face orders of cell `vc`.
"""
function get_face_orders!(v::AbstractVector{<:Integer}, vc::AbstractVoronoiCell)
    if_valid(vc, empty!(v)) do cell
        p = __cxxwrap_p(cell)
        nu = UnsafeIndexable(__get_nu(cell))
        ed = UnsafeIndexable(__get_ed(cell))
        for i in one(p)+true:p, j in OneTo(nu[i])
            k = ed[i, j] + true
            if k > zero(k)
                q = one(k)
                ed[i, j] = -k
                l = __cycle_up(nu, ed[i, nu[i]+j]+true, k)
                while true
                    q += true
                    m = ed[k, l] + true
                    ed[k, l] = -m
                    l = __cycle_up(nu, ed[k, nu[k]+l]+true, m)
                    k = m
                    k == i && break
                end
                push!(v, q)
            end
        end
        __reset_edges!(cell, p, nu, ed)
        return v
    end
end

function get_face_orders!(v::StdVector{Int32}, vc::AbstractVoronoiCell)
    if_valid(vc, empty!(v)) do cell
        __cxxwrap_face_orders!(v, cell)
        return v
    end
end

"""
    face_orders(vc::AbstractVoronoiCell)

Return a vector storing face orders of cell `vc`.
"""
function face_orders(vc::AbstractVoronoiCell)
    v = Int[]
    if_valid(vc, v) do cell
        get_face_orders!(v, cell)
    end
end

function draw_gnuplot(path::AbstractString, vc::AbstractVoronoiCell, disp = (0.0, 0.0, 0.0))
    open(path, "w+") do io
        if_valid(vc) do cell
            draw_gnuplot(io, cell, disp)
        end
    end
end

function draw_gnuplot(io::IO, vc::CheckedVoronoiCell, disp = (0.0, 0.0, 0.0))
    if_valid(vc) do cell
        draw_gnuplot(io, cell, disp)
    end
end

"""
    draw_gnuplot(output, vc::AbstractVoronoiCell, disp=(0.0, 0.0, 0.0))

Outputs the edges of the Voronoi cell in gnuplot format to an output stream or
    to a file given by name. `disp` is a displacement to add to cell position.
"""
function draw_gnuplot(io::IO, vc::VoronoiCell, (dx, dy, dz) = (0.0, 0.0, 0.0))
    p = __cxxwrap_p(vc)
    nu = UnsafeIndexable(__get_nu(vc))
    ed = UnsafeIndexable(__get_ed(vc))
    pts = UnsafeIndexable(__cxxwrap_pts(vc))

    fmt = Format("%g %g %g\n")
    for i in one(p)+true:p, j in OneTo(nu[i])
        k = ed[i, j] + true
        if k > zero(k)
            format(io, fmt, 0.5 * pts[i<<2-3] + dx, 0.5 * pts[i<<2-2] + dy, 0.5 * pts[i<<2-1] + dz)
            l, m = i, j
            while true
                ed[k, ed[l, nu[l]+m]+true] = -l
                ed[l, m] = -k
                l = k
                format(io, fmt, 0.5 * pts[k<<2-3] + dx, 0.5 * pts[k<<2-2] + dy, 0.5 * pts[k<<2-1] + dz)
                search_edge = false
                m = one(m)
                while m <= nu[l]
                    k = ed[l, m] + true
                    if k > zero(k)
                        search_edge = true
                        break
                    end
                    m += one(m)
                end
                search_edge || break
            end
            print(io, "\n\n")
        end
    end
    __reset_edges!(vc, p, nu, ed)
    return nothing
end

"""
    draw_pov(output, vc::AbstractVoronoiCell, disp=(0.0, 0.0, 0.0))

Outputs the edges of the Voronoi cell in POV-Ray format to an output stream or
    to a file given by name. `disp` is a displacement to add to cell position.
"""
function draw_pov(io::IO, vc::VoronoiCell, (dx, dy, dz)=(0.0, 0.0, 0.0))
    p = __cxxwrap_p(vc)
    nu = UnsafeIndexable(__get_nu(vc))
    ed = UnsafeIndexable(__get_ed(vc))
    pts = UnsafeIndexable(__cxxwrap_pts(vc))

    fmtbuf = Format("%g,%g,%g")
    fmt1 = Format("sphere{<%s>,r}\n")
    fmt2 = Format("cylinder{<%s>,<%s>,r}\n")
    for (i, offset1) in zip(OneTo(p), range(0; step=4, length=p))
        p1 = pts[offset1+1], pts[offset1+2], pts[offset1+3]
        posbuf1 = format(fmtbuf, ((dx, dy, dz) .+ 0.5 .* p1)...)
        format(io, fmt1, posbuf1)
        for j in OneTo(nu[i])
            k = ed[i, j]
            if k < i-true
                offset2 = k<<2
                p2 = pts[offset2+1], pts[offset2+2], pts[offset2+3]
                posbuf2 = format(fmtbuf, ((dx, dy, dz) .+ 0.5 .* p2)...)
                if posbuf1 != posbuf2
                    format(io, fmt2, posbuf1, posbuf2)
                end
            end
        end
    end
end

function draw_pov(path::AbstractString, vc::AbstractVoronoiCell, disp = (0.0, 0.0, 0.0))
    open(path, "w+") do io
        if_valid(vc) do cell
            draw_pov(io, cell, disp)
        end
    end
end

function draw_pov(io::IO, vc::CheckedVoronoiCell, disp = (0.0, 0.0, 0.0))
    if_valid(vc) do cell
        draw_pov(io, cell, disp)
    end
end

"""
    draw_pov_mesh(output, vc::AbstractVoronoiCell, disp=(0.0, 0.0, 0.0))

Outputs the edges of the Voronoi cell in POV-Ray Mesh format to an output stream or
    to a file given by name. `disp` is a displacement to add to cell position.
"""
function draw_pov_mesh(io::IO, vc::VoronoiCell, (dx, dy, dz)=(0.0, 0.0, 0.0))
    p = __cxxwrap_p(vc)
    nu = UnsafeIndexable(__get_nu(vc))
    ed = UnsafeIndexable(__get_ed(vc))
    pts = UnsafeIndexable(__cxxwrap_pts(vc))

    format(io, Format("mesh2 {\nvertex_vectors {\n%d\n"), p)
    fmt_pt = Format(",<%g,%g,%g>\n")
    fmt_ind = Format(",<%d,%d,%d>\n")
    for i in one(p):p
        pt = pts[i<<2-3], pts[i<<2-2], pts[i<<2-1]
        format(io, fmt_pt, ((dx, dy, dz) .+ 0.5 .* pt)...)
    end
    format(io, Format("}\nface_indices {\n%d\n"),(p-2)<<1)
    for i in one(p) + true:p
        for j in one(nu[i]):nu[i]
            k = ed[i, j] + true
            if k > zero(k)
                ed[i, j] = -k
                l = __cycle_up(nu, ed[i, nu[i]+j]+true, k)
                m = ed[k, l] + true
                ed[k, l] = -m
                while m != i
                    n = __cycle_up(nu, ed[k, nu[k]+l]+true, m)
                    format(io, fmt_ind, i-true, k-true, m-true)
                    k, l = m, n
                    m = ed[k, l] + true
                    ed[k, l] = -m
                end
            end
        end
    end
    print(io, "}\ninside_vector <0,0,1>\n}\n")
    __reset_edges!(vc, p, nu, ed)
    return nothing
end

function draw_pov_mesh(path::AbstractString, vc::AbstractVoronoiCell, disp = (0.0, 0.0, 0.0))
    open(path, "w+") do io
        if_valid(vc) do cell
            draw_pov_mesh(io, cell, disp)
        end
    end
end

function draw_pov_mesh(io::IO, vc::CheckedVoronoiCell, disp = (0.0, 0.0, 0.0))
    if_valid(vc) do cell
        draw_pov_mesh(io, cell, disp)
    end
end
