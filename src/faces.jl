# Face-resolved view of a Voronoi cell.
#
# The memory layout of the types below is an implementation detail: fields are
# prefixed with underscores and are not part of the public API.

"""
    VoroPlusPlus.Polygon

A single face of a [`VoroPlusPlus.VoronoiFaces`](@ref) collection, represented as an
    `AbstractVector` of the face's vertex positions in the order they are encountered
    when walking the face.

`Polygon`s are lightweight handles referencing the arrays of the `VoronoiFaces` they
    were obtained from. They are invalidated by calling `get_faces!` or `empty!` on that
    object; use `collect(p)` to take a copy of a face's positions.

The type is documented but not exported.
"""
struct Polygon <: AbstractVector{SVector{3,Float64}}
    _pos::Vector{SVector{3,Float64}}
    _indices::Vector{Int32}
    _offsets::Vector{Int32}
    _face_ind::Int
    _neigh_id::Int32
    _tol::Float64
    _center::SVector{3,Float64}
end

Base.IndexStyle(::Type{<:Polygon}) = IndexLinear()

Base.size(p::Polygon) = (Int(p._offsets[p._face_ind+1]) - Int(p._offsets[p._face_ind]),)

@inline function Base.getindex(p::Polygon, k::Integer)
    @boundscheck checkbounds(p, k)
    lo = @inbounds p._offsets[p._face_ind]
    ind = @inbounds p._indices[lo+k-one(k)]
    return @inbounds p._pos[ind]
end

"""
    VoroPlusPlus.Polygon(pos, neigh_id; tol=VoroPlusPlus.DEFAULT_FACE_TOL, center=SVector(0.0, 0.0, 0.0))

Construct a standalone `Polygon` from the vertex positions `pos` and the neighbor ID
    `neigh_id`. Intended for face polygons that do not belong to a `VoronoiFaces`. A `pos`
    that is not already a `Vector{SVector{3,Float64}}` is collected into one. `center` is
    the interior reference point used by [`normal`](@ref) to orient the outward normal; it
    defaults to the origin, which reproduces the historical behavior.
"""
function Polygon(
    pos::AbstractVector{SVector{3,Float64}}, neigh_id::Integer;
    tol::Real=DEFAULT_FACE_TOL,
    center::Union{AbstractVector, Tuple}=zeros(SVector{3,Float64}),
)
    verts = pos isa Vector{SVector{3,Float64}} ? pos : collect(pos)
    n = length(verts)
    indices = Int32.(1:n)
    ctr = SVector{3,Float64}(center[1], center[2], center[3])
    return Polygon(verts, indices, Int32[1, n+1], 1, Int32(neigh_id), Float64(tol), ctr)
end

"""
    face_neighbor(p::Polygon)

Return the neighbor index associated with the face `p`. This is the **internal** particle
    index stored by Voro++: positive values denote particle faces, negative values denote
    wall faces (container-boundary faces use the reserved IDs `-1..-6`), and zero denotes
    an uncut face created on cell construction or shape reset. Use `id_tags(tess)[id]` to
    translate a positive index to a user ID.
"""
face_neighbor(p::Polygon) = p._neigh_id

"""
    VoroPlusPlus.VoronoiFaces

Face-resolved geometry of a Voronoi cell, stored as a vector of
    [`VoroPlusPlus.Polygon`](@ref) faces.

The decomposition is exposed as an `AbstractVector` of faces in the same order as
    [`face_orders`](@ref), [`normals`](@ref), and [`neighbors`](@ref); `vf[i]` is the
    `i`-th face. Vertex positions are given in cell-local coordinates, the same as
    [`vertex_positions`](@ref), and the vertex indices referenced by the faces are
    1-based indices into that vector. Neighbor indices follow [`neighbors`](@ref) and are
    **internal** indices: positive values denote particle faces, negative values denote wall
    faces (container-boundary faces use the reserved IDs `-1..-6`), and zero denotes an uncut
    face created on cell construction or shape reset.

Use [`get_faces!`](@ref) to refill an existing object and [`VoroPlusPlus.VoronoiFaces`](@ref)
    `(vc)` to build one from a cell. The type is documented but not exported.
"""
mutable struct VoronoiFaces <: AbstractVector{Polygon}
    const _vertices::Vector{SVector{3,Float64}}
    const _indices::Vector{Int32}
    const _offsets::Vector{Int32}
    const _neighbors::Vector{Int32}
    _tol::Float64
    _center::SVector{3,Float64}

    function VoronoiFaces()
        return new(SVector{3,Float64}[], Int32[], Int32[1], Int32[], DEFAULT_FACE_TOL,
                   zero(SVector{3,Float64}))
    end
end

Base.IndexStyle(::Type{VoronoiFaces}) = IndexLinear()

Base.size(vf::VoronoiFaces) = (length(vf._offsets) - 1,)

@inline function Base.getindex(vf::VoronoiFaces, i::Integer)
    @boundscheck checkbounds(vf, i)
    nbr = @inbounds vf._neighbors[i]
    return Polygon(vf._vertices, vf._indices, vf._offsets, Int(i), nbr, vf._tol, vf._center)
end

"""
    vertex_positions(vf::VoronoiFaces)

Return the vertex positions stored in `vf`, in cell-local coordinates.
"""
vertex_positions(vf::VoronoiFaces) = vf._vertices

"""
    face_neighbors(vf::VoronoiFaces)

Return the neighbor indices of the faces of `vf`, in face order. The values are the
    **internal** indices stored by Voro++: positive values denote particle faces, negative
    values denote wall faces (container-boundary faces use the reserved IDs `-1..-6`), and
    zero denotes an uncut face created on cell construction or shape reset.
"""
face_neighbors(vf::VoronoiFaces) = vf._neighbors

"""
    empty!(vf::VoronoiFaces)

Empty all internal buffers of `vf`. The stored tolerance is left unchanged; the
orientation center is reset to the origin.
"""
function Base.empty!(vf::VoronoiFaces)
    empty!(vf._vertices)
    empty!(vf._indices)
    empty!(vf._offsets)
    push!(vf._offsets, Int32(1))
    empty!(vf._neighbors)
    vf._center = zero(SVector{3,Float64})
    return vf
end

"""
    get_faces!(vf::VoronoiFaces, vc::AbstractVoronoiCell)

Fill `vf` with the face geometry of cell `vc`, overwriting its contents, and return
`vf`. For invalid `CheckedVoronoiCell`s, `vf` is left empty.
"""
function get_faces!(vf::VoronoiFaces, vc::AbstractVoronoiCell)
    empty!(vf)
    return if_valid(vc, vf) do cell
        vf._tol = __cxxwrap_tol(cell)
        vf._center = vertex_barycenter(cell)
        vertex_positions!(vf._vertices, cell)
        get_face_vertices!(vf._indices, vf._offsets, cell)
        get_neighbors!(vf._neighbors, cell)
        __check_faces!(vf, cell)
        return vf
    end
end

"""
    VoroPlusPlus.VoronoiFaces(vc::AbstractVoronoiCell)

Construct a `VoronoiFaces` from the face geometry of `vc`. For invalid
    `CheckedVoronoiCell`s, the result is empty.
"""
VoronoiFaces(vc::AbstractVoronoiCell) = get_faces!(VoronoiFaces(), vc)

function __check_faces!(vf::VoronoiFaces, cell::VoronoiCell)
    nf = number_of_faces(cell)
    length(vf._neighbors) == nf ||
        error("VoronoiFaces: expected $(nf) face neighbors, got $(length(vf._neighbors))")
    length(vf._vertices) == number_of_vertices(cell) ||
        error("VoronoiFaces: vertex count does not match the cell")
    length(vf._offsets) == nf + 1 ||
        error("VoronoiFaces: expected $(nf + 1) face offsets, got $(length(vf._offsets))")
    vf._offsets[1] == 1 ||
        error("VoronoiFaces: the first face offset must be 1")
    vf._offsets[end] == length(vf._indices) + 1 ||
        error("VoronoiFaces: the last face offset must be length(indices) + 1")
    all(off -> 1 <= off <= length(vf._indices) + 1, vf._offsets) ||
        error("VoronoiFaces: face offset out of range")
    all(ind -> 1 <= ind <= length(vf._vertices), vf._indices) ||
        error("VoronoiFaces: vertex index out of range")
    return vf
end

"""
    normal(p::Polygon; tol)

Return the outward normal of the face `p` as a unit `SVector{3,Float64}`, computed by
    the same fit as [`normals`](@ref): the eigenvector of the smallest eigenvalue of the
    face's scatter matrix, oriented away from the cell center. For polygons obtained from
    a cell, the orientation reference is the cell's vertex barycenter; for standalone
    polygons it is the `center` passed to the constructor (the origin by default).

Returns a zero vector if the face is degenerate or not planar within `tol`. By
    default `tol` is the planarity tolerance recorded for the polygon, which is the
    tolerance of the Voronoi cell it came from.
"""
function normal(p::Polygon; tol::Real=p._tol)
    n = length(p)
    n < 3 && return zero(SVector{3,Float64})
    com = zero(SVector{3,Float64})
    @inbounds for k in 1:n
        com += p[k]
    end
    com /= n
    S = zero(SMatrix{3,3,Float64,9})
    @inbounds for k in 1:n
        d = p[k] - com
        S += d * d'
    end
    return __finish_normal(Hermitian(S), com, p._center, tol)
end

"""
    area(p::Polygon)

Return the area of the face `p`. The calculation uses Newell's method, which is exact
    for the planar faces of a Voronoi cell.
"""
function area(p::Polygon)
    n = length(p)
    n < 3 && return 0.0
    s = zero(SVector{3,Float64})
    @inbounds for k in 1:n
        s += cross(p[k], p[mod1(k+1, n)])
    end
    return norm(s) / 2
end

"""
    centroid(p::Polygon)

Return the area centroid of the face `p`. The calculation assumes a planar convex
    face, as produced by a Voronoi cell; a vertex mean is returned if the face has
    vanishing area.
"""
function centroid(p::Polygon)
    n = length(p)
    n == 0 && return zero(SVector{3,Float64})
    n < 3 && return sum(p) / n
    v0 = p[1]
    acc = zero(SVector{3,Float64})
    A = 0.0
    @inbounds for k in 2:n-1
        a = cross(p[k] - v0, p[k+1] - v0)
        w = norm(a)
        A += w
        acc += (v0 + p[k] + p[k+1]) * (w / 3)
    end
    return A > 0 ? acc / A : sum(p) / n
end

Base.show(io::IO, vf::VoronoiFaces) = print(io, "VoronoiFaces(", length(vf), " faces)")

function Base.show(io::IO, ::MIME"text/plain", vf::VoronoiFaces)
    return print(io, "VoronoiFaces(", length(vf), " faces, ",
                 length(vf._vertices), " vertices)")
end

Base.show(io::IO, p::Polygon) =
    print(io, "Polygon(", length(p), " vertices, neighbor ", p._neigh_id, ")")

Base.show(io::IO, ::MIME"text/plain", p::Polygon) =
    print(io, "Polygon(", length(p), " vertices, neighbor ", p._neigh_id, ")")
