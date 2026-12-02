"""
    VoroPlusPlus.ParticleIndex

Internal cache mapping the sequential internal particle IDs `1..N` of a
    [`Tessellation`](@ref) to the data needed for local cell recomputation:

* `pos[i]`: stored (primary-domain) position of internal particle `i`;
* `ijk[i]`, `q[i]`: block index and in-block index accepted by
  `voro::container::compute_cell`;
* `radius[i]`: particle radius (the `Container` compatibility value for
  monodisperse tessellations; used only by the radical/`ContainerPoly` paths);
* `volume[i]`: volume of the Voronoi cell for the `i`-th particle;
* `n`: number of cached particles.

The index is built lazily by [`VoroPlusPlus.SibsonInterpolator`](@ref) and stored in
    `Tessellation.index`. It is rebuilt in place with the unordered iterator and
    invalidated by `add_point!`, `empty!` and `add_wall!`; raw use of the low-level
    `__cxxwrap_put!` bindings bypasses that invalidation.

The type is documented but not exported.
"""
mutable struct ParticleIndex
    const pos::Vector{SVector{3,Float64}}
    const ijk::Vector{Int32}
    const q::Vector{Int32}
    const radius::Vector{Float64}
    const volume::Vector{Float64}
    n::Int
end

function ParticleIndex()
    return ParticleIndex(
        SVector{3,Float64}[],
        Int32[],
        Int32[],
        Float64[],
        Float64[],
        0
    )
end

function Base.empty!(idx::ParticleIndex)
    empty!(idx.pos)
    empty!(idx.ijk)
    empty!(idx.q)
    empty!(idx.radius)
    empty!(idx.volume)
    idx.n = 0
    return idx
end

function Base.resize!(idx::ParticleIndex, sz::Integer)
    resize!(idx.pos, sz)
    resize!(idx.ijk, sz)
    resize!(idx.q, sz)
    resize!(idx.radius, sz)
    resize!(idx.volume, sz)
    idx.n = sz
    return idx
end
