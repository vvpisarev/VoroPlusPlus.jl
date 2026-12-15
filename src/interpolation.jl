#
# Sibson (natural-neighbor) interpolation.
#
# The implementation follows the stolen-volume construction: inserting the query point
# into the tessellation cuts each natural neighbor's cell by exactly one plane, and the
# volume lost by that neighbor, divided by the volume of the new (ghost) cell, is its
# Sibson coordinate. `sum(stolen) == volume(ghost)` holds exactly for valid neighbor cells
# (verified for monodisperse, polydisperse, periodic and box-clipped queries), so the
# normalized weights are the natural-neighbor coordinates.
#
# The heavy per-neighbor work needs the block coordinates `(ijk, q)` of each particle.
# Those are cached once in `Tessellation.index` (see `ParticleIndex`); the ghost cell's
# face records then give the natural-neighbor internal IDs directly.

"""
    __rebuild_index!(tess::Tessellation) -> ParticleIndex

Rebuild `tess.index` in place with one sweep over all particles. Besides the position,
    block index and radius, this caches each particle's cell volume, which the
    interpolation core uses as the denominator of the stolen-volume ratio.

The sweep uses the **unordered** `c_loop_all` iterator. This is safe for computing cells
    (unlike `c_loop_subset`, see `.known_issues` #18) and it also makes the index
    independent of `tess.ord`. The raw bindings are used deliberately: the IDs read here
    are internal IDs, not user IDs.

The particle count is taken from `length(tess.user_ids)`, which `add_point!` and `empty!`
    maintain in `O(1)`; Voro++'s `total_particles()` itself performs an `O(N)` sweep.
"""
function __rebuild_index!(tess::Tessellation)
    raw = __raw(tess)
    idx = tess.index
    n = length(tess.user_ids)

    empty!(idx)
    resize!(idx, n)
    idx.n = 0            # mark incomplete until the sweep finishes
    n == 0 && return idx

    vc = CheckedVoronoiCell(VoronoiCell(raw), false)
    itor = __container_iterator(raw, UnspecifiedOrder())
    __start!(itor) ||
        throw(ArgumentError("Could not iterate over a non-empty tessellation"))

    while true
        (; x, y, z, r, id) = __cxxwrap_particle_info(itor)
        (; ijk, q) = __cxxwrap_loop_state(itor)
        k = Int(id)
        if !(1 <= k <= n)
            empty!(idx)
            throw(
                ArgumentError(
                    "Particle index build found internal ID $k outside 1:$n; the " *
                    "interpolator requires particles to be inserted through `add_point!`",
                ),
            )
        end
        idx.pos[k] = SVector(x, y, z)
        idx.ijk[k] = Int32(ijk)
        idx.q[k] = Int32(q)
        idx.radius[k] = r
        compute_cell!(vc, raw, itor)
        idx.volume[k] = volume(vc)
        __next!(itor) || break
    end
    idx.n = n
    return idx
end

"""
    __get_index!(tess::Tessellation) -> ParticleIndex

Return the cached [`ParticleIndex`](@ref) of `tess`, rebuilding it in place if the
    particle count no longer matches the cached count. `add_point!`, `empty!` and
    `add_wall!` clear the index eagerly.

The count is `length(tess.user_ids)` rather than Voro++'s `total_particles()`, which
    performs an `O(N)` sweep; this keeps the per-query index check `O(1)`.
"""
function __get_index!(tess::Tessellation)
    idx = tess.index
    if idx.n != length(tess.user_ids)
        idx = __rebuild_index!(tess)
    end
    return idx
end

"""
    SibsonInterpolator(tess::Tessellation)

Reusable natural-neighbor (Sibson) interpolator for `tess`. Construction performs one
    `O(N)` sweep that caches the per-particle block coordinates and cell volumes; each
    subsequent query computes one ghost cell and one cell per natural neighbor (typically
    ~14 cells).

The interpolator owns mutable scratch cells and the ghost cell's edge/face and neighbor
    buffers. It must not be used concurrently on the same container:
    Voro++ has a single internal `voro_compute` per container, and `compute_ghost_cell`
    temporarily mutates the container (see `.known_issues` #6 and #7). Use one
    interpolator per thread.

`interpolate(ip, values, xq)` performs its own accumulation loop and is allocation-free
    after the first query for a given container. `sibson_weights(ip, xq)` allocates
    independent user-ID/weight arrays; the mutating overloads `sibson_weights!` fill
    caller-provided buffers instead.

Adding particles with [`add_point!`](@ref) (or `empty!` / `read_particles!`) invalidates
    the cached particle index; the next query rebuilds it automatically.
"""
mutable struct SibsonInterpolator{T<:Tessellation}
    const tess::T
    const poly::Bool
    const ghost::CheckedVoronoiCell
    const scratch::VoronoiCellAllocated
    const ne::Vector{Int32}
    const seen::Vector{Int32}
end

function SibsonInterpolator(tess::Tessellation)
    __get_index!(tess)
    raw = __raw(tess)
    return SibsonInterpolator{typeof(tess)}(
        tess,
        tess isa Tessellation{<:ContainerPoly},
        CheckedVoronoiCell(VoronoiCell(raw), false),
        VoronoiCell(raw),
        Int32[],
        Int32[],
    )
end

"""
    __box_scale(tess::Tessellation)

Return the largest side length of the bounding box, used to scale the coincidence
    tolerance of the degenerate-query fallback.
"""
function __box_scale(tess::Tessellation)
    lo, hi = bounding_box(tess)
    return maximum((hi[1] - lo[1], hi[2] - lo[2], hi[3] - lo[3]))
end

"""
    __sibson_query(tess, xq)

Validate a 3-element query position, wrap periodic axes into the primary domain and return
    it as a 3-tuple of `Float64`.
"""
function __sibson_query(tess::Tessellation, xq)
    length(xq) == 3 ||
        throw(ArgumentError("Sibson query point must have 3 coordinates, got $(length(xq))"))
    q = (Float64(xq[1]), Float64(xq[2]), Float64(xq[3]))
    all(isfinite, q) ||
        throw(ArgumentError("Sibson query point must have finite coordinates, got $xq"))
    per = periodicity(tess)
    if any(per)
        lo, hi = bounding_box(tess)
        qq = MVector{3,Float64}(q)
        @inbounds for k in 1:3
            if per[k]
                L = hi[k] - lo[k]
                L > 0 ||
                    throw(ArgumentError("Periodic axis $k has non-positive length $L"))
                qq[k] = lo[k] + mod(qq[k] - lo[k], L)
            end
        end
        return Tuple(qq)
    end
    return q
end

"""
    __parse_query(tess, xq, rq)

Split a query into a validated 3-element position and a query radius. A 4-element query is
    accepted only for polydisperse tessellations; the fourth entry is then the query
    radius.
"""
function __parse_query(tess::Tessellation{<:Container}, xq, rq::Real)
    if length(xq) == 4
        throw(
            ArgumentError(
                "A query radius is only supported for polydisperse " *
                "(`ContainerPoly`) tessellations",
            ),
        )
    elseif length(xq) != 3
        throw(ArgumentError("Sibson query point must have 3 coordinates, got $(length(xq))"))
    end
    iszero(rq) ||
        throw(
            ArgumentError(
                "A query radius is only supported for polydisperse " *
                "(`ContainerPoly`) tessellations",
            ),
        )
    return __sibson_query(tess, xq), 0.0
end

function __parse_query(tess::Tessellation{<:ContainerPoly}, xq, rq::Real)
    local q, rr
    if length(xq) == 4
        iszero(rq) ||
            throw(
                ArgumentError(
                    "Give the query radius either as the fourth coordinate or with `rq=`, " *
                    "not both",
                ),
            )
        q = (xq[1], xq[2], xq[3])
        rr = Float64(xq[4])
    elseif length(xq) == 3
        q = xq
        rr = Float64(rq)
    else
        throw(
            ArgumentError(
                "Sibson query point must have 3 coordinates (or 4 to include a radius), " *
                "got $(length(xq))",
            ),
        )
    end
    isfinite(rr) || throw(ArgumentError("Query radius must be finite, got $rr"))
    rr >= 0 || throw(ArgumentError("Query radius must be non-negative, got $rr"))
    return __sibson_query(tess, q), rr
end

"""
    __sibson_fallback_id(tess, q) -> Int32

Return the internal ID of the nearest particle when `q` is within `1e-8` box scales of it,
    or `0` if the query is not coincident with a particle. Used when the ghost cell is
    invalid. The internal ID comes directly from `find_voronoi_cell`, so no user-ID
    translation or full-index search is needed (and duplicate user IDs are irrelevant).
"""
function __sibson_fallback_id(
    tess::Tessellation, q, box_scale::Float64=__box_scale(tess)
)
    (; x, y, z, r, id) = __cxxwrap_find_voronoi_cell(
        __raw(tess), Float64(q[1]), Float64(q[2]), Float64(q[3]),
    )
    r > 0 || return Int32(0)
    d = minimum_image_distance(tess, SVector(x, y, z), q)
    d <= 1e-8 * box_scale || return Int32(0)
    return Int32(id)
end

"""
    __sibson_setup!(ip, q, rq) -> (ghost_volume, fallback_id)

Prepare a query: compute the ghost cell and fill `ip.ne` with the raw face-neighbor
    internal IDs. Returns the ghost-cell volume and `0` for a normal query. If the ghost
    cell is invalid (coincident query, out of bounds, wall destruction), returns
    `(0.0, fallback_id)` where `fallback_id > 0` selects the single-particle fallback and
    `0` means an empty result.
"""
function __sibson_setup!(
    ip::SibsonInterpolator, q, rq::Float64, box_scale::Float64=__box_scale(ip.tess)
)
    tess = ip.tess
    ghost = ip.ghost
    empty!(ip.ne)
    if ip.poly
        compute_ghost_cell!(ghost, tess, (q[1], q[2], q[3], rq))
    else
        compute_ghost_cell!(ghost, tess, q)
    end
    if !isvalid(ghost)
        return 0.0, __sibson_fallback_id(tess, q, box_scale)
    end
    ghost_volume = volume(ghost)
    if !(ghost_volume > 0.0)
        return 0.0, __sibson_fallback_id(tess, q, box_scale)
    end
    __get_neighbors_raw!(ip.ne, __raw(ghost))
    return ghost_volume, Int32(0)
end

"""
    __stolen_volume!(ip, j, idx, raw, q, rq) -> Float64

Return the volume that the cell of internal particle `j` loses when the query `q` is
    inserted, or `0.0` if the cell cannot be recomputed or the loss is below the numerical
    threshold. `idx` and `raw` are the cached particle index and the raw container.
"""
function __stolen_volume!(
    ip::SibsonInterpolator, j::Int32, idx::ParticleIndex, raw, q, rq::Float64,
)
    V = idx.volume[j]
    V > 0.0 || return 0.0
    Bool(__cxxwrap_compute_cell!(ip.scratch, raw, idx.ijk[j], idx.q[j])) || return 0.0
    d = minimum_image_displacement(ip.tess, q, idx.pos[j])
    if ip.poly
        # Radical-plane convention: r_scale = |d|² + r_neighbor² - r_query².
        rsq = sum(abs2, d) + idx.radius[j]^2 - rq^2
        cut_by_particle_position!(ip.scratch, (d[1], d[2], d[3], rsq))
    else
        cut_by_particle_position!(ip.scratch, d)
    end
    stolen = V - volume(ip.scratch)
    return stolen > 1e-12 * V ? stolen : 0.0
end

@inline __value_id(::Nothing, j::Integer) = Int(j)
@inline __value_id(value_ids::AbstractVector{<:Integer}, j::Integer) =
    Int(@inbounds value_ids[j])

"""
    __sibson_interpolate_value(ip, values, q, rq, normalize, value_ids, box_scale)

Evaluate scalar values at an already validated and parsed query `q`. `value_ids` maps
    local internal particle IDs of `ip.tess` to value-array indices (`nothing` means use
    the internal IDs directly).
"""
function __sibson_interpolate_value(
    ip::SibsonInterpolator,
    values::AbstractVector,
    q,
    rq::Float64,
    normalize::Bool,
    value_ids,
    box_scale::Float64,
)
    Tacc = Base.promote_op(*, eltype(values), Float64)
    # `zero(Tacc)` is not defined for every value type that supports accumulation;
    # multiplying the first value by 0.0 gives the correct zero of the promoted type.
    acc = convert(Tacc, values[firstindex(values)] * 0.0)
    ghost_volume, fallback_id = __sibson_setup!(ip, q, rq, box_scale)
    if fallback_id > 0
        return values[__value_id(value_ids, fallback_id)] * 1.0
    end
    ghost_volume > 0.0 || return acc * 0.0

    idx = __get_index!(ip.tess)
    raw = __raw(ip.tess)
    empty!(ip.seen)
    total = 0.0
    for j in ip.ne
        j > 0 || continue              # boundary/wall faces are non-positive
        j in ip.seen && continue
        push!(ip.seen, j)
        (1 <= Int(j) <= idx.n) || continue
        stolen = __stolen_volume!(ip, j, idx, raw, q, rq)
        acc += values[__value_id(value_ids, j)] * stolen
        total += stolen
    end
    total > 0.0 || return acc * 0.0
    denom = normalize ? total : ghost_volume
    return acc / denom
end

# Output helpers for the mutating weights API. `Vector`s are cleared and grown with
# `push!`, so their final length is the number of written entries. Other `AbstractVector`s
# (e.g. views) must already have enough capacity and receive the first `n` entries.
@inline function __init_output!(v::Vector)
    empty!(v)
    return v
end
@inline __init_output!(v::AbstractVector) = v
@inline __init_output!(::Nothing) = nothing

@inline function __store_output!(v::Vector, k::Int, x)
    push!(v, x)
    return v
end
@inline function __store_output!(v::AbstractVector, k::Int, x)
    k <= length(v) ||
        throw(
            DimensionMismatch(
                "output vector has length $(length(v)), but the query produced $k entries",
            ),
        )
    @inbounds v[k] = x
    return v
end
@inline __store_output!(::Nothing, k::Int, x) = nothing

"""
    __sibson_weights_loop!(ids, w, ip, q, rq, normalize) -> n

Weight-filling loop used by the mutating `sibson_weights!` methods. `ids` may be `nothing`
    to request weights only. Raw stolen volumes are written into `w` and then scaled in
    place, so no auxiliary volume buffer is needed.
"""
function __sibson_weights_loop!(
    ids, w::AbstractVector, ip::SibsonInterpolator, q, rq::Float64, normalize::Bool,
)
    tess = ip.tess
    ghost_volume, fallback_id = __sibson_setup!(ip, q, rq)
    __init_output!(ids)
    __init_output!(w)
    if fallback_id > 0
        __store_output!(ids, 1, tess.user_ids[Int(fallback_id)])
        __store_output!(w, 1, 1.0)
        return 1
    end
    ghost_volume > 0.0 || return 0

    idx = __get_index!(tess)
    raw = __raw(tess)
    empty!(ip.seen)
    total = 0.0
    k = 0
    for j in ip.ne
        j > 0 || continue              # boundary/wall faces are non-positive
        j in ip.seen && continue
        push!(ip.seen, j)
        (1 <= Int(j) <= idx.n) || continue
        stolen = __stolen_volume!(ip, j, idx, raw, q, rq)
        stolen > 0.0 || continue
        k += 1
        __store_output!(ids, k, tess.user_ids[j])
        __store_output!(w, k, stolen)
        total += stolen
    end
    k == 0 && return 0
    scale = normalize ? inv(total) : inv(ghost_volume)
    @inbounds for i in 1:k
        w[i] *= scale
    end
    return k
end

"""
    sibson_weights(ip::SibsonInterpolator, xq; normalize=true, rq=0.0)
        -> (user_ids, weights)
    sibson_weights(tess::Tessellation, xq; normalize=true, rq=0.0)
        -> (user_ids, weights)
    sibson_weights(w::AbstractVector, ip::SibsonInterpolator, xq; ...)
        -> n

Return the Sibson (natural-neighbor) weights of the query point `xq` and the **user IDs**
    of the natural neighbors.

With `normalize=true` (the default) the weight of neighbor `i` is `stolen_i / Σ stolen_j`;
    with `normalize=false` it is the raw coordinate `stolen_i / volume(ghost)`. The two
    agree when the stolen volumes partition the ghost cell, but the normalized form is
    more robust for a query very close to a particle (the ghost cell can become
    inaccurate there, while the stolen volumes stay well behaved).

The third form is a **mutating** convenience overload: it fills `w` and returns the number
    of weights written. Prefer the bang version [`sibson_weights!`](@ref). A `Vector`
    output is resized to the number of natural neighbors and reuses its capacity; other
    `AbstractVector`s (e.g. views) must have at least that many entries.

For polydisperse (`ContainerPoly`) tessellations the query radius can be given either as
    a fourth coordinate, `sibson_weights(ip, (x, y, z, rq))`, or with the `rq` keyword
    (default `0.0`). For monodisperse tessellations a nonzero radius is an error.

Periodic queries are wrapped into the primary domain. A query outside a non-periodic
    container, or one whose ghost cell cannot be computed and is not coincident with a
    particle, returns empty vectors.

The returned arrays are independent: they remain valid across subsequent queries.

The no-interpolator method builds a temporary [`SibsonInterpolator`](@ref). The heavy
    [`ParticleIndex`](@ref) is cached in the tessellation, so repeated calls only pay for
    the scratch-cell allocation. See [`SibsonInterpolator`](@ref) for the thread-safety
    caveats.
"""
function sibson_weights(
    ip::SibsonInterpolator, xq; normalize::Bool=true, rq::Real=0.0,
)
    q, rr = __parse_query(ip.tess, xq, rq)
    ids = Int32[]
    w = Float64[]
    __sibson_weights_loop!(ids, w, ip, q, rr, normalize)
    return ids, w
end

function sibson_weights(
    tess::Tessellation, xq; normalize::Bool=true, rq::Real=0.0,
)
    return sibson_weights(SibsonInterpolator(tess), xq; normalize=normalize, rq=rq)
end

function sibson_weights(
    w::AbstractVector{<:Real}, ip::SibsonInterpolator, xq;
    normalize::Bool=true, rq::Real=0.0,
)
    return sibson_weights!(w, ip, xq; normalize=normalize, rq=rq)
end

"""
    sibson_weights!(w::AbstractVector, ip::SibsonInterpolator, xq; normalize=true, rq=0.0)
        -> n
    sibson_weights!(ids::AbstractVector{<:Integer}, w::AbstractVector,
                    ip::SibsonInterpolator, xq; normalize=true, rq=0.0) -> n

Mutating form of [`sibson_weights`](@ref): fill `w` with the natural-neighbor weights and,
    in the two-output form, `ids` with the **user IDs** of the natural neighbors. Returns
    the number of entries written `n`.

A `Vector` output is resized to `n` and reuses its capacity, so repeated calls do not
    allocate once the buffers are large enough. A non-`Vector` `AbstractVector` (e.g. a
    view) must have at least `n` entries; the first `n` entries are written and its length
    is unchanged. Use the returned `n` to slice such buffers.

Raw stolen volumes are written into `w` during the query and normalized in place, so no
    auxiliary weight/volume buffer is needed. This operation reuses the interpolator's
    scratch cells and is therefore not thread-safe on a shared interpolator.
"""
function sibson_weights!(
    w::AbstractVector{<:Real}, ip::SibsonInterpolator, xq;
    normalize::Bool=true, rq::Real=0.0,
)
    q, rr = __parse_query(ip.tess, xq, rq)
    return __sibson_weights_loop!(nothing, w, ip, q, rr, normalize)
end

function sibson_weights!(
    ids::AbstractVector{<:Integer}, w::AbstractVector{<:Real},
    ip::SibsonInterpolator, xq;
    normalize::Bool=true, rq::Real=0.0,
)
    q, rr = __parse_query(ip.tess, xq, rq)
    return __sibson_weights_loop!(ids, w, ip, q, rr, normalize)
end

"""
    interpolate(ip::SibsonInterpolator, values, xq; normalize=true, rq=0.0)
    interpolate(tess::Tessellation, values, xq; normalize=true, rq=0.0)

Interpolate `values` at the query point `xq` using the Sibson natural-neighbor weights.

For an `AbstractVector`, `values[i]` is the value of the particle with **internal ID
    `i`**, i.e. the vector is indexed by insertion order (`values[i]` belongs to the
    `i`-th particle passed to `add_point!`). Pass a vector of length at least
    `length(id_tags(tess))`. Values may be scalars or any type supporting multiplication
    by a scalar and addition (for example `SVector`s); the accumulator type is
    `Base.promote_op(*, eltype(values), Float64)`, so integer values promote to floating
    point.

The implementation accumulates `values[i] * stolen_i` and the stolen-volume sum directly
    in the query loop, then divides by `Σ stolen_i` when `normalize=true` (default) or by
    the ghost-cell volume when `normalize=false`. No weight array is materialized.

With a persistent [`SibsonInterpolator`](@ref), this method performs no allocations after
    the first query on a given container (including the coincident-query fallback).

For an `AbstractArray` with at least two dimensions, the last dimension indexes particles
    and each slice `values[:, ..., :, k]` is the value of the particle with internal ID
    `k`; the result has the shape `size(values)[1:end-1]`. Use
    [`interpolate!`](@ref) to evaluate many query points into preallocated results.

For an `AbstractDict`, values are looked up by **user ID**, so arbitrary (including
    duplicate-free) user-provided IDs work:

```julia
values = Dict(uid => f(pos) for (uid, pos) in zip(id_tags(tess), positions))
interpolate(ip, values, xq)
```

An out-of-bounds query returns zero of the promoted accumulator type. Interpolating on an
    empty tessellation, or with an empty values dictionary, throws `ArgumentError`.
"""
function interpolate(
    ip::SibsonInterpolator, values::AbstractVector, xq;
    normalize::Bool=true, rq::Real=0.0,
)
    isempty(ip.tess.user_ids) &&
        throw(ArgumentError("Cannot interpolate on an empty tessellation"))
    length(values) >= length(ip.tess.user_ids) ||
        throw(
            DimensionMismatch(
                "`values` has length $(length(values)), but the tessellation has " *
                "$(length(ip.tess.user_ids)) particles; values must be indexed by " *
                "internal particle ID (insertion order)",
            ),
        )
    q, rr = __parse_query(ip.tess, xq, rq)
    return __sibson_interpolate_value(
        ip, values, q, rr, normalize, nothing, __box_scale(ip.tess),
    )
end

function interpolate(
    ip::SibsonInterpolator, values::AbstractDict, xq;
    normalize::Bool=true, rq::Real=0.0,
)
    isempty(ip.tess.user_ids) &&
        throw(ArgumentError("Cannot interpolate on an empty tessellation"))
    isempty(values) &&
        throw(ArgumentError("Cannot interpolate with an empty values dictionary"))
    q, rr = __parse_query(ip.tess, xq, rq)
    Tacc = Base.promote_op(*, valtype(values), Float64)
    # As in the vector overload: use the first value's zero, not `zero(Tacc)`.
    acc = convert(Tacc, last(first(values)) * 0.0)
    ghost_volume, fallback_id = __sibson_setup!(ip, q, rr)
    if fallback_id > 0
        return values[ip.tess.user_ids[Int(fallback_id)]] * 1.0
    end
    ghost_volume > 0.0 || return acc * 0.0

    idx = __get_index!(ip.tess)
    raw = __raw(ip.tess)
    empty!(ip.seen)
    total = 0.0
    for j in ip.ne
        j > 0 || continue
        j in ip.seen && continue
        push!(ip.seen, j)
        (1 <= Int(j) <= idx.n) || continue
        stolen = __stolen_volume!(ip, j, idx, raw, q, rr)
        acc += values[ip.tess.user_ids[Int(j)]] * stolen
        total += stolen
    end
    total > 0.0 || return acc * 0.0
    denom = normalize ? total : ghost_volume
    return acc / denom
end

"""
    __interpolate_into_prepared!(res, ip, values, q, rq, normalize, value_ids, box_scale)

Fill `res` with the array-valued interpolation at an already validated and parsed query
    `q`. `value_ids` maps local internal particle IDs of `ip.tess` to value-array indices
    (`nothing` means use the internal IDs directly).
"""
function __interpolate_into_prepared!(
    res::AbstractArray,
    ip::SibsonInterpolator,
    values::AbstractArray,
    q,
    rq::Float64,
    normalize::Bool,
    value_ids,
    box_scale::Float64,
)
    n = ndims(values)
    # Multiply the first slice by 0.0 to get a zero of the promoted value type without
    # requiring `zero(eltype(values))` to exist.
    res .= selectdim(values, n, 1) .* 0.0
    ghost_volume, fallback_id = __sibson_setup!(ip, q, rq, box_scale)
    if fallback_id > 0
        res .= selectdim(values, n, __value_id(value_ids, fallback_id)) .* 1.0
        return res
    end
    ghost_volume > 0.0 || return res

    idx = __get_index!(ip.tess)
    raw = __raw(ip.tess)
    empty!(ip.seen)
    total = 0.0
    for j in ip.ne
        j > 0 || continue              # boundary/wall faces are non-positive
        j in ip.seen && continue
        push!(ip.seen, j)
        (1 <= Int(j) <= idx.n) || continue
        stolen = __stolen_volume!(ip, j, idx, raw, q, rq)
        res .+= selectdim(values, n, __value_id(value_ids, j)) .* stolen
        total += stolen
    end
    total > 0.0 || return res
    denom = normalize ? total : ghost_volume
    res ./= denom
    return res
end

"""
    __interpolate_into!(res, ip, values::AbstractArray, xq; normalize=true, rq=0.0)

Fill `res` with the natural-neighbor interpolation of the array-valued `values` at `xq`.
    The last dimension of `values` indexes particles; `res` must have the shape
    `size(values)[1:end-1]` (or be a writable view with that shape). Used by both the
    allocating array `interpolate` and the batch `interpolate!`.
"""
function __interpolate_into!(
    res::AbstractArray, ip::SibsonInterpolator, values::AbstractArray, xq;
    normalize::Bool=true, rq::Real=0.0,
)
    n = ndims(values)
    n >= 2 ||
        throw(
            ArgumentError(
                "Array-valued interpolation requires at least two dimensions; use an " *
                "AbstractVector for scalar values",
            ),
        )
    isempty(ip.tess.user_ids) &&
        throw(ArgumentError("Cannot interpolate on an empty tessellation"))
    size(values, n) >= length(ip.tess.user_ids) ||
        throw(
            DimensionMismatch(
                "the last dimension of `values` has length $(size(values, n)), but the " *
                "tessellation has $(length(ip.tess.user_ids)) particles",
            ),
    )
    q, rr = __parse_query(ip.tess, xq, rq)
    return __interpolate_into_prepared!(
        res, ip, values, q, rr, normalize, nothing, __box_scale(ip.tess),
    )
end

"""
    interpolate(ip, values::AbstractArray, xq; normalize=true, rq=0.0)
        -> AbstractArray

Interpolate **array-valued** particle data. The last dimension of `values` indexes
    particles; each slice `values[:, ..., :, k]` is the value of the particle with internal
    ID `k`. The result has the shape `size(values)[1:end-1]`.

For a 1-dimensional `values` array use the scalar overload `interpolate(ip, values::AbstractVector, xq)`,
    which returns a scalar.
"""
function interpolate(
    ip::SibsonInterpolator, values::AbstractArray, xq;
    normalize::Bool=true, rq::Real=0.0,
)
    n = ndims(values)
    n >= 2 ||
        throw(
            ArgumentError(
                "Array-valued interpolation requires at least two dimensions; use an " *
                "AbstractVector for scalar values",
            ),
        )
    isempty(ip.tess.user_ids) &&
        throw(ArgumentError("Cannot interpolate on an empty tessellation"))
    size(values, n) >= length(ip.tess.user_ids) ||
        throw(
            DimensionMismatch(
                "the last dimension of `values` has length $(size(values, n)), but the " *
                "tessellation has $(length(ip.tess.user_ids)) particles",
            ),
        )
    Tacc = Base.promote_op(*, eltype(values), Float64)
    res = Array{Tacc}(undef, size(values)[1:end-1])
    return __interpolate_into!(res, ip, values, xq; normalize=normalize, rq=rq)
end

"""
    interpolate!(results::AbstractVector, ip, values::AbstractVector, xs::AbstractVector; ...)
        -> results
    interpolate!(results::AbstractArray, ip, values::AbstractArray, xs::AbstractVector; ...)
        -> results
    interpolate!(buf::AbstractArray{A,M}, ip, values::AbstractArray{B,N}, q; ...)
        -> buf

Batch interpolation: for each query point `xs[i]`, write the result into
    `results[..., i]`. Returns `results`.

The single-query form writes the interpolation at `q` into the preallocated `buf`.
    It requires `M == N - 1` and `size(buf) == size(values)[1:end-1]`; `values` follows
    the same last-dimension-indexes-particles convention as the array `interpolate`.

In the vector form, `values` is a vector of per-particle scalar values and `results` is a
    vector of scalar results, with `length(results) == length(xs)`.

In the array form, the last dimension of `values` indexes particles and the last dimension
    of `results` indexes query points. `results` and `values` must have the same number of
    dimensions and the same leading shape; `size(results, ndims(results)) == length(xs)`
    and `size(values, ndims(values)) >= length(id_tags(ip.tess))`.

The array form writes each result directly into a view of `results`; it does not allocate
    a separate result array per query point.
"""
function interpolate!(
    buf::AbstractArray{A,M}, ip::SibsonInterpolator,
    values::AbstractArray{B,N}, q;
    normalize::Bool=true, rq::Real=0.0,
) where {A,B,M,N}
    N >= 2 ||
        throw(
            ArgumentError(
                "Array-valued interpolation requires at least two dimensions; use " *
                "`interpolate(ip, values::AbstractVector, q)` or the batch vector form",
            ),
        )
    M == N - 1 ||
        throw(
            DimensionMismatch(
                "`buf` has $M dimensions, but a value slice of `values` has $(N - 1) " *
                "dimensions",
            ),
        )
    size(buf) == size(values)[SOneTo(N - 1)] ||
        throw(
            DimensionMismatch(
                "`buf` has shape $(size(buf)), but a value slice of `values` has shape " *
                "$(size(values)[SOneTo(N - 1)])",
            ),
        )
    __interpolate_into!(buf, ip, values, q; normalize=normalize, rq=rq)
    return buf
end

function interpolate!(
    results::AbstractVector, ip::SibsonInterpolator,
    values::AbstractVector, xs::AbstractVector;
    normalize::Bool=true, rq::Real=0.0,
)
    length(results) == length(xs) ||
        throw(
            DimensionMismatch(
                "`results` has length $(length(results)), but `xs` has length $(length(xs))",
            ),
        )
    isempty(ip.tess.user_ids) &&
        throw(ArgumentError("Cannot interpolate on an empty tessellation"))
    length(values) >= length(ip.tess.user_ids) ||
        throw(
            DimensionMismatch(
                "`values` has length $(length(values)), but the tessellation has " *
                "$(length(ip.tess.user_ids)) particles",
            ),
        )
    for (i, xq) in enumerate(xs)
        results[i] = interpolate(ip, values, xq; normalize=normalize, rq=rq)
    end
    return results
end

function interpolate!(
    results::AbstractArray{A,N}, ip::SibsonInterpolator,
    values::AbstractArray{B,N}, xs::AbstractVector;
    normalize::Bool=true, rq::Real=0.0,
) where {A,B,N}
    # The matching `{A,N}`/`{B,N}` parameters enforce equal dimensionality, and the
    # AbstractVector overload handles the scalar `N == 1` case. This guard only catches
    # degenerate zero-dimensional arrays; it is a proper API error rather than an assert.
    N >= 2 ||
        throw(
            ArgumentError(
                "The array form of interpolate! requires at least two dimensions; use " *
                "the AbstractVector overload for scalar results",
            ),
        )
    size(results, N) == length(xs) ||
        throw(
            DimensionMismatch(
                "the last dimension of `results` has length $(size(results, N)), but " *
                "`xs` has length $(length(xs))",
            ),
        )
    size(results)[SOneTo(N - 1)] == size(values)[SOneTo(N - 1)] ||
        throw(
            DimensionMismatch(
                "the leading shape of `results` $(size(results)[SOneTo(N - 1)]) does " *
                "not match the leading shape of `values` " *
                "$(size(values)[SOneTo(N - 1)])",
            ),
        )
    isempty(ip.tess.user_ids) &&
        throw(ArgumentError("Cannot interpolate on an empty tessellation"))
    size(values, N) >= length(ip.tess.user_ids) ||
        throw(
            DimensionMismatch(
                "the last dimension of `values` has length $(size(values, N)), but the " *
                "tessellation has $(length(ip.tess.user_ids)) particles",
            ),
        )
    for (i, xq) in enumerate(xs)
        __interpolate_into!(
            selectdim(results, N, i), ip, values, xq; normalize=normalize, rq=rq,
        )
    end
    return results
end

function interpolate(
    tess::Tessellation, values, xq; normalize::Bool=true, rq::Real=0.0,
)
    return interpolate(
        SibsonInterpolator(tess), values, xq; normalize=normalize, rq=rq,
    )
end
