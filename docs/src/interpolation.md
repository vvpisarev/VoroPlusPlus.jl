# Natural-neighbor (Sibson) interpolation

`VoroPlusPlus` provides Sibson natural-neighbor interpolation directly from an existing
    [`Tessellation`](@ref). No re-tessellation is required: the query point is inserted
    temporarily as a ghost particle, its Voronoi cell is computed, and the volume each
    natural neighbor loses is measured with one plane cut per neighbor.

## Mathematical definition

Let `x` be a query point and `C(x)` its Voronoi cell (the ghost cell) in the tessellation
    with `x` inserted. For each natural neighbor `i`, let

```
S_i = Vol(C_i) - Vol(C_i ∩ C(x))
```

be the volume that cell `C_i` loses. The stolen regions partition `C(x)`, so
    `Σ S_i = Vol(C(x))`. The **Sibson coordinates** (natural-neighbor weights) are

```
λ_i = S_i / Vol(C(x)) = S_i / Σ_j S_j,        Σ_i λ_i = 1,
```

and the interpolated field is `f(x) = Σ_i λ_i f_i`. These coordinates reproduce constant
    and linear fields exactly and are smooth except at the data sites.

The implementation computes `S_i` and, with `normalize=true` (the default), divides by
    `Σ S_i`. Dividing by the sum is more robust than dividing by `Vol(C(x))` for a query
    very close to a particle: the ghost cell can become inaccurate there, while the stolen
    volumes stay well behaved. With `normalize=false` the raw coordinate
    `S_i / Vol(C(x))` is returned; it can sum to slightly less than one when a neighbor
    cell is filtered out.

## API

```@docs
SibsonInterpolator
sibson_weights
sibson_weights!
interpolate
interpolate!
```

### Array-valued data

If each particle carries an array (for example a vector or a tensor), stack the values with
    the **particle index as the last dimension**:

```julia
values = rand(3, N)                 # 3-vector per particle
v = interpolate(ip, values, xq)     # Vector{Float64} of length 3
```

Slices are `values[:, ..., :, k]`; the result has the shape of one slice.

### Batch interpolation

`interpolate!` evaluates many query points into preallocated results:

```julia
xs = [...]                               # query points
results = Matrix{Float64}(undef, 3, length(xs))
interpolate!(results, ip, values, xs)    # results[:, i] = f(xs[i])

scalar_results = Vector{Float64}(undef, length(xs))
interpolate!(scalar_results, ip, particle_values, xs)
```

The array form writes each result directly into a `selectdim(results, ndims(results), i)`
    view; both forms return `results`.

For a single query, a preallocated slice buffer is also supported:

```julia
buf = zeros(3)
interpolate!(buf, ip, values, xq)   # M == N-1, size(buf) == size(values)[1:end-1]
```

### Parallel batch interpolation

When particles are split into subdomains with
`VoroPlusPlus.Parallel.voronoi_tessellation`, a parallel interpolator evaluates the batch
    forms of `interpolate!` concurrently, one task per subdomain:

```julia
ptess = VoroPlusPlus.Parallel.voronoi_tessellation(
    positions; bounds=bounds, periodic=periodic, ntasks=4
)
ip = SibsonInterpolator(ptess)

results = Vector{Float64}(undef, length(xs))
interpolate!(results, ip, particle_values, xs)
```

Each task scans `xs` and computes only the queries inside its subdomain's inner box.
    The vector and array batch result forms are supported. Per-particle values are
    indexed by the particle ID used by the parallel tessellation (the position's index in
    `positions`), rather than by a subdomain-local index. This API is currently limited to
    monodisperse `Container` tessellations, so nonzero `rq` and 4-coordinate queries are
    rejected.

The parallel interpolator is reusable but not reentrant: do not call it concurrently
    from multiple tasks. Results rely on the same skin-based domain decomposition as
    parallel cell computations. Single-query `interpolate`/`sibson_weights` forms are not
    implemented for the parallel interpolator.

### Mutating output buffers

The non-mutating forms allocate the user-ID and weight arrays on every call. To reuse
    buffers, use the mutating forms, which return the number of natural neighbors written:

```julia
w = Float64[]
n = sibson_weights!(w, ip, xq)             # weights only
ids = Int32[]
n = sibson_weights!(ids, w, ip, xq)        # user IDs and weights
```

A `Vector` output is cleared and refilled, so it is resized to `n` and keeps its capacity
    across calls. A non-`Vector` `AbstractVector` (for example a `view`) must already have
    at least `n` entries; the first `n` entries are written and its length is unchanged, so
    slice it with the returned `n`.

### Repeated queries

```julia
ip = SibsonInterpolator(tess)          # one O(N) sweep, cached in tess
ids = Int32[]                          # reusable output buffers
w = Float64[]
for xq in queries
    n = sibson_weights!(ids, w, ip, xq)   # ~14 cell computations per query
    f = interpolate(ip, values, xq)
end
```

Construction caches the block coordinates **and cell volumes** of every particle in
    [`VoroPlusPlus.ParticleIndex`](@ref), which is stored in the tessellation and reused by
    every interpolator. Adding particles with [`add_point!`](@ref) (or `empty!`,
    `read_particles!`) or adding a wall (`add_wall!`) invalidates the cache; the next query
    rebuilds it automatically, so a long-lived interpolator stays correct.

### Occasional queries

```julia
ids, w = sibson_weights(tess, xq)
```

builds a temporary `SibsonInterpolator`. The particle index is already cached in `tess`, so
    after the first call this is nearly as cheap as the explicit-interpolator form; it
    allocates the scratch cells on every call.

### Allocation-free hot path

With a persistent interpolator, `interpolate` accumulates the natural-neighbor sum
    directly in the query loop and never materializes a weight array. After the first
    query on a given container, `interpolate(ip, values, xq)` performs **no allocations**
    for both vector and dictionary values, including the coincident-query fallback.

The mutating `sibson_weights!` forms are also allocation-free once the provided `Vector`s
    have enough capacity (they are reused via `empty!`/`push!`). `sibson_weights` without
    an output buffer intentionally allocates independent user-ID and weight arrays.

## Values and particle IDs

The public ID model is described in [Iteration](@ref):

* `sibson_weights` returns **user-provided IDs**, the same IDs reported by
  `Particle.id`, `eachparticle`, `Subset` iteration and `nearest_particle`.
  `neighbors(cell)` remains the low-level internal-index interface.
* `interpolate(ip, values::AbstractVector, xq)` expects `values` to be indexed by
  **insertion order** (internal ID `1..N`): `values[i]` belongs to the `i`-th particle
  passed to `add_point!`. Values may be scalars or any type supporting multiplication by
  a scalar and addition (for example `SVector`s); the accumulator uses
  `Base.promote_op(*, eltype(values), Float64)`, so integer data promotes to floating
  point.
* `interpolate(ip, values::AbstractDict, xq)` looks values up by **user ID**, which is the
  natural choice for arbitrary IDs:

```julia
values = Dict(uid => f(pos) for (uid, pos) in zip(id_tags(tess), positions))
interpolate(ip, values, xq)
```

Duplicate user IDs are allowed by the tessellation model (internal IDs are unique). The
    vector form of `interpolate` handles them unambiguously; a `Dict` collapses particles
    that share a user ID, so use the vector form (or unique IDs) when duplicates are
    meaningful.

## Periodic containers

Queries are wrapped into the primary domain along every periodic axis, so `xq` may be
    given anywhere as its periodic image. The ghost cell and the neighbor cells are the
    genuine periodic cells; no special handling is needed at the minimum faces.

## Polydisperse containers

For `Tessellation{<:ContainerPoly}` the query point may carry a radius:

```julia
ids, w = sibson_weights(ip, (x, y, z, rq))   # or sibson_weights(ip, (x,y,z); rq=rq)
```

The radical plane between a neighbor of radius `r_i` and the query is cut at
    `rsq = |x - x_i|² + r_i² - rq²`, following Voro++'s radical-tessellation convention.
    The default is `rq = 0`. For monodisperse `Container` tessellations a nonzero radius is
    an error.

## Boundaries, walls and degenerate queries

* The ghost cell is clipped by the container boundary and by walls, and the stolen
  volumes still partition it, so the weights remain normalized.
* Non-particle faces are never returned as natural neighbors: negative internal IDs
  denote wall faces (container-boundary faces use the reserved IDs `-1..-6`) and zero
  denotes an uncut face created on cell construction or shape reset. `add_wall!` assigns
  each added wall a unique negative ID automatically; a positive wall ID would collide
  with the internal particle ID space.
* A query outside a non-periodic container returns empty vectors for `sibson_weights`
  and zero of the promoted accumulator type for `interpolate`.
* Interpolation on an empty tessellation, or with an empty `values` dictionary, throws
  `ArgumentError`; interpolation has no meaning without data sites.
* A query exactly coincident with a particle produces an invalid ghost cell. The
  implementation falls back to unit weight on the nearest particle when it is within
  `1e-8` box scales of the query. Slightly displaced queries converge smoothly to the same
  limit.

## Internal data structure

```@docs
VoroPlusPlus.ParticleIndex
```

## Thread safety

The interpolator owns mutable scratch cells and reuses the ghost cell's edge/face tables.
    Voro++ containers also embed a single internal `voro_compute` and
    `compute_ghost_cell` temporarily mutates the container, so queries on one tessellation
    must not run concurrently. Use one `SibsonInterpolator` per thread and one tessellation
    per thread.
