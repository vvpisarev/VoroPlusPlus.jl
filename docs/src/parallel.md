# Parallelization

The `VoroPlusPlus.Parallel` module splits the container into subdomains that are
    processed concurrently on separate tasks. Parallel tessellations support sequential
    iteration, parallel reductions, and parallel batch natural-neighbor interpolation.

## Parallel tessellation

```@docs
VoroPlusPlus.Parallel.voronoi_tessellation
```

## Iteration and reductions

A `VoroPlusPlus.Parallel.Tessellation` can be iterated sequentially in domain order.
    `eachcell` and `eachparticle` also accept the parallel container and tessellation
    types. `mapreduce` and `sum` evaluate their function concurrently over the
    subdomains.

```@docs
eachcell(::VoroPlusPlus.Parallel.ExtendedContainer)

eachcell(::VoroPlusPlus.Parallel.Tessellation)

eachparticle(::VoroPlusPlus.Parallel.ExtendedContainer)

eachparticle(::VoroPlusPlus.Parallel.Tessellation)

Base.mapreduce(::Any, ::Any, ::VoroPlusPlus.Parallel.Tessellation)

Base.sum(::Any, ::VoroPlusPlus.Parallel.Tessellation)
```

## Parallel batch interpolation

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
