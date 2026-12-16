# Version history

## Version 0.3.0

### Internal-ID tessellation model

C++ side now receives sequential **internal** particle IDs `1..N` in insertion order. The
    user-provided IDs are stored separately in `id_tags(::Tessellation)` and never
    overwrite each other, so duplicate user IDs are supported (they were previously
    silently ambiguous for neighbor-based algorithms).

- New exported `id_tags(tess)` returns the internal→user ID mapping.
- `add_point!(tess, id, pos)` keeps its meaning: `id` is a **user** ID. New convenience
  overloads `add_point!(tess, pos)` and `add_point!(tess, pos, r)` default the user ID to
  the next internal ID.
- `empty!` clears the user-ID mapping returned by `id_tags` in place, so `Subset`s and caches which alias it stay valid.
- `Particle.id`, container iteration, `eachparticle`, `Subset` iteration,
  `nearest_particle`, `draw_particles`, `draw_particles_pov` and `draw_gnuplot` report
  **user IDs**, exactly as in v0.2.
- `neighbors(cell)`, `get_neighbors!(buf, cell)`, `append_neighbors!(buf, cell)` and
  `face_neighbors(cell)` report **internal indices**: positive values denote particle
  faces, negative values denote wall faces (container-boundary faces use the reserved IDs
  `-1..-6`), and zero denotes an uncut face created on cell construction or shape reset.
  A Voro++ cell has no container reference, so these cannot be translated in place. New
  tessellation-aware overloads `neighbors(cell, tess)`, `get_neighbors!(buf, cell, tess)`
  and `append_neighbors!(buf, cell, tess)` get user IDs for particle faces and pass
  wall/uncut IDs through unchanged.
- `draw_particles` and `draw_particles_pov` are now implemented in Julia so their IDs are
  user IDs; the text/POV layout is unchanged. Their particle order follows the
  tessellation's iteration order (`InsertionOrder()` is now honored; before, the C++
  writers always used block order).
- `nearest_particle` and `compute_ghost_cell!` are now exported.

### New wall API

The wall API is reworked to facilitate a transition to wall handle as opaque pointer
in future versions. A `Wall` object now stores a C++ handle
(`WallPlane`/`WallSphere`/etc.), the wall shape and ID. Wall shapes are now
implemented as Julia types so that the exact kind and geometry of a wall are not hidden as
private C++ class attributes. The four built-in shapes are
`VoroPlusPlus.Plane`/`Sphere`/`Cylinder`/`Cone` (subtypes of `VoroPlusPlus.WallShape`). A
unified form `Wall(shape::WallShape, id)` replaces the old
`wall_plane`/`wall_sphere`/`wall_cylinder`/`wall_cone`.

- `add_wall!(tess, shape)` builds a `VoroPlusPlus.Wall` handle (which owns the C++ wall
  object), assigns a **unique, negative wall ID automatically** (`-1..-6` are reserved for
  container-boundary faces), and retains the wall in the
  tessellation. Voro++ stores only a non-owning `wall*`, so this retention fixes the
  dangling-pointer segfault that temporary Julia wall objects could previously cause.
- Wall IDs are never reused, even after `empty!` (which keeps the walls). Read them
  back with `id_tag(wall)`; the shape is available through `VoroPlusPlus.shape(wall)`.
- `point_inside(pt, shape)` has Julia implementations mirroring the C++ checks, so the
  Julia shapes and the C++ handles agree on edge cases. `point_inside` on unknown
  `WallShape` subtypes throws; custom Julia-side walls with full cut support are
  planned for 0.4.
- New exported `cut_cell!(vc, shape, (x, y, z); wall_id=-99)` (and the `Wall` overload
  `cut_cell!(vc, wall, (x, y, z))`) cuts a `CheckedVoronoiCell` by a wall shape from the
  Julia side, mirroring Voro++'s `wall::cut_cell` step-by-step (same plane construction,
  the same `1e-5` skip thresholds, and the wall ID as the new-face tag). It returns `vc`
  and invalidates it when the cut destroys the cell.
- Raw containers are served by the internal `VoroPlusPlus.__add_wall!(con, w)`, which
  takes C++ wall handles and is developer-facing; the caller keeps the handle alive.

### Natural-neighbor (Sibson) interpolation

- New `SibsonInterpolator(tess)`, `sibson_weights(ip, xq)` / `sibson_weights(tess, xq)`
  and `interpolate(ip, values, xq)` (see the new
  "Natural-neighbor interpolation" documentation page).
- Weights are the natural-neighbor coordinates `stolen / volume(ghost cell)`, normalized
  by default; `normalize=false` returns the raw coordinates.
- Works on periodic and non-periodic `Container` and `ContainerPoly` tessellations;
  polydisperse queries accept a fourth coordinate or `rq=`.
- `interpolate(ip, values, xq)` is allocation-free after the first query with a persistent
  interpolator. It accumulates `values[i] * stolen_i` and the stolen-volume sum directly,
  with no weight array.
- New mutating `sibson_weights!(w, ip, xq)` and
  `sibson_weights!(ids, w, ip, xq)` fill caller-provided buffers and return the number of
  natural neighbors; the `Vector` forms reuse capacity and are allocation-free after the
  first call. `sibson_weights` without output buffers still allocates independent arrays.
- Normalized weights now divide by the sum of the stolen volumes rather than the ghost-cell
  volume. The two agree when the partition is exact, but the sum is more robust for a query
  very close to a particle. `normalize=false` keeps the raw geometric coordinate
  `stolen_i / volume(ghost)`.
- `interpolate` throws `ArgumentError` on an empty tessellation or with an empty values
  dictionary instead of returning a possibly differently-typed zero. Its accumulator type
  is `Base.promote_op(*, eltype(values), Float64)`, so scalar, integer and static-array
  values are supported with a stable return type.
- New `interpolate(ip, values::AbstractArray, xq)` for array-valued particle data: the
  last dimension of `values` indexes particles and the result has shape
  `size(values)[1:end-1]`.
- New `interpolate!(results, ip, values, xs)` for batch interpolation over a vector of
  query points. The array form fills `results[..., i]` directly; the vector form fills
  scalar `results[i]`.
- New single-query preallocated form
  `interpolate!(buf::AbstractArray{A,M}, ip, values::AbstractArray{B,N}, q)` with
  `M == N - 1`, writing the interpolation of one slice into `buf`.
- The new internal `VoroPlusPlus.ParticleIndex` caches particle positions, block
  coordinates and cell volumes in the tessellation. It is rebuilt in place (using the
  safe unordered iterator) and invalidated by `add_point!` / `empty!` / `add_wall!`.

### Other changes

- Multithreaded domain decomposition moved into the `VoroPlusPlus.Parallel` module:
  `parallel_voronoi_tessellation` is now `Parallel.voronoi_tessellation`, and
  `ParallelTessellation` is now `Parallel.Tessellation` (the parallel type no longer
  collides with the exported sequential `Tessellation`). The `foreach`, `map!`,
  `mapreduce` and `sum` methods dispatch on `Parallel.Tessellation`, and iterating over
  it yields `particle => cell` pairs sequentially in domain order. `eachparticle` and
  `eachcell` are extended to `Parallel.Tessellation` as sequential, domain-ordered
  iterators too, and `foreach`, `map!`, `mapreduce` and `sum` dispatch on them as
  parallel operations.
- Parallel batch natural-neighbor interpolation: `SibsonInterpolator(ptess)` for a
  `Parallel.Tessellation` builds one interpolator per subdomain, and the batch
  `interpolate!` vector/array forms evaluate query points in parallel, with each task
  owning the queries inside its subdomain. Per-particle values are indexed by the
  parallel tessellation's global particle ID; monodisperse only.
- `get_face_vertices!` and `face_vertices` now use 1-based vertex indices, matching
  `vertex_positions`; previously they returned 0-based indices. The `StdVector`
  overload of `get_face_vertices!` was removed (the generic path handles
  `StdVector` buffers).
- New `VoroPlusPlus.VoronoiFaces` and `VoroPlusPlus.Polygon` types (public, not
  exported) exposing cell face geometry as an `AbstractVector` of faces, with
  `get_faces!`, `face_neighbors`, `face_neighbor`, `normal`, `area`, and
  `centroid(p::Polygon)` methods. A new `get_face_vertices!(vertices, offsets, vc)`
  overload returns face offsets and concatenated vertex indices separately.
- Completed the incomplete `__id_tag` rename (internal particle-ID→user-ID
  translation) in all call sites; the public accessor is `id_tags` (renamed from
  `user_ids` in tests and docs).

### Breaking changes

| Before (0.2.x) | After (0.3.0) |
|---|---|
| `Particle.id` / iteration IDs were the values passed to Voro++ | same public meaning: **user IDs** (translated from internal IDs) |
| `neighbors(vc)` returned values usable as user IDs (IDs were unique) | returns **internal indices**; use `neighbors(vc, tess)` or `id_tags(tess)[ids]` |
| `draw_particles` / `draw_particles_pov` used C++ writers with block order | Julia writers with tessellation ordering; IDs are user IDs |
| duplicate user IDs made neighbor-based algorithms ambiguous | supported: internal IDs are unique |
| `wall_plane`/`wall_sphere`/`wall_cylinder`/`wall_cone(...[, id])` returned C++ wall objects | `VoroPlusPlus.Plane`/`Sphere`/`Cylinder`/`Cone` shapes; `add_wall!` builds the `Wall` |
| wall IDs supplied by the user (default `-99`) | auto-assigned, unique, negative; read back via `id_tag(wall)` |
| `add_wall!(con::AbstractContainer, ...)` public | `add_wall!` for `Tessellation` only; raw containers via `VoroPlusPlus.__add_wall!` (developer API) |
| `parallel_voronoi_tessellation(pos; ...)` / `ParallelTessellation` | `VoroPlusPlus.Parallel.voronoi_tessellation(pos; ...)` / `VoroPlusPlus.Parallel.Tessellation` |

### Dependencies

- No wrapper/JLL changes in 0.3.0. Version 0.4 will require `voropp_wrapper_jll` 0.4,
  which exports walls as `shared_ptr<voro::wall>` and supports Julia-side custom wall
  callbacks (`point_inside`/cut).


## Version 0.2.2

- `max_radius` is now exported: it reports the real maximum particle radius for
  `ContainerPoly` and the fixed compatibility value `0.5` for monodisperse `Container`.
- `voropp_wrapper_jll` compat bound bumped to `0.3.1`.

## Version 0.2.1

- New `Particle(::Container, ::CxxParticleInfo)` and
  `Particle(::ContainerPoly, ::CxxParticleInfo)` constructors, so typed particle info
  from the wrapper can be converted without unpacking fields at the call site.
- `Subset`: region-restricted iteration — `sphere_region(tess, center, r)` and
  `box_region(tess, lower, upper)` return a reusable iterator yielding the same
  `particle => cell` pairs as full iteration, restricted to a region. Works with
  `eachparticle`/`eachcell`; regions can be changed with `reset_to_sphere!` /
  `reset_to_box!`. Includes a transparent workaround for two upstream
  `c_loop_subset` bugs on periodic containers (min-face undercount/segfault, and
  corrupted block indices when computing cells through the loop object).
- `bounding_box` / `periodicity` now accept raw containers as well as tessellations.
- `if_valid` and `isinside` exported; `neighbors`, `face_vertices`,
  `Base.copyto!` for checked cells implemented.
- A periodic region query must be shorter than one period (`2r < L`, `upper-lower < L`),
  otherwise `ArgumentError`.

### Fixes

- Ghost cells: NaN and out-of-bounds coordinates reached C++ (NaN passed the
  `x < min || x > max` test) and were wrapped as `int` on periodic containers.
  All four `compute_ghost_cell!` methods are now guarded by `isinside` and mark the
  cell invalid. Behavior change: out-of-bounds ghost queries are no longer wrapped
  to their periodic image.
- `isvalid` now extends `Base.isvalid`.
- `nearest_particle` returns a `NaN` position on failure instead of meaningless coords.

## Version 0.2.0

- New object model: `Tessellation{C,O}` wraps a raw container + iteration order.
  `container(...)` now returns a raw container; `voronoi_tessellation`,
  `polydisperse_container`, `read_particles` return a `Tessellation`.
- Multithreaded domain decomposition: `parallel_voronoi_tessellation(pos; bounds,
  periodic, ntasks)` with `voronoi_volume`, `foreach`, `map!`, `mapreduce`, `sum`.
- Full `VoronoiCell` interface: face areas/perimeters/vertices/orders, normals,
  centroid, vertex positions, `draw_pov` / `draw_pov_mesh`, `plane_intersects`.
- Ghost cells: `compute_ghost_cell!` for `Tessellation{<:Container}` and
  `Tessellation{<:ContainerPoly}`.
- Raw CxxWrap bindings now return named structs instead of positional tuples:
  `CxxBoxBounds`, `CxxPBC`, `CxxParticleInfo`, `CxxVec3D`, `CxxLoopIndices`.
- `bounding_box` and `periodicity` read named fields; `periodicity` returns a plain
  3-tuple of `Bool`.

### Breaking changes
| Before (0.1.3) | After (0.2.0) |
|----------------|---------------|
| `Container{C,O}` (ordered wrapper) | `Tessellation{C,O}` |
| `RawContainer` / `RawContainerPoly` | `Container` / `ContainerPoly` |
| `AbstractContainer` (wrapper supertype) | `AbstractTessellation{T}` |
| `AbstractRawContainer` | `AbstractContainer` |
| `Container_Iterator_Subset`, `cis_*`, `ci_*` | `ContainerSubsetIterator` |
| `find_voronoi_cell` | `nearest_particle` |
| `Unsafe(con)` wrapper | removed — reuse is now the default |

- Container iteration yields the *same* mutable `CheckedVoronoiCell` on every step.
  Retain independent cells with `copy(vc)`, `take!(vc)`, or `convert(VoronoiCell, vc)`.
- `CheckedVoronoiCell` fields `vc.cell` / `vc.valid` became `vc[]` / `isvalid(vc)`.

### Dependencies
- `voropp_wrapper_jll` compat `0.1.3` → `0.3`.

## Version 0.1

Initial release.
