# Version history

## Version 0.3.0 (unreleased)

- `get_face_vertices!` and `face_vertices` now use 1-based vertex indices, matching
  `vertex_positions`; previously they returned 0-based indices. The `StdVector`
  overload of `get_face_vertices!` was removed (the generic path handles
  `StdVector` buffers).
- New `VoroPlusPlus.VoronoiFaces` and `VoroPlusPlus.Polygon` types (public, not
  exported) exposing cell face geometry as an `AbstractVector` of faces, with
  `get_faces!`, `face_neighbors`, `face_neighbor`, `normal`, `area`, and
  `centroid(p::Polygon)` methods. A new `get_face_vertices!(vertices, offsets, vc)`
  overload returns face offsets and concatenated vertex indices separately.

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
