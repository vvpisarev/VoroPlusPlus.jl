# Container

Container is a box in which the tessellation is performed.

Voro++ supports periodic and non-periodic mono- and polydisperse containers.

```@docs
container

polydisperse_container
```

# Tessellation

`VoroPlusPlus.Tessellation` encapsulates `container` or `container_poly` object 
from Voro++ with an ordering object.

```@docs
VoroPlusPlus.Tessellation
```

## Thread safety

A `Tessellation` (and the raw container it wraps) embeds a single mutable
    `voro_compute` search object. It must not be mutated or used for cell computation
    concurrently from multiple tasks. In particular, iteration, `compute_cell!`,
    `compute_ghost_cell!`, and `empty!` are not thread-safe on a shared
    container/tessellation, even if each task uses its own `VoronoiCell` and loop
    iterator. Use one container/tessellation, cell, and iterator per thread.

For thread-parallel analysis, use the features listed on the
    [Parallelization](@ref) page instead of sharing a sequential tessellation between
    tasks.

## Creating a tessellation over pre-specified points

### Pass coordinates as array
```@docs
VoroPlusPlus.voronoi_tessellation
```

### Read particle data from file
```@docs
read_particles

read_polydisperse_particles

read_particles!
```

## Particle ordering

Ordering defines in which order the particles and their Voronoi cells are given upon
    iteration over a container.

`UnspecifiedOrder()` means that the order of insertion is not preserved upon iteration.

`InsertionOrder()` means that the iteration produces particles in the same order they've
    been inserted. This type wraps `voro::particle_order` class.

With Voro++, it's possible to insert some particles with order tracking and some without
    it. In Julia, this is not possible through public interface.

```@docs
VoroPlusPlus.InsertionOrder

VoroPlusPlus.UnspecifiedOrder
```

## Particle IDs

A `Tessellation` keeps two ID spaces:

* **Internal IDs** are the sequential IDs `1..N` passed to Voro++. They are assigned by
  [`add_point!`](@ref) in insertion order and are the values stored in Voro++'s cell
  records.
* **User IDs** are the IDs supplied by the caller (through the `id=` keyword of
  `voronoi_tessellation`, through a particle file, or as the second argument of
  `add_point!`). They are stored in a separate Julia vector and may repeat.

Public APIs that return a `Particle` — container iteration, `eachparticle`, `Subset`
    iteration, [`nearest_particle`](@ref), and the drawing helpers — report **user IDs**.
    The cell-level neighbor APIs (`neighbors`, `get_neighbors!`, `append_neighbors!`,
    `face_neighbors`) report **internal indices**, because a Voro++ cell does not carry a
    reference to its container: positive values are particle faces, negative values are
    wall faces (including container-boundary faces with reserved IDs `-1..-6`), and zero
    denotes an uncut face created on cell construction or shape reset. Translate positive
    entries with [`id_tags`](@ref) or use the tessellation-aware overloads
    (`neighbors(cell, tess)`, which translate particle faces and pass wall/uncut entries
    through unchanged, keeping one entry per face).

The internal IDs are unique even when user IDs are not, which is what allows
    neighbor-based algorithms (natural-neighbor interpolation in particular) to work with
    duplicate user IDs.

```@docs
id_tags
```

## Geometric properties of a container

```@docs
bounding_box

periodicity

max_radius

total_particles

ordering

isinside

nearest_particle
```

## Adding particles to the tessellation

```@docs
add_point!
```

## Clearing a tessellation

```@docs
Base.empty!(::Union{VoroPlusPlus.Tessellation,VoroPlusPlus.AbstractContainer})
```

## Timing cell computation

```@docs
VoroPlusPlus.compute_all_cells
```

## Output data to a file or IO stream

```@docs
draw_gnuplot

draw_pov

draw_particles

draw_particles_pov

draw_cells_gnuplot
```
