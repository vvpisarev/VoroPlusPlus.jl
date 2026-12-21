# Voronoi cells

Typically, the users should not need to instantiate cell objects directly and instead use 
    ones produced by container iteration.

For completeness, the constructor `VoronoiCell` is exposed. It is a wrapper for `voro::voronoicell_neighbor`
    class

```@docs
VoroPlusPlus.VoronoiCell
```

## `CheckedVoronoiCell`

Iteration over a container produces `CheckedVoronoiCell` objects which contain a reference to 
    Voronoi cell object and a boolean flag showing if the cell computation was successful.
    The public API for `CheckedVoronoiCell` is the same as for `VoronoiCell`, but the latter 
    throws an error or returns a default value (if it makes sense) if the flag is `false`.

The object without the boolean flag is obtained as `checked_cell[]` without transfering the 
    ownership or as `take!(checked_cell)` with transfering the ownership.

```@docs
Base.isvalid(::VoroPlusPlus.CheckedVoronoiCell)

Base.getindex(::VoroPlusPlus.CheckedVoronoiCell)

Base.take!(::VoroPlusPlus.CheckedVoronoiCell)
```

## Conditional computation of properties

To avoid explicit validity flag check, there is an utility function `if_valid` which allows 
    computations of properties for underlying Voronoi cell if the validity flag is `true` 
    and returning a default value or triggering a fallback function otherwise.

For most functions from this package, the default is already implemented, so that the 
    interface is shared between `VoronoiCell` and `CheckedVoronoiCell`.

```@docs
VoroPlusPlus.if_valid
```

## Initialize a cell with a given shape

```@docs
voronoicell_box

voronoicell_tetrahedron

voronoicell_octahedron
```

## Reshape a Voronoi cell

```@docs
translate!

reset_to_box!

reset_to_tetrahedron!

reset_to_octahedron!

cut_by_particle_position!
```

## Ghost cells

A ghost cell is the Voronoi cell of a particle that is not part of the tessellation. It is
    used by the natural-neighbor interpolation code and is available on the public API:

```@docs
compute_ghost_cell!
```

## Properties of Voronoi cells

### Cell statistics

```@docs
volume

surface_area

total_edge_distance

max_radius_squared

centroid

number_of_faces

number_of_edges

number_of_vertices
```

### Geometric predicates

```@docs
plane_intersects
```

### Vertices and normals

```@docs
vertex_positions

vertex_positions!

vertex_orders!

get_normals!

normals
```

### Faces

The `get_*!` variants fill a pre-allocated vector and return it, the plain variants
    allocate and return a new vector.

```@docs
face_areas

get_face_areas!

face_perimeters

get_face_perimeters!

face_vertices

get_face_vertices!

face_orders

get_face_orders!
```

### Neighbors

`neighbors(vc)`, `get_neighbors!(v, vc)` and `append_neighbors!(v, vc)` return the
    **internal** particle indices stored in the cell: positive values are particle faces,
    negative values are wall faces (container-boundary faces use the reserved IDs
    `-1..-6`), and zero denotes an uncut face created on cell construction or shape reset.
    This is the only information a Voro++ cell retains; it does not know which container
    it belongs to.

To work with user IDs, use the tessellation-aware overloads, which translate particle
    faces through [`id_tags`](@ref) and pass wall and uncut-face IDs through unchanged, so
    the result keeps one entry per face and stays aligned with `face_orders`, `normals`
    and `get_face_areas!`:

```julia
neighbors(cell, tess)               # user IDs
get_neighbors!(buffer, cell, tess)  # fill a buffer with user IDs
```

```@docs
neighbors

get_neighbors!

append_neighbors!
```

### Faces as objects

`VoronoiFaces` stores the complete face geometry of a cell and exposes it as an
`AbstractVector` of `Polygon` faces, in the same order as `face_orders`, `normals`,
and `neighbors`. Each `Polygon` is itself an `AbstractVector` of vertex positions, so
it can be indexed, iterated, and broadcast like a vector of `SVector{3,Float64}`.
The types are documented but not exported; use `VoroPlusPlus.VoronoiFaces` and
`VoroPlusPlus.Polygon`.

```@docs
VoroPlusPlus.VoronoiFaces

VoroPlusPlus.Polygon

get_faces!

face_neighbors

face_neighbor

normal

area

Base.empty!(::VoroPlusPlus.VoronoiFaces)
```

`vertex_positions(vf::VoronoiFaces)` returns the stored vertex positions and
`centroid(p::Polygon)` returns a face's area centroid; see the method docstrings in
the sections above.

## Cell output

```@docs
draw_gnuplot(::IO, ::VoronoiCell)

draw_pov_mesh(::IO, ::VoronoiCell)
```

