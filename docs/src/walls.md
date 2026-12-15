# Walls

Users may add walls to the tessellation. A wall is described by a pure-Julia *shape*
data type — [`VoroPlusPlus.Plane`](@ref), [`VoroPlusPlus.Sphere`](@ref),
[`VoroPlusPlus.Cylinder`](@ref), or [`VoroPlusPlus.Cone`](@ref) — all subtypes of
[`VoroPlusPlus.WallShape`](@ref). These types only carry geometry; they hold no C++
state.

`add_wall!(tess, shape)` builds a `VoroPlusPlus.Wall` handle from the shape (which
wraps the corresponding C++ wall object), assigns it a unique non-positive wall ID, and
retains the wall in the tessellation. Voro++ stores only a non-owning pointer to each
wall, so this retention is what keeps the handle alive for the lifetime of the
tessellation.

!!! note "Wall IDs"
    Wall IDs must be non-positive. Cell face records use the same integer space as
    particle IDs, so a positive wall ID would be indistinguishable from an internal
    particle ID in `neighbors` and in the natural-neighbor machinery.

    IDs are **auto-assigned** by `add_wall!`; the user cannot choose them. They start at
    `-7` (`-1..-6` are reserved for the six container walls) and are never reused —
    even after `empty!`, which keeps the walls. Read a wall's ID
    back with [`id_tag`](@ref). Negative entries returned by `neighbors` that are not in
    `-1..-6` are wall faces.

Walls clip the tessellation: cells are cut by the wall planes during computation, and
    [`isinside`](@ref) tests against the walls as well. Adding a wall also invalidates
    the cached particle index, because wall cuts change cell volumes.

The Julia [`point_inside`](@ref) implementations mirror the C++ checks of Voro++, so
    the Julia-side shapes and the C++ handles agree on every edge case (including exact
    boundary points). Subtypes of [`VoroPlusPlus.WallShape`](@ref) outside the four
    built-in shapes throw `ArgumentError` from `point_inside`; custom Julia-side walls
    (with full cell-cutting support) are planned for v0.4.

!!! note "Wall lifetime"
    Voro++ stores a non-owning pointer to each wall. `add_wall!(tess, shape)` retains
    the `VoroPlusPlus.Wall` in the tessellation, so
    `add_wall!(tess, VoroPlusPlus.Plane((1, 0, 0), 0.5))` is safe. For a raw
    `AbstractContainer`, the internal `VoroPlusPlus.__add_wall!` accepts C++ wall handles
    directly (developer API), and the caller must keep the wall object alive for as long
    as the container is used.

## Example

```julia
tess = voronoi_tessellation(pos; bounds=((0, 0, 0), (1, 1, 1)))
add_wall!(tess, VoroPlusPlus.Sphere((0.5, 0.5, 0.5), 0.2))

# Wall faces of cells carry the wall's (negative) ID; particles carry positive IDs.
using VoroPlusPlus: id_tag
wall_id = id_tag(tess.walls[1])          # -7
for (_, cell) in tess
    ns = neighbors(cell)                 # internal IDs; wall faces are non-positive
    @assert all(n -> n != 0, ns)
end
```

```@docs
VoroPlusPlus.AbstractWall

VoroPlusPlus.WallShape

VoroPlusPlus.Wall

VoroPlusPlus.Plane

VoroPlusPlus.Plane(::SVector{3,Float64}, ::Real)

VoroPlusPlus.Sphere

VoroPlusPlus.Sphere(::SVector{3,Float64}, ::Real)

VoroPlusPlus.Cylinder

VoroPlusPlus.Cylinder(::SVector{3,Float64}, ::SVector{3,Float64}, ::Real)

VoroPlusPlus.Cone

VoroPlusPlus.Cone(::SVector{3,Float64}, ::SVector{3,Float64}, ::Real)

add_wall!

point_inside

point_inside_walls

id_tag
```
