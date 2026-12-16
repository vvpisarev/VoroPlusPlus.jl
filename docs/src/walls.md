# Walls

Users may add walls to the tessellation. A wall is described by a pure-Julia *shape*
data type — [`VoroPlusPlus.Plane`](@ref), [`VoroPlusPlus.Sphere`](@ref),
[`VoroPlusPlus.Cylinder`](@ref), or [`VoroPlusPlus.Cone`](@ref) — all subtypes of
[`VoroPlusPlus.WallShape`](@ref). These types only carry geometry; they hold no C++
state.

`add_wall!(tess, shape)` builds a CxxWrap handle from the shape (which wraps the
corresponding C++ wall object), bundles it with the Julia shape object and a unique
negative wall ID into a `VoroPlusPlus.Wall` object, and retains the wall in the
tessellation. The purpose of this retention is to keep the handles alive for the
lifetime of the tessellation, as Voro++ stores only a non-owning pointer to each wall.

!!! note "Wall IDs"
    Wall IDs are negative. Cell face records use the same integer space as particle IDs,
    so a positive wall ID would be indistinguishable from an internal particle ID in
    `neighbors` and in the natural-neighbor machinery.

    `add_wall!` auto-assigns unique negative IDs for each added wall; `-1..-6` are
    reserved for the six container-boundary faces. Those IDs are never reused — even
    after `empty!`, which keeps the wall storage intact. Read a wall's ID back with
    [`id_tag`](@ref), and the shape with [`VoroPlusPlus.shape`](@ref).

    In `neighbors` and `face_neighbors`, positive values refer to particles, negative
    values are wall faces (including container-boundary faces), and zero denotes an
    uncut face created on cell construction or shape reset.

Walls clip the tessellation: cells are cut by the wall planes during computation, and
    [`isinside`](@ref) tests against the walls as well. Adding a wall also invalidates
    the cached particle index, because wall cuts change cell volumes.

The Julia [`point_inside`](@ref) implementations mirror the C++ checks of Voro++, so
    the Julia-side shapes and the C++ handles must agree on every edge case (including
    exact boundary points). Likewise, [`cut_cell!`](@ref) mirrors the C++ `wall::cut_cell`
    operation, so a Julia-side shape cut produces the same cell state as the C++ wall
    cut. Subtypes of [`VoroPlusPlus.WallShape`](@ref) outside the four built-in shapes
    throw `ArgumentError` from `point_inside` and `cut_cell!`; custom Julia-side walls
    (with full cell-cutting support) are planned for v0.4.

!!! note "Wall lifetime"
    Voro++ stores a non-owning pointer to each wall. `add_wall!(tess, shape)` retains
    the `VoroPlusPlus.Wall` in the tessellation, so
    `add_wall!(tess, VoroPlusPlus.Plane((1, 0, 0), 0.5))` is safe.

## Example

```julia
tess = voronoi_tessellation(pos; bounds=((0, 0, 0), (1, 1, 1)))
add_wall!(tess, VoroPlusPlus.Sphere((0.5, 0.5, 0.5), 0.2))

# Wall faces of cells carry the wall's (negative) ID; particles carry positive IDs.
using VoroPlusPlus: id_tag
wall_id = id_tag(tess.walls[1])          # negative ID of the sphere wall
for (_, cell) in tess
    ns = neighbors(cell)                 # internal IDs: particle > 0, wall < 0, uncut == 0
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

cut_cell!

id_tag

VoroPlusPlus.shape
```
