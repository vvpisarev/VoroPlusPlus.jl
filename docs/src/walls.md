# Walls

Users may add walls to the tessellation.

Currently, only the default type of walls defined within Voro++ are supported.

!!! note "Wall IDs"
    A wall ID must be non-positive (the Voro++ default is `-99`). Cell face records use the
    same integer space as particle IDs, so a positive wall ID would be indistinguishable
    from an internal particle ID in `neighbors` and in the natural-neighbor machinery.

Adding a wall to a [`Tessellation`](@ref) invalidates the cached particle index, because
    wall cuts change cell volumes.

!!! note "Wall lifetime"
    Voro++ stores a non-owning pointer to each wall. `add_wall!(tess, wall)` retains the
    Julia wall object in the tessellation, so `add_wall!(tess, wall_plane(...))` is safe.
    For a raw `AbstractContainer`, the caller must keep the wall object alive for as long
    as the container is used.

```@docs
VoroPlusPlus.AbstractWall

add_wall!

point_inside_walls

wall_plane

wall_sphere

wall_cylinder

wall_cone
```