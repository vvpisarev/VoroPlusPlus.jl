const CxxWrapWall = Union{WallPlane, WallSphere, WallCylinder, WallCone}

"""
    VoroPlusPlus.Sphere <: VoroPlusPlus.WallShape

Spherical wall shape, constructed as `VoroPlusPlus.Sphere(center, radius)`.

The wall surface is ``(x-x_0)^2 + (y-y_0)^2 + (z-z_0)^2 = r^2``; the *inside* of the wall
    is ``(x-x_0)^2 + (y-y_0)^2 + (z-z_0)^2 < r^2``, matching Voro++'s `voro::wall_sphere`.

This type is not exported; use it with [`add_wall!`](@ref).
"""
struct Sphere <: WallShape
    _center::SVector{3,Float64}
    _radius::Float64
end

"""
    VoroPlusPlus.Sphere(center, radius)

Return a spherical wall shape.

# Arguments

- `center`: the sphere center `(x0, y0, z0)`
- `radius`: the radius `r`

This method is not exported; use it as `VoroPlusPlus.Sphere(...)`.
"""
Sphere(::SVector{3,Float64}, ::Real)

"""
    VoroPlusPlus.Plane <: VoroPlusPlus.WallShape

Planar wall shape, constructed as `VoroPlusPlus.Plane(normal, offset)`.

The wall surface is ``ax + by + cz = d``; the *inside* of the wall is ``ax + by + cz < d``,
    matching Voro++'s `voro::wall_plane`.

This type is not exported; use it with [`add_wall!`](@ref).
"""
struct Plane <: WallShape
    _normal::SVector{3,Float64}
    _offset::Float64
end

"""
    VoroPlusPlus.Plane(normal, offset)

Return a planar wall shape.

# Arguments

- `normal`: the plane normal `(a, b, c)`
- `offset`: the offset `d` in the plane equation ``ax + by + cz = d``

This method is not exported; use it as `VoroPlusPlus.Plane(...)`.
"""
Plane(::SVector{3,Float64}, ::Real)

"""
    VoroPlusPlus.Cone <: VoroPlusPlus.WallShape

Conical wall shape, constructed as `VoroPlusPlus.Cone(apex, axis, angle)`.

A point ``\\mathbf{r}`` is *inside* the wall when ``r_{\\parallel} > 0`` and
    ``r_{\\perp} < r_{\\parallel} \\tan{\\alpha}``, where ``\\mathbf{r}_{\\parallel}`` is
    the orthogonal projection of ``\\mathbf{r} - \\mathbf{r}_\\text{apex}`` onto the axis
    ``(\\mathbf{r} - \\mathbf{r}_\\text{apex})^\\text{T}\\mathbf{a} / ||\\mathbf{a}||``,
    ``\\mathbf{r}_{\\perp} = \\mathbf{r} - \\mathbf{r}_\\text{apex} - \\mathbf{r}_{\\parallel}``.
    This mirrors Voro++'s `voro::wall_cone`.

This type is not exported; use it with [`add_wall!`](@ref).
"""
struct Cone <: WallShape
    _apex::SVector{3,Float64}
    _axis::SVector{3,Float64}
    _angle_r::Float64
end

"""
    VoroPlusPlus.Cone(apex, axis, angle)

Return a conical wall shape.

# Arguments

- `apex`: the cone apex `(x0, y0, z0)`
- `axis`: the axis direction `(ax, ay, az)`, pointing into the inside half-space
- `angle`: the half-angle in radians, measured from the axis

This method is not exported; use it as `VoroPlusPlus.Cone(...)`.
"""
Cone(::SVector{3,Float64}, ::SVector{3,Float64}, ::Real)

"""
    VoroPlusPlus.Cylinder <: VoroPlusPlus.WallShape

Cylindrical wall shape, constructed as `VoroPlusPlus.Cylinder(origin, axis, radius)`.

The *inside* of the wall is the set of points whose distance from the axis
    is strictly less than ``r``, matching Voro++'s `voro::wall_cylinder`.

This type is not exported; use it with [`add_wall!`](@ref).
"""
struct Cylinder <: WallShape
    _origin::SVector{3, Float64}
    _axis::SVector{3, Float64}
    _radius::Float64
end

"""
    VoroPlusPlus.Cylinder(origin, axis, radius)

Return a cylindrical wall shape.

# Arguments

- `origin`: a point on the cylinder axis
- `axis`: the (infinitely long) cylinder axis direction
- `radius`: the radius `r`

This method is not exported; use it as `VoroPlusPlus.Cylinder(...)`.
"""
Cylinder(::SVector{3,Float64}, ::SVector{3,Float64}, ::Real)

const CxxWallShape = Union{Plane, Sphere, Cylinder, Cone}

"""
    Wall(shape::WallShape, id::Integer)

Return a wall of given shape with a given ID.

!!! note "Wall IDs"
    Wall IDs must be negative. Cell face records use the same integer space as particle
    IDs, so a positive wall ID would be indistinguishable from an internal particle ID in
    `neighbors` and in the natural-neighbor machinery, and zero is reserved for uncut
    faces created on cell construction or shape reset.

!!! note "Developer API primarily"
    This constructor is mainly used within [`add_wall!`](@ref). The users are
    supposed to use `add_wall!(::Tessellation, ::WallShape)` to create walls and
    immediately add them to a tessellation with all necessary bookkeeping encapsulated.
"""
function Wall(::WallShape, ::Integer)
    throw(ArgumentError(
        "`Wall` constructor is supported only for `CxxWallShape` shapes; " *
        "custom Julia-side walls are planned for v0.4.")
    )
end

"""
    point_inside(pt, shape::WallShape)

Return whether point `pt` lies within `shape`. For the built-in shapes
    ([`VoroPlusPlus.Plane`](@ref), [`VoroPlusPlus.Sphere`](@ref),
    [`VoroPlusPlus.Cylinder`](@ref), [`VoroPlusPlus.Cone`](@ref)) the Julia implementation
    mirrors the C++ Voro++ check (even where a more idiomatic / numerically stable test
    could be written) so that edge-case behavior is consistent between the two.

`point_inside` also accepts the C++ wall handles (`WallPlane`, ...) and the
    [`VoroPlusPlus.Wall`](@ref) wrappers, querying the C++ implementation directly.

For any other `WallShape` subtype this throws `ArgumentError`; custom Julia-side walls are
    planned for v0.4.
"""
function point_inside(pt, ::T) where {T<:WallShape}
    throw(ArgumentError("`point_inside(pt, ::$T)` is not implemented by user"))
end

function point_inside(pt, w::Sphere)
    xx, yy, zz = pt
    x, y, z = Float64.((xx, yy, zz))
    xc, yc, zc = w._center
    rc = w._radius
    dx, dy, dz = (x, y, z) .- (xc, yc, zc)
    return dx*dx + dy*dy + dz*dz < rc*rc
end

function point_inside(pt, w::Plane)
    xx, yy, zz = pt
    x, y, z = Float64.((xx, yy, zz))
    nx, ny, nz = w._normal
    d = w._offset
    return x*nx + y*ny + z*nz < d
end

function point_inside(pt, w::Cylinder)
    xx, yy, zz = pt
    x, y, z = Float64.((xx, yy, zz))
    xc, yc, zc = w._origin
    ax, ay, az = w._axis
    rc = w._radius
    dx, dy, dz = (x, y, z) .- (xc, yc, zc)
    pa = (ax*dx + ay*dy + az*dz) * inv(ax*ax + ay*ay + az*az)
    dx, dy, dz = (dx, dy, dz) .- (ax, ay, az) .* pa
    return dx*dx + dy*dy + dz*dz < rc*rc
end

function point_inside(pt, w::Cone)
    xx, yy, zz = pt
    x, y, z = Float64.((xx, yy, zz))
    xc, yc, zc = w._apex
    ax, ay, az = w._axis
    gra = tan(w._angle_r)
    dx, dy, dz = (x, y, z) .- (xc, yc, zc)
    pa = (ax*dx + ay*dy + az*dz) * inv(ax*ax + ay*ay + az*az)
    dx, dy, dz = (dx, dy, dz) .- (ax, ay, az) .* pa
    pa *= gra
    return dx*dx + dy*dy + dz*dz < abs(pa) * pa # automatically false if pa < 0
end

"""
    cut_cell!(vc::CheckedVoronoiCell, shape::WallShape, (x, y, z); wall_id=-99)
    cut_cell!(vc::CheckedVoronoiCell, w::Wall, (x, y, z))

Cut cell `vc` by wall `shape` (or `w`), mirroring Voro++'s `voro::wall::cut_cell`
    interface. The Julia implementation mirrors the C++ `cut_cell_base` operation
    step-by-step (same floating-point operations, same edge-case behavior), so the
    Julia-side cut produces the same cell state as the C++ wall cut.

`vc` must hold a cell in the cell-centered relative coordinates used by Voro++, and
    `(x, y, z)` is the absolute position of the particle owning the cell (the cell
    center), in the same coordinate system as the wall geometry. `wall_id` is the ID
    recorded on the faces created by the cut (the C++ wall's `w_id`); it defaults to
    `-99`, the Voro++ default wall ID. The `Wall` method uses [`id_tag`](@ref) as the
    wall ID.

A planar wall cuts the cell exactly. Spherical, cylindrical, and conical walls are
    approximated by a single plane applied at the point of the wall closest to the cell
    center; this works well for particle arrangements packed against the wall, but loses
    accuracy for sparse particle distributions (the same approximation Voro++ applies).

Return `vc`. If the cut destroys the cell, `vc` is invalidated (`isvalid(vc) === false`).
    Cutting an already invalid `vc` is a no-op, matching the C++ behavior of cutting a
    destroyed cell.

For any `WallShape` subtype other than the four built-in shapes this throws
    `ArgumentError`; custom Julia-side walls are planned for v0.4.
"""
function cut_cell!(vc::CheckedVoronoiCell, shape::WallShape, pos; wall_id::Integer=-99)
    throw(ArgumentError("`cut_cell!(vc, ::$(typeof(shape)), pos)` is not implemented by user"))
end

function cut_cell!(vc::CheckedVoronoiCell, w::Sphere, pos; wall_id::Integer=-99)
    isvalid(vc) || return vc
    xx, yy, zz = pos
    x, y, z = Float64.((xx, yy, zz))
    xc, yc, zc = w._center
    rc = w._radius
    dx, dy, dz = (x, y, z) .- (xc, yc, zc)
    dq = dx*dx + dy*dy + dz*dz
    if dq > 1e-5
        dq = 2*(sqrt(dq)*rc - dq)
        vc._valid = Bool(__cxxwrap_nplane!(vc._cell, dx, dy, dz, dq, convert(Int32, wall_id)))
    end
    return vc
end

function cut_cell!(vc::CheckedVoronoiCell, w::Plane, pos; wall_id::Integer=-99)
    isvalid(vc) || return vc
    xx, yy, zz = pos
    x, y, z = Float64.((xx, yy, zz))
    nx, ny, nz = w._normal
    d = w._offset
    dq = 2*(d - x*nx - y*ny - z*nz)
    vc._valid = Bool(__cxxwrap_nplane!(vc._cell, nx, ny, nz, dq, convert(Int32, wall_id)))
    return vc
end

function cut_cell!(vc::CheckedVoronoiCell, w::Cylinder, pos; wall_id::Integer=-99)
    isvalid(vc) || return vc
    xx, yy, zz = pos
    x, y, z = Float64.((xx, yy, zz))
    xc, yc, zc = w._origin
    ax, ay, az = w._axis
    rc = w._radius
    asi = 1/(ax*ax + ay*ay + az*az)
    dx, dy, dz = (x, y, z) .- (xc, yc, zc)
    pa = (dx*ax + dy*ay + dz*az)*asi
    dx, dy, dz = (dx, dy, dz) .- (ax, ay, az) .* pa
    pa = dx*dx + dy*dy + dz*dz
    if pa > 1e-5
        pa = 2*(sqrt(pa)*rc - pa)
        vc._valid = Bool(__cxxwrap_nplane!(vc._cell, dx, dy, dz, pa, convert(Int32, wall_id)))
    end
    return vc
end

function cut_cell!(vc::CheckedVoronoiCell, w::Cone, pos; wall_id::Integer=-99)
    isvalid(vc) || return vc
    xx, yy, zz = pos
    x, y, z = Float64.((xx, yy, zz))
    xc, yc, zc = w._apex
    ax, ay, az = w._axis
    ang = w._angle_r
    asi = 1/(ax*ax + ay*ay + az*az)
    sang, cang = sincos(ang)
    dx, dy, dz = (x, y, z) .- (xc, yc, zc)
    pa = (dx*ax + dy*ay + dz*az)*asi
    dx, dy, dz = (dx, dy, dz) .- (ax, ay, az) .* pa
    pa = dx*dx + dy*dy + dz*dz
    if pa > 1e-5
        pa = 1/sqrt(pa)
        q = sqrt(asi)
        xf, yf, zf = -sang*q .* (ax,ay, az) .+ cang*pa .* (dx, dy, dz)
        pa = 2*(xf*(xc - x) + yf*(yc - y) + zf*(zc - z))
        vc._valid = Bool(__cxxwrap_nplane!(vc._cell, xf, yf, zf, pa, convert(Int32, wall_id)))
    end
    return vc
end

function cut_cell!(vc::CheckedVoronoiCell, w::Wall, pos)
    return cut_cell!(vc, w._shape, pos; wall_id=id_tag(w))
end

"""
    id_tag(w::Wall)

Get the ID of a wall.
"""
id_tag(w::Wall) = w._id

"""
    VoroPlusPlus.shape(w::Wall)::WallShape

Return the shape of the wall.

This function is unexported.
"""
shape(w::Wall) = w._shape

"""
    add_wall!(tess::Tessellation, shape::WallShape)

Add a wall for `shape` to the tessellation `tess`.

A [`VoroPlusPlus.Wall`](@ref) handle is built from the shape, assigned an auto-generated,
    unique negative wall ID (`-1..-6` are reserved for the six container-boundary
    faces), and retained in `tess` so that the C++ container's non-owning
    `wall*` cannot dangle (Voro++ does not copy the wall). Read the ID back with
    [`id_tag`](@ref) and the shape with [`VoroPlusPlus.shape`](@ref). IDs are never
    reused, even after `empty!`.

Adding a wall also invalidates the cached [`ParticleIndex`](@ref), because wall cuts
    change the cell volumes cached there. Walls are not removed by `empty!`.

```julia
add_wall!(tess, VoroPlusPlus.Sphere((0.5, 0.5, 0.5), 0.2))
```
"""
function add_wall!(con::Tessellation, w::CxxWallShape)
    wall = Wall(w, con._next_wall_id)
    con._next_wall_id -= true
    push!(con.walls, wall)
    __cxxwrap_add_wall!(__raw(con), wall._handle)
    empty!(con.index)
    return con
end

"""
    __add_wall!(con::AbstractContainer, w::CxxWrapWall)

Add the raw C++ wall object (`WallPlane`, ...) `w` to the container `con`. This is a
    developer-facing escape hatch from [`add_wall!`](@ref); the caller must keep `w`
    alive for as long as the container is used (Voro++ stores a non-owning pointer).
"""
function __add_wall!(con::AbstractContainer, w::CxxWrapWall)
    __cxxwrap_add_wall!(con, w)
    return con
end

"""
    point_inside((x, y, z), w::AbstractWall)

Return whether the 3D cartesian coordinates `(x, y, z)` are inside wall `w`.
"""
function point_inside(pt, w::CxxWrapWall)
    x, y, z = pt
    xx, yy, zz = Float64.((x, y, z))
    return convert(Bool, __cxxwrap_point_inside(w, xx, yy, zz))
end

function point_inside(pt, w::Wall)
    return point_inside(pt, w._handle)
end

"""
    point_inside_walls((x, y, z), con::Tessellation)

Return whether the 3D cartesian coordinates `(x, y, z)` are inside all walls added
    to `con`.
"""
function point_inside_walls(pt, con::Union{AbstractContainer,Tessellation})
    x, y, z = pt
    xx, yy, zz = Float64.((x, y, z))
    return convert(Bool, __cxxwrap_point_inside_walls(__raw(con), xx, yy, zz))
end

"""
    __wall_plane((a, b, c), d, wall_id)

Return a planar wall described by the equation `ax + by + cz = d`. The inside of the wall is
    defined as `ax + by + cz < d`.
"""
function __wall_plane(nrm, distance::Real, wid::Integer)
    nx, ny, nz = nrm
    a, b, c = Float64.((nx, ny, nz))
    d = Float64(distance)
    shape = Plane(SVector(a, b, c), d)
    handle = WallPlane(a, b, c, d, convert(Int32, wid))
    return Wall(handle, shape, wid)
end

function Wall(w::Plane, wid::Integer)
    return __wall_plane(w._normal, w._offset, wid)
end

"""
    __wall_sphere((x0, y0, z0), r, wall_id)

Return a spherical wall described by the equation
    ``(x-x_0)^2 + (y-y_0)^2 + (z-z_0)^2 = r^2``. The inside of the wall is defined as
    ``(x-x_0)^2 + (y-y_0)^2 + (z-z_0)^2 < r^2``.
"""
function __wall_sphere(center, radius::Real, wid::Integer)
    x, y, z = center
    xc, yc, zc = Float64.((x, y, z))
    r = Float64(radius)
    handle = WallSphere(xc, yc, zc, r, wid)
    shape = Sphere(SVector(xc, yc, zc), r)
    return Wall(handle, shape, wid)
end

function Wall(w::Sphere, wid::Integer)
    return __wall_sphere(w._center, w._radius, wid)
end

"""
    __wall_cylinder(origin, axis, r, wall_id)

Define a cylindrical wall described by a point `origin` on the axis, the direction `axis`
    and the cylinder radius `r`.
"""
function __wall_cylinder(origin, axis, radius::Real, wid::Integer)
    x, y, z = origin
    xc, yc, zc = Float64.((x, y, z))
    ax, ay, az = axis
    xa, ya, za = Float64.((ax, ay, az))
    r = Float64(radius)
    handle = WallCylinder(xc, yc, zc, xa, ya, za, r, wid)
    shape = Cylinder(SVector(xc, yc, zc), SVector(xa, ya, za), r)
    return Wall(handle, shape, wid)
end

function Wall(w::Cylinder, wid::Integer)
    return __wall_cylinder(w._origin, w._axis, w._radius, wid)
end

"""
    __wall_cone(apex, axis, angle, wall_id)

Define a conical wall described by the point `apex`, the direction `axis`
    and the angle (in radians) measured from the axis.
"""
function __wall_cone(apex, axis, angle::Real, wid::Integer)
    x, y, z = apex
    xc, yc, zc = Float64.((x, y, z))
    ax, ay, az = axis
    xa, ya, za = Float64.((ax, ay, az))
    ang = Float64(angle)
    handle = WallCone(xc, yc, zc, xa, ya, za, ang, wid)
    shape = Cone(SVector(xc, yc, zc), SVector(ax, ay, az), ang)
    return Wall(handle, shape, wid)
end

function Wall(w::Cone, wid::Integer)
    return __wall_cone(w._apex, w._axis, w._angle_r, wid)
end
