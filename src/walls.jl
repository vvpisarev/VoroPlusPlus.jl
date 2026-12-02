"""
    add_wall!(con::Union{AbstractContainer,Tessellation}, w::AbstractWall)

Add wall `w` to container `con`.

For a [`Tessellation`](@ref), the wall object is retained in `con` so that the C++
    container's non-owning `wall*` cannot dangle (Voro++ does not copy the wall). Adding a
    wall also invalidates the cached [`ParticleIndex`](@ref), because wall cuts change the
    cell volumes cached there. For a raw container, the caller is responsible for keeping
    `w` alive for as long as the container is used.

Walls are not removed by `empty!`.

The wall ID must be non-positive (the Voro++ default is `-99`): cell face records share
    the integer space with particle internal IDs, so a positive wall ID would be
    indistinguishable from a particle in `neighbors` and interpolation.
"""
function add_wall!(con::Tessellation, w::AbstractWall)
    push!(con.walls, w)
    __cxxwrap_add_wall!(__raw(con), w)
    empty!(con.index)
    return con
end

function add_wall!(con::AbstractContainer, w::AbstractWall)
    __cxxwrap_add_wall!(con, w)
    return con
end

function point_inside(pt, w::AbstractWall)
    x, y, z = pt
    xx, yy, zz = Float64.((x, y, z))
    return convert(Bool, __cxxwrap_point_inside(w, xx, yy, zz))
end

"""
    point_inside_walls(pt, con::AbstractContainer)

Check if point `pt` is inside all walls added to `con`.
"""
function point_inside_walls(pt, con::Union{AbstractContainer,Tessellation})
    x, y, z = pt
    xx, yy, zz = Float64.((x, y, z))
    return convert(Bool, __cxxwrap_point_inside_walls(__raw(con), xx, yy, zz))
end

"""
    wall_plane((a, b, c), d[, wall_id=-99])

Define a planar wall described by the equation `ax + by + cz = d`. The inside of the wall is
    defined as `ax + by + cz < d`.
"""
function wall_plane(nrm, distance::Real)
    nx, ny, nz = nrm
    a, b, c = Float64.((nx, ny, nz))
    d = Float64(distance)
    return WallPlane(a, b, c, d)
end

function wall_plane(nrm, distance::Real, wid::Integer)
    nx, ny, nz = nrm
    a, b, c = Float64.((nx, ny, nz))
    d = Float64(distance)
    return WallPlane(a, b, c, d, convert(Int32, wid))
end

"""
    wall_sphere((x0, y0, z0), r[, wall_id=-99])

Define a spherical wall described by the equation `(x-x0)^2 + (y-y0)^2 + (z-z0)^2 = r^2`.
    The inside of the wall is defined as `(x-x0)^2 + (y-y0)^2 + (z-z0)^2 < r^2`.
"""
function wall_sphere(center, radius::Real)
    x, y, z = center
    xc, yc, zc = Float64.((x, y, z))
    r = Float64(radius)
    return WallSphere(xc, yc, zc, r)
end

function wall_sphere(center, radius::Real, wid::Integer)
    x, y, z = center
    xc, yc, zc = Float64.((x, y, z))
    r = Float64(radius)
    return WallSphere(xc, yc, zc, r, wid)
end


"""
    wall_cylinder(origin, axis, r[, wall_id=-99])

Define a cylindrical wall described by a point `origin` on the axis, the direction `axis`
    and the cylinder radius `r`.
"""
function wall_cylinder(origin, axis, radius::Real)
    x, y, z = origin
    xc, yc, zc = Float64.((x, y, z))
    ax, ay, az = axis
    xa, ya, za = Float64.((ax, ay, az))
    r = Float64(radius)
    return WallCylinder(xc, yc, zc, xa, ya, za, r)
end

function wall_cylinder(origin, axis, radius::Real, wid::Integer)
    x, y, z = origin
    xc, yc, zc = Float64.((x, y, z))
    ax, ay, az = axis
    xa, ya, za = Float64.((ax, ay, az))
    r = Float64(radius)
    return WallCylinder(xc, yc, zc, xa, ya, za, r, wid)
end

"""
    wall_cone(apex, axis, angle[, wall_id=-99])

Define a conical wall described by the point `apex`, the direction `axis`
    and the angle (in radians) measured from the axis.
"""
function wall_cone(apex, axis, angle::Real)
    x, y, z = apex
    xc, yc, zc = Float64.((x, y, z))
    ax, ay, az = axis
    xa, ya, za = Float64.((ax, ay, az))
    ang = Float64(angle)
    return WallCone(xc, yc, zc, xa, ya, za, ang)
end

function wall_cone(apex, axis, angle::Real, wid::Integer)
    x, y, z = apex
    xc, yc, zc = Float64.((x, y, z))
    ax, ay, az = axis
    xa, ya, za = Float64.((ax, ay, az))
    ang = Float64(angle)
    return WallCone(xc, yc, zc, xa, ya, za, ang, wid)
end
