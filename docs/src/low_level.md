# Low-level API and Voro++ coverage

This page documents the raw CxxWrap interface generated from the C++ wrapper in
[`voropp-cxxwrap-julia`](https://github.com/vvpisarev/voropp-cxxwrap-julia) and
summarizes how much of the public Voro++ API that wrapper covers. The status was
checked against wrapper v0.3.1 (`src/wrapper.cpp`, `src/containers.cpp`,
`src/loops.cpp`, and `src/cell.cpp`) and the Voro++ 0.4.6 headers in the `voro`
checkout at `2cb6cef`.

The names below are the raw CxxWrap registrations. Functions whose names begin with
`__cxxwrap_` adapt the C++ API for Julia (for example by returning a struct or by
taking a `std::vector` as the first argument), and a trailing `!` usually marks a
mutating function (exceptions include `__cxxwrap_restore_loop_state` and
`__cxxwrap_check_facets`). Functions returning a C++ `bool` are handled with
`convert(Bool, x)` on the Julia side where a Julia `Bool` is required. The high-level
Julia API is documented on the other pages; most raw names are implementation details.
Coverage reflects the wrapper source tree: a pre-built `voropp_wrapper_jll` binary can
lag behind until it is rebuilt from that source.

> **Scope: only `voronoicell_neighbor` is exported intentionally.**
>
> `VoronoiCell` is the single cell type in the wrapper and maps
> `voro::voronoicell_neighbor`. The neighbor-free `voro::voronoicell` is deliberately
> not mapped, and `voronoicell_base` is not a mapped type either; the registered subset
> of its methods is exposed through `VoronoiCell` (see the cell table below). Every
> cell-taking container function (`compute_cell`, `compute_ghost_cell`, and
> `apply_walls`) is registered with `voronoicell_neighbor` as the cell argument, so the
> absence of the `voronoicell` type is not a gap for the container cell-computation
> path. The one public initializer with no `voronoicell_neighbor` counterpart is
> `voronoicell::init_l_shape()`, which is therefore unavailable; see the gap table.

## Type mapping

| Voro++ type | Julia type | Supertype |
|-------------|------------|-----------|
| `container` | `Container` | `AbstractContainer` |
| `container_poly` | `ContainerPoly` | `AbstractContainer` |
| `container_periodic` | `ContainerTriclinic` | `AbstractContainer` |
| `container_periodic_poly` | `ContainerTriclinicPoly` | `AbstractContainer` |
| `c_loop_all` | `ContainerIterator` | — |
| `c_loop_subset` | `ContainerSubsetIterator` | — |
| `c_loop_order` | `InsertionOrderIterator` | — |
| `c_loop_all_periodic` | `TriclinicContainerIterator` | — |
| `c_loop_order_periodic` | `TriclinicInsertionOrderIterator` | — |
| `particle_order` | `InsertionOrder` | `ContainerIterationOrder` |
| `voronoicell_neighbor` | `VoronoiCell` | `AbstractVoronoiCell` |
| `wall_plane` | `WallPlane` | `AbstractWall` |
| `wall_sphere` | `WallSphere` | `AbstractWall` |
| `wall_cylinder` | `WallCylinder` | `AbstractWall` |
| `wall_cone` | `WallCone` | `AbstractWall` |

The four wall rows map the C++ *handle* types. In the high-level API, walls are described
by pure-Julia shapes (`VoroPlusPlus.Plane`, `VoroPlusPlus.Sphere`, `VoroPlusPlus.Cylinder`,
and `VoroPlusPlus.Cone`, all `<: VoroPlusPlus.WallShape`); `add_wall!(tess, shape)` builds a
`VoroPlusPlus.Wall` handle (`<: AbstractWall`) that owns the C++ handle and an auto-assigned
wall ID. The private factories `VoroPlusPlus.__wall_plane`, `__wall_sphere`, `__wall_cylinder`,
and `__wall_cone` build a `Wall` directly from parameters and an explicit ID (developer API).

The wrapper also maps several helper structs: `box_bounds` → `CxxBoxBounds`, `pbc` →
`CxxPBC`, `vec3d` → `CxxVec3D`, `particle_info` → `CxxParticleInfo`, and
`loop_indices` → `CxxLoopIndices`.

## Coverage at a glance

| Voro++ component | Coverage |
|------------------|----------|
| `container`, `container_poly` | Broad: constructors, particle insertion and import, cell computation, ghost cells, walls, drawing, domain output, bounds, and `max_radius` (`container` returns a fixed `0.5`). `print_custom` and loop-filtered output overloads are not exported. |
| `container_periodic`, `container_periodic_poly` | Core insertion, import, cell computation, ghost cells, drawing, and triclinic bounds. No wall API, `point_inside`, `total_particles`, `draw_domain_*`, or `max_radius`. |
| Loop classes | All five concrete loop types; iteration primitives, position info, and state save/restore. `setup_intbox` and the individual `x`/`y`/`z`/`pid` accessors are not exported. |
| `particle_order` | Default constructor only; ordering is populated through the container `put`/`import` overloads. |
| `wall_plane`, `wall_sphere`, `wall_cylinder`, `wall_cone` | Constructors (with and without wall ID) and `point_inside` on the C++ handles; the high-level API uses `VoroPlusPlus.*` shapes with auto-assigned IDs (see the type mapping). `cut_cell` is not exported directly. |
| `voronoicell_neighbor` | Broad cell API, including geometry, face/vertex data, neighbors, plane cutting, drawing, and diagnostics. `solid_angles`, `minkowski`, `output_custom`, and the `output_*` helpers are not exported. |
| `pre_container`, `pre_container_poly` | Not exported. |
| `voronoicell` | Intentionally not exported; `VoronoiCell` is the only cell type. Consequently the fixed-shape helper `voronoicell::init_l_shape()` is unavailable. |
| Base and internal classes | Not mapped; see the table at the end of this page. |

```@docs
VoroPlusPlus.AbstractContainer

VoroPlusPlus.Container
```

## `container` and `container_poly`

`Container` wraps `container`, and `ContainerPoly` wraps `container_poly`. The two
share most of their API through `container_base` and `wall_list`; `container_poly`
adds a radius to every particle and exposes the real `max_radius` member.

| Method | C++ signature | Exported as | Status |
|--------|---------------|-------------|--------|
| **Constructor** | | | |
| `container` | `container(double ax, double bx, double ay, double by, double az, double bz, int nx, int ny, int nz, bool xperiodic, bool yperiodic, bool zperiodic, int init_mem)` | `Container(...)` | ✅ |
| `container_poly` | `container_poly(double ax, double bx, double ay, double by, double az, double bz, int nx, int ny, int nz, bool xperiodic, bool yperiodic, bool zperiodic, int init_mem)` | `ContainerPoly(...)` | ✅ |
| **Geometry and data access** | | | |
| `ax`, `bx`, `ay`, `by`, `az`, `bz` | `const double` members of `container_base` | `__cxxwrap_bounds(con)` → `CxxBoxBounds` | ✅ both |
| `xperiodic`, `yperiodic`, `zperiodic` | `const bool` members of `container_base` | `__cxxwrap_periodic(con)` → `CxxPBC` | ✅ both |
| `max_radius` | `double` member of `radius_poly` | `__cxxwrap_max_radius(con)` | ⚠️ `container` returns a fixed `0.5`; ✅ `container_poly` |
| **Inherited from `container_base`** | | | |
| `point_inside` | `bool point_inside(double x, double y, double z)` | `__cxxwrap_point_inside(con, x, y, z)` | ✅ both |
| `draw_domain_gnuplot` | `void draw_domain_gnuplot(FILE *fp)` and `(const char *filename)` | `__cxxwrap_draw_domain_gnuplot(con, fp)` and `(con, filename)` | ✅ both |
| `draw_domain_pov` | `void draw_domain_pov(FILE *fp)` and `(const char *filename)` | `__cxxwrap_draw_domain_pov(con, fp)` and `(con, filename)` | ✅ both |
| `total_particles` | `int total_particles()` | `__cxxwrap_total_particles(con)` | ✅ both |
| **Particle management** | | | |
| `clear` | `void clear()` | `__cxxwrap_clear!(con)` | ✅ both |
| `put` | `container`: `void put(int n, double x, double y, double z)`; `container_poly`: `void put(int n, double x, double y, double z, double r)` | `__cxxwrap_put!(con, id, x, y, z[, r])` | ✅ both |
| `put` with ordering | `void put(particle_order &vo, int n, double x, double y, double z[, double r])` | `__cxxwrap_put!(con, ord, id, x, y, z[, r])` | ✅ both |
| `import` | all four overloads: `(FILE*)`, `(particle_order&, FILE*)`, `(const char*)`, `(particle_order&, const char*)` | `__cxxwrap_import!(con, fp)`, `(con, ord, fp)`, `(con, filename)`, `(con, ord, filename)` | ✅ both |
| `compute_all_cells` | `void compute_all_cells()` | `__cxxwrap_compute_all_cells(con)` | ✅ both |
| `sum_cell_volumes` | `double sum_cell_volumes()` | `__cxxwrap_sum_cell_volumes(con)` | ✅ both |
| **Cell computation** | | | |
| `find_voronoi_cell` | `bool find_voronoi_cell(double x, double y, double z, double &rx, double &ry, double &rz, int &pid)` | `__cxxwrap_find_voronoi_cell(con, x, y, z)` → `CxxParticleInfo` | ✅ both |
| `compute_cell` | `template<class v_cell, class c_loop> bool compute_cell(v_cell &c, c_loop &vl)` | `__cxxwrap_compute_cell!(vc, con, cl)` | ✅ both for `c_loop_all`, `c_loop_order`, and `c_loop_subset` |
| `compute_cell` | `template<class v_cell> bool compute_cell(v_cell &c, int ijk, int q)` | `__cxxwrap_compute_cell!(vc, con, ijk, q)` | ✅ both |
| `compute_ghost_cell` | `template<class v_cell> bool compute_ghost_cell(v_cell &c, double x, double y, double z[, double r])` | `__cxxwrap_compute_ghost_cell!(vc, con, x, y, z[, r])` | ✅ both |
| **Particle output** | | | |
| `draw_particles` | `void draw_particles(FILE *fp)` and `(const char *filename)` | `__cxxwrap_draw_particles(con, fp)` and `(con, filename)` | ✅ both |
| `draw_particles_pov` | `void draw_particles_pov(FILE *fp)` and `(const char *filename)` | `__cxxwrap_draw_particles_pov(con, fp)` and `(con, filename)` | ✅ both |
| `draw_cells_gnuplot` | `void draw_cells_gnuplot(FILE *fp)` and `(const char *filename)` | `__cxxwrap_draw_cells_gnuplot(con, fp)` and `(con, filename)` | ✅ both |
| `draw_cells_pov` | `void draw_cells_pov(FILE *fp)` and `(const char *filename)` | `__cxxwrap_draw_cells_pov(con, fp)` and `(con, filename)` | ✅ both |
| **Walls** | | | |
| `add_wall` | `void add_wall(wall &w)` for `wall_plane`, `wall_sphere`, `wall_cylinder`, and `wall_cone` | `__cxxwrap_add_wall!(con, w)` | ✅ both for the four concrete wall types |
| `point_inside_walls` | `bool point_inside_walls(double x, double y, double z)` | `__cxxwrap_point_inside_walls(con, x, y, z)` | ✅ both |
| `apply_walls` | `template<class c_class> bool apply_walls(c_class &c, double x, double y, double z)` | `__cxxwrap_apply_walls!(vc, con, x, y, z)` | ✅ both |

!!! note "Raw IDs are internal IDs"
    The raw `__cxxwrap_put!` and loop bindings operate on the IDs Voro++ actually stores.
    In a [`Tessellation`](@ref) these are the sequential **internal** IDs `1..N`; the
    user-provided IDs live in `Tessellation.user_ids`. Prefer [`add_point!`](@ref) and the
    high-level iteration API, which translate for you. Raw `put` calls bypass the
    user-ID bookkeeping and the `ParticleIndex` invalidation.

### Not exported for `container` and `container_poly`

| Method or member | Status |
|------------------|--------|
| `region_count` | ❌ both |
| `initialize_voronoicell`, `initialize_search`, `frac_pos`, `region_index` | ❌ both (internal cell-search helpers) |
| `contains_neighbor` | ❌ both |
| `deallocate` | ❌ both |
| `add_wall(wall *w)`, `add_wall(wall &w)`, `add_wall(wall_list &wl)` | ❌ both (only the four concrete wall types are registered) |
| `print_custom` (all three overloads) | ❌ both |
| `draw_particles(c_loop&, FILE*)`, `draw_particles_pov(c_loop&, FILE*)`, `draw_cells_gnuplot(c_loop&, FILE*)`, `draw_cells_pov(c_loop&, FILE*)` | ❌ both (loop-restricted output is not exported) |
| Data members `max_len_sq`, `id`, `p`, `co`, `mem`, `ps`, `nx`, `ny`, `nz`, `nxy`, `nxyz`, `boxx`, `boxy`, `boxz`, `xsp`, `ysp`, `zsp`, `mrad`, `walls`, `wep`, and `ppr` (poly only) | ❌ all individual members |

### Notes

- `__cxxwrap_find_voronoi_cell` returns a `CxxParticleInfo`. Voro++ does not return a
  radius from `find_voronoi_cell`, so the wrapper reports `r = 0.5` on success and
  `r = -1` on failure.
- For `container`, `__cxxwrap_max_radius` is a compatibility helper that returns the
  hard-coded default radius `0.5`; `container` uses `radius_mono`, which has no
  `max_radius` member. Use `container_poly` when a real maximum radius is needed.
- `__cxxwrap_compute_cell!`, `__cxxwrap_compute_ghost_cell!`, and
  `__cxxwrap_apply_walls!` accept only `VoronoiCell` (`voronoicell_neighbor`),
  matching the intentional single-cell-type policy.
- `__cxxwrap_bounds` and `__cxxwrap_periodic` are aggregate helpers. They are the
  only way the bounding box and periodicity flags are exposed.
- The loop-argument overloads of `draw_particles`, `draw_particles_pov`,
  `draw_cells_gnuplot`, and `draw_cells_pov` are not exported; build the cells or
  particles directly from a loop object (see the Loop classes section below) when
  region-restricted output is needed.

## `container_periodic` and `container_periodic_poly`

`ContainerTriclinic` wraps `container_periodic`, and `ContainerTriclinicPoly` wraps
`container_periodic_poly`. Both are fully periodic triclinic containers built from
the six basis-vector components `bx`, `bxy`, `by`, `bxz`, `byz`, and `bz`. They do
not inherit the wall or rectangular-domain API of `container_base`.

| Method | C++ signature | Exported as | Status |
|--------|---------------|-------------|--------|
| **Constructor** | | | |
| `container_periodic` | `container_periodic(double bx, double bxy, double by, double bxz, double byz, double bz, int nx, int ny, int nz, int init_mem)` | `ContainerTriclinic(...)` | ✅ |
| `container_periodic_poly` | `container_periodic_poly(double bx, double bxy, double by, double bxz, double byz, double bz, int nx, int ny, int nz, int init_mem)` | `ContainerTriclinicPoly(...)` | ✅ |
| **Geometry and data access** | | | |
| `bx`, `bxy`, `by`, `bxz`, `byz`, `bz` | `const double` members of `unitcell` | `__cxxwrap_bounds(con)` → `CxxBoxBounds` | ✅ both (repacked; see notes) |
| **Inherited from `container_periodic_base`** | | | |
| `print_all_particles` | `void print_all_particles()` | `__cxxwrap_print_all_particles(con)` | ✅ `container_periodic`; ❌ `container_periodic_poly` |
| `check_compartmentalized` | `void check_compartmentalized()` | `__cxxwrap_check_compartmentalized(con)` | ✅ `container_periodic`; ❌ `container_periodic_poly` |
| `region_count` | `void region_count()` | — | ❌ both |
| `create_all_images` | `void create_all_images()` | — | ❌ both |
| `initialize_voronoicell`, `initialize_search`, `frac_pos`, `region_index` | internal cell-search helpers | — | ❌ both |
| **Inherited from `unitcell`** | | | |
| `draw_domain_gnuplot` | `void draw_domain_gnuplot(FILE *fp)` and `(const char *filename)` | — | ❌ both |
| `draw_domain_pov` | `void draw_domain_pov(FILE *fp)` and `(const char *filename)` | — | ❌ both |
| `intersects_image` | `bool intersects_image(double dx, double dy, double dz, double &vol)` | — | ❌ both |
| `images` | `void images(std::vector<int> &vi, std::vector<double> &vd)` | — | ❌ both |
| **Inherited from `voro_base`** | | | |
| `contains_neighbor` | `bool contains_neighbor(const char *format)` | — | ❌ both |
| **Particle management** | | | |
| `clear` | `void clear()` | `__cxxwrap_clear!(con)` | ✅ both |
| `put` | `container_periodic`: `void put(int n, double x, double y, double z)`; `container_periodic_poly`: `void put(int n, double x, double y, double z, double r)` | `__cxxwrap_put!(con, id, x, y, z[, r])` | ✅ both |
| `put` with block indices | `void put(int n, double x, double y, double z[, double r], int &ai, int &aj, int &ak)` | — | ❌ both |
| `put` with ordering | `void put(particle_order &vo, int n, double x, double y, double z[, double r])` | `__cxxwrap_put!(con, ord, id, x, y, z[, r])` | ✅ both |
| `import` | all four overloads: `(FILE*)`, `(particle_order&, FILE*)`, `(const char*)`, `(particle_order&, const char*)` | `__cxxwrap_import!(con, fp)`, `(con, ord, fp)`, `(con, filename)`, `(con, ord, filename)` | ✅ both |
| `compute_all_cells` | `void compute_all_cells()` | `__cxxwrap_compute_all_cells(con)` | ✅ both |
| `sum_cell_volumes` | `double sum_cell_volumes()` | `__cxxwrap_sum_cell_volumes(con)` | ✅ both |
| **Cell computation** | | | |
| `find_voronoi_cell` | `bool find_voronoi_cell(double x, double y, double z, double &rx, double &ry, double &rz, int &pid)` | `__cxxwrap_find_voronoi_cell(con, x, y, z)` → `CxxParticleInfo` | ✅ both |
| `compute_cell` | `template<class v_cell, class c_loop> bool compute_cell(v_cell &c, c_loop &vl)` | `__cxxwrap_compute_cell!(vc, con, cl)` | ✅ both for `c_loop_all_periodic` and `c_loop_order_periodic` |
| `compute_cell` | `template<class v_cell> bool compute_cell(v_cell &c, int ijk, int q)` | `__cxxwrap_compute_cell!(vc, con, ijk, q)` | ✅ both |
| `compute_ghost_cell` | `template<class v_cell> bool compute_ghost_cell(v_cell &c, double x, double y, double z[, double r])` | `__cxxwrap_compute_ghost_cell!(vc, con, x, y, z[, r])` | ✅ both |
| **Particle output** | | | |
| `draw_particles` | `void draw_particles(FILE *fp)` and `(const char *filename)` | `__cxxwrap_draw_particles(con, fp)` and `(con, filename)` | ✅ both |
| `draw_particles_pov` | `void draw_particles_pov(FILE *fp)` and `(const char *filename)` | `__cxxwrap_draw_particles_pov(con, fp)` and `(con, filename)` | ✅ both |
| `draw_cells_gnuplot` | `void draw_cells_gnuplot(FILE *fp)` and `(const char *filename)` | `__cxxwrap_draw_cells_gnuplot(con, fp)` and `(con, filename)` | ✅ both |
| `draw_cells_pov` | `void draw_cells_pov(FILE *fp)` and `(const char *filename)` | `__cxxwrap_draw_cells_pov(con, fp)` and `(con, filename)` | ✅ both |
| **Not exported** | | | |
| `max_radius` | `double` member of `radius_poly` (poly only) | — | ❌ `container_periodic_poly`; — `container_periodic` (no member) |
| `print_custom` (all three overloads) | `void print_custom(...)` | — | ❌ both |
| `add_wall`, `point_inside_walls`, `apply_walls` | not present in these classes | — | — |
| `point_inside`, `total_particles` | not present in these classes | — | — |

### Notes

- **Repacked bounds.** `__cxxwrap_bounds` for a triclinic container returns
  `CxxBoxBounds(bx, bxy, by, bxz, byz, bz)` field-by-field as
  `ax ← bx`, `ay ← bxy`, `az ← by`, `bx ← bxz`, `by ← byz`, `bz ← bz`. The result is
  the six unit-cell basis components, not an axis-aligned box.
- `__cxxwrap_find_voronoi_cell` reports `r = 0.5` on success and `r = -1` on failure
  because the C++ signature does not return the particle radius.
- `print_all_particles` and `check_compartmentalized` are service methods registered
  only for `container_periodic`, not for `container_periodic_poly`.
- The periodic containers have no wall API and no `point_inside` or
  `total_particles`. `print_all_particles` is available for `container_periodic`
  but not for `container_periodic_poly`.
- Individual data members (`max_len_sq`, `ey`, `ez`, `wy`, `wz`, `oy`, `oz`, `oxyz`,
  `id`, `p`, `co`, `mem`, `img`, `init_mem`, `ps`, `unit_voro`, `nx`, `ny`, `nz`,
  `nxy`, `nxyz`, `boxx`, `boxy`, `boxz`, `xsp`, `ysp`, `zsp`, `mrad`, and the poly
  `ppr` and `max_radius`) are not exported.
- The wrapper registers these types, but the high-level `container` and
  `polydisperse_container` builders in this package construct only `Container` and
  `ContainerPoly`.

## Loop classes

The wrapper maps all five concrete loop classes. `c_loop_base` is not a mapped type;
the common methods are registered separately for each concrete class.

| C++ class | Julia type | Registered constructors |
|-----------|------------|-------------------------|
| `c_loop_all` | `ContainerIterator` | `ContainerIterator(con::Container)`, `ContainerIterator(con::ContainerPoly)` |
| `c_loop_subset` | `ContainerSubsetIterator` | `ContainerSubsetIterator(con::Container)`, `ContainerSubsetIterator(con::ContainerPoly)` |
| `c_loop_order` | `InsertionOrderIterator` | `InsertionOrderIterator(con::Container, ord::InsertionOrder)`, `InsertionOrderIterator(con::ContainerPoly, ord::InsertionOrder)` |
| `c_loop_all_periodic` | `TriclinicContainerIterator` | `TriclinicContainerIterator(con::ContainerTriclinic)`, `TriclinicContainerIterator(con::ContainerTriclinicPoly)` |
| `c_loop_order_periodic` | `TriclinicInsertionOrderIterator` | `TriclinicInsertionOrderIterator(con::ContainerTriclinic, ord::InsertionOrder)`, `TriclinicInsertionOrderIterator(con::ContainerTriclinicPoly, ord::InsertionOrder)` |

### Common loop methods

| Method | C++ signature | Exported as | Status |
|--------|---------------|-------------|--------|
| `start` | `bool start()` | `__cxxwrap_start!(cl)` | ✅ all five |
| `inc` | `bool inc()` | `__cxxwrap_inc!(cl)` | ✅ all five |
| `pos` (coordinates) | `void pos(double &x, double &y, double &z)` | `__cxxwrap_pos(cl)` → `CxxVec3D` | ✅ all five |
| `pos` (particle info) | `void pos(int &pid, double &x, double &y, double &z, double &r)` | `__cxxwrap_particle_info(cl)` → `CxxParticleInfo` | ✅ all five |
| `x()`, `y()`, `z()`, `pid()` | individual accessors | — | ❌ all five (use the two `pos` helpers) |
| `i`, `j`, `k`, `ijk`, `q` | public members of `c_loop_base` | `__cxxwrap_loop_state(cl)` → `CxxLoopIndices` | ✅ all five |
| restore loop state | assignment to `i`, `j`, `k`, `ijk`, `q` | `__cxxwrap_restore_loop_state(cl, i, j, k, ijk, q)` | ✅ all five |
| `setup_sphere` | `void setup_sphere(double vx, double vy, double vz, double r, bool bounds_test)` | `__cxxwrap_setup_sphere!(cl, vx, vy, vz, r, bounds_test)` | ✅ `c_loop_subset` only |
| `setup_box` | `void setup_box(double xmin, double xmax, double ymin, double ymax, double zmin, double zmax, bool bounds_test)` | `__cxxwrap_setup_box!(cl, xmin, xmax, ymin, ymax, zmin, zmax, bounds_test)` | ✅ `c_loop_subset` only |
| `setup_intbox` | `void setup_intbox(int ai, int bi, int aj, int bj, int ak, int bk)` | — | ❌ `c_loop_subset` |

### Loop notes

- `__cxxwrap_loop_state` and `__cxxwrap_restore_loop_state` are registered for all
  five loop classes and support resumable iteration. The state struct contains the
  block indices `i`, `j`, `k`, the linear block index `ijk`, and the particle index
  `q`.
- `__cxxwrap_particle_info` reports the radius as `0.5` for monodisperse containers
  (where `ps == 3`) and the stored radius otherwise.
- Loop data members `nx`, `ny`, `nz`, `nxy`, `nxyz`, `ps`, `p`, `id`, and `co` are
  not exported. `c_loop_subset::mode`, `c_loop_order::vo`/`cp`/`op`, and the private
  `next_block` helpers are also not exported.
- The loop-restricted output overloads on the containers are not exported; combine a
  loop with `compute_cell` and the drawing functions manually if selective output is
  needed.
- `c_loop_subset` is only usable with the rectangular containers (`container` and
  `container_poly`); use the periodic loop types with the triclinic containers.

## `particle_order` (`InsertionOrder`)

| Method | C++ signature | Exported as | Status |
|--------|---------------|-------------|--------|
| `particle_order` | `particle_order(int init_size = init_ordering_size)` | `InsertionOrder()` | ✅ default constructor only |
| `add` | `void add(int ijk, int q)` | — | ❌ |
| `o`, `op` | `int *` members | — | ❌ |
| `size` | `int` member | — | ❌ |

`InsertionOrder` is filled indirectly by the container overloads
`__cxxwrap_put!(con, ord, ...)` and `__cxxwrap_import!(con, ord, ...)`; it is then
consumed by `InsertionOrderIterator` or `TriclinicInsertionOrderIterator`.

## `voronoicell_neighbor` (`VoronoiCell`)

This is the only exported cell class, covering `voronoicell_neighbor` and the public
methods it inherits from `voronoicell_base`. See the scope note at the top of the
page for why `voronoicell` is absent.

| Method | C++ signature | Exported as | Status |
|--------|---------------|-------------|--------|
| **Constructors** | | | |
| `voronoicell_neighbor` | `voronoicell_neighbor()` | `VoronoiCell()` | ✅ |
| `voronoicell_neighbor` | `voronoicell_neighbor(double max_len_sq)` | `VoronoiCell(max_len_sq)` | ✅ |
| `voronoicell_neighbor` | `voronoicell_neighbor(c_class &con)` | `VoronoiCell(con)` | ✅ for `Container` and `ContainerPoly`; ❌ for triclinic containers |
| **Assignment** | | | |
| `operator=` | `void operator=(voronoicell_neighbor &c)` | `__cxxwrap_copyto!(dest, src)` | ✅ |
| `operator=` | `void operator=(voronoicell &c)` | — | ❌ |
| **Plane cutting** | | | |
| `nplane` | `bool nplane(double x, double y, double z, double rsq, int p_id)` | `__cxxwrap_nplane!(vc, x, y, z, rsq, p_id)` | ✅ |
| `nplane` | `bool nplane(double x, double y, double z, int p_id)` | `__cxxwrap_nplane!(vc, x, y, z, p_id)` | ✅ |
| `plane` | `bool plane(double x, double y, double z, double rsq)` | `__cxxwrap_plane!(vc, x, y, z, rsq)` | ✅ |
| `plane` | `bool plane(double x, double y, double z)` | `__cxxwrap_plane!(vc, x, y, z)` | ✅ |
| **Initialization** | | | |
| `init` | `void init(double xmin, double xmax, double ymin, double ymax, double zmin, double zmax)` | `__cxxwrap_init!(vc, xmin, xmax, ymin, ymax, zmin, zmax)` | ✅ |
| `init_octahedron` | `void init_octahedron(double l)` | `__cxxwrap_init_octahedron!(vc, l)` | ✅ |
| `init_tetrahedron` | `void init_tetrahedron(double x0, double y0, double z0, double x1, double y1, double z1, double x2, double y2, double z2, double x3, double y3, double z3)` | `__cxxwrap_init_tetrahedron!(vc, ...)` | ✅ |
| base initializers | `init_base`, `init_octahedron_base`, `init_tetrahedron_base` | — | ❌ |
| **Translation** | | | |
| `translate` | `void translate(double x, double y, double z)` | `__cxxwrap_translate!(vc, x, y, z)` | ✅ |
| **Output (POV-Ray and Gnuplot)** | | | |
| `draw_pov` | `void draw_pov(double x, double y, double z, FILE *fp)` | `__cxxwrap_draw_pov(fp, vc, x, y, z)` | ✅ |
| `draw_pov` | `void draw_pov(double x, double y, double z, const char *filename)` | `__cxxwrap_draw_pov(filename, vc, x, y, z)` | ✅ |
| `draw_pov_mesh` | `void draw_pov_mesh(double x, double y, double z, FILE *fp)` | `__cxxwrap_draw_pov_mesh(fp, vc, x, y, z)` | ✅ |
| `draw_pov_mesh` | `void draw_pov_mesh(double x, double y, double z, const char *filename)` | `__cxxwrap_draw_pov_mesh(filename, vc, x, y, z)` | ✅ |
| `draw_gnuplot` | `void draw_gnuplot(double x, double y, double z, FILE *fp)` | `__cxxwrap_draw_gnuplot(fp, vc, x, y, z)` | ✅ |
| `draw_gnuplot` | `void draw_gnuplot(double x, double y, double z, const char *filename)` | `__cxxwrap_draw_gnuplot(filename, vc, x, y, z)` | ✅ |
| all `output_*` | `output_vertex_orders`, `output_vertices` (both overloads), `output_face_areas`, `output_face_orders`, `output_face_freq_table`, `output_face_vertices`, `output_face_perimeters`, `output_normals`, `output_solid_angles`, `output_neighbors`, and both `output_custom` overloads | — | ❌ (use the vector-based accessors where available) |
| **Geometric properties** | | | |
| `volume` | `double volume()` | `__cxxwrap_volume(vc)` | ✅ |
| `max_radius_squared` | `double max_radius_squared()` | `__cxxwrap_max_radius_squared(vc)` | ✅ |
| `total_edge_distance` | `double total_edge_distance()` | `__cxxwrap_total_edge_distance(vc)` | ✅ |
| `surface_area` | `double surface_area()` | `__cxxwrap_surface_area(vc)` | ✅ |
| `centroid` | `void centroid(double &cx, double &cy, double &cz)` | `__cxxwrap_centroid(vc)` → `CxxVec3D` | ✅ |
| `number_of_faces` | `int number_of_faces()` | `__cxxwrap_number_of_faces(vc)` | ✅ |
| `number_of_edges` | `int number_of_edges()` | `__cxxwrap_number_of_edges(vc)` | ✅ |
| **Vertex information** | | | |
| `vertex_orders` | `void vertex_orders(std::vector<int> &v)` | `__cxxwrap_vertex_orders!(v, vc)` | ✅ |
| `vertices` | `void vertices(std::vector<double> &v)` | `__cxxwrap_vertices!(v, vc)` | ✅ |
| `vertices` | `void vertices(double x, double y, double z, std::vector<double> &v)` | `__cxxwrap_vertices!(v, vc, x, y, z)` | ✅ |
| **Face information** | | | |
| `solid_angles` | `void solid_angles(std::vector<double> &v)` | — | ❌ |
| `face_areas` | `void face_areas(std::vector<double> &v)` | `__cxxwrap_face_areas!(v, vc)` | ✅ |
| `minkowski` | `void minkowski(double r, double &ar, double &vo)` | — | ❌ |
| `face_orders` | `void face_orders(std::vector<int> &v)` | `__cxxwrap_face_orders!(v, vc)` | ✅ |
| `face_freq_table` | `void face_freq_table(std::vector<int> &v)` | `__cxxwrap_face_freq_table!(v, vc)` | ✅ |
| `face_vertices` | `void face_vertices(std::vector<int> &v)` | `__cxxwrap_face_vertices!(v, vc)` | ✅ |
| `face_perimeters` | `void face_perimeters(std::vector<double> &v)` | `__cxxwrap_face_perimeters!(v, vc)` | ✅ |
| **Normal vectors** | | | |
| `normals` | `void normals(std::vector<double> &v)` | `__cxxwrap_normals!(v, vc)` | ✅ |
| **Plane intersection** | | | |
| `plane_intersects` | `bool plane_intersects(double x, double y, double z, double rsq)` | `__cxxwrap_plane_intersects(vc, x, y, z, rsq)` | ✅ |
| `plane_intersects_guess` | `bool plane_intersects_guess(double x, double y, double z, double rsq)` | `__cxxwrap_plane_intersects_guess(vc, x, y, z, rsq)` | ✅ |
| **Neighbor information** | | | |
| `neighbors` | `virtual void neighbors(std::vector<int> &v)` | `__cxxwrap_neighbors!(v, vc)` | ✅ |
| `print_edges_neighbors` | `virtual void print_edges_neighbors(int i)` | `__cxxwrap_print_edges_neighbors(vc, i)` | ✅ |
| **Diagnostics and utilities** | | | |
| `construct_relations` | `void construct_relations()` | `__cxxwrap_construct_relations!(vc)` | ✅ |
| `check_relations` | `void check_relations()` | `__cxxwrap_check_relations(vc)` | ✅ |
| `check_duplicates` | `void check_duplicates()` | `__cxxwrap_check_duplicates(vc)` | ✅ |
| `check_facets` | `void check_facets()` | `__cxxwrap_check_facets(vc)` | ✅ |
| `print_edges` | `void print_edges()` | `__cxxwrap_print_edges(vc)` | ✅ |
| `cycle_up` | `inline int cycle_up(int a, int p)` | `__cxxwrap_cycle_up(vc, a, p)` | ✅ |
| `cycle_down` | `inline int cycle_down(int a, int p)` | `__cxxwrap_cycle_down(vc, a, p)` | ✅ |

### Public data members

| Member | Type | Exported as | Status |
|--------|------|-------------|--------|
| `current_vertices` | `int` | `__cxxwrap_current_vertices(vc)` | ✅ |
| `current_vertex_order` | `int` | — | ❌ |
| `current_delete_size` | `int` | — | ❌ |
| `current_delete2_size` | `int` | — | ❌ |
| `current_xsearch_size` | `int` | — | ❌ |
| `p` | `int` | `__cxxwrap_p(vc)` | ✅ |
| `up` | `int` | `__cxxwrap_up(vc)` | ✅ |
| `ed` | `int **` | `__cxxwrap_ed(vc)` | ✅ |
| `nu` | `int *` | `__cxxwrap_nu(vc)` | ✅ |
| `mask` | `unsigned int *` | — | ❌ |
| `pts` | `double *` | `__cxxwrap_pts(vc)` | ✅ |
| `tol` | `double` | `__cxxwrap_tol(vc)` | ✅ |
| `tol_cu` | `double` | — | ❌ |
| `big_tol` | `double` | — | ❌ |
| `mne` | `int **` | `__cxxwrap_mne(vc)` | ✅ |
| `ne` | `int **` | `__cxxwrap_ne(vc)` | ✅ |

### Cell notes

- `VoronoiCell` can be constructed from `Container` and `ContainerPoly` only. The
  triclinic containers are not registered as cell constructors; use
  `VoronoiCell(max_len_sq)` with a value large enough for the periodic domain and
  pass it to the triclinic `compute_cell` overloads.
- The vector-based methods (`__cxxwrap_vertex_orders!`, `__cxxwrap_vertices!`,
  `__cxxwrap_face_areas!`, `__cxxwrap_face_orders!`, `__cxxwrap_face_freq_table!`,
  `__cxxwrap_face_vertices!`, `__cxxwrap_face_perimeters!`, `__cxxwrap_normals!`,
  and `__cxxwrap_neighbors!`) fill and resize the passed Julia vector; they are the
  replacements for the corresponding unexported `output_*` methods.
- `solid_angles` and `minkowski` have no vector or tuple wrapper and are the main
  missing cell methods. `output_custom` is also not exported.
- `ed[i][j]` has no dedicated accessor; use the `int **` pointer returned by
  `__cxxwrap_ed`.
- `tol` is exported, but `tol_cu` and `big_tol` are not. The vertex/delete-stack
  bookkeeping members (`current_vertex_order`, `current_delete_size`,
  `current_delete2_size`, `current_xsearch_size`, and `mask`) are also not exported.
- `print_edges`, `print_edges_neighbors`, `check_relations`, and `check_duplicates`
  write diagnostics to standard output. `check_facets` reports facet errors to
  standard error and temporarily mutates the edge table while checking it (the edges
  are restored with `reset_edges`).

## Wall classes

| C++ class | Julia handle type | Julia shape → `Wall` factory | `point_inside` | `cut_cell` |
|-----------|-----------------|---------------------------|----------------|------------|
| `wall_plane` | `WallPlane` | `VoroPlusPlus.Plane` → `__wall_plane((a, b, c), d, id)` | ✅ `__cxxwrap_point_inside(w, x, y, z)` | ❌ |
| `wall_sphere` | `WallSphere` | `VoroPlusPlus.Sphere` → `__wall_sphere(center, r, id)` | ✅ `__cxxwrap_point_inside(w, x, y, z)` | ❌ |
| `wall_cylinder` | `WallCylinder` | `VoroPlusPlus.Cylinder` → `__wall_cylinder(origin, axis, r, id)` | ✅ `__cxxwrap_point_inside(w, x, y, z)` | ❌ |
| `wall_cone` | `WallCone` | `VoroPlusPlus.Cone` → `__wall_cone(apex, axis, angle, id)` | ✅ `__cxxwrap_point_inside(w, x, y, z)` | ❌ |

Both raw constructor overloads (with and without the wall ID) remain registered for all
four concrete C++ wall types, but the supported way to create walls is the shape types
plus the private `__wall_*` factories, which return `VoroPlusPlus.Wall` handles. The
abstract `wall` class and `wall_list` are not mapped.
`add_wall` is now used at the `Tessellation` level: `add_wall!(tess, shape)` retains the
`Wall` and installs its handle through `__cxxwrap_add_wall!(con, wall._handle)`; calling
`__cxxwrap_add_wall!` (or the internal `VoroPlusPlus.__add_wall!`) on a raw container
remains possible but leaves lifetime management to the caller. A cell is cut by the
installed walls through `__cxxwrap_apply_walls!(vc, con, x, y, z)`. The per-wall
`cut_cell` overloads are not exported directly.

```@docs
VoroPlusPlus.__add_wall!
```

## Voro++ classes not exposed

| Class or component | Status |
|--------------------|--------|
| `voronoicell` | Intentionally not exported; `VoronoiCell` is the only cell type. The fixed-shape testing helper `init_l_shape()` has no neighbor-cell equivalent. |
| `voronoicell_base` | Not mapped as a type; only the registered subset of its methods is reachable through `VoronoiCell`. |
| `pre_container`, `pre_container_poly`, `pre_container_base` | Not exported; `put`/`import`, `guess_optimal`, and `setup` are unavailable. |
| `unitcell` | Not mapped; triclinic domain helpers such as `draw_domain_gnuplot`, `draw_domain_pov`, `intersects_image`, and `images` are unavailable. |
| `container_base`, `container_periodic_base` | Not mapped as types; only methods registered on the concrete containers are reachable. |
| `voro_base` | Not mapped; `contains_neighbor` and the raw grid data members are unavailable. |
| `wall`, `wall_list` | Not mapped; only the four concrete wall types are registered. |
| `c_loop_base` | Not mapped; the common methods are registered on each concrete loop type. |
| `voro_compute<>` | Internal computation helper; not exposed. |
| Voro++ 2D library and `zeo` | Outside the scope of this wrapper. |

## Summary of remaining gaps

| Gap | Affected types | Workaround |
|-----|----------------|------------|
| `print_custom` output | all container types | Iterate with a loop, compute the cell, and format the output in Julia. |
| Loop-filtered `draw_particles`, `draw_particles_pov`, `draw_cells_gnuplot`, `draw_cells_pov` | all container types | Iterate a loop object and call the per-cell drawing functions. |
| `solid_angles` and `minkowski` | `VoronoiCell` | Compute solid angles or Minkowski measures in Julia from vertices and face data. |
| `voronoicell::init_l_shape()` | `VoronoiCell` | Intentional exclusion: this fixed L-shape testing helper exists only on the unexported `voronoicell`. |
| `output_custom` and all `output_*` helpers | `VoronoiCell` | Use the vector-based accessors (`__cxxwrap_vertex_orders!`, `__cxxwrap_vertices!`, `__cxxwrap_face_areas!`, `__cxxwrap_face_orders!`, `__cxxwrap_face_freq_table!`, `__cxxwrap_face_vertices!`, `__cxxwrap_face_perimeters!`, `__cxxwrap_normals!`, `__cxxwrap_neighbors!`). |
| `pre_container` workflow | all containers | Choose the block grid manually and build a container directly. |
| `c_loop_subset::setup_intbox` | `ContainerSubsetIterator` | Use `setup_box` with floating-point bounds. |
| `particle_order::add`, `size`, `o`, `op` | `InsertionOrder` | The order is built by the container `put`/`import` overloads. |
| `max_radius` for `container`, `container_periodic`, and `container_periodic_poly` | mono and triclinic containers | `container` reports a fixed `0.5`; triclinic types do not expose it. Use `container_poly` for a real maximum radius. |
| `find_voronoi_cell` radius | all containers | The wrapper reports `r = 0.5` because Voro++ does not return the radius. |
| Cell constructors from triclinic containers | `VoronoiCell` | Construct `VoronoiCell(max_len_sq)` with a value large enough for the periodic domain; it can then be used with the triclinic `compute_cell` overloads. |
