"""
    Parallel

Multithreaded domain-decomposition interface. Split a tessellation into subdomains and
    evaluate cells in parallel.

Create one with [`Parallel.voronoi_tessellation`](@ref) and query it with `foreach`,
    `map!`, `mapreduce` or `sum`, or iterate over it to obtain `particle => cell` pairs
    sequentially. The `eachparticle`/`eachcell` wrappers are sequentially iterable but
    also support these parallel operations.
"""
module Parallel

using Base: OneTo
using Base.Threads: @spawn
using StaticArrays: @MVector, @SVector, MVector, SOneTo, SVector

using ..VoroPlusPlus: AbstractContainer, AbstractTessellation
using ..VoroPlusPlus: Container, ContainerPoly
using ..VoroPlusPlus: CheckedVoronoiCell, Particle
using ..VoroPlusPlus: reset_to_box!, volume
using ..VoroPlusPlus: OPT_PART_PER_BLOCK, container
using ..VoroPlusPlus: __cxxwrap_put!
using ..VoroPlusPlus: __tessellation_view
using ..VoroPlusPlus: __sibson_interpolate_value, __interpolate_into_prepared!
import ..VoroPlusPlus: EachCell, EachParticle, Subset
import ..VoroPlusPlus: eachcell, eachparticle, particle_type
import ..VoroPlusPlus: SibsonInterpolator, interpolate!


include("tessellation.jl")
include("interpolation.jl")

end # module Parallel
