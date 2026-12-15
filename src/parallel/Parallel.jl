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
using StaticArrays: @MVector, @SVector, SVector

using ..VoroPlusPlus: AbstractContainer, AbstractTessellation
using ..VoroPlusPlus: Container, ContainerPoly
using ..VoroPlusPlus: CheckedVoronoiCell, Particle
using ..VoroPlusPlus: reset_to_box!, volume
using ..VoroPlusPlus: OPT_PART_PER_BLOCK, container
using ..VoroPlusPlus: __cxxwrap_put!
import ..VoroPlusPlus: EachCell, EachParticle, Subset
import ..VoroPlusPlus: eachcell, eachparticle, particle_type


include("tessellation.jl")

end # module Parallel
