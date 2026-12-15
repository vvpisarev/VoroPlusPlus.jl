"""
    Parallel

Multithreaded domain-decomposition interface. Split a tessellation into subdomains and
    evaluate cells in parallel.

Create one with [`Parallel.voronoi_tessellation`](@ref) and query it with `foreach`,
    `map!`, `mapreduce` or `sum`.
"""
module Parallel

using Base: OneTo
using Base.Threads: @spawn
using StaticArrays: @MVector, @SVector, SVector

using ..VoroPlusPlus: AbstractContainer, AbstractTessellation
using ..VoroPlusPlus: Container, ContainerPoly
using ..VoroPlusPlus: ContainerSubsetIterator, Particle, VoronoiCell, volume
using ..VoroPlusPlus: OPT_PART_PER_BLOCK, container
using ..VoroPlusPlus: __cxxwrap_compute_cell!, __cxxwrap_inc!, __cxxwrap_particle_info
using ..VoroPlusPlus: __cxxwrap_put!, __cxxwrap_setup_box!, __cxxwrap_start!


include("tessellation.jl")

end # module Parallel
