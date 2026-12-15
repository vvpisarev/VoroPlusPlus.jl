struct SubdomainInterpolator{S,T,I}
    sub::S
    tess::T
    ip::I
end

"""
    Interpolator(tess::Parallel.Tessellation)

Internal parallel natural-neighbor interpolator. Holds one regular
    [`SibsonInterpolator`](@ref) per subdomain, each operating on that subdomain's raw
    container and local particle index.
"""
mutable struct Interpolator{T<:Tessellation,S}
    const tess::T
    const domains::Array{S,3}
    const id_bound::Int
    const nonempty::Bool
end

function Interpolator(tess::Tessellation)
    states = map(tess.subdomains.domain) do sub
        local_tess = __tessellation_view(sub.con, sub.user_ids)
        ip = SibsonInterpolator(local_tess)
        return SubdomainInterpolator(sub, local_tess, ip)
    end
    id_bound = 0
    nonempty = false
    for sub in tess.subdomains.domain
        if !isempty(sub.user_ids)
            nonempty = true
            id_bound = max(id_bound, Int(maximum(sub.user_ids)))
        end
    end
    return Interpolator{typeof(tess),eltype(states)}(
        tess, states, id_bound, nonempty
    )
end

function SibsonInterpolator(tess::Tessellation)
    return Interpolator(tess)
end

function __parallel_box_scale(tess::Tessellation)
    return maximum((
        tess.x_max - tess.x_min,
        tess.y_max - tess.y_min,
        tess.z_max - tess.z_min,
    ))
end

function __parallel_query(tess::Tessellation, xq, rq::Real)
    if length(xq) == 4
        throw(
            ArgumentError(
                "A query radius is only supported for polydisperse " *
                "(`ContainerPoly`) tessellations",
            ),
        )
    elseif length(xq) != 3
        throw(ArgumentError("Sibson query point must have 3 coordinates, got $(length(xq))"))
    end
    iszero(rq) ||
        throw(
            ArgumentError(
                "A query radius is only supported for polydisperse " *
                "(`ContainerPoly`) tessellations",
            ),
        )
    q = (Float64(xq[1]), Float64(xq[2]), Float64(xq[3]))
    all(isfinite, q) ||
        throw(ArgumentError("Sibson query point must have finite coordinates, got $xq"))
    px, py, pz = tess.periodic
    if px || py || pz
        lo = (tess.x_min, tess.y_min, tess.z_min)
        hi = (tess.x_max, tess.y_max, tess.z_max)
        per = (px, py, pz)
        qq = MVector{3,Float64}(q)
        @inbounds for k in 1:3
            if per[k]
                L = hi[k] - lo[k]
                L > 0 || throw(ArgumentError("Periodic axis $k has non-positive length $L"))
                qq[k] = lo[k] + mod(qq[k] - lo[k], L)
            end
        end
        return Tuple(qq)
    end
    return q
end

@inline function __parallel_axis_contains(v, lo, hi, global_hi)
    return v >= lo && (v < hi || (v == hi && hi == global_hi))
end

@inline function __parallel_contains(
    sub::ExtendedContainer, tess::Tessellation, q
)
    x, y, z = q
    return __parallel_axis_contains(x, sub.x_min, sub.x_max, tess.x_max) &&
           __parallel_axis_contains(y, sub.y_min, sub.y_max, tess.y_max) &&
           __parallel_axis_contains(z, sub.z_min, sub.z_max, tess.z_max)
end

function interpolate!(
    results::AbstractVector, ip::Interpolator,
    values::AbstractVector, xs::AbstractVector;
    normalize::Bool=true, rq::Real=0.0,
)
    length(results) == length(xs) ||
        throw(
            DimensionMismatch(
                "`results` has length $(length(results)), but `xs` has length $(length(xs))",
            ),
        )
    ip.nonempty || throw(ArgumentError("Cannot interpolate on an empty tessellation"))
    length(values) >= ip.id_bound ||
        throw(
            DimensionMismatch(
                "`values` has length $(length(values)), but the tessellation has " *
                "$(ip.id_bound) particles",
            ),
        )
    for xq in xs
        __parallel_query(ip.tess, xq, rq)
    end
    isempty(xs) && return results

    z = values[firstindex(values)] * 0.0
    for i in 1:length(xs)
        results[i] = z
    end
    box_scale = __parallel_box_scale(ip.tess)
    foreach(ip.tess.subdomains) do sub
        state = ip.domains[sub.domain_index]
        local_ip = state.ip
        value_ids = state.sub.user_ids
        for (i, xq) in enumerate(xs)
            q = __parallel_query(ip.tess, xq, rq)
            if __parallel_contains(sub, ip.tess, q)
                results[i] = __sibson_interpolate_value(
                    local_ip, values, q, 0.0, normalize, value_ids, box_scale,
                )
            end
        end
    end
    return results
end

function interpolate!(
    results::AbstractArray{A,N}, ip::Interpolator,
    values::AbstractArray{B,N}, xs::AbstractVector;
    normalize::Bool=true, rq::Real=0.0,
) where {A,B,N}
    N >= 2 ||
        throw(
            ArgumentError(
                "The array form of interpolate! requires at least two dimensions; use " *
                "the AbstractVector overload for scalar results",
            ),
        )
    size(results, N) == length(xs) ||
        throw(
            DimensionMismatch(
                "the last dimension of `results` has length $(size(results, N)), but " *
                "`xs` has length $(length(xs))",
            ),
        )
    size(results)[SOneTo(N - 1)] == size(values)[SOneTo(N - 1)] ||
        throw(
            DimensionMismatch(
                "the leading shape of `results` $(size(results)[SOneTo(N - 1)]) does " *
                "not match the leading shape of `values` " *
                "$(size(values)[SOneTo(N - 1)])",
            ),
        )
    ip.nonempty || throw(ArgumentError("Cannot interpolate on an empty tessellation"))
    size(values, N) >= ip.id_bound ||
        throw(
            DimensionMismatch(
                "the last dimension of `values` has length $(size(values, N)), but the " *
                "tessellation has $(ip.id_bound) particles",
            ),
        )
    for xq in xs
        __parallel_query(ip.tess, xq, rq)
    end
    isempty(xs) && return results

    for i in 1:length(xs)
        selectdim(results, N, i) .= selectdim(values, N, 1) .* 0.0
    end
    box_scale = __parallel_box_scale(ip.tess)
    foreach(ip.tess.subdomains) do sub
        state = ip.domains[sub.domain_index]
        local_ip = state.ip
        value_ids = state.sub.user_ids
        for (i, xq) in enumerate(xs)
            q = __parallel_query(ip.tess, xq, rq)
            if __parallel_contains(sub, ip.tess, q)
                __interpolate_into_prepared!(
                    selectdim(results, N, i),
                    local_ip,
                    values,
                    q,
                    0.0,
                    normalize,
                    value_ids,
                    box_scale,
                )
            end
        end
    end
    return results
end
