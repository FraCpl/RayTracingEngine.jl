mutable struct Ray{T}
    origin::Vector{T}   # Ray origin position
    dir::Vector{T}      # Ray direction
    invdir::Vector{T}   # 1/direction
    t::T                # Distance to hit
    idxFace::Int64      # ID face hit
    idxSkip::Int64      # ID face to skip when checking for intersections
end

Ray(origin::Vector{T}, dir::Vector{T}) where {T} = Ray(origin, normalize(dir), similar(dir), T(Inf), 0, -1)
Ray() = Ray(zeros(Float32, 3), zeros(Float32, 3))
Base.copy(r::Ray{T}) where {T} = Ray(copy(r.origin), copy(r.dir), copy(r.invdir), r.t, r.idxFace, r.idxSkip)

@inline function resetRay!(ray::Ray{T}) where {T}
    ray.t = T(Inf)
    ray.idxFace = 0
    ray.idxSkip = -1
    return nothing
end

@inline function invdirRay!(ray::Ray{T}) where {T}
    ray.invdir[1] = 1/ray.dir[1]
    ray.invdir[2] = 1/ray.dir[2]
    ray.invdir[3] = 1/ray.dir[3]
    return nothing
end

@inline function rayHitPosition!(posHit::Vector{T}, ray::Ray{T}) where {T}
    posHit[1] = ray.origin[1] + ray.t*ray.dir[1]
    posHit[2] = ray.origin[2] + ray.t*ray.dir[2]
    posHit[3] = ray.origin[3] + ray.t*ray.dir[3]
    return nothing
end

@inline function intersect!(ray::Ray{X}, tri::GeometryBasics.Triangle{3, X}, triAux::GeometryBasics.Triangle{3, X}, idx::Int64) where {X}
    v1, _, _ = tri
    _, E12, E13 = triAux
    P = Quats.cross3(ray.dir, E13)
    detM = Quats.dot3(P, E12)
    abs(detM) ≤ X(EPS_PARALLEL) && return nothing
    invDet = inv(detM)

    T = ray.origin - v1
    u = Quats.dot3(P, T) * invDet
    (u < X(ZERO_WITH_TOL) || u > X(ONE_WITH_TOL)) && return nothing

    P = Quats.cross3(T, E12)
    v = Quats.dot3(P, ray.dir) * invDet
    (v < X(ZERO_WITH_TOL) || u + v > X(ONE_WITH_TOL)) && return nothing

    t = Quats.dot3(E13, P) * invDet
    if t > X(EPS_MIN_DIST) && t < ray.t
        ray.t = t
        ray.idxFace = idx
    end
end

struct BBox{T}
    # We use scalars instead of vectors to allow for a fast BVH computation
    minx::T
    miny::T
    minz::T
    maxx::T
    maxy::T
    maxz::T
end

@inline BBox(bmin::Vector{T}, bmax::Vector{T}) where {T} = BBox(bmin[1], bmin[2], bmin[3], bmax[1], bmax[2], bmax[3])
@inline BBox(model::M) where {M<:GeometryBasics.Mesh} = BBox(model.position)

function BBox(vertices)
    bmin = Vector(vertices[1])
    bmax = Vector(vertices[1])
    for v in vertices
        @inbounds for i in 1:3
            bmin[i] = min(bmin[i], v[i])
            bmax[i] = max(bmax[i], v[i])
        end
    end
    return BBox(bmin, bmax)
end

@inline fastmin(a, b) = ifelse(a ≤ b, a, b)
@inline fastmax(a, b) = ifelse(a ≥ b, a, b)

@inline function intersect(ray::Ray{T}, bbox::BBox{T}) where {T}

    # X-axis
    t1 = (bbox.minx - ray.origin[1]) * ray.invdir[1]
    t2 = (bbox.maxx - ray.origin[1]) * ray.invdir[1]
    tmin = fastmin(t1, t2)
    tmax = fastmax(t1, t2)

    # Y-axis
    t1 = (bbox.miny - ray.origin[2]) * ray.invdir[2]
    t2 = (bbox.maxy - ray.origin[2]) * ray.invdir[2]
    tmin = fastmax(tmin, fastmin(t1, t2))
    tmax = fastmin(tmax, fastmax(t1, t2))

    # Z-axis
    t1 = (bbox.minz - ray.origin[3]) * ray.invdir[3]
    t2 = (bbox.maxz - ray.origin[3]) * ray.invdir[3]
    tmin = fastmax(tmin, fastmin(t1, t2))
    tmax = fastmin(tmax, fastmax(t1, t2))

    return tmax ≥ fastmax(tmin, zero(T))
end

struct SphereModel{T}
    origin::Vector{T}
    R::T
end

@inline function intersect!(ray::Ray{T}, sphere::SphereModel{T}) where {T}
    c = zero(T)
    d = zero(T)
    @inbounds for i in 1:3
        # position of ray origin wrt sphere origin
        x = ray.origin[i] - sphere.origin[i]
        c += ray.dir[i]*x
        d += x*x
    end
    δ = c*c - d + sphere.R*sphere.R
    δ ≤ 0 && return nothing
    ρ = - c - √δ
    if 0 < ρ < ray.t
        ray.t = ρ
    end
    return nothing
end
