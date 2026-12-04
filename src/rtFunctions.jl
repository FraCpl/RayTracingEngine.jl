# Qdyn = 1/2ρV^2
function rayTracingDrag(model::M, dirVel::Vector{Float64}, Qdyn=1.0, Cx=1.0; Nrays::Int=DEFAULT_NRAYS) where {M<:GeometryBasics.Mesh}
    S, posCoP = rayTracingSrp(model, dirVel; Nrays=Nrays, Nrec=1, mode=:drag)
    forceDrag = -Qdyn*Cx*S*normalize(dirVel)
    torqueDrag = posCoP × forceDrag
    return forceDrag, torqueDrag
end

# Newton theory for hypersonic flow
# dirVel is the direction of the velocity of the body (and not the direction of the flow as`
# seen from the body).
#
# The output torque is computed with respect to the origin of the 3D model provided as input,
# or with respect to the point specified by the optional argument 'posRef'.
#
# To compute drag, lift, and torque coefficients instead of drag, lift and torque, just set
# the dynamic pressure to 1.0, and divide the outputs by the reference surface of the body
# (to be chosen by the user).
#
# References:
# [1] Anderson, Fundamentals of Aerodynamics (Chapter 14)
# [2] Heybey, Newtonian Aerodynamics for General Body Shapes with Several Applications,
#     https://ntrs.nasa.gov/api/citations/19660012440/downloads/19660012440.pdf
function rayTracingHypersonicAero(
    model::M, dirVel::Vector{T}, Qdyn=1.0, CpMax=1.84; Nrays::Int=DEFAULT_NRAYS, posRef=zeros(T, 3)
) where {T,M<:GeometryBasics.Mesh}
    dvel = normalize(dirVel)
    force, torque = rayTracingSrp(model, dvel; Nrays=Nrays, Nrec=1, mode=:hyper)
    force .*= CpMax*Qdyn
    torque .*= CpMax*Qdyn
    torque .-= posRef × force
    drag = Quats.dot3(force, dvel) .* dvel
    lift = force - drag
    return drag, lift, torque
end

# [1] Anderson, Fundamentals of Aerodynamics
# [2] Maughmer, Long, Prediction of Forces and Moments for Hypersonic Flight Vehicle Control
#     Effectors, https://ntrs.nasa.gov/api/citations/19920001852/downloads/19920001852.pdf
function computeCpMax(
    M::Float64,             # Mach number
    γ::Float64=1.4,         # Heat capacity ratio, https://en.wikipedia.org/wiki/Heat_capacity_ratio
)
    A = (γ + 1)^2 * M^2 / (4 * γ * M^2 - 2 * (γ - 1))
    B = (1 - γ + 2 * γ * M^2) / (γ + 1)
    p02_p1 = A^(γ / (γ - 1)) * B            # Eq. (8.80)
    CpMax = 2 / (γ * M^2) * (p02_p1 - 1)    # Eq (11.22)
    return CpMax
end

function rayTracingSurface(model::M, dirObs::Vector{T}; Nrays::Int=DEFAULT_NRAYS) where {T,M<:GeometryBasics.Mesh}
    return first(rayTracingSrp(model, dirObs; Nrays=Nrays, Nrec=1, mode=:surf))
end

function rayTracingAltimeter(model::M, ray::Ray, bbox::BBox=BBox(model)) where {M<:GeometryBasics.Mesh}
    resetRay!(ray)                          # Initialize ray
    invdirRay!(ray)
    if intersect(ray, bbox)                # Check if the ray intersects the object's bounding box
        Nf = length(model)
        @inbounds for k in 1:Nf
            intersect!(ray, model[k], k)    # Intersect ray with model and identify closest hit
        end
    end
    return nothing                                  # ray.t is the distance to model
end

function rayTracingAltimeter(model::BVHModel{T}, ray::Ray{T}, anyHit::Bool=false) where {T}
    intersect!(ray, model, anyHit)
    return nothing
end

@views function rayTracingSrp(
    model::M, dirSun::Vector{T}, Psrp::T=T(1.0); Nrays::Int=DEFAULT_NRAYS, Nrec::Int=3, mode::Symbol=:srp
) where {T,M<:GeometryBasics.Mesh}
    anyHit = !(mode == :srp || mode == :hyper)
    α = 0.7;
    rd = 0.1;
    rs = 0.2

    # Model box
    bbox = BBox(model.position)
    X0 = [(bbox.minx + bbox.maxx)/2; (bbox.miny + bbox.maxy)/2; (bbox.minz + bbox.maxz)/2]
    R = maximum([bbox.maxx; bbox.maxy; bbox.maxz] - X0)
    Nf = length(model)

    # Creates rays matrix
    coords = T.(1.1*R*range(-1, 1, round(Int, √Nrays)))
    dirRay = -normalize(dirSun)
    R_IS = T.(genOrthogonalAxes(dirSun))
    Ap = (coords[2] - coords[1])^2

    # Intersect model
    surf = 0.0;
    posCoP = zeros(T, 3)
    forceSrp = zeros(T, 3);
    torqueSrp = zeros(T, 3)
    ray = Ray(zeros(T, 3), T.(dirRay))
    tmp1 = ray.tmp1;
    tmp2 = ray.tmp2;
    tmp3 = ray.tmp3;
    tmp4 = ray.tmp4
    for x in coords, y in coords
        # Update ray origin
        resetRay!(ray)
        invdirRay!(ray)
        tmp1[1] = x;
        tmp1[2] = y;
        tmp1[3] = 3R
        mul!(tmp2, R_IS, tmp1)
        @inbounds for k in 1:3
            ray.origin[k] = tmp2[k] + X0[k]
        end

        # Check if the ray intersects the object's bounding box
        if intersect(ray, bbox)
            psrp = Psrp
            # Initialize ray recursion
            @inbounds for n in 1:Nrec
                # Intersect ray with entire model (closest intersection)
                @inbounds for k in 1:Nf
                    intersect!(ray, model[k], k)
                    if anyHit && ray.t < Inf
                        break
                    end
                end

                # Check if any intersection has been found
                if ray.t == Inf
                    break
                elseif mode == :srp
                    # Compute SRP
                    N = tmp1;
                    newDir = tmp2
                    cosθ = rayReflection!(N, newDir, model[ray.idxFace], ray)
                    frc, trq, psrp, posHit = srpFormula(ray, psrp, Ap, N, α, rd, rs, cosθ)
                    forceSrp .+= frc
                    torqueSrp .+= trq

                    # Update ray for next reflection
                    if n < Nrec
                        ray.t = Inf
                        ray.dir .= newDir
                        ray.origin .= posHit .+ RAY_SHIFT .* newDir
                        invdirRay!(ray)
                    end
                elseif mode == :hyper
                    posHit = tmp1;
                    N = tmp2;
                    frc = tmp4
                    # Newton theory for hypersonic aerodynamics
                    cosθ = rayReflection!(N, tmp3, model[ray.idxFace], ray) # N is the outward normal
                    frc .= N .* (-cosθ*Ap)                                    # sinα = sin(π/2 - θ) = cosθ, Ap = dS*cosθ = dS*sinα,
                    rayHitPosition!(posHit, ray)
                    cross!(tmp3, posHit, frc)
                    torqueSrp .+= tmp3
                    forceSrp .+= frc
                else
                    # Compute surface and center of pressure
                    surf += Ap
                    posCoP .+= ray.origin
                end
            end
        end
    end

    # Output
    if mode == :srp
        return forceSrp, torqueSrp
    elseif mode == :hyper
        return forceSrp, torqueSrp
    else
        return surf, posCoP ./ surf*Ap
    end
end

function rayReflection(tri, ray)
    N = similar(ray.dir)
    newDir = similar(ray.dir)
    cosθ = rayReflection!(N, newDir, tri, ray)
    return N, cosθ, newDir
end

function rayReflection!(N, newDir, tri, ray)
    E1 = tri[2] - tri[1]
    E2 = tri[3] - tri[2]
    cross!(N, Vector(E1), Vector(E2))
    N ./= norm(N)
    cosθ = -dot3(N, ray.dir)

    # Fix normal direction of current face on the basis of ray
    # intersection result (the dot product between minus ray direction
    # and face normal must be positive)
    if cosθ < 0.0
        N .*= -1.0
        cosθ = -cosθ
    end
    newDir .= ray.dir .+ 2cosθ .* N
    return cosθ
end

function srpFormula(ray, Psrp, Ap, N, α, rd, rs, cosθ)

    # Compute forces generated by each single ray intersecting the object
    c1 = Psrp*Ap*(α + rd)
    c2 = -2*Psrp*Ap*(rs*cosθ + rd/3)
    forceSrp = c1 .* ray.dir .+ c2 .* N

    # Compute total torque wrt the origin of the model
    # (i.e., origin of the coordinates of the vertex of the model)
    posHit = ray.origin + ray.t*ray.dir
    torqueSrp = posHit × forceSrp

    # Update SRP flux for next batch of reflected rays
    return forceSrp, torqueSrp, Psrp*rs, posHit
end

function genOrthogonalAxes(zB_A)
    nu = norm(zB_A)
    if nu > 0.0
        zB_A = zB_A ./ nu
        VB_A = [zB_A × [i==1; i==2; i==3] for i in 1:3]
        vNorm = norm.(VB_A)
        iMax = findfirst(vNorm .≥ 0.2)
        vB_A = VB_A[iMax] ./ vNorm[iMax]
        return [(vB_A × zB_A) vB_A zB_A]
    end
    return Matrix(1.0I, 3, 3)
end
