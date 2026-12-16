struct RayTracingCamera{T}
    width::Int
    height::Int
    img::Matrix{T}
    depth::Matrix{T}
    fxinv::T
    fyinv::T
    u0inv::T
    v0inv::T

    # Allocations
    ray::Ray{T}
    rayShadow::Ray{T}
end

function RayTracingCamera(width, height, Kcam::Matrix{T}) where {T}
    img = zeros(T, height, width)
    depth = zeros(T, height, width)
    ray = Ray(zeros(T, 3), T.([0, 0, 1]))
    rayShadow = Ray(zeros(T, 3), T.([0, 0, 1]))
    fx = Kcam[1, 1]
    fy = Kcam[2, 2]
    u0 = Kcam[1, 3]
    v0 = Kcam[2, 3]
    return RayTracingCamera(width, height, img, depth, T(1/fx), T(1/fy), -u0/fx, -v0/fy, ray, rayShadow)
end

function rayTracingImage_singleThread(
    cam::RayTracingCamera{T},       # Ray tracing camera model
    bvh::BVHModel{T},               # BVH of the scene
    pos_W::Vector{T},               # Position of the sensor in World frame
    q_WS::Vector{T},                # Attitude of the sensor in World frame (zS: boresight)
    dirSun_W::Vector{T},            # Direction of the Sun in World frame (must be unit vector)
) where {T}

    # Initialize outputs and rays
    ray = cam.ray
    rayShadow = cam.rayShadow
    ray.origin .= pos_W
    rayShadow.dir .= dirSun_W

    SHDW_SHIFT = T(1.0 + 1e-6)
    Tzero = T(0.0)
    R_WS = Quats.q_toDcmCore(q_WS)
    xS_W = mcol3(R_WS, 1)
    yS_W = mcol3(R_WS, 2)
    zS_W = mcol3(R_WS, 3)

    @inbounds for i in 1:cam.width, j in 1:cam.height
        # initialize pixel value and depth
        cam.img[j, i] = Tzero
        cam.depth[j, i] = Tzero

        # Compute pixel line of sight direction in Sensor frame
        u = cam.fxinv * i + cam.u0inv
        v = cam.fyinv * j + cam.v0inv

        # Compute pixel line of sight direction in World frame
        ray.dir .= Quats.normalize(u * xS_W + v * yS_W + zS_W)

        # Intersect with the scene
        if RayTracingEngine.intersect!(ray, bvh)

            # Update depth map
            cam.depth[j, i] = ray.t

            # Compute normal and check for preliminary illumination condition
            N, _, _ = bvh.modelAux[ray.idxFace]
            Quats.dot3(N, dirSun_W) < 0 && continue     # Check: surface normal and light direction shall lie in the same hemisphere
            Quats.dot3(N, ray.dir) > 0 && continue      # Check: surface normal and observer direction shall lie in the same hemisphere

            # Update shadow ray origin
            RayTracingEngine.rayHitPosition!(rayShadow.origin, ray)
            rayShadow.origin .*= SHDW_SHIFT         # Shift to avoid self-intersection
            rayShadow.idxSkip = ray.idxFace         # Avoid self-intersection

            # Intersect with light
            if !RayTracingEngine.intersect!(rayShadow, bvh, true)
                # Compute pixel value (Lambert BRDF)
                cam.img[j, i] = Quats.dot3(N, dirSun_W)
            end
        end
    end
    return cam.img
end


# Not working properly yet
function rayTracingImage(
    cam::RayTracingCamera{T},       # Ray tracing camera model
    bvh::BVHModel{T},               # BVH of the scene
    pos_W::Vector{T},               # Position of the sensor in World frame
    q_WS::Vector{T},                # Attitude of the sensor in World frame (zS: boresight)
    dirSun_W::Vector{T},            # Direction of the Sun in World frame (must be unit vector)
) where {T}

    # Initialize outputs and rays
    ray0 = cam.ray
    rayShadow0 = cam.rayShadow
    ray0.origin .= pos_W
    rayShadow0.dir .= dirSun_W

    SHDW_SHIFT = T(1.0 + 1e-6)
    Tzero = T(0.0)
    R_WS = Quats.q_toDcmCore(q_WS)
    xS_W = mcol3(R_WS, 1)
    yS_W = mcol3(R_WS, 2)
    zS_W = mcol3(R_WS, 3)

    # One independent ray pair per thread
    rays = [copy(ray0) for _ in 1:Threads.maxthreadid()]
    shadowRays = [copy(rayShadow0) for _ in 1:Threads.maxthreadid()]
    stacks = [Int[] for _ in 1:Threads.maxthreadid()]

    @threads for i in 1:cam.width
        tid = threadid()
        ray = rays[tid]
        rayShadow = shadowRays[tid]
        stack = stacks[tid]

        @inbounds for j in 1:cam.height
            # initialize pixel value and depth
            cam.img[j, i] = Tzero
            cam.depth[j, i] = Tzero

            # Compute pixel line of sight direction in Sensor frame
            u = cam.fxinv * i + cam.u0inv
            v = cam.fyinv * j + cam.v0inv

            # Compute pixel line of sight direction in World frame
            ray.dir .= Quats.normalize(u * xS_W + v * yS_W + zS_W)

            # Intersect with the scene
            if RayTracingEngine.intersect!(ray, bvh, false, stack)

                # Update depth map
                cam.depth[j, i] = ray.t

                # Compute normal and check for preliminary illumination condition
                N, _, _ = bvh.modelAux[ray.idxFace]
                Quats.dot3(N, dirSun_W) < 0 && continue     # Check: surface normal and light direction shall lie in the same hemisphere
                Quats.dot3(N, ray.dir) > 0 && continue      # Check: surface normal and observer direction shall lie in the same hemisphere

                # Update shadow ray origin
                RayTracingEngine.rayHitPosition!(rayShadow.origin, ray)
                rayShadow.origin .*= SHDW_SHIFT         # Shift to avoid self-intersection
                rayShadow.idxSkip = ray.idxFace         # Avoid self-intersection

                # Intersect with light
                if !RayTracingEngine.intersect!(rayShadow, bvh, true, stack)
                    # Compute pixel value (Lambert BRDF)
                    cam.img[j, i] = Quats.dot3(N, dirSun_W)
                end
            end
        end
    end
    return cam.img
end
