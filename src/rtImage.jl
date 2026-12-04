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

function rayTracingImage(
    cam::RayTracingCamera{T},       # Ray tracing camera model
    bvh::BVHModel{T},               # BVH of the scene
    pos_W::Vector{T},               # Position of the sensor in World frame
    q_WS::Vector{T},                # Attitude of the sensor in World frame (zS: boresight)
    dirSun_W::Vector{T},            # Direction of the Sun in World frame (must be unit vector)
    flipNormal::Bool=false,
) where {T}

    # Initialize outputs and rays
    ray = cam.ray
    rayShadow = cam.rayShadow
    ray.origin .= pos_W
    rayShadow.dir .= dirSun_W

    SHDW_SHIFT = T(1.0 + 1e-6)
    Tone = T(1.0)
    Tzero = T(0.0)

    @inbounds for i in 1:cam.width, j in 1:cam.height
        # initialize pixel value and depth
        cam.img[j, i] = Tzero
        cam.depth[j, i] = Tzero

        # Compute pixel line of sight direction in Sensor frame
        dir_S = normalize((cam.fxinv*T(i) + cam.u0inv, cam.fyinv*T(j) + cam.v0inv, Tone))

        # Compute pixel line of sight direction in World frame
        ray.dir .= q_transformVector(q_WS, dir_S)

        # Intersect with the scene
        if RayTracingEngine.intersect!(ray, bvh)

            # Update depth map
            cam.depth[j, i] = ray.t

            # Compute normal and check for preliminary illumination condition
            v1, v2, v3 = bvh.model[ray.idxFace]
            N = Quats.cross3(v2 - v1, v3 - v2)          # Caution, non-unitary norm here!

            flipNormal && (N = -N)
            Quats.dot3(N, dirSun_W) < 0 && continue     # Check: surface normal and light direction shall lie in the same hemisphere
            Quats.dot3(N, cam.ray.dir) > 0 && continue  # Check: surface normal and observer direction shall lie in the same hemisphere

            # Update shadow ray origin
            RayTracingEngine.rayHitPosition!(rayShadow.origin, ray)
            rayShadow.origin .*= SHDW_SHIFT         # Shift to avoid self-intersection
            rayShadow.idxSkip = ray.idxFace         # Avoid self-intersection

            # Intersect with light
            if !RayTracingEngine.intersect!(rayShadow, bvh, true)
                # Normalize surface normal
                N = normalize(N)

                # Compute pixel value (Lambert BRDF)
                cam.img[j, i] = Quats.dot3(N, dirSun_W)

                # cosi = Quats.dot3(dirSun_W, N)
                # cosr = -Quats.dot3(cam.ray.dir, N)
                # α = acos(clamp(-Quats.dot3(cam.ray.dir, dirSun_W), -t1, t1))
                # β = exp(-α/1.0473)
                # cam.img[j, i] = T((1.0 - β + β/(cosi + cosr))*cosi)
            end
        end
    end
    return cam.img
end
