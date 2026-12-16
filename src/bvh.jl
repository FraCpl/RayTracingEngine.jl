struct BVHNode{T}
    bbox::BBox{T}
    left::Int       # index of left child, -1 if leaf
    right::Int      # index of right child, -1 if leaf
    start::Int      # start index into triangle list
    count::Int      # number of triangles (only valid if leaf)
end

struct BVHModel{T,M<:GeometryBasics.Mesh}
    model::M
    modelAux::Vector{Triangle{3, T}}
    nodes::Vector{BVHNode{T}}
    tri_indices::Vector{Int}
    stack::Vector{Int}
end

function buildTriAux(tri, flipNormal)
    v1, v2, v3 = tri
    e12 = v2 - v1
    e13 = v3 - v1
    N = flipNormal ? normalize(cross(e13, e12)) : normalize(cross(e12, e13))
    return Triangle(N, e12, e13)
end

function buildBvh(model::M; maxLeafSize::Int=4, flipNormal::Bool=false) where {M<:GeometryBasics.Mesh}
    n = length(model)

    # Init
    tri_indices = collect(1:n)
    bmin = Vector(model[1][1])      # Just to reduce allocations
    bmax = similar(bmin)            # Just to reduce allocations

    # Compute auxiliary data
    # This precomputes faces normal and edges to speed up ray tracing at the cost of a higher
    # memory need to load BVH model.
    modelAux = [buildTriAux(tri, flipNormal) for tri in model]

    # Compute centroids
    # This is use for sorting, so 1/3 coefficient does not matter
    centroids = [v1 + v2 + v3 for (v1, v2, v3) in model]

    # Build BVH
    nodes = BVHNode{eltype(model[1][1])}[]
    _build!(nodes, model, tri_indices, 1, n, maxLeafSize, bmin, bmax, centroids)
    return BVHModel(model, modelAux, nodes, tri_indices, Int[])
end

function _build!(nodes, model, tri_indices, start, stop, maxLeafSize, bmin, bmax, centroids)
    count = stop - start + 1

    # compute bbox for [start:stop]
    @inbounds for i in 1:3
        bmin[i] = model[tri_indices[start]][1][i]
        bmax[i] = bmin[i]
    end
    for i in start:stop
        v1, v2, v3 = model[tri_indices[i]]
        for j in 1:3
            bmin[j] = min(bmin[j], v1[j], v2[j], v3[j])
            bmax[j] = max(bmax[j], v1[j], v2[j], v3[j])
        end
    end
    node_bbox = BBox(bmin, bmax)
    node_idx = length(nodes) + 1

    if count <= maxLeafSize
        push!(nodes, BVHNode(node_bbox, -1, -1, start, count))
        return node_idx
    end

    # choose split axis (longest axis)
    diagx = node_bbox.maxx - node_bbox.minx
    diagy = node_bbox.maxy - node_bbox.miny
    diagz = node_bbox.maxz - node_bbox.minz
    axis = findmax((diagx, diagy, diagz))[2]

    # partition tri_indices[start:stop] by centroid along axis
    mid = (start + stop) >>> 1
    v = view(tri_indices, start:stop)
    sort!(v; by=i -> centroids[i][axis])#begin

    # push placeholder parent (pre-order)
    push!(nodes, BVHNode(node_bbox, -1, -1, -1, 0))

    # build children
    left = _build!(nodes, model, tri_indices, start, mid, maxLeafSize, bmin, bmax, centroids)
    right = _build!(nodes, model, tri_indices, mid+1, stop, maxLeafSize, bmin, bmax, centroids)

    # overwrite parent with correct child indices
    nodes[node_idx] = BVHNode(node_bbox, left, right, -1, 0)
    return node_idx
end

function intersect!(ray::Ray{T}, bvh::BVHModel{T,M}, anyHit=false, stack::Vector{Int}=bvh.stack) where {T,M<:GeometryBasics.Mesh}
    resetRay!(ray)
    invdirRay!(ray)
    empty!(stack)
    push!(stack, 1)     # start at root
    tInf = T(Inf)
    while !isempty(stack)
        node_idx = pop!(stack)
        node = bvh.nodes[node_idx]

        if intersect(ray, node.bbox)
            if node.left < 0   # leaf
                @inbounds for i in node.start:(node.start + node.count - 1)
                    idx = bvh.tri_indices[i]
                    if idx != ray.idxSkip
                        tri = bvh.model[idx]
                        triAux = bvh.modelAux[idx]
                        intersect!(ray, tri, triAux, idx)
                        anyHit && ray.t < tInf && break
                    end
                end
            else               # internal
                push!(stack, node.left)
                push!(stack, node.right)
            end
        end
    end
    return ray.t < tInf
end
