"""
    delete_holes!(tri::Triangulation)

Deletes all the exterior faces to the boundary nodes specified in the triangulation `tri`.

# Extended help
This function works in two stages:

1. First, [`find_all_triangles_to_delete`](@ref) is used to identify all triangles in the exterior faces.
2. Once all the triangles to delete have been found, they are deleted using [`delete_all_exterior_triangles!`](@ref).
"""
function delete_holes!(tri::Triangulation)
    triangles_to_delete = find_all_triangles_to_delete(tri)
    delete_all_exterior_triangles!(tri, triangles_to_delete)
    return tri
end

"""
    delete_all_exterior_triangles!(tri::Triangulation, triangles)

Deletes all the triangles in the set `triangles` from the triangulation `tri`.
"""
function delete_all_exterior_triangles!(tri::Triangulation, triangles)
    for T in each_triangle(triangles)
        delete_triangle!(tri, T; protect_boundary = true, update_ghost_edges = false)
    end
    return tri
end

"""
    find_all_triangles_to_delete(tri::Triangulation) -> Set{Triangle}

Returns a set of all the triangles that are in the exterior faces of the triangulation `tri`.

# Extended help
The interior of the domain is to the left of each boundary edge. Starting from the triangles to the left of the boundary edges,
this function spreads to neighbouring triangles without ever crossing a boundary edge. The triangles reached this way are
the triangles inside the domain. All other triangles, including the ghost triangles, are returned.
"""
function find_all_triangles_to_delete(tri::Triangulation)
    I = integer_type(tri)
    interior_edges = Set{NTuple{2, I}}()
    edges_to_process = NTuple{2, I}[]
    for e in keys(get_boundary_edge_map(tri))
        push!(edges_to_process, edge_vertices(e))
    end
    while !isempty(edges_to_process)
        u, v = pop!(edges_to_process)
        (u, v) ∈ interior_edges && continue
        w = get_adjacent(tri, u, v)
        (!edge_exists(w) || is_ghost_vertex(w)) && continue
        for (i, j) in ((u, v), (v, w), (w, u))
            push!(interior_edges, (i, j))
            if !contains_boundary_edge(tri, i, j) && !contains_boundary_edge(tri, j, i)
                push!(edges_to_process, (j, i))
            end
        end
    end
    T = triangle_type(tri)
    triangles_to_delete = Set{T}()
    for V in each_triangle(tri)
        i, j, _ = triangle_vertices(V)
        (i, j) ∉ interior_edges && add_triangle!(triangles_to_delete, V)
    end
    return triangles_to_delete
end
