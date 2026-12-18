function comodo_to_matrix(F, V)
    nv = length(V)
    nf = length(F)
    vertices = zeros(Float64, nv, 3)
    faces    = zeros(Int,     nf, 3)
    for (i, v) in enumerate(V)
        vertices[i, 1] = Float64(v[1])
        vertices[i, 2] = Float64(v[2])
        vertices[i, 3] = Float64(v[3])
    end
    for (i, f) in enumerate(F)
        faces[i, 1] = Int(f[1])
        faces[i, 2] = Int(f[2])
        faces[i, 3] = Int(f[3])
    end
    return vertices, faces
end

#######################################################


function add_boundary(Fb, V_tet, threshold)

    C_prostate = Comodo.meshconnectivity(Fb, V_tet)
    con_F2F = C_prostate.face_face

    N_f = Comodo.facenormal(Fb, V_tet)
    Fb_centers = Comodo.simplexcenter(Fb, V_tet)

    center = mean(V_tet)
    dir_out = [normalize(c - center) for c in Fb_centers]

    dots = [dot(N_f[i], dir_out[i]) for i in eachindex(Fb)]

    is_urethra = dots .<= 0

    changed = true
    while changed
        changed = false
        for i in eachindex(Fb)
            if is_urethra[i]
                for neighbor in con_F2F[i]
                    if neighbor <= length(Fb) && !is_urethra[neighbor] && dots[neighbor] < threshold
                        is_urethra[neighbor] = true
                        changed = true
                    end
                end
            end
        end
    end

    Fb_urethra = Fb[is_urethra]
    Fb_exterior = Fb[.!is_urethra]

    return Fb_urethra, Fb_exterior
end



function flag_interior_qpoints(grid, ip_scalar, qr_scalar, F_cg, V_cg)

    cv_scalar = CellValues(qr_scalar, ip_scalar)
    n_cells = getncells(grid)
    n_qp = getnquadpoints(qr_scalar)

    all_qp_tuples = NTuple{3,Float64}[]

    for cell_id in 1:n_cells
        coords = getcoordinates(grid, cell_id)
        Ferrite.reinit!(cv_scalar, coords)
        for qp in 1:n_qp
            x = spatial_coordinate(cv_scalar, qp, coords)
            push!(all_qp_tuples, (Float64(x[1]), Float64(x[2]), Float64(x[3])))
        end
    end
    vertices_cg, faces_cg = comodo_to_matrix(F_cg, V_cg)

    testp = zeros(Float64, length(all_qp_tuples), 3)
    for (i, p) in enumerate(all_qp_tuples)
        testp[i, :] = [p[1], p[2], p[3]]
    end

    in_cg = intriangulation(vertices_cg, faces_cg, testp, 1)
    println("Inside:      $(sum(in_cg .== 1))")
    println("Outside:     $(sum(in_cg .== 0))")
    println("Undecided:   $(sum(in_cg .== -1))")
    is_cg = Vector{Vector{Bool}}(undef, n_cells)
    idx = 1
    for cell_id in 1:n_cells
        is_cg[cell_id] = (in_cg[idx:idx+n_qp-1] .== 1)
        idx += n_qp
    end
    return is_cg
end 