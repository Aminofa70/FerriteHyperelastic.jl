# Figure 2d: deformed state of a twisted beam with an Ogden material (Ferrite solver).
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# - Geometry: 10 x 40 x 10 mm beam, 5 x 20 x 5 hex8 elements (Comodo hexbox, converted to a Ferrite grid).
# - Material: uncoupled two-term Ogden (as FEBio "Ogden") with c1 = c2 = 1e-3, m1 = 12, m2 = -12 and
#   bulk modulus K = 100 c1, solved with a three-field u-p-Θ mixed formulation.
# - Boundary conditions: back face fully fixed; front face rotated rigidly about the y axis through its
#   centre, up to a total twist of 2π (360°) in 50 load steps.
# - Solver: full Newton-Raphson with a direct sparse solve on the free dofs; the torque My about the
#   rotation axis is computed from the front-face reactions at each step.
# - Output: final deformed mesh coloured by displacement magnitude, with the undeformed mesh edges,
#   saved as SVG, PDF and PNG in assets/paper_figures/.

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.FEBio
using FerriteHyperelastic.FEBio.XML
using FerriteHyperelastic.Printf
using FerriteHyperelastic.BlockArrays
using FerriteHyperelastic.LinearAlgebra
CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Control parameters ---
# Total twist of the front face (2π = 360°) and the number of load steps.
# pointSpacing is not used below.
pointSpacing = 3.0
alphaRotTotal = 2.0 * pi
numTimeSteps = 50

# Ogden parameter sets with c2 = c1 and m2 = -m1; the bulk modulus is K = k_factor * c1.
# Only cases[1] (m1 = 12) is solved in this script.
cases = [(c1 = 1e-3, m1 = 12.0),
         (c1 = 1e-3, m1 = 8.0)]
k_factor = 1e2

# --- Geometry and mesh ---
# Hex8 beam; boxEl is set by hand (ceil.(Int64, boxDim ./ pointSpacing) is an alternative).
boxDim = [10.0, 40.0, 10.0]
boxEl = [5,20,5]
E, V, F, Fb, Cb = hexbox(boxDim, boxEl)
elementType = "hex8"
faceType = "quad4"

# Back face (Cb = 4) is fixed; front face (Cb = 3) is rotated. The rotation axis passes through
# the centre of the front face.
indNodesBack = elements2indices(Fb[Cb .== 4])
F2 = Fb[Cb .== 3]
indNodesFront = elements2indices(F2)
V2_centre = mean(V[indNodesFront])

# --- Ferrite grid ---
# Convert the Comodo mesh to a Ferrite grid and name the back and front faces.
grid = ComodoToFerrite(E, V)
addface!(grid, "back", Fb[Cb .== 4])
addface!(grid, "front", Fb[Cb .== 3])

# --- Boundary conditions ---
# Displacement of a front-face point X for a rigid rotation θ = αtot * t about the y axis through
# (cx, cz); t is the load factor in [0, 1]. Returns u = (x_new - x, 0, z_new - z).
function rotation_front(X, t, cx, cz, αtot)
    θ = αtot * t
    x, y, z = X
    x_new = cx + (x - cx) * cos(θ) + (z - cz) * sin(θ)
    z_new = cz - (x - cx) * sin(θ) + (z - cz) * cos(θ)
    return Ferrite.Vec{3}((x_new - x, 0.0, z_new - z))
end

# Constraint handler: back face fixed in all directions, front face follows rotation_front.
function create_bc(dh, cx, cz, αtot)
    ch = Ferrite.ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "back"), (x, t) -> [0.0, 0.0, 0.0], [1, 2, 3]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> rotation_front(x, t, cx, cz, αtot), [1, 2, 3]))
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end

# --- Material model ---
# Uncoupled two-term Ogden material: coefficients c1, c2, exponents m1, m2 and bulk modulus K.
struct Ogden
    c1::Float64
    c2::Float64
    m1::Float64
    m2::Float64
    K::Float64
end

# Helpers: convert a 3x3 matrix to a Tensors.jl 2nd-order tensor and a 3x3x3x3 array to a 4th-order tensor.
function tensor2_from_matrix(A::AbstractMatrix{<:Real})
    return Tensor{2,3}(Float64[
        A[1, 1] A[1, 2] A[1, 3]
        A[2, 1] A[2, 2] A[2, 3]
        A[3, 1] A[3, 2] A[3, 3]
    ])
end

function tensor4_from_array(A::Array{Float64,4})
    return Tensor{4,3}(A)
end

# Unit tensor e_a ⊗ e_b, used as a perturbation direction for finite differences.
function basis_tensor_2(a::Int, b::Int)
    A = zeros(3, 3)
    A[a, b] = 1.0
    return tensor2_from_matrix(A)
end

# True if every component of x is finite.
function finite_tensor(x)
    return all(isfinite, collect(x))
end

# True if two eigenvalues of C = F^T F (nearly) coincide or any is non-positive/non-finite.
# Eigenvalue-based AD derivatives are unreliable there, so finite differences are used instead.
function has_repeated_eigs(F; tol=1.0e-8)
    C = tdot(F)
    eigC = eigvals(Symmetric(Matrix(C)))
    if any(x -> x <= 0.0 || !isfinite(x), eigC)
        return true
    end
    gap12 = abs(eigC[1] - eigC[2])
    gap23 = abs(eigC[2] - eigC[3])
    gap13 = abs(eigC[1] - eigC[3])
    scale = max(maximum(abs.(eigC)), 1.0)
    return min(gap12, gap23, gap13) < tol * scale
end

# Three-field strain energy as a function of F, the dilatation Θ and the pressure p_field:
# Psi = sum_i c_i/m_i^2 (λ̃1^m_i + λ̃2^m_i + λ̃3^m_i - 3) + K/2 (ln Θ)^2 + p (J - Θ),
# with deviatoric stretches λ̃a = J^(-1/3) λa. Returns 1e30 for inadmissible states.
function Ψ(F_arg, Θ, p_field, mp::Ogden)
    c1, c2, m1, m2, K = mp.c1, mp.c2, mp.m1, mp.m2, mp.K

    if Θ <= 0.0 || !isfinite(Θ) || !isfinite(p_field)
        return 1.0e30
    end

    C = tdot(F_arg)
    # Tensors.jl eigvals also works with automatic differentiation.
    eigC = eigvals(C)

    if any(x -> x <= 0.0 || !isfinite(x), eigC)
        return 1.0e30
    end

    λ1 = sqrt(eigC[1])
    λ2 = sqrt(eigC[2])
    λ3 = sqrt(eigC[3])
    J = λ1 * λ2 * λ3
    if J <= 0.0 || !isfinite(J)
        return 1.0e30
    end

    Jm13 = J^(-1.0 / 3.0)
    λ̃1 = Jm13 * λ1
    λ̃2 = Jm13 * λ2
    λ̃3 = Jm13 * λ3

    Ψiso =
        c1 / m1^2 * (λ̃1^m1 + λ̃2^m1 + λ̃3^m1 - 3.0) +
        c2 / m2^2 * (λ̃1^m2 + λ̃2^m2 + λ̃3^m2 - 3.0)
    Ψvol = 0.5 * K * (log(Θ))^2
    Ψcoup = p_field * (J - Θ)
    Ψtotal = Ψiso + Ψvol + Ψcoup

    if !isfinite(Ψtotal)
        return 1.0e30
    end
    return Ψtotal
end

# First Piola-Kirchhoff stress P = dPsi/dF by central finite differences with step εP.
function numerical_P(F, Θ, p_field, mp::Ogden; εP=1.0e-6)
    Pmat = zeros(3, 3)
    for a in 1:3, b in 1:3
        Eab = basis_tensor_2(a, b)
        Ψplus = Ψ(F + εP * Eab, Θ, p_field, mp)
        Ψminus = Ψ(F - εP * Eab, Θ, p_field, mp)
        Pmat[a, b] = (Ψplus - Ψminus) / (2.0 * εP)
    end
    return tensor2_from_matrix(Pmat)
end

# Tangent dP/dF (4th-order) by central finite differences of numerical_P with step εA.
function numerical_tangent_F(F, Θ, p_field, mp::Ogden; εA=1.0e-5, εP=1.0e-6)
    A = zeros(Float64, 3, 3, 3, 3)
    for a in 1:3, b in 1:3
        Eab = basis_tensor_2(a, b)
        Pplus = numerical_P(F + εA * Eab, Θ, p_field, mp; εP=εP)
        Pminus = numerical_P(F - εA * Eab, Θ, p_field, mp; εP=εP)
        dP = (Pplus - Pminus) / (2.0 * εA)
        for i in 1:3, j in 1:3
            A[i, j, a, b] = dP[i, j]
        end
    end
    return tensor4_from_array(A)
end

# Derivatives of Ψ needed by the element: dPsi/dF, d2Psi/dF2, dPsi/dΘ and d2Psi/dΘ2.
# dPsi/dF and d2Psi/dF2 come from AD (Tensors.hessian), with a finite-difference fallback for
# repeated eigenvalues or non-finite AD results. The Θ derivatives are analytical:
# dPsi/dΘ = K ln(Θ)/Θ - p,  d2Psi/dΘ2 = K (1 - ln Θ)/Θ^2.
function constitutive_driver(F_arg, Θ, p_field, mp::Ogden)
    use_numeric = has_repeated_eigs(F_arg)

    if !use_numeric
        try
            ∂²Ψ∂F²_ad, ∂Ψ∂F_ad = Tensors.hessian(y -> Ψ(y, Θ, p_field, mp), F_arg, :all)
            if finite_tensor(∂Ψ∂F_ad) && finite_tensor(∂²Ψ∂F²_ad)
                ∂Ψ∂F = ∂Ψ∂F_ad
                ∂²Ψ∂F² = ∂²Ψ∂F²_ad
            else
                use_numeric = true
            end
        catch
            use_numeric = true
        end
    end

    if use_numeric
        ∂Ψ∂F = numerical_P(F_arg, Θ, p_field, mp)
        ∂²Ψ∂F² = numerical_tangent_F(F_arg, Θ, p_field, mp)
    end

    K = mp.K
    if Θ <= 0.0 || !isfinite(Θ)
        ∂Ψ∂Θ = 1.0e30
        ∂²Ψ∂Θ² = 1.0e30
    else
        lnΘ = log(Θ)
        ∂Ψ∂Θ = K * lnΘ / Θ - p_field
        ∂²Ψ∂Θ² = K * (1.0 - lnΘ) / Θ^2
    end

    return ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂Θ, ∂²Ψ∂Θ²
end

# --- Assembly ---
# Element residual fe and tangent Ke for the mixed u-p-Θ formulation (no body force).
# Blocks: 1 = displacement u, 2 = pressure p, 3 = dilatation Θ.
function assemble_element!(Ke, fe, cell, cvu, cvp, cvΘ, mp, ue, pe, Θe)
    reinit!(cvu, cell)
    reinit!(cvp, cell)
    reinit!(cvΘ, cell)
    fill!(Ke, 0.0)
    fill!(fe, 0.0)

    nu = getnbasefunctions(cvu)
    np = getnbasefunctions(cvp)
    nΘ = getnbasefunctions(cvΘ)

    for qp in 1:getnquadpoints(cvu)
        dΩ = getdetJdV(cvu, qp)
        ∇u = function_gradient(cvu, qp, ue)
        F_qp = one(∇u) + ∇u
        p̂ = function_value(cvp, qp, pe)
        Θ̂ = function_value(cvΘ, qp, Θe)

        ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂Θ, ∂²Ψ∂Θ² = constitutive_driver(F_qp, Θ̂, p̂, mp)

        if !finite_tensor(∂Ψ∂F) || !finite_tensor(∂²Ψ∂F²) || !isfinite(∂Ψ∂Θ) || !isfinite(∂²Ψ∂Θ²)
            error("Stopping: bad constitutive output in cell $(cellid(cell)), qp $qp")
        end

        Finv = inv(F_qp)
        J = det(F_qp)

        # Block 1: equilibrium, r_u = ∫ grad(N) : P dΩ. The u-p coupling is
        # d(r_u)/dp = ∫ J tr(F^-1 grad(N)) N^p dΩ, added symmetrically to blocks (1,2) and (2,1).
        for i in 1:nu
            ∇Nᵢ = shape_gradient(cvu, qp, i)
            fe[BlockIndex((1,), (i,))] += (∇Nᵢ ⊡ ∂Ψ∂F) * dΩ
            for j in 1:nu
                ∇Nⱼ = shape_gradient(cvu, qp, j)
                Ke[BlockIndex((1, 1), (i, j))] += (∇Nᵢ ⊡ ∂²Ψ∂F² ⊡ ∇Nⱼ) * dΩ
            end
            δJ_i = J * tr(Finv ⋅ ∇Nᵢ)
            for j in 1:np
                Nⱼᵖ = shape_value(cvp, qp, j)
                Ke[BlockIndex((1, 2), (i, j))] += δJ_i * Nⱼᵖ * dΩ
                Ke[BlockIndex((2, 1), (j, i))] += δJ_i * Nⱼᵖ * dΩ
            end
        end

        # Block 2: kinematic constraint, r_p = ∫ N^p (J - Θ) dΩ.
        for i in 1:np
            Nᵢᵖ = shape_value(cvp, qp, i)
            fe[BlockIndex((2,), (i,))] += Nᵢᵖ * (J - Θ̂) * dΩ
            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)
                Ke[BlockIndex((2, 3), (i, j))] -= Nᵢᵖ * NⱼΘ * dΩ
            end
        end

        # Block 3: Θ equation, r_Θ = ∫ N^Θ dPsi/dΘ dΩ.
        for i in 1:nΘ
            NᵢΘ = shape_value(cvΘ, qp, i)
            fe[BlockIndex((3,), (i,))] += NᵢΘ * ∂Ψ∂Θ * dΩ
            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)
                Ke[BlockIndex((3, 3), (i, j))] += NᵢΘ * ∂²Ψ∂Θ² * NⱼΘ * dΩ
            end
            for j in 1:np
                Nⱼᵖ = shape_value(cvp, qp, j)
                Ke[BlockIndex((3, 2), (i, j))] -= NᵢΘ * Nⱼᵖ * dΩ
            end
        end
    end
    return
end

# Assemble the global tangent K and residual f for the full solution vector w = [u; p; Θ] dofs.
# Each cell's dofs are split into u, p and Θ parts in the order the fields were added.
function assemble_global!(K, f, cvu, cvp, cvΘ, dh, mp, w)
    nu = getnbasefunctions(cvu)
    np = getnbasefunctions(cvp)
    nΘ = getnbasefunctions(cvΘ)
    ntot = nu + np + nΘ

    fe = BlockedArray(zeros(ntot), [nu, np, nΘ])
    ke = BlockedArray(zeros(ntot, ntot), [nu, np, nΘ], [nu, np, nΘ])

    assembler = start_assemble(K, f)
    for cell in CellIterator(dh)
        global_dofs = celldofs(cell)
        @assert length(global_dofs) == ntot
        ue = w[global_dofs[1:nu]]
        pe = w[global_dofs[(nu + 1):(nu + np)]]
        Θe = w[global_dofs[(nu + np + 1):end]]
        assemble_element!(ke, fe, cell, cvu, cvp, cvΘ, mp, ue, pe, Θe)
        assemble!(assembler, global_dofs, ke, fe)
    end
    return
end

# --- FE setup ---
# Cell values for u, p and Θ with 2 x 2 x 2 Gauss quadrature.
function create_values(ipu, ipp, ipΘ)
    qr = QuadratureRule{RefHexahedron}(2)
    return CellValues(qr, ipu), CellValues(qr, ipp), CellValues(qr, ipΘ)
end

# DofHandler with fields :u (vector), :p and :Θ.
function create_dofhandler(grid, ipu, ipp, ipΘ)
    dh = DofHandler(grid)
    add!(dh, :u, ipu)
    add!(dh, :p, ipp)
    add!(dh, :Θ, ipΘ)
    close!(dh)
    return dh
end

# --- Torque about the rotation axis ---
# Set of node ids on the front face.
function front_node_set(grid)
    nodes = Set{Int}()
    for (cid, fid) in getfacetset(grid, "front")
        union!(nodes, Ferrite.facets(getcells(grid, cid))[fid])
    end
    return nodes
end

# Torque My about the y axis through (cx, cz) from the nodal reaction forces g on the front face:
# My = sum over front nodes of (z - cz) f_x - (x - cx) f_z, using current (deformed) positions.
function torque_y(dh, u, g, fnodes, cx, cz)
    My = 0.0
    seen = Set{Int}()
    for cell in CellIterator(dh)
        nodes = getnodes(cell)
        X = getcoordinates(cell)
        dofs = celldofs(cell)
        for (a, n) in enumerate(nodes)
            (n in fnodes && !(n in seen)) || continue
            push!(seen, n)
            # u dofs of local node a (first field, node-wise interleaved x, y, z).
            d = dofs[(3a - 2):(3a)]
            x = X[a][1] + u[d[1]]  # current position
            z = X[a][3] + u[d[3]]
            My += (z - cz) * g[d[1]] - (x - cx) * g[d[3]]  # (r × f)_y
        end
    end
    return My
end

# --- Solver ---
# Incremental Newton-Raphson solve of the mixed problem for one Ogden parameter set.
# Uses trilinear u and element-wise constant p and Θ.
# Returns the load factors, the torque My per step and the nodal displacements UT per step.
function solve(c1, c2, m1, m2, bulk, grid, numSteps, cx, cz, αtot;
               NEWTON_TOL = 1.0e-8, NEWTON_MAXITER = 100)

    mp = Ogden(c1, c2, m1, m2, bulk)

    ipu = Lagrange{RefHexahedron, 1}()^3
    ipp = DiscontinuousLagrange{RefHexahedron, 0}()
    ipΘ = DiscontinuousLagrange{RefHexahedron, 0}()

    dh = create_dofhandler(grid, ipu, ipp, ipΘ)
    dbcs = create_bc(dh, cx, cz, αtot)
    cvu, cvp, cvΘ = create_values(ipu, ipp, ipΘ)
    fnodes = front_node_set(grid)

    nd = ndofs(dh)
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)
    Ksys = allocate_matrix(dh)
    g = zeros(nd)

    My_curve = zeros(numSteps + 1)
    time_curve = zeros(numSteps + 1)

    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT[1] = [Point{3, Float64}(0.0, 0.0, 0.0) for _ in 1:getnnodes(grid)]

    # Θ = 1 in the reference state (p and u start at zero).
    Θ_dof_range = dof_range(dh, :Θ)
    for cell in CellIterator(dh)
        for d in celldofs(cell)[Θ_dof_range]
            un[d] = 1.0
        end
    end
    apply!(un, dbcs)
    u .= un

    # Load stepping: the load factor is the BC time argument, so θ = αtot * load_factor.
    for step in 1:numSteps
        load_factor = step / numSteps
        println("\n=== Load step $step / $numSteps, load factor = $load_factor ===")
        Ferrite.update!(dbcs, load_factor)

        Δu .= 0.0
        newton_itr = 0
        # Newton iterations: solve the tangent system on the free dofs only.
        while true
            u .= un .+ Δu
            apply!(u, dbcs)
            assemble_global!(Ksys, g, cvu, cvp, cvΘ, dh, mp, u)

            free = Ferrite.free_dofs(dbcs)
            normg = norm(g[free])
            println("  Newton iteration $newton_itr: residual = $normg")
            if normg < NEWTON_TOL
                break
            elseif newton_itr ≥ NEWTON_MAXITER
                error("Newton failed to converge at load factor = $load_factor")
            end

            ΔΔu .= 0.0
            ΔΔu[free] .= Ksys[free, free] \ g[free]
            Δu .-= ΔΔu
            newton_itr += 1
        end
        un .= u

        # g was last assembled at the converged state, so on the front face it holds the reactions.
        My_curve[step + 1] = torque_y(dh, u, g, fnodes, cx, cz)
        time_curve[step + 1] = load_factor
        println("  My = $(My_curve[step + 1])")

        # Nodal displacement vectors for plotting.
        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))
        UT[step + 1] = [Point{3, Float64}(v[1], v[2], v[3]) for v in u_nodes]
    end

    return time_curve, My_curve, UT
end

# --- Run: m1 = 12 ---
cx, cz = V2_centre[1], V2_centre[3]
c = cases[1]
t_fer, My_fer, UT = solve(c.c1, c.c1, c.m1, -c.m1, c.c1 * k_factor, grid, numTimeSteps, cx, cz, alphaRotTotal)

# --- Post-processing ---
# Deformed coordinates at the final step and axis limits containing both configurations.
step_plot = numTimeSteps + 1

V0 = [Point{3, Float64}(v[1], v[2], v[3]) for v in V]
V_def = V0 .+ UT[step_plot]
u_mag = norm.(UT[step_plot])

allp = vcat(V0, V_def)
min_p = minp(allp)
max_p = maxp(allp)

# --- Figure ---
fig = Figure(size=(1000, 1000), fontsize=24, backgroundcolor = :transparent)
ax = AxisGeom(fig[1, 1], width=700, height=700,
              viewmode=:fitzoom, protrusions=(70, 30, 25, 0),
              xlabel=L"x\ [\mathrm{mm}]", ylabel=L"y\ [\mathrm{mm}]", zlabel=L"z\ [\mathrm{mm}]",
              xlabelsize=24, ylabelsize=24, zlabelsize=24,
              xticklabelsize=20, yticklabelsize=20, zticklabelsize=20)

# Deformed boundary surface coloured by displacement magnitude (rasterised).
hp = meshplot!(ax, Fb, V_def;
               color = u_mag, colormap = :balance,
               colorrange = (0, maximum(u_mag)),
               strokecolor = :black, strokewidth = 0.0,
               transparency = false, rasterize = 4)

# Undeformed mesh edges: one line segment per edge of each quad face (mod1 closes the loop).
edge_pts = Point3f[]
for f in Fb
    for i in 1:4
        push!(edge_pts, Point3f(V0[f[i]]), Point3f(V0[f[mod1(i + 1, 4)]]))
    end
end
linesegments!(ax, edge_pts, color=:black, linewidth=0.8)

limits!(ax, min_p[1], max_p[1], min_p[2], max_p[2], min_p[3], max_p[3])

Colorbar(fig[1, 2], hp.plots[1], label=L"\Vert \mathbf{u} \Vert\ [\mathrm{mm}]",
         labelsize=24, ticklabelsize=20, height=Relative(0.75),
         width=30, ticksize=8, tickwidth=1.5, spinewidth=1.5)
colgap!(fig.layout, 1, 10)

# A caption label "(d) Deformed state" below the plot can be added here if needed.
resize_to_layout!(fig)

# --- Save ---
# Write the figure as SVG, PDF and high-resolution PNG, creating the folders if needed.
Fig_case = "Figure_2d"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig; pt_per_unit = 1)
save(dir_png, fig, px_per_unit=4)

fig
