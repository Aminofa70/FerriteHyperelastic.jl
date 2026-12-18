# Figure 7b: breast model deformed by gravity, solved with FerriteHyperelastic/Ferrite.
#
# Figure 7 of the paper "FerriteHyperelastic: A Julia Package for Finite Element Analysis
# of Hyperelastic Materials".
#
# - Geometry/mesh: idealized breast from Mammo.breast_surface, meshed with linear tetrahedra
#   (TetGen). The chest-wall surface is fixed (u = 0).
# - Material: nearly incompressible two-term Ogden model, c1 = c2 = 2e-3/3 MPa, m1 = 12,
#   m2 = -12, bulk modulus K = 100 c1.
# - Loading: gravity body force (density 1e-9 tonne/mm^3, g = 9810 mm/s^2), ramped linearly
#   over 25 load steps.
# - Solver: three-field (u, p, Θ) mixed formulation (P1/P0/P0), Newton-Raphson in each step.
# - Output: deformed surface colored by displacement magnitude, saved as SVG, PDF and PNG
#   in assets/paper_figures.

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Mammo
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.Geogram
using FerriteHyperelastic.Geogram.FileIO
using FerriteHyperelastic.Printf
using FerriteHyperelastic.Statistics
using FerriteHyperelastic.BlockArrays
using FerriteHyperelastic.LinearAlgebra
# CairoMakie backend with LaTeX fonts for publication figures.
CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Geometry parameters ---
# Shape parameters for Mammo.breast_surface (lengths in mm).
n = 3
r = 40.0
r1 = r / 2.5
r2 = r / 7.0
w = (r1 - r2) / 20.0
h = r2 / 1.5
sy = 1.0
gravityShiftPercentage = 0.5

# --- Load parameters ---
# Units: mm, s, tonne, so stresses are in MPa.
time_steps = 25
step_size = 1.0 / time_steps
numSteps = time_steps
load_time = 1.0
tissueDensity = 1.0e-9  # 1e-9 tonne/mm^3 = 1000 kg/m^3
gravityConstant = 9.81 * 1e3  # g in mm/s^2
gravityVector = Tensors.Vec{3, Float64}((0.0, 0.0, gravityConstant))

# --- Ogden parameters ---
# c2 = c1 and m2 = -m1; bulk modulus K = 100 c1 (nearly incompressible).
bulkModulusFactor = 100.0
c1 = 2.0e-3 / 3.0
m1 = 12.0
c2 = c1
m2 = -m1
Kbulk = bulkModulusFactor * c1

# --- Mesh ---
# Breast surface (faces F1, vertices V1, face markers C1), meshed with linear tetrahedra by
# TetGen. Maximum element volume = 20 x the volume of a regular tetrahedron whose edge is the
# mean surface edge length.
F1, V1, C1, C_skin = breast_surface( n, r, r1, r2, w, h,sy,gravityShiftPercentage)
pointSpacing = mean(edgelengths(F1, V1))
v_region = mean(V1)
vol1 = 20.0 * pointSpacing^3 / (6.0 * sqrt(2.0))
stringOpt = "paAqY"
E, V, CE, Fb, Cb = tetgenmesh(F1,V1;facetmarkerlist = C1, V_regions = [v_region], region_vol = vol1, stringOpt = stringOpt)
# Convert to a Ferrite grid; boundary faces with marker 2 form the fixed chest-wall facet set.
grid = ComodoToFerrite(E, V)
indices_chest_nodes = unique(reduce(vcat, Fb[Cb .== 2]))
addfacetset!(grid, "chest", boundary_facets(grid, indices_chest_nodes))
F = element2faces(E)
println("Number of elements = ", length(E))

# --- Boundary conditions ---
# Constraint handler that fixes all displacement components (u = 0) on the
# chest-wall facet set. Returns the closed ConstraintHandler.
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    add!(   ch,  Dirichlet(     :u,   getfacetset(dh.grid, "chest"),  (x, t) -> Tensors.Vec{3, Float64}((0.0, 0.0, 0.0)), [1, 2, 3]))
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end

# --- Material model ---
# Two-term Ogden parameters: c1, c2 [MPa], exponents m1, m2, bulk modulus K [MPa].
struct Ogden
    c1::Float64
    c2::Float64
    m1::Float64
    m2::Float64
    K::Float64
end
# Convert a 3x3 matrix to a second-order Tensor.
function tensor2_from_matrix(A::AbstractMatrix{<:Real})
    return Tensor{2, 3}(Float64[
        A[1, 1] A[1, 2] A[1, 3]
        A[2, 1] A[2, 2] A[2, 3]
        A[3, 1] A[3, 2] A[3, 3]
    ])
end

# Convert a 3x3x3x3 array to a fourth-order Tensor.
function tensor4_from_array(A::Array{Float64, 4})
    return Tensor{4, 3}(A)
end

# Unit basis tensor e_a x e_b, used as a finite-difference perturbation direction.
function basis_tensor_2(a::Int, b::Int)
    A = zeros(3, 3)
    A[a, b] = 1.0
    return tensor2_from_matrix(A)
end

# True if every component of x is finite.
function finite_tensor(x)
    return all(isfinite, collect(x))
end

# True if C = F^T F has nearly repeated or non-positive eigenvalues. The principal-stretch
# form of Psi is not smoothly differentiable there, so the caller falls back to finite differences.
function has_repeated_eigs(F; tol = 1.0e-8)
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

# Mixed (u, p, Θ) strain energy of the Ogden model:
#   Psi = sum_{i=1,2} c_i/m_i^2 (λ̃1^m_i + λ̃2^m_i + λ̃3^m_i - 3) + K/2 (ln Θ)^2 + p (J - Θ)
# with λ_a = sqrt(eig(C)), J = λ1 λ2 λ3 and isochoric stretches λ̃_a = J^(-1/3) λ_a.
# Returns a large penalty value (1e30) for invalid states.
function Ψ(F_arg, Θ, p_field, mp::Ogden)

    c1, c2, m1, m2, K = mp.c1, mp.c2, mp.m1, mp.m2, mp.K

    if Θ <= 0.0 || !isfinite(Θ) || !isfinite(p_field)
        return 1.0e30
    end

    C = tdot(F_arg)
    Cmat = Matrix(C)

    eigC = eigvals(Symmetric(Cmat))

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

    if λ̃1 <= 0.0 || λ̃2 <= 0.0 || λ̃3 <= 0.0 ||
       !isfinite(λ̃1) || !isfinite(λ̃2) || !isfinite(λ̃3)

        return 1.0e30
    end

    # Isochoric Ogden part
    Ψiso =
        c1 / m1^2 * (λ̃1^m1 + λ̃2^m1 + λ̃3^m1 - 3.0) +
        c2 / m2^2 * (λ̃1^m2 + λ̃2^m2 + λ̃3^m2 - 3.0)

    # Volumetric part, written in terms of the dilatation field Θ
    Ψvol = 0.5 * K * (log(Θ))^2

    # Pressure p acts as a Lagrange multiplier enforcing J = Θ
    Ψcoup = p_field * (J - Θ)

    Ψtotal = Ψiso + Ψvol + Ψcoup

    if !isfinite(Ψtotal)
        return 1.0e30
    end

    return Ψtotal
end

# First Piola-Kirchhoff stress P = dPsi/dF by central finite differences with step εP.
function numerical_P(F, Θ, p_field, mp::Ogden; εP = 1.0e-6)

    Pmat = zeros(3, 3)

    for a in 1:3
        for b in 1:3
            Eab = basis_tensor_2(a, b)

            Ψplus = Ψ(F + εP * Eab, Θ, p_field, mp)
            Ψminus = Ψ(F - εP * Eab, Θ, p_field, mp)

            Pmat[a, b] = (Ψplus - Ψminus) / (2.0 * εP)
        end
    end
    return tensor2_from_matrix(Pmat)
end
# Fourth-order tangent A = dP/dF by central differences of numerical_P with step εA.
function numerical_tangent_F(F, Θ, p_field, mp::Ogden; εA = 1.0e-5, εP = 1.0e-6)

    A = zeros(Float64, 3, 3, 3, 3)

    for a in 1:3
        for b in 1:3
            Eab = basis_tensor_2(a, b)

            Pplus = numerical_P(F + εA * Eab, Θ, p_field, mp; εP = εP)
            Pminus = numerical_P(F - εA * Eab, Θ, p_field, mp; εP = εP)

            dP = (Pplus - Pminus) / (2.0 * εA)
            for i in 1:3
                for j in 1:3
                    A[i, j, a, b] = dP[i, j]
                end
            end
        end
    end
    return tensor4_from_array(A)
end

# Material response at a quadrature point: returns dPsi/dF, d2Psi/dF2, dPsi/dΘ, d2Psi/dΘ2.
# F-derivatives use automatic differentiation, or finite differences when the eigenvalues of C
# are repeated or AD gives non-finite values. The Θ-derivatives are analytic.
function constitutive_driver(F_arg, Θ, p_field, mp::Ogden)
    use_numeric = has_repeated_eigs(F_arg)
    if !use_numeric
        try
            ∂²Ψ∂F²_ad, ∂Ψ∂F_ad =
                Tensors.hessian(y -> Ψ(y, Θ, p_field, mp), F_arg, :all)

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
        # dPsi/dΘ = K ln(Θ)/Θ - p,  d2Psi/dΘ2 = K (1 - ln Θ)/Θ^2
        lnΘ = log(Θ)
        ∂Ψ∂Θ = K * lnΘ / Θ - p_field
        ∂²Ψ∂Θ² = K * (1.0 - lnΘ) / Θ^2
    end
    return ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂Θ, ∂²Ψ∂Θ²
end

# --- Body force ---
# Gravity body force per unit volume, b = -load_factor * ρ * A, where A is the
# acceleration of the moving reference frame (the force acts opposite to A).
function static_moving_frame_gravity_body_force(ρ, A, load_factor)
    return -load_factor * ρ * A
end

# --- Element assembly ---
# Element tangent Ke and residual fe of the three-field (u, p, Θ) formulation.
# ue, pe, Θe are the element DOF values; the blocks are ordered (u, p, Θ).
function assemble_element!(Ke,fe,cell,cvu,cvp, cvΘ, mp, ue, pe, Θe, ρ, A, load_factor)

    reinit!(cvu, cell)
    reinit!(cvp, cell)
    reinit!(cvΘ, cell)

    fill!(Ke, 0.0)
    fill!(fe, 0.0)

    nu = getnbasefunctions(cvu)
    np = getnbasefunctions(cvp)
    nΘ = getnbasefunctions(cvΘ)

    b = static_moving_frame_gravity_body_force(ρ, A, load_factor)

    for qp in 1:getnquadpoints(cvu)

        dΩ = getdetJdV(cvu, qp)

        ∇u = function_gradient(cvu, qp, ue)
        F_qp = one(∇u) + ∇u

        p̂ = function_value(cvp, qp, pe)
        Θ̂ = function_value(cvΘ, qp, Θe)

        ∂Ψ∂F, ∂²Ψ∂F², ∂Ψ∂Θ, ∂²Ψ∂Θ² =
            constitutive_driver(F_qp, Θ̂, p̂, mp)

        # Stop with diagnostics if the material response is not finite.
        if !finite_tensor(∂Ψ∂F) ||
           !finite_tensor(∂²Ψ∂F²) ||
           !isfinite(∂Ψ∂Θ) ||
           !isfinite(∂²Ψ∂Θ²)

            println("\nNaN/Inf from constitutive_driver")
            println("cell = ", cellid(cell))
            println("qp = ", qp)
            println("detF = ", det(F_qp))
            println("Θ = ", Θ̂)
            println("p = ", p̂)
            println("eigC = ", eigvals(Symmetric(Matrix(tdot(F_qp)))))
            error("Stopping: bad constitutive output")
        end

        Finv = inv(F_qp)
        J = det(F_qp)

        if !isfinite(J) || !finite_tensor(Finv)
            println("\nNaN/Inf from det(F) or inv(F)")
            println("cell = ", cellid(cell))
            println("qp = ", qp)
            println("F = ", F_qp)
            error("Stopping: bad F")
        end

        # Displacement equations: R_u = ∫ ∇N : P dΩ - ∫ N . b dΩ, with tangent block K_uu.
        for i in 1:nu

            ∇Nᵢ = shape_gradient(cvu, qp, i)
            Nᵢ = shape_value(cvu, qp, i)

            fe[BlockIndex((1,), (i,))] += (∇Nᵢ ⊡ ∂Ψ∂F) * dΩ

            fe[BlockIndex((1,), (i,))] -= (Nᵢ ⋅ b) * dΩ

            for j in 1:nu
                ∇Nⱼ = shape_gradient(cvu, qp, j)

                Ke[BlockIndex((1, 1), (i, j))] +=
                    (∇Nᵢ ⊡ ∂²Ψ∂F² ⊡ ∇Nⱼ) * dΩ
            end

            # Linearized volume change δJ = J tr(F^-1 ∇N); gives the K_up and K_pu blocks.
            δJ_i = J * tr(Finv ⋅ ∇Nᵢ)

            for j in 1:np
                Nⱼᵖ = shape_value(cvp, qp, j)

                Ke[BlockIndex((1, 2), (i, j))] += δJ_i * Nⱼᵖ * dΩ
                Ke[BlockIndex((2, 1), (j, i))] += δJ_i * Nⱼᵖ * dΩ
            end
        end

        # Pressure equations: R_p = ∫ N^p (J - Θ) dΩ.
        for i in 1:np

            Nᵢᵖ = shape_value(cvp, qp, i)

            fe[BlockIndex((2,), (i,))] += Nᵢᵖ * (J - Θ̂) * dΩ

            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)

                Ke[BlockIndex((2, 3), (i, j))] -= Nᵢᵖ * NⱼΘ * dΩ
            end
        end

        # Dilatation equations: R_Θ = ∫ N^Θ (K ln(Θ)/Θ - p) dΩ.
        for i in 1:nΘ

            NᵢΘ = shape_value(cvΘ, qp, i)

            fe[BlockIndex((3,), (i,))] += NᵢΘ * ∂Ψ∂Θ * dΩ

            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)

                Ke[BlockIndex((3, 3), (i, j))] +=
                    NᵢΘ * ∂²Ψ∂Θ² * NⱼΘ * dΩ
            end

            for j in 1:np
                Nⱼᵖ = shape_value(cvp, qp, j)

                Ke[BlockIndex((3, 2), (i, j))] -= NᵢΘ * Nⱼᵖ * dΩ
            end
        end
    end
    return
end

# --- Global assembly ---
# Assemble the global tangent K and residual f for the current solution vector w.
function assemble_global!(K, f,cvu,cvp,cvΘ,dh,mp, w, ρ, A, load_factor)
    nu = getnbasefunctions(cvu)
    np = getnbasefunctions(cvp)
    nΘ = getnbasefunctions(cvΘ)
    ntot = nu + np + nΘ

    fe = BlockedArray(zeros(ntot), [nu, np, nΘ])
    ke = BlockedArray(zeros(ntot, ntot), [nu, np, nΘ], [nu, np, nΘ])

    assembler = start_assemble(K, f)

    for cell in CellIterator(dh)

        global_dofs = celldofs(cell)

        # Cell DOFs are ordered by field: u, then p, then Θ.
        global_dofs_u = global_dofs[1:nu]
        global_dofs_p = global_dofs[(nu + 1):(nu + np)]
        global_dofs_Θ = global_dofs[(nu + np + 1):end]

        @assert length(global_dofs) == ntot

        ue = w[global_dofs_u]
        pe = w[global_dofs_p]
        Θe = w[global_dofs_Θ]
        assemble_element!(  ke,  fe, cell, cvu, cvp,cvΘ, mp, ue, pe, Θe, ρ, A, load_factor, )
        assemble!(assembler, global_dofs, ke, fe)
    end

    return
end

# --- FE setup ---
# Cell values for u, p and Θ with a degree-2 tetrahedral quadrature rule.
function create_values(ipu, ipp, ipΘ)
    qr = QuadratureRule{RefTetrahedron}(2)

    cvu = CellValues(qr, ipu)
    cvp = CellValues(qr, ipp)
    cvΘ = CellValues(qr, ipΘ)

    return cvu, cvp, cvΘ
end

# DofHandler with fields u (vector), p and Θ (scalars).
function create_dofhandler(grid, ipu, ipp, ipΘ)
    dh = DofHandler(grid)

    add!(dh, :u, ipu)
    add!(dh, :p, ipp)
    add!(dh, :Θ, ipΘ)

    close!(dh)

    return dh
end

# --- Solver ---
# Incremental Newton-Raphson solution under gravity; the load factor rises linearly from
# 0 to 1 over numSteps steps. Returns the nodal displacements per step (UT), their
# magnitudes (UT_mag) and the maximum magnitude per step (ut_mag_max).
function solve(c1,c2,m1,m2,bulk,grid,load_time,numSteps,tissueDensity,gravityVector;NEWTON_TOL = 1.0e-8,NEWTON_MAXITER = 100)

    mp = Ogden(c1, c2, m1, m2, bulk)

    # Linear displacement, element-wise constant pressure and dilatation (P1/P0/P0).
    ipu = Lagrange{RefTetrahedron, 1}()^3
    ipp = DiscontinuousLagrange{RefTetrahedron, 0}()
    ipΘ = DiscontinuousLagrange{RefTetrahedron, 0}()

    dh = create_dofhandler(grid, ipu, ipp, ipΘ)
    dbcs = create_bc(dh)
    cvu, cvp, cvΘ = create_values(ipu, ipp, ipΘ)

    nd = ndofs(dh)

    # Result storage; index 1 holds the undeformed state.
    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)

    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)

    Tf = load_time
    Δt = Tf / numSteps

    # Undeformed initial state: u = 0, p = 0, Θ = 1.
    Θ_dof_range = dof_range(dh, :Θ)

    for cell in CellIterator(dh)
        gdofs = celldofs(cell)

        for d in gdofs[Θ_dof_range]
            un[d] = 1.0
        end
    end

    apply!(un, dbcs)
    u .= un

    # Store the initial nodal displacements.
    u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))

    ux = getindex.(u_nodes, 1)
    uy = getindex.(u_nodes, 2)
    uz = getindex.(u_nodes, 3)

    disp_pts = [ Point{3, Float64}((ux[j], uy[j], uz[j])) for j in eachindex(ux)]

    UT[1] = disp_pts
    UT_mag[1] = norm.(disp_pts)
    ut_mag_max[1] = maximum(UT_mag[1])

    ρ = tissueDensity
    A = gravityVector

    # Load stepping.
    for step in 1:numSteps

        t = step * Δt
        load_factor = step / numSteps

        println("\n=== Load step $step / $numSteps, t = $t, load_factor = $load_factor ===")

        Ferrite.update!(dbcs, t)

        Δu .= 0.0
        newton_itr = 0

        # Newton iterations on the step increment Δu.
        while true

            u .= un .+ Δu
            apply!(u, dbcs)

            Ksys = allocate_matrix(dh)
            g = zeros(nd)

            assemble_global!(  Ksys,  g, cvu, cvp, cvΘ, dh, mp, u, ρ, A, load_factor)

            # Convergence check on the residual norm over the free DOFs.
            normg = norm(g[Ferrite.free_dofs(dbcs)])

            println("  Newton iteration $newton_itr: residual = $normg")

            if normg < NEWTON_TOL
                println("  Converged in $newton_itr iterations")
                break
            elseif newton_itr ≥ NEWTON_MAXITER
                error("Newton failed to converge at t = $t")
            end

            free = Ferrite.free_dofs(dbcs)

            if any(!isfinite, Ksys.nzval) || any(!isfinite, g)
                println("Ksys finite = ", all(isfinite, Ksys.nzval))
                println("g finite = ", all(isfinite, g))
                error("Stopping: Ksys or g contains NaN/Inf")
            end

            ΔΔu .= 0.0

            # Solve K ΔΔu = g on the free DOFs; constrained DOFs get no correction.
            ΔΔu[free] .= Ksys[free, free] \ g[free]

            α = 1.0
            Δu .-= α .* ΔΔu

            newton_itr += 1
        end

        # Accept the converged state and store the nodal displacements.
        un .= u

        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))

        ux = getindex.(u_nodes, 1)
        uy = getindex.(u_nodes, 2)
        uz = getindex.(u_nodes, 3)

        disp_pts = [Point{3, Float64}((ux[j], uy[j], uz[j]))  for j in eachindex(ux) ]

        UT[step + 1] = disp_pts
        UT_mag[step + 1] = norm.(disp_pts)
        ut_mag_max[step + 1] = maximum(UT_mag[step + 1])
    end

    return UT, UT_mag, ut_mag_max
end

# --- Run the simulation ---
UT, UT_mag, ut_mag_max = solve( c1, c2, m1,m2, Kbulk, grid, load_time, numSteps, tissueDensity, gravityVector)

# --- Post-processing ---
# Deformed node positions at the final load step (scale = 1: true scale).
numInc = length(UT)
scale = 1.0
V0 = [Point{3, Float64}(v[1], v[2], v[3]) for v in V]
V_def = V0 .+ scale .* UT[end]
u_mag = UT_mag[end]

# Bounding box of the undeformed and deformed shapes, for optional axis limits.
allp = vcat(V0, V_def)
min_p = minp(allp)
max_p = maxp(allp)

# --- Plotting ---
# Deformed surface colored by displacement magnitude ||u||; the color range covers all steps.
fig = Figure(size=(1000, 1000), fontsize=24, backgroundcolor = :transparent)
ax = AxisGeom(fig[1, 1], width=700, height=700,
              viewmode=:fitzoom, protrusions=(110, 10, 25, 0), zlabeloffset=70,
              azimuth=1.675π, elevation=π/8,
              xlabel=L"x\ [\mathrm{mm}]", ylabel=L"y\ [\mathrm{mm}]", zlabel=L"z\ [\mathrm{mm}]",
              xlabelsize=24, ylabelsize=24, zlabelsize=24,
              xticklabelsize=20, yticklabelsize=20, zticklabelsize=20)

hp = meshplot!(ax, Fb, V_def;
               color = u_mag, colormap = Reverse(:Spectral),
               colorrange = (0, maximum(ut_mag_max)),
               strokecolor = :black, strokewidth = 0.05,
               transparency = false, rasterize = 4)

# Optional extras: overlay the undeformed surface edges (linesegments!) and fix the axis
# limits with limits! using min_p and max_p.
Colorbar(fig[1, 2], hp.plots[1], label=L"\Vert \mathbf{u} \Vert\ [\mathrm{mm}]",
         labelsize=24, ticklabelsize=20, height=Relative(0.75),
         width=30, ticksize=8, tickwidth=1.5, spinewidth=1.5)
colgap!(fig.layout, 1, 0)

# A panel label such as "(b) Deformed state" can be added below the axis with Label.
resize_to_layout!(fig)

# --- Save ---
# Write the figure as SVG, PDF and PNG to assets/paper_figures.
Fig_case = "Figure_7b"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig; pt_per_unit = 1)
save(dir_png, fig, px_per_unit=4)

# Display the figure.
fig
