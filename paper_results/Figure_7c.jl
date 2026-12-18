# Figure 7c: maximum displacement of the gravity-loaded breast model, FerriteHyperelastic vs FEBio.
#
# Figure 7 of the paper "FerriteHyperelastic: A Julia Package for Finite Element Analysis
# of Hyperelastic Materials".
#
# - Geometry/mesh: idealized breast from Mammo.breast_surface, meshed with linear tetrahedra
#   (TetGen). The chest-wall surface is fixed (u = 0).
# - Material: two-term Ogden model with c2 = c1, m2 = -m1, bulk modulus K = 100 c1;
#   two parameter sets, c1 = 2e-3/3 MPa with m1 = 12 and m1 = 8.
# - Loading: gravity body force (density 1e-9 tonne/mm^3, g = 9810 mm/s^2), ramped linearly
#   over 25 load steps.
# - Solvers: FEBio (the febio4 executable must be available) and the Ferrite three-field
#   (u, p, Θ) mixed formulation with Newton-Raphson.
# - Output: maximum ||u|| vs load factor for both solvers, with the RMSE between them in the
#   legend, saved as SVG, PDF and PNG in assets/paper_figures.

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
using FerriteHyperelastic.FEBio
using FerriteHyperelastic.FEBio.XML
# CairoMakie backend with LaTeX fonts for publication figures.
CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Parameters ---
# FEBio executable name or full path.
const FEBIO_EXEC = "febio4"

# Ogden parameter sets to compare: c2 = c1, m2 = -m1, K = k_factor * c1.
cases = [(c1 =  2.0e-3 / 3.0, m1 = 12.0),
         (c1 = 2.0e-3 / 3.0, m1 = 8.0)]
k_factor = 1e2
material_type = "Ogden"  # FEBio material type used in run_febio_case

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

# --- FEBio reference solution ---
# Write a FEBio input file for one parameter set (same mesh, material, chest support and
# gravity load), run FEBio and read the nodal displacement log. Returns the output times
# and the maximum displacement magnitude at each time.
function run_febio_case(c1, m1)
    k = c1 * k_factor

    # FEBio input and output files go to assets/temp of Mammo.
    saveDir = joinpath(mammodir(), "assets", "temp")
    if !isdir(saveDir)
        mkdir(saveDir)
    end

    filename_FEB = joinpath(saveDir, "febioInputFile_01.feb")
    filename_xplt = joinpath(saveDir, "febioInputFile_01.xplt")
    filename_log = joinpath(saveDir, "febioInputFile_01_LOG.txt")
    # Log-file names are relative to the directory of the .feb file.
    filename_disp = "febioInputFile_01_DISP.txt"
    filename_stress = "febioInputFile_01_STRESS.txt"

    # Build the FEBio XML input. Control: static analysis, time stepping and solver settings.
    doc, febio_spec_node = feb_doc_initialize()

    aen(febio_spec_node, "Module"; type="solid")

    control_node = aen(febio_spec_node, "Control")
    aen(control_node, "analysis", "STATIC")
    aen(control_node, "time_steps", time_steps)
    aen(control_node, "step_size", step_size)
    aen(control_node, "plot_zero_state", 1)
    aen(control_node, "plot_range", @sprintf("%.2f, %.2f", 0, -1))
    aen(control_node, "plot_level", "PLOT_MAJOR_ITRS")
    aen(control_node, "plot_stride", 1)
    aen(control_node, "output_level", "OUTPUT_MAJOR_ITRS")
    aen(control_node, "adaptor_re_solve", 1)

    time_stepper_node = aen(control_node, "time_stepper"; type="default")
    aen(time_stepper_node, "max_retries", 5)
    aen(time_stepper_node, "opt_iter", 10)
    aen(time_stepper_node, "dtmin", step_size/100)
    aen(time_stepper_node, "dtmax", step_size)
    aen(time_stepper_node, "aggressiveness", 0)
    aen(time_stepper_node, "cutback", 5e-1)
    aen(time_stepper_node, "dtforce", 0)

    solver_node = aen(control_node, "solver"; type="solid")
    aen(solver_node, "symmetric_stiffness", 1)
    aen(solver_node, "equation_scheme", 1)
    aen(solver_node, "equation_order", "default")
    aen(solver_node, "optimize_bw", 0)
    aen(solver_node, "lstol", 9e-1)
    aen(solver_node, "lsmin", 1e-2)
    aen(solver_node, "lsiter", 5)
    aen(solver_node, "max_refs", 70)
    aen(solver_node, "check_zero_diagonal", 0)
    aen(solver_node, "zero_diagonal_tol", 0)
    aen(solver_node, "force_partition", 0)
    aen(solver_node, "reform_each_time_step", 1)
    aen(solver_node, "reform_augment", 0)
    aen(solver_node, "diverge_reform", 1)
    aen(solver_node, "min_residual", 1e-20)
    aen(solver_node, "max_residual", 0)
    aen(solver_node, "dtol", 1e-3)
    aen(solver_node, "etol", 1e-2)
    aen(solver_node, "rtol", 0)
    aen(solver_node, "rhoi", 0)
    aen(solver_node, "alpha", 1)
    aen(solver_node, "beta", 2.5e-01)
    aen(solver_node, "gamma", 5e-01)
    aen(solver_node, "logSolve", 0)
    aen(solver_node, "arc_length", 0)
    aen(solver_node, "arc_length_scale", 0)
    qn_method_node = aen(solver_node, "qn_method"; type="BFGS")
    aen(qn_method_node, "max_ups", 0)
    aen(qn_method_node, "max_buffer_size", 0)
    aen(qn_method_node, "cycle_buffer", 0)
    aen(qn_method_node, "cmax", 0)

    # Global constants.
    Globals_node = aen(febio_spec_node, "Globals")

    Constants_node = aen(Globals_node, "Constants")
    aen(Constants_node, "R", 8.3140000e-06)
    aen(Constants_node, "T", 298)
    aen(Constants_node, "F", 9.6485000e-05)

    # Material: Ogden with c2 = c1, m2 = -m1 and bulk modulus k. The other branches are only
    # used if material_type is changed.
    Material_node = aen(febio_spec_node, "Material")

    material_node = aen(Material_node, "material"; id="1", name="Material1", type=material_type)
    if material_type == "neo-Hookean"
        aen(material_node, "E", E_youngs)
        aen(material_node, "v", ν)
        aen(material_node, "density", tissueDensity)
    elseif material_type == "Ogden unconstrained"
        aen(material_node, "c1", c1)
        aen(material_node, "m1", m1)
        aen(material_node, "c2", c1)
        aen(material_node, "m2", -m1)
        aen(material_node, "cp", k)
        aen(material_node, "density", tissueDensity)
    elseif material_type == "Ogden"
        aen(material_node, "c1", c1)
        aen(material_node, "m1", m1)
        aen(material_node, "c2", c1)
        aen(material_node, "m2", -m1)
        aen(material_node, "k", k)
        aen(material_node, "density", tissueDensity)
    end

    # Mesh: nodes and linear tetrahedra (tet4) in one solid domain.
    Mesh_node = aen(febio_spec_node, "Mesh")

    Nodes_node = aen(Mesh_node, "Nodes"; name="nodeSet_all")
    for (i, v) in enumerate(V)
        aen(Nodes_node, "node", join([@sprintf("%.16e", x) for x ∈ v], ','); id=@sprintf("%i", i))
    end

    Elements_node_1 = aen(Mesh_node, "Elements"; name="Part1", type="tet4")
    for (i, e) in enumerate(E)
        aen(Elements_node_1, "elem", join([@sprintf("%i", j) for j ∈ e], ','); id=@sprintf("%i", i))
    end

    MeshDomains_node = aen(febio_spec_node, "MeshDomains")
    aen(MeshDomains_node, "SolidDomain"; mat="Material1", name="Part1")

    # Fix all displacement components of the chest-wall nodes.
    bcSupportList = "bcSupportList"
    aen(Mesh_node, "NodeSet", join([@sprintf("%i", x) for x ∈ indices_chest_nodes], ','); name=bcSupportList)

    Boundary_node = aen(febio_spec_node, "Boundary")
    bc_node = aen(Boundary_node, "bc"; name="zero_displacement", node_set=bcSupportList, type="zero displacement")
    aen(bc_node, "x_dof", 1)
    aen(bc_node, "y_dof", 1)
    aen(bc_node, "z_dof", 1)

    # Gravity as a "moving frame" body load with frame acceleration gravityVector, scaled by load curve 1.
    Loads_node = aen(febio_spec_node, "Loads")
    body_load_node = aen(Loads_node, "body_load"; type="moving frame")
    aen(body_load_node, "wx", 0.0; lc="1")
    aen(body_load_node, "wy", 0.0; lc="1")
    aen(body_load_node, "wz", 0.0; lc="1")
    aen(body_load_node, "ax", gravityVector[1]; lc="1")
    aen(body_load_node, "ay", gravityVector[2]; lc="1")
    aen(body_load_node, "az", gravityVector[3]; lc="1")

    # Load curve 1: linear ramp from 0 at t = 0 to 1 at t = 1.
    LoadData_node = aen(febio_spec_node, "LoadData")

    load_controller_node = aen(LoadData_node, "load_controller"; id="1", name="LC_1", type="loadcurve")
    aen(load_controller_node, "interpolate", "LINEAR")
    points_node = aen(load_controller_node, "points")
    aen(points_node, "pt", @sprintf("%.2f, %.2f", 0.0, 0.0))
    aen(points_node, "pt", @sprintf("%.2f, %.2f", 1.0, 1.0))

    # Output: plot-file variables, plus log files of nodal displacements and principal stresses.
    Output_node = aen(febio_spec_node, "Output")

    plotfile_node = aen(Output_node, "plotfile"; type="febio")
    aen(plotfile_node, "var"; type="displacement")
    aen(plotfile_node, "var"; type="stress")
    aen(plotfile_node, "var"; type="relative volume")
    aen(plotfile_node, "var"; type="reaction forces")
    aen(plotfile_node, "var"; type="contact pressure")
    aen(plotfile_node, "compression", @sprintf("%i", 0))

    logfile_node = aen(Output_node, "logfile"; file=filename_log)
    aen(logfile_node, "node_data"; data="ux;uy;uz", delim=",", file=filename_disp)
    aen(logfile_node, "element_data"; data="s1;s2;s3", delim=",", file=filename_stress)

    # Write the .feb file and run FEBio.
    XML.write(filename_FEB, doc)

    run_febio(filename_FEB, FEBIO_EXEC)

    # Read the displacement log; DD_disp is indexed from 0, one entry per output time.
    DD_disp = read_logfile(joinpath(saveDir, filename_disp))
    numInc = length(DD_disp)

    time_curve_febio = zeros(Float64, numInc)
    febio_ut_mag_max = zeros(Float64, numInc)

    for i in 0:(numInc-1)
        u_febio = [Point{3,Float64}(v) for v in DD_disp[i].data]
        febio_ut_mag_max[i+1] = maximum(norm.(u_febio))
        time_curve_febio[i+1] = DD_disp[i].time
    end

    return time_curve_febio, febio_ut_mag_max
end

# --- Ferrite solution ---
# The functions below solve the same problem with FerriteHyperelastic/Ferrite.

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

# --- Run both solvers and compare ---
# Piecewise-linear interpolation of y(x) at the points xq (x sorted ascending); points
# outside the range of x are extrapolated from the end segments.
function interp_linear(xq, x, y)
    return [begin
        k = clamp(searchsortedlast(x, xi), 1, length(x) - 1)
        y[k] + (y[k+1] - y[k]) * (xi - x[k]) / (x[k+1] - x[k])
    end for xi in xq]
end
# Root-mean-square difference of two equal-length vectors.
rmse(a, b) = sqrt(sum(abs2, a .- b) / length(a))

# For each parameter set: FEBio curve, Ferrite curve (load factor = step/numSteps) and the
# RMSE of the Ferrite curve interpolated to the FEBio output times.
results = []
for c in cases
    t_feb, umax_feb = run_febio_case(c.c1, c.m1)
    _, _, umax_fer = solve(c.c1, c.c1, c.m1, -c.m1, c.c1 * k_factor, grid, load_time, numSteps, tissueDensity, gravityVector)
    t_fer = collect(0:numSteps) ./ numSteps
    err = rmse(interp_linear(t_feb, t_fer, umax_fer), umax_feb)
    @printf("c1 = %g, m1 = %g : RMSE = %.4e\n", c.c1, c.m1, err)
    push!(results, (t_feb = t_feb, umax_feb = umax_feb, t_fer = t_fer, umax_fer = umax_fer, rmse = err))
end

# --- Plotting ---
# Max ||u|| vs load factor: FEBio as lines, Ferrite as open circles, one color per parameter set.
colors = [colorant"red", colorant"black"]
# Compact number format for legend labels.
fmt(x) = @sprintf("%g", x)

fig = Figure(size=(900, 750), fontsize=22, backgroundcolor = :transparent)
ax = Axis(fig[1, 1], width=650, height=480,
          xlabel=L"\mathrm{Load\ factor}", ylabel=L"\Vert \mathbf{u} \Vert_{\max}\ [\mathrm{mm}]",
          xlabelsize=24, ylabelsize=24, xticklabelsize=20, yticklabelsize=20)

for (r, col) in zip(results, colors)
    lines!(ax, r.t_feb, r.umax_feb, color=col, linewidth=2.5)
    scatter!(ax, r.t_fer, r.umax_fer, color=(col, 0.0), strokecolor=col, strokewidth=2, markersize=14)
end

# Legend labels: parameter values and RMSE of each set.
rmse_str = [@sprintf("%.2e", r.rmse) for r in results]
param_labels = [L"c_1 = %$(fmt(c.c1))\ \mathrm{MPa},\ m_1 = %$(fmt(c.m1)),\ \mathrm{RMSE} = %$(rm)"
                for (c, rm) in zip(cases, rmse_str)]

# One framed legend (top left): parameter sets as color patches, then the solvers
# as line (FEBio) and marker (FerriteHyperelastic).
axislegend(ax,
    [[PolyElement(color=col) for col in colors[1:length(cases)]]...,
     LineElement(color=:black, linewidth=2.5),
     MarkerElement(marker=:circle, color=(:black, 0.0), strokecolor=:black, strokewidth=2, markersize=14)],
    [param_labels..., L"\mathrm{FEBio}", L"\mathrm{FerriteHyperelastic}"],
    position=:lt, labelsize=18, rowgap=2,
    framevisible=true, framecolor=:black, framewidth=1.0,
    backgroundcolor=:white,
    padding=(8, 8, 6, 6),
    margin=(8, 8, 8, 8))

# A panel label such as "(c) Breast under gravity loading" can be added below the axis with Label.
resize_to_layout!(fig)

# --- Save ---
# Write the figure as SVG, PDF and PNG to assets/paper_figures.
Fig_case = "Figure_7c"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
