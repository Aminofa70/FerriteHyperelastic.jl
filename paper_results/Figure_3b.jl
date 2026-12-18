# Figure 3b: twist of a hyperelastic beam with an uncoupled Ogden material, FEBio versus FerriteHyperelastic.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# Geometry/mesh: 10 x 40 x 10 mm beam (long in y) meshed with hex8 elements of about 3 mm (4 x 14 x 4), built with
#   Comodo.hexbox; the same mesh is used by both solvers.
# Material: two-term uncoupled Ogden model with c2 = c1, m2 = -m1 and bulk modulus k = 100 c1, for two parameter
#   sets (c1 = 1e-3 MPa, m1 = 12) and (c1 = 1e-3 MPa, m1 = 8).
#   Psi = sum_i c_i/m_i^2 (l1~^m_i + l2~^m_i + l3~^m_i - 3) + k/2 (ln J)^2, with l~ the deviatoric principal stretches.
# Boundary conditions: the back face is fully fixed; the front face is rotated rigidly by 360 degrees about the
#   y-axis through its centre, ramped linearly over 25 load steps.
# Solvers: FEBio (front face bound to a rigid body with a prescribed rotation) and a Ferrite.jl three-field
#   u-p-Theta formulation (trilinear u, constant p and Theta per element) solved by Newton-Raphson.
# Output: the torque M_y on the front face versus twist angle for both solvers and both parameter sets, with the
#   RMSE of Ferrite against FEBio; saved as Figure_3b in svg, pdf and png.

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

# --- Parameters ---
# Name or full path of the FEBio executable.
const FEBIO_EXEC = "febio4"

# Target element size (mm), total twist of the front face (2 pi rad = 360 degrees) and number of load steps,
# which is the same for FEBio and Ferrite.
pointSpacing = 3.0
alphaRotTotal = 2.0 * pi
numTimeSteps = 25

# Material parameter sets (c1 in MPa). The other Ogden constants follow as c2 = c1, m2 = -m1, k = k_factor * c1.
cases = [(c1 = 1e-3, m1 = 12.0),
         (c1 = 1e-3, m1 = 8.0)]
k_factor = 1e2

# --- Mesh ---
# Hexahedral box mesh shared by FEBio and Ferrite: E elements, V nodes, Fb boundary faces, Cb face labels.
boxDim = [10.0, 40.0, 10.0]
boxEl = ceil.(Int64, boxDim ./ pointSpacing)
E, V, F, Fb, Cb = hexbox(boxDim, boxEl)
elementType = "hex8"
faceType = "quad4"

# Back face (label 4) is clamped; front face (label 3) is twisted.
# The rotation axis is parallel to y and passes through the centre of the front face.
indNodesBack = elements2indices(Fb[Cb .== 4])
F2 = Fb[Cb .== 3]
indNodesFront = elements2indices(F2)
V2_centre = mean(V[indNodesFront])

# --- FEBio model ---
# Build the FEBio input file for one Ogden parameter set (c1, m1), run FEBio and read the rigid-body moment.
# Returns the FEBio time points (load factor 0..1) and the torque M_y about the rotation axis.
function run_febio_case(c1, m1)
    k = c1 * k_factor

    # Output folder and file names; the .txt log files are written next to the .feb file.
    saveDir = joinpath(febiojl_dir(), "assets", "temp")
    if !isdir(saveDir)
        mkdir(saveDir)
    end
    filename_FEB = joinpath(saveDir, "febioInputFile_01.feb")
    filename_log = joinpath(saveDir, "febioInputFile_01_LOG.txt")
    filename_disp = "febioInputFile_01_DISP.txt"
    filename_stress = "febioInputFile_01_STRESS.txt"
    filename_rigid = "febioInputFile_01_RIGID.txt"

    # Control section: static analysis with numTimeSteps equal steps, auto time stepper and BFGS solver settings.
    doc, febio_spec_node = feb_doc_initialize()
    aen(febio_spec_node, "Module"; type = "solid")
    control_node = aen(febio_spec_node, "Control")
        aen(control_node, "analysis", "STATIC")
        aen(control_node, "time_steps", numTimeSteps)
        aen(control_node, "step_size", 1.0 / numTimeSteps)
        aen(control_node, "plot_zero_state", 1)
        aen(control_node, "plot_range", @sprintf("%.2f, %.2f", 0, -1))
        aen(control_node, "plot_level", "PLOT_MAJOR_ITRS")
        aen(control_node, "plot_stride", 1)
        aen(control_node, "output_level", "OUTPUT_MAJOR_ITRS")
        aen(control_node, "adaptor_re_solve", 1)
    time_stepper_node = aen(control_node, "time_stepper"; type = "default")
        aen(time_stepper_node, "max_retries", 5)
        aen(time_stepper_node, "opt_iter", 10)
        aen(time_stepper_node, "dtmin", (1.0 / numTimeSteps) / 1000.0)
        aen(time_stepper_node, "dtmax", 1.0 / numTimeSteps)
        aen(time_stepper_node, "aggressiveness", 0)
        aen(time_stepper_node, "cutback", 5e-1)
        aen(time_stepper_node, "dtforce", 0)
    solver_node = aen(control_node, "solver"; type = "solid")
        aen(solver_node, "symmetric_stiffness", 1)
        aen(solver_node, "equation_scheme", 1)
        aen(solver_node, "equation_order", "default")
        aen(solver_node, "optimize_bw", 0)
        aen(solver_node, "lstol", 9e-1)
        aen(solver_node, "lsmin", 1e-2)
        aen(solver_node, "lsiter", 5)
        aen(solver_node, "max_refs", 25)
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
    qn_method_node = aen(solver_node, "qn_method"; type = "BFGS")
        aen(qn_method_node, "max_ups", 0)
        aen(qn_method_node, "max_buffer_size", 0)
        aen(qn_method_node, "cycle_buffer", 0)
        aen(qn_method_node, "cmax", 0)
    Globals_node = aen(febio_spec_node, "Globals")
    Constants_node = aen(Globals_node, "Constants")
        aen(Constants_node, "R", 8.3140000e-06)
        aen(Constants_node, "T", 298)
        aen(Constants_node, "F", 9.6485000e-05)

    # Materials: 1 = uncoupled Ogden for the beam; 2 = rigid body for the front-face plate, centred on the face.
    Material_node = aen(febio_spec_node, "Material")
    material_node = aen(Material_node, "material"; id = "1", name = "Material1", type = "Ogden")
        aen(material_node, "c1", c1)
        aen(material_node, "m1", m1)
        aen(material_node, "c2", c1)
        aen(material_node, "m2", -m1)
        aen(material_node, "k", k)
    material_node = aen(Material_node, "material"; id = "2", name = "Material2", type = "rigid body")
        aen(material_node, "density", @sprintf("%.16e", 1.0))
        aen(material_node, "center_of_mass", join([@sprintf("%.16e", x) for x ∈ V2_centre], ','))

    # Mesh: nodes, hex8 solid elements (Part1) and quad4 shell elements on the front face (Part2).
    # The shell element ids continue after the solid element ids.
    Mesh_node = aen(febio_spec_node, "Mesh")
    Nodes_node = aen(Mesh_node, "Nodes"; name = "nodeSet_all")
        for (i, v) ∈ enumerate(V)
            aen(Nodes_node, "node", join([@sprintf("%.16e", x) for x ∈ v], ','); id = @sprintf("%i", i))
        end
    Elements_node = aen(Mesh_node, "Elements"; name = "Part1", type = elementType)
        for (i, e) in enumerate(E)
            aen(Elements_node, "elem", join([@sprintf("%i", i) for i ∈ e], ", "); id = @sprintf("%i", i))
        end
    Elements_node = aen(Mesh_node, "Elements"; name = "Part2", type = faceType)
        for (i, e) in enumerate(F2)
            aen(Elements_node, "elem", join([@sprintf("%i", i) for i ∈ e], ", "); id = @sprintf("%i", i + length(E)))
        end

    # Node sets for the clamped back face and the twisted front face.
    bcSupportList = "bcSupportList"
    bcPrescribe = "bcPrescribe"
    aen(Mesh_node, "NodeSet", join([@sprintf("%i", x) for x ∈ indNodesBack], ','); name = bcSupportList)
    aen(Mesh_node, "NodeSet", join([@sprintf("%i", x) for x ∈ indNodesFront], ','); name = bcPrescribe)
    MeshDomains_node = aen(febio_spec_node, "MeshDomains")
        aen(MeshDomains_node, "SolidDomain"; mat = "Material1", name = "Part1")
        aen(MeshDomains_node, "ShellDomain"; mat = "Material2", name = "Part2")

    # Boundary conditions: back face fixed in x, y and z.
    Boundary_node = aen(febio_spec_node, "Boundary")
    bc_node = aen(Boundary_node, "bc"; name = "zero_displacement_xyz", node_set = bcSupportList, type = "zero displacement")
        aen(bc_node, "x_dof", 1)
        aen(bc_node, "y_dof", 1)
        aen(bc_node, "z_dof", 1)

    # Rigid body (id 2): all translations and the rotations about x (Ru) and z (Rw) are fixed;
    # the rotation about y (Rv) is prescribed as alphaRotTotal scaled by load curve 1.
    Rigid_node = aen(febio_spec_node, "Rigid")
        rigid_bc = aen(Rigid_node, "rigid_bc"; name = "RigidFix_end", type = "rigid_fixed")
            aen(rigid_bc, "rb", 2)
            aen(rigid_bc, "Rx_dof", 1)
            aen(rigid_bc, "Ry_dof", 1)
            aen(rigid_bc, "Rz_dof", 1)
            aen(rigid_bc, "Ru_dof", 1)
            aen(rigid_bc, "Rv_dof", 0)
            aen(rigid_bc, "Rw_dof", 1)
        rigid_bc = aen(Rigid_node, "rigid_bc"; name = "RigidPrescribe_end_rotation", type = "rigid_rotation")
            aen(rigid_bc, "rb", 2)
            aen(rigid_bc, "dof", "Rv")
            aen(rigid_bc, "value", alphaRotTotal; lc = "1")
            aen(rigid_bc, "relative", 0)

    # Load curve 1: linear ramp from 0 at t = 0 to 1 at t = 1.
    LoadData_node = aen(febio_spec_node, "LoadData")
    load_controller_node = aen(LoadData_node, "load_controller"; id = "1", name = "LC_1", type = "loadcurve")
        aen(load_controller_node, "interpolate", "LINEAR")
    points_node = aen(load_controller_node, "points")
        aen(points_node, "pt", @sprintf("%.2f, %.2f", 0, 0))
        aen(points_node, "pt", @sprintf("%.2f, %.2f", 1, 1))

    # Output: plot file variables, plus log files for nodal displacements, principal stresses and rigid-body moments.
    Output_node = aen(febio_spec_node, "Output")
    plotfile_node = aen(Output_node, "plotfile"; type = "febio")
        aen(plotfile_node, "var"; type = "displacement")
        aen(plotfile_node, "var"; type = "stress")
        aen(plotfile_node, "var"; type = "relative volume")
        aen(plotfile_node, "var"; type = "reaction forces")
        aen(plotfile_node, "var"; type = "contact pressure")
        aen(plotfile_node, "compression", @sprintf("%i", 0))
    logfile_node = aen(Output_node, "logfile"; file = filename_log)
        aen(logfile_node, "node_data"; data = "ux;uy;uz", delim = ",", file = filename_disp)
        aen(logfile_node, "element_data"; data = "s1;s2;s3", delim = ",", file = filename_stress)
        aen(logfile_node, "rigid_body_data"; data = "Mx;My;Mz", delim = ",", file = filename_rigid)

    # Write the .feb file and run FEBio.
    XML.write(filename_FEB, doc)
    run_febio(filename_FEB, FEBIO_EXEC)

    # Read M_y of the rigid plate for every increment (the log is 0-indexed; data[1] is the only rigid body,
    # and its second entry is My).
    DD_rigid = read_logfile(joinpath(saveDir, filename_rigid))
    numInc = length(DD_rigid)
    My_curve = zeros(numInc)
    time_curve = zeros(numInc)
    for i in 0:numInc-1
        My_curve[i+1] = DD_rigid[i].data[1][2]
        time_curve[i+1] = DD_rigid[i].time
    end
    return time_curve, My_curve
end

# --- Ferrite model ---
# Convert the same Comodo mesh to a Ferrite grid and name the clamped and twisted facet sets.
grid = ComodoToFerrite(E, V)
addface!(grid, "back", Fb[Cb .== 4])
addface!(grid, "front", Fb[Cb .== 3])

# Displacement of a front-face point X for a rigid rotation θ = αtot t about the y-axis through (cx, cz).
# Returns u = x_new - X with u_y = 0, i.e. the rotated position minus the reference position.
function rotation_front(X, t, cx, cz, αtot)
    θ = αtot * t
    x, y, z = X
    x_new = cx + (x - cx) * cos(θ) + (z - cz) * sin(θ)
    z_new = cz - (x - cx) * sin(θ) + (z - cz) * cos(θ)
    return Ferrite.Vec{3}((x_new - x, 0.0, z_new - z))
end

# Dirichlet BCs: back face clamped (u = 0) and the front face following the rigid rotation;
# the time t passed to update! is the load factor.
function create_bc(dh, cx, cz, αtot)
    ch = Ferrite.ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "back"), (x, t) -> [0.0, 0.0, 0.0], [1, 2, 3]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> rotation_front(x, t, cx, cz, αtot), [1, 2, 3]))
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end

# --- Material model ---
# Parameters of the two-term uncoupled Ogden model (same form as FEBio's "Ogden" material); K is the bulk modulus.
struct Ogden
    c1::Float64
    c2::Float64
    m1::Float64
    m2::Float64
    K::Float64
end

# Convert a 3x3 matrix to a Tensors.jl second-order tensor.
function tensor2_from_matrix(A::AbstractMatrix{<:Real})
    return Tensor{2,3}(Float64[
        A[1, 1] A[1, 2] A[1, 3]
        A[2, 1] A[2, 2] A[2, 3]
        A[3, 1] A[3, 2] A[3, 3]
    ])
end

# Convert a 3x3x3x3 array to a Tensors.jl fourth-order tensor.
function tensor4_from_array(A::Array{Float64,4})
    return Tensor{4,3}(A)
end

# Basis tensor e_a ⊗ e_b (1 at entry (a, b), zero elsewhere), used for finite-difference perturbations.
function basis_tensor_2(a::Int, b::Int)
    A = zeros(3, 3)
    A[a, b] = 1.0
    return tensor2_from_matrix(A)
end

# True if every entry of the tensor is finite.
function finite_tensor(x)
    return all(isfinite, collect(x))
end

# True if C = F^T F has (nearly) repeated eigenvalues, relative to tol, or non-positive/non-finite ones.
# Automatic differentiation of the eigenvalue-based energy is unreliable there, so finite differences are used.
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

# Three-field energy density Psi(F, Θ, p):
#   Psi = sum_{i=1,2} c_i/m_i^2 (l1~^m_i + l2~^m_i + l3~^m_i - 3) + K/2 (ln Θ)^2 + p (J - Θ),
# with principal stretches l_a = sqrt(eig(C)), J = l1 l2 l3 and deviatoric stretches l_a~ = J^(-1/3) l_a.
# Inadmissible states (Θ <= 0, non-positive eigenvalues, non-finite values) return a large penalty value 1e30.
function Ψ(F_arg, Θ, p_field, mp::Ogden)
    c1, c2, m1, m2, K = mp.c1, mp.c2, mp.m1, mp.m2, mp.K

    if Θ <= 0.0 || !isfinite(Θ) || !isfinite(p_field)
        return 1.0e30
    end

    C = tdot(F_arg)
    # Tensors.jl eigvals also works with dual numbers, so Ψ can be differentiated automatically.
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

# Tangent A = dP/dF (A[i, j, a, b] = dP_ij/dF_ab) by central finite differences of numerical_P with step εA.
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

# Derivatives of Psi at one quadrature point: dPsi/dF and d2Psi/dF2 (automatic differentiation, falling back
# to finite differences for repeated eigenvalues or failures), and the analytical Θ derivatives
#   dPsi/dΘ = K ln Θ / Θ - p,   d2Psi/dΘ2 = K (1 - ln Θ) / Θ^2.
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
# Element residual fe and tangent Ke of the u-p-Θ formulation (no body force), stored as 3 x 3 blocks
# ordered (u, p, Θ). Residuals: int grad(N) : P dV, int N_p (J - Θ) dV and int N_Θ dPsi/dΘ dV.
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

        # Block u: momentum balance with the u-u stiffness; u-p and p-u coupling through the
        # linearised volume change δJ = J tr(F^-1 grad(N)).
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

        # Block p: kinematic constraint J - Θ = 0 and its p-Θ coupling.
        for i in 1:np
            Nᵢᵖ = shape_value(cvp, qp, i)
            fe[BlockIndex((2,), (i,))] += Nᵢᵖ * (J - Θ̂) * dΩ
            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)
                Ke[BlockIndex((2, 3), (i, j))] -= Nᵢᵖ * NⱼΘ * dΩ
            end
        end

        # Block Θ: volumetric constitutive equation dPsi/dΘ = 0 and its Θ-Θ and Θ-p terms.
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

# Assemble the global tangent K and residual f for the full solution vector w = (u, p, Θ).
# Cell dofs are ordered u, then p, then Θ, which matches the block layout of the element arrays.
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
# Cell values for the u, p and Θ interpolations with 2x2x2 Gauss quadrature.
function create_values(ipu, ipp, ipΘ)
    qr = QuadratureRule{RefHexahedron}(2)
    return CellValues(qr, ipu), CellValues(qr, ipp), CellValues(qr, ipΘ)
end

# DofHandler with the fields :u, :p and :Θ, added in that order.
function create_dofhandler(grid, ipu, ipp, ipΘ)
    dh = DofHandler(grid)
    add!(dh, :u, ipu)
    add!(dh, :p, ipp)
    add!(dh, :Θ, ipΘ)
    close!(dh)
    return dh
end

# --- Torque ---
# Set of node ids on the "front" facet set.
function front_node_set(grid)
    nodes = Set{Int}()
    for (cid, fid) in getfacetset(grid, "front")
        union!(nodes, Ferrite.facets(getcells(grid, cid))[fid])
    end
    return nodes
end

# Torque about the y-axis through (cx, cz) from the nodal forces g on the front nodes:
# M_y = sum over front nodes of (z - cz) f_x - (x - cx) f_z, with x, z the current node positions.
# Each node is counted once, although it belongs to several cells.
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
            # The u dofs come first in celldofs and are interleaved per node (x, y, z).
            d = dofs[(3a - 2):(3a)]
            x = X[a][1] + u[d[1]]
            z = X[a][3] + u[d[3]]
            My += (z - cz) * g[d[1]] - (x - cx) * g[d[3]]
        end
    end
    return My
end

# --- Solver ---
# Incremental Newton-Raphson solve of the twisted beam for Ogden parameters (c1, c2, m1, m2) and bulk modulus,
# over numSteps load steps up to the total rotation αtot about the axis through (cx, cz).
# Returns the load factor and the torque M_y at each step (index 1 is the undeformed state).
function solve(c1, c2, m1, m2, bulk, grid, numSteps, cx, cz, αtot;
               NEWTON_TOL = 1.0e-8, NEWTON_MAXITER = 100)

    mp = Ogden(c1, c2, m1, m2, bulk)

    # Trilinear displacement; pressure p and volume variable Θ constant per element (discontinuous).
    ipu = Lagrange{RefHexahedron, 1}()^3
    ipp = DiscontinuousLagrange{RefHexahedron, 0}()
    ipΘ = DiscontinuousLagrange{RefHexahedron, 0}()

    dh = create_dofhandler(grid, ipu, ipp, ipΘ)
    dbcs = create_bc(dh, cx, cz, αtot)
    cvu, cvp, cvΘ = create_values(ipu, ipp, ipΘ)
    fnodes = front_node_set(grid)

    # un: converged solution of the previous step, u: current iterate,
    # Δu: increment within the step, ΔΔu: Newton correction (all over u, p and Θ dofs).
    nd = ndofs(dh)
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)
    Ksys = allocate_matrix(dh)
    g = zeros(nd)

    My_curve = zeros(numSteps + 1)
    time_curve = zeros(numSteps + 1)

    # Initial state: u = 0, p = 0 and Θ = 1 (no volume change).
    Θ_dof_range = dof_range(dh, :Θ)
    for cell in CellIterator(dh)
        for d in celldofs(cell)[Θ_dof_range]
            un[d] = 1.0
        end
    end
    apply!(un, dbcs)
    u .= un

    for step in 1:numSteps
        load_factor = step / numSteps
        println("\n=== Load step $step / $numSteps, load factor = $load_factor ===")
        Ferrite.update!(dbcs, load_factor)

        # Newton iterations: converge when the residual norm on the free dofs drops below NEWTON_TOL.
        Δu .= 0.0
        newton_itr = 0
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

            # Direct solve on the free dofs only; the constrained dofs get a zero correction.
            ΔΔu .= 0.0
            ΔΔu[free] .= Ksys[free, free] \ g[free]
            Δu .-= ΔΔu
            newton_itr += 1
        end
        un .= u

        # g was assembled at the converged state, so its entries on the front-face dofs are the reaction forces.
        My_curve[step + 1] = torque_y(dh, u, g, fnodes, cx, cz)
        time_curve[step + 1] = load_factor
        println("  My = $(My_curve[step + 1])")
    end

    return time_curve, My_curve
end

# --- Run both solvers for each parameter set ---
# Linear interpolation of the data (x, y) at the query points xq; x must be sorted.
# Points outside the range of x are linearly extrapolated from the first or last interval.
function interp_linear(xq, x, y)
    return [begin
        k = clamp(searchsortedlast(x, xi), 1, length(x) - 1)
        y[k] + (y[k+1] - y[k]) * (xi - x[k]) / (x[k+1] - x[k])
    end for xi in xq]
end

# Root-mean-square error between two equally long vectors.
rmse(a, b) = sqrt(sum(abs2, a .- b) / length(a))

# x and z coordinates of the rotation axis (centre of the front face).
cx, cz = V2_centre[1], V2_centre[3]

# For each parameter set: run FEBio and Ferrite (c2 = c1, m2 = -m1, K = k_factor c1), then compute the RMSE of
# Ferrite against FEBio with the Ferrite curve interpolated at the FEBio time points.
results = []
for c in cases
    t_feb, My_feb = run_febio_case(c.c1, c.m1)
    t_fer, My_fer = solve(c.c1, c.c1, c.m1, -c.m1, c.c1 * k_factor, grid, numTimeSteps, cx, cz, alphaRotTotal)
    err = rmse(interp_linear(t_feb, t_fer, My_fer), My_feb)
    @printf("c1 = %g, m1 = %g : RMSE = %.4e\n", c.c1, c.m1, err)
    push!(results, (t_feb = t_feb, My_feb = My_feb, t_fer = t_fer, My_fer = My_fer, rmse = err))
end

# --- Plot: M_y versus applied twist angle ---
# The x-axis is the twist angle in degrees: load factor x 360.
colors = [colorant"red", colorant"black"]
fmt(x) = @sprintf("%g", x)
θmax = rad2deg(alphaRotTotal)

fig = Figure(size=(900, 750), fontsize=22, backgroundcolor = :transparent)
ax = Axis(fig[1, 1], width=650, height=480,
          xlabel=L"\theta\ [^\circ]", ylabel=L"M_y\ [\mathrm{N\,mm}]",
          xlabelsize=24, ylabelsize=24, xticklabelsize=20, yticklabelsize=20,
          xticks=0:90:360)

# FEBio as solid lines and FerriteHyperelastic as hollow circles; colour identifies the parameter set.
for (r, col) in zip(results, colors)
    lines!(ax, θmax .* r.t_feb, r.My_feb, color=col, linewidth=2.5)
    scatter!(ax, θmax .* r.t_fer, r.My_fer, color=(col, 0.0), strokecolor=col, strokewidth=2, markersize=14)
end

# Legend labels with c1, m1 and the RMSE of each parameter set.
rmse_str = [@sprintf("%.2e", r.rmse) for r in results]
param_labels = [L"c_1 = %$(fmt(c.c1))\ \mathrm{MPa},\ m_1 = %$(fmt(c.m1)),\ \mathrm{RMSE} = %$(rm)"
                for (c, rm) in zip(cases, rmse_str)]

# One framed legend in the top left: colour patches for the parameter sets, then line/marker keys for the solvers.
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

# To add the caption "(b) Twist of beam" below the axis, add a Label in fig[2, 1] before resizing.
resize_to_layout!(fig)

# --- Save ---
# Write the figure as svg, pdf and high-resolution png into assets/paper_figures/<format>/.
Fig_case = "Figure_3b"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
