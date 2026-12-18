# Figure 3c: fibre-reinforced cube under uniaxial loading, FEBio vs FerriteHyperelastic.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# - Geometry/mesh: 10 x 10 x 10 cube, 5 x 5 x 5 linear hexahedra (hexbox from Comodo).
# - Material: compressible neo-Hookean matrix (E = 10, nu = 0.4) plus an exponential-power fibre
#   family (ksi = 1, alpha = 0, beta = 2, lam0 = 1) whose direction is given by the angles (theta, phi).
# - Loading: symmetry conditions on the bottom (u_z = 0), front (u_y = 0) and left (u_x = 0) faces;
#   the top face is moved in z by +/- 50 % of the cube height (tension or compression).
# - Three cases are run with the same mesh and BCs, each solved twice: with FEBio (external febio4
#   executable) and with a Ferrite + FESolvers Newton solver (10 equal load steps).
# - Output: |F_z| on the top face versus |u_z| for both solvers, with the RMSE between them,
#   saved as Figure_3c in svg, pdf and png under assets/paper_figures.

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
using FerriteHyperelastic.FESolvers
using FerriteHyperelastic.LinearAlgebra

CairoMakie.activate!()
set_theme!(theme_latexfonts())

# Name (or full path) of the FEBio executable used by run_febio.
const FEBIO_EXEC = "febio4"

# --- Parameters ---
# Cube size, target element size and applied nominal strain (displacement / height).
sampleSize = 10.0
pointSpacing = 2.0
strainApplied = 0.5
loadingOption = "compression"

# Neo-Hookean matrix: Young's modulus and Poisson's ratio.
E_youngs = 10.0
ν = 0.4

# Fibre (FEBio "fiber-exp-pow"): stiffness ksi, exponents alpha and beta, threshold stretch lam0,
# and the fibre direction angles theta, phi in degrees (overwritten per case below).
ksi = 1.0
alpha = 0.0
beta = 2.0
lam0 = 1.0
theta = 90.0
phi = 90.0

# Load cases: fibre angles (theta, phi) in degrees, loading direction and legend label.
# A two-case variant (only the two compression cases) was used earlier.
cases = [
    (label = L"\theta = 90^\circ,\ \phi = 90^\circ\mathrm{,\ compression}", theta = 90.0, phi = 90.0, loadingOption = "compression"),
    (label = L"\theta = 0^\circ,\ \phi = 0^\circ\mathrm{,\ compression}",   theta = 0.0,  phi = 0.0,  loadingOption = "compression"),
    (label = L"\theta = 0^\circ,\ \phi = 90^\circ\mathrm{,\ tension}",      theta = 0.0,  phi = 90.0, loadingOption = "tension"),
]

# --- Mesh ---
# Hexahedral mesh of the cube; boxEl is the number of elements per direction.
boxDim = sampleSize.*[1,1,1]
boxEl = ceil.(Int64,boxDim./pointSpacing)
E,V,F,Fb,CFb_type = hexbox(boxDim,boxEl)

# Boundary face sets, selected by the hexbox face labels (1 bottom, 2 top, 6 and 3 two side faces).
Fb_bottom = Fb[CFb_type.==1]
Fb_top = Fb[CFb_type.==2]
Fb_s1 = Fb[CFb_type.==6]
Fb_s2 = Fb[CFb_type.==3]

displacement_prescribed = -strainApplied*sampleSize

# --- FEBio model ---
# Builds the FEBio input file for the current global case (loadingOption, theta, phi), runs FEBio
# and reads the nodal reaction forces. Returns (time, applied z displacement, z force on top face).
function run_febio_case()
    # Top-face displacement: positive in tension, negative in compression.
    if loadingOption=="tension"
        displacement_prescribed = strainApplied*sampleSize
    elseif loadingOption=="compression"
        displacement_prescribed = -strainApplied*sampleSize
    end

    # Output folder and file names; the log files are written next to the .feb file.
    saveDir = joinpath(febiojl_dir(),"assets","temp")
    if !isdir(saveDir)
        mkdir(saveDir)
    end

    filename_FEB = joinpath(saveDir,"febioInputFile_01.feb")
    filename_xplt = joinpath(saveDir,"febioInputFile_01.xplt")
    filename_log = joinpath(saveDir,"febioInputFile_01_LOG.txt")
    filename_disp = "febioInputFile_01_DISP.txt"
    filename_stress = "febioInputFile_01_STRESS.txt"
    filename_force = "febioInputFile_01_REACTION_FORCE.txt"

    # FEBio XML document: solid module, static analysis in 10 steps of 0.1.
    doc,febio_spec_node = feb_doc_initialize()

    aen(febio_spec_node,"Module"; type = "solid")

    control_node = aen(febio_spec_node,"Control")
        aen(control_node,"analysis","STATIC")
        aen(control_node,"time_steps",10)
        aen(control_node,"step_size",0.1)
        aen(control_node,"plot_zero_state",1)
        aen(control_node,"plot_range",@sprintf("%.2f, %.2f",0,-1))
        aen(control_node,"plot_level","PLOT_MAJOR_ITRS")
        aen(control_node,"plot_stride",1)
        aen(control_node,"output_level","OUTPUT_MAJOR_ITRS")
        aen(control_node,"adaptor_re_solve",1)

    # Automatic time stepper settings.
    time_stepper_node = aen(control_node,"time_stepper"; type = "default")
        aen(time_stepper_node,"max_retries",5)
        aen(time_stepper_node,"opt_iter",10)
        aen(time_stepper_node,"dtmin",1e-3)
        aen(time_stepper_node,"dtmax",0.1)
        aen(time_stepper_node,"aggressiveness",0)
        aen(time_stepper_node,"cutback",5e-1)
        aen(time_stepper_node,"dtforce",0)

    # Nonlinear solid solver settings (BFGS quasi-Newton).
    solver_node = aen(control_node,"solver"; type = "solid")
        aen(solver_node,"symmetric_stiffness",1)
        aen(solver_node,"equation_scheme",1)
        aen(solver_node,"equation_order","default")
        aen(solver_node,"optimize_bw",0)
        aen(solver_node,"lstol",9e-1)
        aen(solver_node,"lsmin",1e-2)
        aen(solver_node,"lsiter",5)
        aen(solver_node,"max_refs",70)
        aen(solver_node,"check_zero_diagonal",0)
        aen(solver_node,"zero_diagonal_tol",0)
        aen(solver_node,"force_partition",0)
        aen(solver_node,"reform_each_time_step",1)
        aen(solver_node,"reform_augment",0)
        aen(solver_node,"diverge_reform",1)
        aen(solver_node,"min_residual",1e-20)
        aen(solver_node,"max_residual",0)
        aen(solver_node,"dtol",1e-3)
        aen(solver_node,"etol",1e-2)
        aen(solver_node,"rtol",0)
        aen(solver_node,"rhoi",0)
        aen(solver_node,"alpha",1)
        aen(solver_node,"beta",2.5e-01)
        aen(solver_node,"gamma",5e-01)
        aen(solver_node,"logSolve",0)
        aen(solver_node,"arc_length",0)
        aen(solver_node,"arc_length_scale",0)
    qn_method_node = aen(solver_node,"qn_method"; type = "BFGS")
        aen(qn_method_node,"max_ups",0)
        aen(qn_method_node,"max_buffer_size",0)
        aen(qn_method_node,"cycle_buffer",0)
        aen(qn_method_node,"cmax",0)

    Globals_node   = aen(febio_spec_node,"Globals")

    Constants_node = aen(Globals_node,"Constants")
        aen(Constants_node,"R",8.3140000e-06)
        aen(Constants_node,"T",298)
        aen(Constants_node,"F",9.6485000e-05)

    # Material: solid mixture of a neo-Hookean matrix and an exponential-power fibre.
    Material_node = aen(febio_spec_node,"Material")

    material_node = aen(Material_node,"material"; id = "1", name="Material1", type="solid mixture")

        solid_node_01 = aen(material_node,"solid"; type="neo-Hookean")
            aen(solid_node_01,"E", E_youngs)
            aen(solid_node_01,"v", ν)

        solid_node_02 = aen(material_node,"solid"; type="fiber-exp-pow")
            aen(solid_node_02,"ksi", ksi)
            aen(solid_node_02,"alpha", alpha)
            aen(solid_node_02,"beta", beta)
            aen(solid_node_02,"lam0", lam0)
            mat_axis_node = aen(solid_node_02,"fiber"; type="angles")
                aen(mat_axis_node,"theta", theta)
                aen(mat_axis_node,"phi", phi)

    # Mesh: nodes and hex8 elements.
    Mesh_node = aen(febio_spec_node,"Mesh")

    Nodes_node = aen(Mesh_node,"Nodes"; name="nodeSet_all")
        for (i,v) in enumerate(V)
            aen(Nodes_node,"node", join([@sprintf("%.16e",x) for x ∈ v],','); id = @sprintf("%i", i))
        end

    Elements_node = aen(Mesh_node,"Elements"; name="Part1", type="hex8")
        for (i,e) in enumerate(E)
            aen(Elements_node,"elem", join([@sprintf("%i", i) for i ∈ e], ", "); id = @sprintf("%i", i))
        end

    # Node sets for the loaded top face and the three symmetry faces.
    bcPrescribeList_z = "bcPrescribeList_z"
    bcSupportList_x = "bcSupportList_x"
    bcSupportList_y = "bcSupportList_y"
    bcSupportList_z = "bcSupportList_z"
    indNodes_bcPrescribeList_z = elements2indices(Fb_top)
    aen(Mesh_node,"NodeSet",join([@sprintf("%i",x) for x ∈ indNodes_bcPrescribeList_z],','); name=bcPrescribeList_z)
    aen(Mesh_node,"NodeSet",join([@sprintf("%i",x) for x ∈ elements2indices(Fb_s1)],','); name=bcSupportList_x)
    aen(Mesh_node,"NodeSet",join([@sprintf("%i",x) for x ∈ elements2indices(Fb_s2)],','); name=bcSupportList_y)
    aen(Mesh_node,"NodeSet",join([@sprintf("%i",x) for x ∈ elements2indices(Fb_bottom)],','); name=bcSupportList_z)

    MeshDomains_node = aen(febio_spec_node, "MeshDomains")
        aen(MeshDomains_node,"SolidDomain"; mat = "Material1", name="Part1")

    # Boundary conditions: symmetry (zero normal displacement) on three faces,
    # prescribed z displacement on the top face scaled by load curve 1.
    Boundary_node = aen(febio_spec_node, "Boundary")

    bc_node = aen(Boundary_node,"bc"; name="zero_displacement_x", node_set=bcSupportList_x, type="zero displacement")
        aen(bc_node,"x_dof",1)
        aen(bc_node,"y_dof",0)
        aen(bc_node,"z_dof",0)

    bc_node = aen(Boundary_node,"bc"; name="zero_displacement_y", node_set=bcSupportList_y, type="zero displacement")
        aen(bc_node,"x_dof",0)
        aen(bc_node,"y_dof",1)
        aen(bc_node,"z_dof",0)

    bc_node = aen(Boundary_node,"bc"; name="zero_displacement_z", node_set=bcSupportList_z, type="zero displacement")
        aen(bc_node,"x_dof",0)
        aen(bc_node,"y_dof",0)
        aen(bc_node,"z_dof",1)

    bc_node4 = aen(Boundary_node,"bc"; name="prescribed_disp_z", node_set=bcPrescribeList_z, type="prescribed displacement")
        aen(bc_node4,"dof","z")
        aen(bc_node4,"value",displacement_prescribed; lc=@sprintf("%i",1))
        aen(bc_node4,"relative",@sprintf("%i",0))

    # Linear load curve from 0 at t = 0 to 1 at t = 1.
    LoadData_node = aen(febio_spec_node,"LoadData")

    load_controller_node = aen(LoadData_node,"load_controller"; id="1", name="LC_1", type="loadcurve")
        aen(load_controller_node,"interpolate","LINEAR")

    points_node = aen(load_controller_node,"points")
        aen(points_node,"pt",@sprintf("%.2f, %.2f",0,0))
        aen(points_node,"pt",@sprintf("%.2f, %.2f",1,1))

    # Output: plot file variables and text logs of displacement, sigma_zz and reaction forces.
    Output_node = aen(febio_spec_node,"Output")

    plotfile_node = aen(Output_node,"plotfile"; type="febio")
        aen(plotfile_node,"var"; type="displacement")
        aen(plotfile_node,"var"; type="stress")
        aen(plotfile_node,"var"; type="relative volume")
        aen(plotfile_node,"var"; type="reaction forces")
        aen(plotfile_node,"var"; type="contact pressure")
        aen(plotfile_node,"compression",@sprintf("%i",0))

    logfile_node = aen(Output_node,"logfile"; file=filename_log)
        aen(logfile_node,"node_data"; data="ux;uy;uz", delim=",", file=filename_disp)
        aen(logfile_node,"element_data"; data="sz", delim=",", file=filename_stress)
        aen(logfile_node,"node_data"; data="Rx;Ry;Rz", delim=",", file=filename_force)

    # Write the .feb file, run FEBio and read the reaction-force log.
    XML.write(filename_FEB, doc)

    run_febio(filename_FEB,FEBIO_EXEC)

    DD_force = read_logfile(joinpath(saveDir,filename_force))
    numInc = length(DD_force)

    # Force-displacement curve; DD_force is indexed by step starting at 0.
    time_curve  = zeros(Float64, numInc)
    disp_curve  = zeros(Float64, numInc)
    force_curve = zeros(Float64, numInc)

    for i in 0:numInc-1
        Fz = [d[3] for d in DD_force[i].data]

        time_curve[i + 1] = DD_force[i].time

        # The load curve is linear, so the applied displacement is u_top * t.
        disp_curve[i + 1] = displacement_prescribed * DD_force[i].time

        # Total z force on the top face = minus the sum of the nodal reaction forces.
        force_curve[i + 1] = - sum(Fz[indNodes_bcPrescribeList_z])
    end

    return time_curve, disp_curve, force_curve
end

# --- Ferrite model: grid ---
# Convert the Comodo mesh to a Ferrite grid and register the boundary face sets.
grid = ComodoToFerrite(E, V)

addface!(grid, "bottom", Fb_bottom)
addface!(grid, "front", Fb_s2)
addface!(grid, "top", Fb_top)
addface!(grid, "left", Fb_s1)

# --- FE setup ---
# Trilinear vector interpolation with 2x2x2 Gauss points. Returns (cell values, facet values).
function create_values()
    order = 1
    dim = 3
    ip = Lagrange{RefHexahedron, order}()^dim
    qr = QuadratureRule{RefHexahedron}(2)
    qr_face = FacetQuadratureRule{RefHexahedron}(1)
    cell_values = CellValues(qr, ip)
    facet_values = FacetValues(qr_face, ip)
    return cell_values, facet_values
end

# DofHandler with a single 3D displacement field :u.
function create_dofhandler(grid)
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, Ferrite.Lagrange{Ferrite.RefHexahedron, 1}()^3)
    Ferrite.close!(dh)
    return dh
end

# --- Boundary conditions ---
# Same BCs as the FEBio model: u_z = 0 (bottom), u_y = 0 (front), u_x = 0 (left) and
# u_z = displacement_prescribed * t on the top face. Reads the global displacement_prescribed.
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0], [3])
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> [0.0], [2])
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "left"), (x, t) -> [0.0], [1])
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "top"), (x, t) -> [displacement_prescribed * t], [3])
    add!(ch, dbc)
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end

# --- Material model ---
# Neo-Hookean matrix (Lame parameters mu, lambda) plus one exponential-power fibre family
# (xi, alpha, beta) with direction angles theta (azimuth) and phi (polar), both in radians.
struct NeoHookeFiber
    μ::Float64
    λ::Float64
    ξ::Float64
    α::Float64
    β::Float64
    θ::Float64
    ϕ::Float64
end

# Matrix energy: Psi_m = mu/2 (I1 - 3) - mu ln J + lambda/2 (ln J)^2, with I1 = tr C, J = sqrt(det C).
function Ψ_matrix(C, mp::NeoHookeFiber)
    μ = mp.μ
    λ = mp.λ
    Ic = tr(C)
    J = sqrt(det(C))
    return μ / 2 * (Ic - 3) - μ * log(J) + λ / 2 * (log(J))^2
end

# Fibre energy, active in tension only. With n = (cos th sin ph, sin th sin ph, cos ph),
# In = n . C n and x = max(In - 1, 0):
#   alpha > 0: Psi_f = xi/(alpha beta) (exp(alpha x^beta) - 1)
#   alpha = 0: Psi_f = xi/beta x^beta (the alpha -> 0 limit)
function Ψ_fiber(C, mp::NeoHookeFiber)
    n_r = Ferrite.Vec{3}((cos(mp.θ) * sin(mp.ϕ), sin(mp.θ) * sin(mp.ϕ), cos(mp.ϕ)))
    Iₙ = n_r ⋅ (C ⋅ n_r)
    λ₀ = 1.0
    I₀ = sqrt(λ₀)
    x = max(Iₙ - I₀, 0.0)
    if mp.α ≈ 0.0
        return (mp.ξ / mp.β) * x^mp.β
    else
        return (mp.ξ / (mp.α * mp.β)) * (exp(mp.α * x^mp.β) - 1.0)
    end
end

# Total strain energy Psi(C) = Psi_m + Psi_f.
function Ψ(C, mp::NeoHookeFiber)
    return Ψ_matrix(C, mp) + Ψ_fiber(C, mp)
end

# Second Piola-Kirchhoff stress S = 2 dPsi/dC and tangent term dSdC = 2 d2Psi/dC2, both from automatic
# differentiation of Psi (same convention as the Ferrite hyperelasticity tutorial).
function constitutive_driver(C, mp::NeoHookeFiber)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end

# --- Assembly ---
# Element residual ge (internal forces, no external load) and tangent ke for element
# displacements ue, using P = F S and dP/dF = I (x) S + 2 F . dSdC : (F^T (x) I).
function assemble_element!(ke, ge, cell, cv, mp, ue)
    reinit!(cv, cell)
    fill!(ke, 0.0)
    fill!(ge, 0.0)
    ndofs = getnbasefunctions(cv)

    for qp in 1:getnquadpoints(cv)
        dΩ = getdetJdV(cv, qp)
        ∇u = function_gradient(cv, qp, ue)
        F = one(∇u) + ∇u

        C = tdot(F)
        S, ∂S∂C = constitutive_driver(C, mp)
        P = F ⋅ S
        I = one(S)
        ∂P∂F = otimesu(I, S) + 2 * F ⋅ ∂S∂C ⊡ otimesu(F', I)

        for i in 1:ndofs
            ∇δui = shape_gradient(cv, qp, i)
            ge[i] += (∇δui ⊡ P) * dΩ
            ∇δui∂P∂F = ∇δui ⊡ ∂P∂F
            for j in 1:ndofs
                ∇δuj = shape_gradient(cv, qp, j)
                ke[i, j] += (∇δui∂P∂F ⊡ ∇δuj) * dΩ
            end
        end
    end
    return
end

# Assemble the global tangent K and residual g for the displacement vector u.
function assemble_global!(K, g, dh, cv, mp, u)
    n = ndofs_per_cell(dh)
    ke = zeros(n, n)
    ge = zeros(n)
    assembler = start_assemble(K, g)
    for cell in CellIterator(dh)
        global_dofs = celldofs(cell)
        ue = u[global_dofs]
        assemble_element!(ke, ge, cell, cv, mp, ue)
        assemble!(assembler, global_dofs, ke, ge)
    end
    return
end

# --- Material parameters ---
# Lame parameters from E and nu: mu = E / (2(1 + nu)), lambda = E nu / ((1 + nu)(1 - 2 nu)).
E_mod = E_youngs
μ = E_mod / (2 * (1 + ν))
λ = (E_mod * ν) / ((1 + ν) * (1 - 2ν))

mp = NeoHookeFiber(μ, λ, ksi, alpha, beta, deg2rad(theta), deg2rad(phi))

# --- FESolvers problem definition ---
# Stores the converged displacement vector and time of every load step.
mutable struct NeoHookePost
    solutions::Vector{Vector{Float64}}
    times::Vector{Float64}
end
NeoHookePost() = NeoHookePost(Vector{Float64}[], Float64[])

# Problem passed to FESolvers: model definition, work buffers and post-processing storage.
struct NeoHookeProblem{PD, PB, PP}
    def::PD
    buf::PB
    post::PP
end

# Model definition: dof handler, constraints and material.
struct NeoHookeModel{DH, CH, M}
    dh::DH
    ch::CH
    material::M
end

# Build the model from the global grid and the current global material mp.
function NeoHookeModel()
    dh = create_dofhandler(grid)
    ch = create_bc(dh)
    return NeoHookeModel(dh, ch, mp)
end

# Work buffers: cell values, tangent K, residual r, unknowns u and current time.
struct NeoHookeBuffer{CV, KT, T}
    cv::CV
    K::KT
    r::Vector{T}
    u::Vector{T}
    time::Vector{T}
end

# Allocate the buffers for a model, starting from u = 0 at t = 0.
function build_buffer(model::NeoHookeModel)
    cv, fv = create_values()
    K = allocate_matrix(model.dh)
    r = zeros(ndofs(model.dh))
    u = zeros(ndofs(model.dh))
    return NeoHookeBuffer(cv, K, r, u, [0.0])
end

build_problem(def::NeoHookeModel) = NeoHookeProblem(def, build_buffer(def), NeoHookePost())

# FESolvers interface: access to unknowns, residual and Jacobian.
FESolvers.getunknowns(p::NeoHookeProblem) = p.buf.u
FESolvers.getresidual(p::NeoHookeProblem) = p.buf.r
FESolvers.getjacobian(p::NeoHookeProblem) = p.buf.K

# New load step: update the time and apply the prescribed displacements to u.
function FESolvers.update_to_next_step!(p::NeoHookeProblem, time)
    p.buf.time .= time
    Ferrite.update!(p.def.ch, time)
    return apply!(p.buf.u, p.def.ch)
end

# Newton update: add the increment (zero on constrained dofs), then reassemble K and r
# and zero the constrained rows and columns.
function FESolvers.update_problem!(p::NeoHookeProblem, Δu, _)
    if !isnothing(Δu)
        apply_zero!(Δu, p.def.ch)
        p.buf.u .+= Δu
    end
    assemble_global!(p.buf.K, p.buf.r, p.def.dh, p.buf.cv, p.def.material, p.buf.u)
    return apply_zero!(p.buf.K, p.buf.r, p.def.ch)
end

# Convergence measure: norm of the residual on the free dofs.
FESolvers.calculate_convergence_measure(p::NeoHookeProblem, args...) = norm(FESolvers.getresidual(p)[Ferrite.free_dofs(p.def.ch)])

# After each converged step, store the solution and time.
function FESolvers.postprocess!(p::NeoHookeProblem, solver)
    push!(p.post.solutions, copy(p.buf.u))
    push!(p.post.times, p.buf.time[1])
    return println("Time step $(length(p.post.times)) completed, t = $(p.buf.time[1])")
end

FESolvers.handle_converged!(::NeoHookeProblem) = nothing

# Global indices of the z dofs on the top face, obtained from a temporary constraint handler.
function get_top_z_dofs(dh)
    ch_temp = ConstraintHandler(dh)
    add!(ch_temp, Dirichlet(:u, getfacetset(dh.grid, "top"), (x, t) -> [0.0], [3]))
    close!(ch_temp)
    return ch_temp.prescribed_dofs
end

# --- Ferrite solver ---
# Solves the current global case with Newton iterations in 10 load steps of 0.1 and returns
# (time, applied z displacement, z force on top face).
function run_ferrite_case()
    def = NeoHookeModel()
    problem = build_problem(def)

    solver = QuasiStaticSolver(
        NewtonSolver(;
            linsolver = BackslashSolver(),
            linesearch = NoLineSearch(),
            maxiter = 30,
            tolerance = 1.0e-9,
            update_jac_first = true,
            update_jac_each = true
        ),
        FixedTimeStepper(; num_steps = 10, Δt = 0.1, t_start = 0.0)
    )
    solve_problem!(problem, solver)

    z_dofs = get_top_z_dofs(def.dh)
    cv, _ = create_values()
    K = allocate_matrix(def.dh)
    g = zeros(ndofs(def.dh))

    # Top-face force at each step = sum of the internal forces on the top z dofs.
    time_curve = copy(problem.post.times)
    force_curve = zeros(length(time_curve))
    for (k, u) in enumerate(problem.post.solutions)
        assemble_global!(K, g, def.dh, cv, mp, u)
        force_curve[k] = sum(g[z_dofs])
    end
    # Prepend the unloaded state if t = 0 was not stored.
    if time_curve[1] > 0.0
        time_curve = vcat(0.0, time_curve)
        force_curve = vcat(0.0, force_curve)
    end
    disp_curve = displacement_prescribed .* time_curve
    return time_curve, disp_curve, force_curve
end

# --- Run all cases ---
# Piecewise-linear interpolation of y(x) at the points xq (x sorted, linear extrapolation outside).
function interp_linear(xq, x, y)
    return [begin
        k = clamp(searchsortedlast(x, xi), 1, length(x) - 1)
        y[k] + (y[k+1] - y[k]) * (xi - x[k]) / (x[k+1] - x[k])
    end for xi in xq]
end
# Root-mean-square error between two equal-length vectors.
rmse(a, b) = sqrt(sum(abs2, a .- b) / length(a))

# For each case, set the global loading and fibre angles used by both solvers, run FEBio and
# Ferrite, and compute the RMSE of the Ferrite force at the FEBio time points.
results = []
for c in cases
    global loadingOption = c.loadingOption
    global theta = c.theta
    global phi = c.phi
    global displacement_prescribed = loadingOption == "tension" ? strainApplied*sampleSize : -strainApplied*sampleSize
    global mp = NeoHookeFiber(μ, λ, ksi, alpha, beta, deg2rad(theta), deg2rad(phi))

    t_feb, u_feb, F_feb = run_febio_case()
    t_fer, u_fer, F_fer = run_ferrite_case()

    err = rmse(interp_linear(t_feb, t_fer, F_fer), F_feb)
    @printf("θ = %g, ϕ = %g, %s : RMSE = %.4e\n", theta, phi, loadingOption, err)
    push!(results, (case = c, u_feb = u_feb, F_feb = F_feb, u_fer = u_fer, F_fer = F_fer, rmse = err))
end

# --- Plot ---
# |F_z| versus |u_z|: FEBio as solid lines, FerriteHyperelastic as open circles, one colour per case.
colors = [colorant"royalblue", colorant"firebrick", colorant"darkgreen"]

fig = Figure(size=(900, 750), fontsize=22, backgroundcolor = :transparent)
ax = Axis(fig[1, 1], width=650, height=480,
          xlabel=L"|u_z|\ [\mathrm{mm}]", ylabel=L"|F_z|\ [\mathrm{N}]",
          xlabelsize=24, ylabelsize=24, xticklabelsize=20, yticklabelsize=20)

for (r, col) in zip(results, colors)
    lines!(ax, abs.(r.u_feb), abs.(r.F_feb), color=col, linewidth=2.5)
    scatter!(ax, abs.(r.u_fer), abs.(r.F_fer), color=(col, 0.0), strokecolor=col, strokewidth=2, markersize=14)
end

# Legend labels: fibre angles, loading direction and RMSE of each case.
fmt(x) = @sprintf("%g", x)
case_labels = [begin
        th, ph, lo = fmt(r.case.theta), fmt(r.case.phi), r.case.loadingOption
        rm = @sprintf("%.2e", r.rmse)
        L"\theta = %$(th)^\circ,\ \phi = %$(ph)^\circ,\ \mathrm{%$(lo)},\ \mathrm{RMSE} = %$(rm)"
    end for r in results]

# One framed legend at the top left: colour patches for the cases, then the line / marker
# styles for the two solvers.
axislegend(ax,
    [[PolyElement(color=col) for col in colors[1:length(results)]]...,
     LineElement(color=:black, linewidth=2.5),
     MarkerElement(marker=:circle, color=(:black, 0.0), strokecolor=:black, strokewidth=2, markersize=14)],
    [case_labels..., L"\mathrm{FEBio}", L"\mathrm{FerriteHyperelastic}"],
    position=:lt, labelsize=18, rowgap=2,
    framevisible=true, framecolor=:black, framewidth=1.0,
    backgroundcolor=:white,
    padding=(8, 8, 6, 6),
    margin=(8, 8, 8, 8))

# A caption label "(c) Fiber-reinforced cube under uniaxial loading" below the axis can be
# added here if needed.
resize_to_layout!(fig)

# --- Save ---
# Write the figure as svg, pdf and png (4x resolution) under assets/paper_figures.
Fig_case = "Figure_3c"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
