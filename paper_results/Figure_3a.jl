# Figure 3a: uniaxial tension of a compressible neo-Hookean cube, FEBio versus FerriteHyperelastic.
# Paper: "FerriteHyperelastic: A Julia Package for Finite Element Analysis of Hyperelastic Materials".
#
# Geometry/mesh: 10 x 10 x 10 mm cube meshed with 5 x 5 x 5 linear hexahedra (hex8), built with Comodo.hexbox.
# Material: compressible neo-Hookean, two parameter sets (E = 1.0 MPa, nu = 0.40) and (E = 3.0 MPa, nu = 0.35).
#   Psi = mu/2 (I1 - 3) - mu ln J + lambda/2 (ln J)^2, with mu and lambda computed from E and nu.
# Boundary conditions: symmetry supports (u_z = 0 on the bottom face, u_x = 0 on the left face, u_y = 0 on the
#   front face) and a prescribed u_z = +6 mm on the top face, ramped linearly over 10 load steps.
# Solvers: the same problem is solved by FEBio (written to a .feb file and run with febio4) and by a
#   displacement-based Newton-Raphson solver written with Ferrite.jl.
# Output: the top-face reaction force F_z versus applied displacement u_z for both solvers and both parameter
#   sets, with the RMSE of Ferrite against FEBio; saved as Figure_3a in svg, pdf and png.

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

CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Parameters ---
# Name or full path of the FEBio executable.
const FEBIO_EXEC = "febio4"

# Load magnitude (mm), load direction ("tension" or "compression") and number of Ferrite load steps.
load_value = 6
loadingOption = "tension"
numSteps = 10

# The two material parameter sets compared in the figure (E in MPa).
cases = [(E_youngs = 1.0,   ν = 0.40),
         (E_youngs = 3.0, ν = 0.35)]

# --- Mesh ---
# Hexahedral box mesh: E elements, V nodes, Fb boundary faces and CFb_type the face label of each boundary face.
boxDim = [10, 10, 10]
boxEl  = [5, 5, 5]
E,V,F,Fb,CFb_type = hexbox(boxDim,boxEl)

# Boundary face sets: 1 = bottom (z min), 2 = top (z max), 6 = x-support side, 3 = y-support side.
Fb_bottom = Fb[CFb_type.==1]
Fb_top = Fb[CFb_type.==2]
Fb_s1 = Fb[CFb_type.==6]
Fb_s2 = Fb[CFb_type.==3]

# Signed z-displacement of the top face: positive for tension, negative for compression.
if loadingOption=="tension"
    displacement_prescribed = load_value
elseif loadingOption=="compression"
    displacement_prescribed = -load_value
end

# --- FEBio model ---
# Build the FEBio input file for one parameter set (E_youngs, ν), run FEBio and read the reaction forces.
# Returns the FEBio time points (load factor 0..1) and the total z reaction force on the top face.
function run_febio_case(E_youngs, ν)
    # Output folder and file names; the .txt log files are written next to the .feb file.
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

    # Control section: static analysis, 10 steps of size 0.1, auto time stepper and full-Newton/BFGS solver settings.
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
    time_stepper_node = aen(control_node,"time_stepper"; type = "default")
        aen(time_stepper_node,"max_retries",5)
        aen(time_stepper_node,"opt_iter",10)
        aen(time_stepper_node,"dtmin",1e-3)
        aen(time_stepper_node,"dtmax",0.1)
        aen(time_stepper_node,"aggressiveness",0)
        aen(time_stepper_node,"cutback",5e-1)
        aen(time_stepper_node,"dtforce",0)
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

    # Material: FEBio's built-in compressible neo-Hookean model, defined by E and ν.
    Material_node = aen(febio_spec_node,"Material")
    material_node = aen(Material_node,"material"; id = "1", name="Material1", type="neo-Hookean")
        aen(material_node,"E", E_youngs)
        aen(material_node,"v", ν)

    # Mesh: nodes and hex8 elements (1-based ids, as in the Comodo mesh).
    Mesh_node = aen(febio_spec_node,"Mesh")
    Nodes_node = aen(Mesh_node,"Nodes"; name="nodeSet_all")
        for (i,v) in enumerate(V)
            aen(Nodes_node,"node", join([@sprintf("%.16e",x) for x ∈ v],','); id = @sprintf("%i",i))
        end
    Elements_node = aen(Mesh_node,"Elements"; name="Part1", type="hex8")
        for (i,e) in enumerate(E)
            aen(Elements_node,"elem", join([@sprintf("%i", i) for i ∈ e], ", "); id = @sprintf("%i",i))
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

    # Boundary conditions: one zero-displacement component per symmetry face, and prescribed u_z on the top face
    # scaled by load curve 1.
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

    # Load curve 1: linear ramp from 0 at t = 0 to 1 at t = 1.
    LoadData_node = aen(febio_spec_node,"LoadData")
    load_controller_node = aen(LoadData_node,"load_controller"; id="1", name="LC_1", type="loadcurve")
        aen(load_controller_node,"interpolate","LINEAR")
    points_node = aen(load_controller_node,"points")
        aen(points_node,"pt",@sprintf("%.2f, %.2f", 0.0, 0.0))
        aen(points_node,"pt",@sprintf("%.2f, %.2f", 1.0, 1.0))

    # Output: plot file variables, plus log files for nodal displacements, element sigma_zz and nodal reaction forces.
    Output_node = aen(febio_spec_node,"Output")
    plotfile_node = aen(Output_node,"plotfile"; type="febio")
        aen(plotfile_node,"var"; type="displacement")
        aen(plotfile_node,"var"; type="stress")
        aen(plotfile_node,"var"; type="relative volume")
        aen(plotfile_node,"var"; type="reaction forces")
        aen(plotfile_node,"var"; type="contact pressure")
        aen(plotfile_node,"compression", @sprintf("%i", 0))
    logfile_node = aen(Output_node,"logfile"; file=filename_log)
        aen(logfile_node,"node_data"; data="ux;uy;uz", delim=",", file=filename_disp)
        aen(logfile_node,"element_data"; data="sz", delim=",", file=filename_stress)
        aen(logfile_node,"node_data"; data="Rx;Ry;Rz", delim=",", file=filename_force)

    # Write the .feb file and run FEBio.
    XML.write(filename_FEB, doc)
    run_febio(filename_FEB,FEBIO_EXEC)

    # Read the nodal reaction forces of every increment (the log is 0-indexed) and sum Rz over the top-face nodes.
    # The minus sign turns the support reaction into the force applied to the top face.
    DD_force = read_logfile(joinpath(saveDir,filename_force))
    numInc = length(DD_force)
    Fz_curve = zeros(numInc)
    time_curve = zeros(numInc)
    for i in 0:1:numInc-1
        Fz = [d[3] for d in DD_force[i].data]
        Fz_curve[i+1] = -sum(Fz[indNodes_bcPrescribeList_z])
        time_curve[i+1] = DD_force[i].time
    end
    return time_curve, Fz_curve
end

# --- Ferrite model ---
# Convert the same Comodo mesh to a Ferrite grid and name the boundary facet sets used by the Dirichlet BCs.
grid = ComodoToFerrite(E, V)
addface!(grid, "bottom", Fb[CFb_type .== 1])
addface!(grid, "front", Fb[CFb_type .== 3])
addface!(grid, "top", Fb[CFb_type .== 2])
addface!(grid, "left", Fb[CFb_type .== 6])

# Compressible neo-Hookean material parameters: shear modulus μ and Lamé parameter λ.
struct NeoHooke
    μ::Float64
    λ::Float64
end

# Strain energy density as a function of the right Cauchy-Green tensor C:
# Psi = mu/2 (I1 - 3) - mu ln J + lambda/2 (ln J)^2, with I1 = tr(C) and J = sqrt(det C).
function Ψ(C, mp::NeoHooke)
    μ = mp.μ
    λ = mp.λ
    Ic = tr(C)
    J = sqrt(det(C))
    return μ / 2 * (Ic - 3) - μ * log(J) + λ / 2 * (log(J))^2
end

# Second Piola-Kirchhoff stress S = 2 dPsi/dC and its tangent dS/dC = 2 d2Psi/dC2,
# both obtained by automatic differentiation of Ψ.
function constitutive_driver(C, mp::NeoHooke)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end;

# Cell and facet values for trilinear vector-valued interpolation with 2x2x2 Gauss quadrature.
function create_values()
    ip = Lagrange{RefHexahedron,1}()^3
    qr = QuadratureRule{RefHexahedron}(2)
    qr_face = FacetQuadratureRule{RefHexahedron}(2)
    return CellValues(qr, ip), FacetValues(qr_face, ip)
end

# DofHandler with a single trilinear displacement field :u.
function create_dofhandler(grid)
    dh = DofHandler(grid)
    add!(dh, :u, Lagrange{RefHexahedron,1}()^3)
    close!(dh)
    return dh
end

# Dirichlet BCs matching the FEBio model: u_z = 0 (bottom), u_y = 0 (front), u_x = 0 (left) and u_z = t on the top.
# The "time" t passed to update! is used directly as the top-face displacement.
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "bottom"), (x, t) -> [0.0], [3])
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> [0.0], [2])
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "left"), (x, t) -> [0.0], [1])
    add!(ch, dbc)
    dbc = Dirichlet(:u, getfacetset(dh.grid, "top"), (x, t) -> [t], [3])
    add!(ch, dbc)
    Ferrite.close!(ch)
    t = 0.0
    Ferrite.update!(ch, t)
    return ch
end

# Element residual ge and tangent ke for the displacement ue of one cell.
# ge_i = int grad(N_i) : P dV, ke_ij = int grad(N_i) : dP/dF : grad(N_j) dV, with P = F S.
function assemble_element!(ke, ge, cell, cv, mp, ue)
    reinit!(cv, cell)
    fill!(ke, 0.0)
    fill!(ge, 0.0)
    ndofs = getnbasefunctions(cv)
    for qp in 1:getnquadpoints(cv)
        dΩ = getdetJdV(cv, qp)
        # Deformation gradient F = I + grad(u) and right Cauchy-Green tensor C = F^T F.
        ∇u = function_gradient(cv, qp, ue)
        F = one(∇u) + ∇u
        C = tdot(F)
        S, ∂S∂C = constitutive_driver(C, mp)
        P = F ⋅ S
        I = one(S)
        # dP/dF obtained from S and dS/dC by the chain rule.
        ∂P∂F = otimesu(I, S) + 2 * otimesu(F, I) ⊡ ∂S∂C ⊡ otimesu(F', I)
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
end;

# Assemble the global tangent K and residual (internal force) vector g for the displacement vector u.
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
end;

# Global dof numbers of the x, y and z displacement components on the top face.
# A temporary ConstraintHandler is used only to collect these dofs.
function get_top_dofs(dh, grid)
    function dofs_for_component(comp)
        ch_temp = ConstraintHandler(dh)
        add!(ch_temp, Dirichlet(:u, getfacetset(grid, "top"), (x, t) -> [0.0], [comp]))
        close!(ch_temp)
        return ch_temp.prescribed_dofs
    end

    x_dofs = dofs_for_component(1)
    y_dofs = dofs_for_component(2)
    z_dofs = dofs_for_component(3)

    return x_dofs, y_dofs, z_dofs
end

# Incremental Newton-Raphson solve for Young's modulus E and Poisson's ratio ν, with the top displacement
# ramped linearly over numSteps steps. Returns nodal displacements per step, their magnitudes and maxima,
# the top-face reaction force Fz, the load factor and the applied displacement at each step.
function solve(E, ν, grid, displacement_prescribed, numSteps)

    # --- Material ---
    # Convert (E, ν) to the shear modulus μ and Lamé parameter λ.
    μ = E / (2 * (1 + ν))
    λ = (E * ν) / ((1 + ν) * (1 - 2ν))
    mp = NeoHooke(μ, λ)

    # --- FE setup ---
    dh = create_dofhandler(grid)
    dbcs = create_bc(dh)
    cv, _ = create_values()

    nd = ndofs(dh)

    # Per-step storage, including step 0 (undeformed state).
    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)

    Fz = zeros(Float64, numSteps + 1)

    time_curve = zeros(Float64, numSteps + 1)
    disp_curve = zeros(Float64, numSteps + 1)

    # --- Newton vectors ---
    # un: converged solution of the previous step, u: current iterate,
    # Δu: increment within the step, ΔΔu: Newton correction.
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)

    K = allocate_matrix(dh)
    g = zeros(nd)

    NEWTON_TOL = 1.0e-8
    NEWTON_MAXITER = 100

    # --- Initial condition ---
    apply!(un, dbcs)
    u .= un

    x_dofs, y_dofs, z_dofs = get_top_dofs(dh, grid)

    # --- Load stepping ---
    for step in 0:numSteps

        i = step + 1

        # Load factor from 0 to 1 and the corresponding top-face displacement.
        time = step / numSteps

        uz_prescribed = time * displacement_prescribed

        time_curve[i] = time
        disp_curve[i] = uz_prescribed

        println("\n=== Step $step, time = $time, uz = $uz_prescribed ===")

        # The BC function uses t as the displacement value, so pass the displacement rather than the load factor.
        Ferrite.update!(dbcs, uz_prescribed)

        fill!(Δu, 0.0)
        newton_itr = 0

        # Newton iterations: converge when the residual norm on the free dofs drops below NEWTON_TOL.
        while true
            u .= un .+ Δu
            apply!(u, dbcs)

            assemble_global!(K, g, dh, cv, mp, u)

            normg = norm(g[Ferrite.free_dofs(dbcs)])

            if normg < NEWTON_TOL
                println("  Converged in $newton_itr iterations")
                break
            elseif newton_itr ≥ NEWTON_MAXITER
                error("Newton failed to converge at step = $step")
            end

            apply_zero!(K, g, dbcs)

            # Solve K ΔΔu = g with a sparse direct solver.
            ΔΔu .= K \ g
            apply_zero!(ΔΔu, dbcs)

            Δu .-= ΔΔu
            newton_itr += 1
        end

        un .= u

        # --- Reaction force ---
        # Re-assemble at the converged state; the internal force on the top-face z dofs sums to the applied force Fz.
        assemble_global!(K, g, dh, cv, mp, u)
        Fz[i] = sum(g[z_dofs])

        println("  Fz = $(Fz[i])")

        # --- Post-processing ---
        # Nodal displacement vectors and their magnitudes for this step.
        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))

        ux = getindex.(u_nodes, 1)
        uy = getindex.(u_nodes, 2)
        uz = getindex.(u_nodes, 3)

        disp_points = [ Point{3, Float64}([ux[j], uy[j], uz[j]])  for j in eachindex(ux)]

        UT[i] = disp_points
        UT_mag[i] = norm.(disp_points)
        ut_mag_max[i] = maximum(UT_mag[i])
    end

    return UT, UT_mag, ut_mag_max, Fz, time_curve, disp_curve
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

# For each parameter set: run FEBio and Ferrite, then compute the RMSE of Ferrite against FEBio
# with the Ferrite curve interpolated at the FEBio time points.
results = []
for c in cases
    t_feb, Fz_feb = run_febio_case(c.E_youngs, c.ν)
    _, _, _, Fz_fer, t_fer, _ = solve(c.E_youngs, c.ν, grid, displacement_prescribed, numSteps)
    Fz_feb = (Fz_feb)
    Fz_fer = (Fz_fer)
    err = rmse(interp_linear(t_feb, t_fer, Fz_fer), Fz_feb)
    @printf("E = %g, ν = %g : RMSE = %.4e\n", c.E_youngs, c.ν, err)
    push!(results, (t_feb = t_feb, Fz_feb = Fz_feb, t_fer = t_fer, Fz_fer = Fz_fer, rmse = err))
end

# --- Plot: F_z versus applied displacement u_z ---
r1, r2 = results
c1 = colorant"royalblue"
c2 = colorant"firebrick"
rm1 = @sprintf("%.2e", r1.rmse)
rm2 = @sprintf("%.2e", r2.rmse)

fig = Figure(size=(900, 750), fontsize=22,backgroundcolor = :transparent)
ax = Axis(fig[1, 1], width=650, height=480,
          xlabel=L"u_z\ [\mathrm{mm}]", ylabel=L"F_z\ [\mathrm{N}]",
          xlabelsize=24, ylabelsize=24, xticklabelsize=20, yticklabelsize=20)

# FEBio as solid lines and FerriteHyperelastic as hollow circles; colour identifies the parameter set.
# The x-axis value is the applied displacement = load factor x prescribed displacement.
lines!(ax, displacement_prescribed .* r1.t_feb, r1.Fz_feb, color=c1, linewidth=2.5)
scatter!(ax, displacement_prescribed .* r1.t_fer, r1.Fz_fer, color=(c1, 0.0), strokecolor=c1, strokewidth=2, markersize=14)
lines!(ax, displacement_prescribed .* r2.t_feb, r2.Fz_feb, color=c2, linewidth=2.5)
scatter!(ax, displacement_prescribed .* r2.t_fer, r2.Fz_fer, color=(c2, 0.0), strokecolor=c2, strokewidth=2, markersize=14)

# Legend labels with E, ν and the RMSE of each parameter set.
fmt(x) = @sprintf("%g", x)
param_labels = [L"E = %$(fmt(c.E_youngs))\ \mathrm{MPa},\ \nu = %$(fmt(c.ν)),\ \mathrm{RMSE} = %$(rm)"
                for (c, rm) in zip(cases, (rm1, rm2))]

# One framed legend in the top left: colour patches for the parameter sets, then line/marker keys for the solvers.
axislegend(ax,
    [PolyElement(color=c1),
     PolyElement(color=c2),
     LineElement(color=:black, linewidth=2.5),
     MarkerElement(marker=:circle, color=(:black, 0.0), strokecolor=:black, strokewidth=2, markersize=14)],
    [param_labels..., L"\mathrm{FEBio}", L"\mathrm{FerriteHyperelastic}"],
    position=:lt, labelsize=18, rowgap=2,
    framevisible=true, framecolor=:black, framewidth=1.0,
    backgroundcolor=:white,
    padding=(8, 8, 6, 6),
    margin=(8, 8, 8, 8))

# To add the caption "(a) Uniaxial tension of cube" below the axis, add a Label in fig[2, 1] before resizing.
resize_to_layout!(fig)

# --- Save ---
# Write the figure as svg, pdf and high-resolution png into assets/paper_figures/<format>/.
Fig_case = "Figure_3a"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig)
save(dir_png, fig, px_per_unit=4)

fig
