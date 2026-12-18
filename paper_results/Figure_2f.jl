# Figure 2f: deformed state of a transversely isotropic cube under uniaxial compression.
# From the paper "FerriteHyperelastic: A Julia Package for Finite Element Analysis
# of Hyperelastic Materials".
#
# - Geometry/mesh: 10 x 10 x 10 mm cube with 5 x 5 x 5 trilinear hexahedra (Comodo `hexbox`).
# - Material: compressible Neo-Hookean matrix (E = 10, ν = 0.4) plus a tension-only fibre
#   family along y (θ = ϕ = 90°) with ξ = 1, α = 0 (power-law limit), β = 2.
# - Boundary conditions: u_3 = 0 on the bottom, u_2 = 0 on the front, u_1 = 0 on the left,
#   and u_3 = -5 t mm on the top face for t in [0, 1] (compression; set up in Figure 2e).
# - Solver: FESolvers quasi-static Newton–Raphson, 10 fixed steps of Δt = 0.1.
# - Output: final deformed mesh coloured by |u|, drawn over the undeformed edges; saved as
#   Figure_2f SVG, PDF and PNG in assets/paper_figures/.

# --- Packages ---
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.CairoMakie
using FerriteHyperelastic.CairoMakie.Colors
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.FESolvers

# Use the vector (Cairo) backend and LaTeX-style fonts for publication output.
CairoMakie.activate!()
set_theme!(theme_latexfonts())

# --- Control parameters ---
# Magnitude of the top-face displacement [mm] and its direction ("tension" or "compression").
load_value = 5
loadingOption = "compression"

# --- Mesh ---
# E: elements, V: vertices, Fb: boundary faces,
# CFb_type: boundary face labels (1 bottom, 2 top, 3 front, 6 left).
boxDim = [10, 10, 10]
boxEl  = [5, 5, 5]
E,V,F,Fb,CFb_type = hexbox(boxDim,boxEl)

# Boundary face subsets by label (kept for reference; the facet sets below are built directly).
Fb_bottom = Fb[CFb_type.==1]
Fb_top = Fb[CFb_type.==2]
Fb_s1 = Fb[CFb_type.==6]
Fb_s2 = Fb[CFb_type.==3]

# Final z-displacement of the top face: positive for tension, negative for compression.
if loadingOption=="tension"
    displacement_prescribed = load_value
elseif loadingOption=="compression"
    displacement_prescribed = -load_value
end

# Convert to a Ferrite grid and register the labelled faces as named facet sets.
grid = ComodoToFerrite(E, V)
addface!(grid, "bottom", Fb[CFb_type .== 1])
addface!(grid, "front", Fb[CFb_type .== 3])
addface!(grid, "top", Fb[CFb_type .== 2])
addface!(grid, "left", Fb[CFb_type .== 6])

# --- FE setup ---
# Trilinear vector interpolation with 2x2x2 Gauss quadrature on cells (facet values are
# created but not used, since there is no traction load). Returns (cell_values, facet_values).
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

# DofHandler with one trilinear 3-component displacement field :u.
function create_dofhandler(grid)
    dh = Ferrite.DofHandler(grid)
    Ferrite.add!(dh, :u, Ferrite.Lagrange{Ferrite.RefHexahedron, 1}()^3)
    Ferrite.close!(dh)
    return dh
end

# --- Boundary conditions ---
# Symmetry-type supports on bottom (u_3), front (u_2) and left (u_1), plus the top-face
# displacement u_3 = displacement_prescribed * t, ramped linearly with pseudo-time t.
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
# Neo-Hookean matrix (μ, λ) plus one fibre family: ξ stiffness, α exponential coefficient,
# β power exponent, and fibre direction angles θ (azimuth) and ϕ (polar), in radians.
struct NeoHookeFiber
    μ::Float64
    λ::Float64
    ξ::Float64
    α::Float64
    β::Float64
    θ::Float64
    ϕ::Float64
end

# Compressible Neo-Hookean matrix energy:
# Psi_m = μ/2 (I1 - 3) - μ ln J + λ/2 (ln J)^2, with I1 = tr C and J = sqrt(det C).
function Ψ_matrix(C, mp::NeoHookeFiber)
    μ = mp.μ
    λ = mp.λ
    Ic = tr(C)
    J = sqrt(det(C))
    return μ / 2 * (Ic - 3) - μ * log(J) + λ / 2 * (log(J))^2
end

# Fibre energy. Fibre direction n = (cos θ sin ϕ, sin θ sin ϕ, cos ϕ), In = n . C n, and
# x = max(In - 1, 0) so the fibres carry load only in tension:
#   α > 0: Psi_f = ξ/(α β) (exp(α x^β) - 1)
#   α = 0: Psi_f = ξ/β x^β   (the α -> 0 limit of the expression above)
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

# Total strain energy Psi(C) = Psi_matrix + Psi_fiber.
function Ψ(C, mp::NeoHookeFiber)
    return Ψ_matrix(C, mp) + Ψ_fiber(C, mp)
end

# Second Piola–Kirchhoff stress S = 2 dPsi/dC and tangent dS/dC = 2 d2Psi/dC2,
# both obtained by automatic differentiation of Psi.
function constitutive_driver(C, mp::NeoHookeFiber)
    ∂²Ψ∂C², ∂Ψ∂C = Tensors.hessian(y -> Ψ(y, mp), C, :all)
    S = 2.0 * ∂Ψ∂C
    ∂S∂C = 2.0 * ∂²Ψ∂C²
    return S, ∂S∂C
end

# --- Assembly ---
# Element stiffness ke and residual ge for element displacements ue (total Lagrangian).
# Residual: ge_i = ∫ grad(δu_i) : P dΩ, with P = F S.
# Tangent:  dP/dF = I ⊗̄ S + 2 F . dS/dC : (F^T ⊗̄ I).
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

# Assemble the global tangent K and residual g for the current displacement vector u.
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
# Lamé parameters from Young's modulus E_mod and Poisson's ratio ν.
E_mod = 10.0
ν = 0.4
μ = E_mod / (2 * (1 + ν))
λ = (E_mod * ν) / ((1 + ν) * (1 - 2ν))

# Fibre parameters: ξ > 0, α ≥ 0 (α = 0 gives the power law), β ≥ 2.
# θ = ϕ = 90° puts the fibres along the y axis.
ξ = 1.0
α = 0.0
β = 2.0
θ = deg2rad(90.0)
ϕ = deg2rad(90.0)

mp = NeoHookeFiber(μ, λ, ξ, α, β, θ, ϕ)

# --- FESolvers problem definition ---
# Storage for the converged displacement vector and time of every step.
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

# Model definition: DofHandler, constraints and material.
struct NeoHookeModel{DH, CH, M}
    dh::DH
    ch::CH
    material::M
end

# Build the model from the global grid and material parameters mp.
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

# Start of a new step: update the time and apply the new prescribed displacements to u.
function FESolvers.update_to_next_step!(p::NeoHookeProblem, time)
    p.buf.time .= time
    Ferrite.update!(p.def.ch, time)
    return apply!(p.buf.u, p.def.ch)
end

# Newton iteration: add the increment Δu (zeroed on constrained dofs), then reassemble
# K and r and zero the constrained rows/columns.
function FESolvers.update_problem!(p::NeoHookeProblem, Δu, _)
    if !isnothing(Δu)
        apply_zero!(Δu, p.def.ch)
        p.buf.u .+= Δu
    end
    assemble_global!(p.buf.K, p.buf.r, p.def.dh, p.buf.cv, p.def.material, p.buf.u)
    return apply_zero!(p.buf.K, p.buf.r, p.def.ch)
end

# Convergence measure: norm of the residual on the free dofs only.
FESolvers.calculate_convergence_measure(p::NeoHookeProblem, args...) = norm(FESolvers.getresidual(p)[free_dofs(p.def.ch)])

# After each converged step, store a copy of u and the time.
function FESolvers.postprocess!(p::NeoHookeProblem, solver)
    push!(p.post.solutions, copy(p.buf.u))
    push!(p.post.times, p.buf.time[1])
    return println("Time step $(length(p.post.times)) completed, t = $(p.buf.time[1])")
end

FESolvers.handle_converged!(::NeoHookeProblem) = nothing

# --- Solver ---
# Quasi-static Newton–Raphson with a full Jacobian update every iteration, no line search,
# and 10 fixed steps of Δt = 0.1 (t from 0 to 1).
def = NeoHookeModel()
problem = build_problem(def)

solver = QuasiStaticSolver(
    NewtonSolver(;
        linsolver = BackslashSolver(),
        linesearch = NoLineSearch(),
        maxiter = 500,
        tolerance = 1.0e-8,
        update_jac_first = true,
        update_jac_each = true
    ),
    FixedTimeStepper(; num_steps = 10, Δt = 0.1, t_start = 0.0)
)
solve_problem!(problem, solver)

# --- Post-processing ---
# Convert the stored dof vectors to nodal displacements. Returns, for each step, the nodal
# displacement vectors UT, their magnitudes UT_mag, and the maximum magnitude ut_mag_max.
function solution(disp, numSteps)
    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps)
    ut_mag_max = zeros(Float64, numSteps)

    dh = create_dofhandler(grid)

    for step in 1:numSteps
        U = disp[step]
        u_nodes = vec(evaluate_at_grid_nodes(dh, U, :u))
        ux = getindex.(u_nodes, 1)
        uy = getindex.(u_nodes, 2)
        uz = getindex.(u_nodes, 3)
        disp_points = [Point{3, Float64}([ux[j], uy[j], uz[j]]) for j in eachindex(ux)]
        UT[step] = disp_points
        UT_mag[step] = norm.(disp_points)
        ut_mag_max[step] = maximum(UT_mag[step])
    end
    return UT, UT_mag, ut_mag_max
end

disp = problem.post.solutions
numSteps = length(problem.post.times)

UT, UT_mag, ut_mag_max = solution(disp, numSteps)

numInc = length(UT)
scale = 1.0

# Undeformed nodes V0 and final deformed nodes V_def (displacement scale factor 1).
V0 = [Point{3, Float64}(v[1], v[2], v[3]) for v in V]
V_def = V0 .+ scale .* UT[end]
u_mag = UT_mag[end]

# Axis limits that contain both the undeformed and the deformed shape.
allp = vcat(V0, V_def)
min_p = minp(allp)
max_p = maxp(allp)

# --- Plotting ---
fig = Figure(size=(1000, 1000), fontsize=24, backgroundcolor = :transparent)
ax = AxisGeom(fig[1, 1], width=450, height=700,
               viewmode=:fitzoom, protrusions=(70, 30, 25, 0),
              xlabel=L"x\ [\mathrm{mm}]", ylabel=L"y\ [\mathrm{mm}]", zlabel=L"z\ [\mathrm{mm}]",
              xlabelsize=24, ylabelsize=24, zlabelsize=24,
              xticklabelsize=20, yticklabelsize=20, zticklabelsize=20)

# Deformed boundary surface coloured by |u|; the colour range runs from 0 to the
# largest |u| over all steps.
hp = meshplot!(ax, Fb, V_def;
               color = u_mag, colormap = :balance,
               colorrange = (0, maximum(ut_mag_max)),
               strokecolor = :black, strokewidth = 0.0,
               transparency = false, rasterize = 4)

# Edges of the undeformed boundary quads, drawn as line segments for reference.
# mod1 wraps vertex 4 back to vertex 1 to close each quad.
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

# No caption is drawn (the paper sets it); a "(f) Deformed state" caption Label in a row
# below can be added here if a standalone figure is wanted.
resize_to_layout!(fig)

# --- Save ---
# Write SVG, PDF and a 4x-resolution PNG to assets/paper_figures/, creating the folders if needed.
Fig_case = "Figure_2f"

dir_svg = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "svg", "$(Fig_case).svg")
dir_pdf = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "pdf", "$(Fig_case).pdf")
dir_png = joinpath(FerriteHyperelastic_dir(), "assets", "paper_figures", "png", "$(Fig_case).png")
mkpath.(dirname.([dir_svg, dir_pdf, dir_png]))

save(dir_svg, fig)
save(dir_pdf, fig; pt_per_unit = 1)
save(dir_png, fig, px_per_unit=4)

fig
