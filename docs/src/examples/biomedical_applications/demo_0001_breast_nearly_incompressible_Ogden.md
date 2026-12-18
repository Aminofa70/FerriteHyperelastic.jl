# Gravity loading of a breast model with a nearly incompressible Ogden material

This tutorial computes the large deformation of an idealised breast under its own weight.
The geometry is a parametric breast surface generated with
[Mammo.jl](https://github.com/COMODO-research/Mammo.jl), meshed with linear tetrahedra through TetGen
(via Comodo.jl), and converted to a Ferrite grid with ComodoFerrite.jl.

Breast tissue is soft and nearly incompressible. It is modelled with a two-term Ogden
hyperelastic law written in terms of the isochoric principal stretches. To avoid
volumetric locking of linear tetrahedra, the problem is solved with a three-field
``(\mathbf{u}, p, \Theta)`` mixed formulation: continuous linear displacements, plus an
element-wise constant pressure ``p`` and dilatation ``\Theta``.

The chest wall is fully clamped and a gravity body force is ramped up linearly over a
number of load steps. Each step is solved with a full Newton-Raphson method. The tangent
is obtained by automatic differentiation of the strain-energy function; because the principal
stretches can coincide, it is evaluated at a slightly perturbed deformation gradient (see the
material section). The result is an
interactive plot of the deformed breast, coloured by displacement magnitude, with a
slider to step through the load history.

## Packages

````julia
using Mammo
using Mammo.Comodo
using Mammo.Comodo.GLMakie
using Mammo.Comodo.GeometryBasics
using Mammo.Comodo.Rotations
using Random
using Statistics
using Printf
using ComodoFerrite
using Ferrite
using SparseArrays
using BlockArrays
using LinearAlgebra
````

## Visualization settings

Close any open GLMakie windows and set a few plotting defaults.

````julia
GLMakie.closeall()

strokewidth = 0.5
cmap = Makie.Categorical(:Spectral)
depth_shift = Float32(0.0)
````

## Problem parameters

### Geometry

These parameters control the parametric breast surface produced by `breast_surface`,
which deforms a closed hemisphere: `n` is the hemisphere refinement level, `r` the base
radius, `r1` and `r2` the outer areola and nipple radii, `w` and `h` the areola bulge
and nipple heights, `sy` a scaling in the ``y`` direction, and `gravityShiftPercentage`
a lateral (``x``) shift of the apex, as a fraction of `r`, that mimics sagging.
All lengths are in mm.

````julia
n = 3
r = 40.0
r1 = r / 2.5
r2 = r / 7.0
w = (r1 - r2) / 20.0
h = r2 / 1.5
sy = 1.0
gravityShiftPercentage = 0.5
````

### Loading

The gravity load is applied over `numSteps` equal increments of a pseudo-time running
from 0 to `load_time`. The model uses the consistent unit system mm, tonne, s, so that
forces are in N and stresses in MPa: the soft tissue density is
``\rho = 10^{-9}`` tonne/mm³ (1000 kg/m³) and the gravitational acceleration is
``g = 9810`` mm/s².

````julia
time_steps = 25
step_size = 1.0 / time_steps
numSteps = time_steps
load_time = 1.0

tissueDensity = 1.0e-9
gravityConstant = 9.81 * 1e3

gravityVector = Tensors.Vec{3,Float64}((0.0, 0.0, gravityConstant))
````

### Ogden material parameters

The two-term Ogden model uses coefficients ``c_1, c_2`` (MPa) and exponents
``m_1, m_2``. With ``c_2 = c_1`` and ``m_2 = -m_1`` the small-strain shear modulus is
``\mu = (c_1 + c_2)/2 = c_1`` (about 0.67 kPa here). The bulk modulus is chosen as
``K = 100\,c_1``, so the material is nearly, but not exactly, incompressible.

````julia
bulkModulusFactor = 100.0

c1 = 2.0e-3 / 3.0
m1 = 8.0
c2 = c1
m2 = -m1
Kbulk = bulkModulusFactor * c1
````

## Geometry and mesh

`breast_surface` returns a closed triangulated surface `F1, V1` together with face
labels `C1`, where label 2 marks the flat base of the hemisphere (the chest wall). TetGen fills the volume with
linear tetrahedra. The target element volume `vol1` corresponds to a regular
tetrahedron with edge length about ``20^{1/3}`` times the mean surface edge length. The
tetrahedral mesh is converted to a Ferrite `Grid`, and the boundary facets whose nodes
all lie on the chest wall are collected in the facet set `"chest"`.

````julia
F1, V1, C1, C_skin = breast_surface(n, r, r1, r2, w, h, sy, gravityShiftPercentage,)
pointSpacing = mean(edgelengths(F1, V1))

v_region = mean(V1)

vol1 = 20.0 * pointSpacing^3 / (6.0 * sqrt(2.0))

stringOpt = "paAqY"

E, V, CE, Fb, Cb = tetgenmesh(F1, V1; facetmarkerlist=C1, V_regions=[v_region], region_vol=vol1, stringOpt=stringOpt,)
grid = ComodoToFerrite(E, V)

indices_chest_nodes = unique(reduce(vcat, Fb[Cb .== 2]))

addfacetset!(grid, "chest", boundary_facets(grid, indices_chest_nodes))

F = element2faces(E)

println("Number of nodes = ", length(V))
println("Number of elements = ", length(E))
println("Number of chest nodes = ", length(indices_chest_nodes))
````

## Boundary conditions

The breast is attached to the chest wall, so all three displacement components are
fixed to zero on the `"chest"` facet set. The pressure and dilatation fields are
element-wise constant and need no boundary conditions.

````julia
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "chest"), (x, t) -> Tensors.Vec{3,Float64}((0.0, 0.0, 0.0)), [1, 2, 3]))
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end
````

## Ogden material

The material parameters are stored in a small struct.

````julia
struct Ogden
    c1::Float64
    c2::Float64
    m1::Float64
    m2::Float64
    K::Float64
end
````

### Why the tangent is evaluated at a slightly perturbed ``\mathbf{F}``

The Ogden energy is written in terms of the principal stretches, i.e. through the eigenvalues
``c_a = \lambda_a^2`` of ``\mathbf{C}``. The energy itself is smooth, but the individual eigenvalues are
not: where two of them coincide, as in the undeformed state ``\mathbf{F} = \mathbf{I}`` or in any uniaxial
state with ``\lambda_2 = \lambda_3``, the second derivative computed through the eigen-decomposition
contains terms of the form

```math
\frac{f'(c_a) - f'(c_b)}{c_a - c_b} \;\to\; \frac{0}{0} \quad \text{for } c_a = c_b ,
```

so `Tensors.hessian` returns `NaN`. This is a property of eigenvalues, not a bug in Tensors.jl: any
automatic-differentiation tool that differentiates through `eigvals` fails in the same way. (The
Neo-Hookean model never meets this problem because it is written with ``\operatorname{tr}\mathbf{C}`` and
``\det\mathbf{F}`` only.) The first derivative, i.e. the stress, is well defined everywhere.

The constitutive driver therefore keeps the simple "define ``\Psi`` and differentiate it" workflow and
only treats the tangent specially:

- the stress ``\mathbf{P} = \partial\Psi/\partial\mathbf{F}`` is computed with `Tensors.gradient` at the
  actual ``\mathbf{F}``. It is exact, so the residual and the converged solution are not affected;
- the tangent ``\partial^2\Psi/\partial\mathbf{F}^2`` is computed with `Tensors.hessian` at
  ``\mathbf{F} + \delta\,\mathbf{G}``. The tiny perturbation splits any repeated eigenvalues, so the
  derivative is well defined, and the tangent is off by only ``\mathcal{O}(\delta)``, which does not
  affect the convergence of Newton's method.

The two choices in this technique are:

- ``\delta = 10^{-8}``: the perturbation error grows like ``\delta`` and the round-off error like
  ``\varepsilon/\delta`` (with ``\varepsilon \approx 2.2\times10^{-16}`` the machine precision), so the
  total error is smallest at ``\delta \approx \sqrt{\varepsilon} \approx 10^{-8}``, giving a tangent
  accurate to about ``10^{-8}``;
- ``\mathbf{G}``: a fixed random ``3\times3`` direction of unit norm. A direction without structure splits
  repeated eigenvalues for any ``\mathbf{F}`` (the identity, diagonal or skew-symmetric matrices can
  fail to do so), and the fixed seed makes the results reproducible.

Compared with switching to a finite-difference tangent at repeated eigenvalues, this works for any
Ogden exponents ``m_k``, needs one gradient and one Hessian per quadrature point, and needs no
eigenvalue-gap detection.

````julia
const PERTURBATION_DIRECTION = let A = randn(MersenneTwister(1234), 3, 3)
    Tensor{2, 3}(A / norm(A))
end
````

`finite_tensor` checks that all components of a tensor are finite (no `NaN` or `Inf`); the element
routine uses it as a safety check on the constitutive output.

````julia
function finite_tensor(x)
    return all(isfinite, collect(x))
end
````

### Mixed strain-energy function

The principal stretches ``\lambda_a`` are the square roots of the eigenvalues of
``\mathbf{C}``, ``J = \lambda_1\lambda_2\lambda_3``, and the isochoric stretches are
``\tilde{\lambda}_a = J^{-1/3}\lambda_a``. The three-field energy is

```math
\Psi(\mathbf{F}, \Theta, p) =
\sum_{k=1}^{2} \frac{c_k}{m_k^2}\left(\tilde{\lambda}_1^{m_k} + \tilde{\lambda}_2^{m_k} + \tilde{\lambda}_3^{m_k} - 3\right)
+ \frac{K}{2}(\ln \Theta)^2 + p\,(J - \Theta),
```

where the volumetric part is written in terms of the independent dilatation ``\Theta``,
and the pressure ``p`` acts as a Lagrange multiplier that enforces ``J = \Theta`` in a
weak sense. A large penalty value (``10^{30}``) is returned for inadmissible states,
such as non-positive stretches or non-finite values.

````julia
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
````

### Constitutive driver

`constitutive_driver` returns everything the element routine needs at one quadrature point:
``\partial\Psi/\partial\mathbf{F}`` (exact, at ``\mathbf{F}``) and ``\partial^2\Psi/\partial\mathbf{F}^2``
(at ``\mathbf{F} + \delta\,\mathbf{G}``, see above). Because ``\mathbf{F}`` also enters through ``J``,
both include the pressure term ``p\,\partial J/\partial\mathbf{F} = p\,J\,\mathbf{F}^{-T}``. The
``\Theta``-derivatives are evaluated analytically:

```math
\frac{\partial\Psi}{\partial\Theta} = \frac{K\ln\Theta}{\Theta} - p, \qquad
\frac{\partial^2\Psi}{\partial\Theta^2} = \frac{K(1 - \ln\Theta)}{\Theta^2} .
```

````julia
function constitutive_driver(F_arg, Θ, p_field, mp::Ogden; δ = 1.0e-8)

    ψ(y) = Ψ(y, Θ, p_field, mp)

    # Exact stress at the actual deformation gradient
    ∂Ψ∂F = Tensors.gradient(ψ, F_arg)

    # Tangent at a slightly perturbed deformation gradient (splits repeated eigenvalues)
    ∂²Ψ∂F² = Tensors.hessian(ψ, F_arg + δ * PERTURBATION_DIRECTION)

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
````

## Gravity body force

The body force per unit reference volume is ``\mathbf{b} = -\lambda\,\rho\,\mathbf{A}``,
where ``\lambda \in [0, 1]`` is the current load factor and
``\mathbf{A} = (0, 0, g)``. Gravity therefore acts in the negative ``z`` direction.

````julia
function static_moving_frame_gravity_body_force(ρ, A, load_factor)
    return -load_factor * ρ * A
end
````

## Element assembly

The element routine evaluates the residual and the tangent of the three-field problem.
The element vectors and matrices are `BlockedArray`s with blocks ordered as
``(\mathbf{u}, p, \Theta)``. With shape functions ``N_i`` (displacement),
``N^p_i`` (pressure) and ``N^\Theta_i`` (dilatation), the residuals are

```math
\begin{aligned}
R^u_i &= \int_{\Omega_0} \nabla N_i : \frac{\partial \Psi}{\partial \mathbf{F}}\, d\Omega - \int_{\Omega_0} N_i \cdot \mathbf{b}\, d\Omega, \\
R^p_i &= \int_{\Omega_0} N^p_i\,(J - \Theta)\, d\Omega, \\
R^\Theta_i &= \int_{\Omega_0} N^\Theta_i\, \frac{\partial \Psi}{\partial \Theta}\, d\Omega .
\end{aligned}
```

Linearising these residuals gives the blocks ``K_{uu}`` (from the tangent
``\partial^2\Psi/\partial\mathbf{F}^2``), the symmetric coupling blocks
``K_{up} = K_{pu}^T`` built from ``\delta J = J\,\mathbf{F}^{-T} : \nabla N_i``,
``K_{p\Theta} = K_{\Theta p}^T = -\int N^p N^\Theta\, d\Omega`` and
``K_{\Theta\Theta}`` from ``\partial^2\Psi/\partial\Theta^2``. The routine stops with a
diagnostic message if the constitutive response or the kinematics become non-finite.

````julia
function assemble_element!(Ke, fe, cell, cvu, cvp, cvΘ, mp, ue, pe, Θe, ρ, A, load_factor)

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

        # Block 1: displacement equilibrium

        for i in 1:nu

            ∇Nᵢ = shape_gradient(cvu, qp, i)
            Nᵢ = shape_value(cvu, qp, i)

            # Internal residual
            fe[BlockIndex((1,), (i,))] += (∇Nᵢ ⊡ ∂Ψ∂F) * dΩ

            # External gravity body force
            fe[BlockIndex((1,), (i,))] -= (Nᵢ ⋅ b) * dΩ

            # Kuu
            for j in 1:nu
                ∇Nⱼ = shape_gradient(cvu, qp, j)

                Ke[BlockIndex((1, 1), (i, j))] +=
                    (∇Nᵢ ⊡ ∂²Ψ∂F² ⊡ ∇Nⱼ) * dΩ
            end

            # Variation of J: δJ_i = J F⁻ᵀ : ∇Nᵢ
            δJ_i = J * tr(Finv ⋅ ∇Nᵢ)

            # Kup and Kpu
            for j in 1:np
                Nⱼᵖ = shape_value(cvp, qp, j)

                Ke[BlockIndex((1, 2), (i, j))] += δJ_i * Nⱼᵖ * dΩ
                Ke[BlockIndex((2, 1), (j, i))] += δJ_i * Nⱼᵖ * dΩ
            end
        end

        # Block 2: pressure equation (weak form of J = Θ)

        for i in 1:np

            Nᵢᵖ = shape_value(cvp, qp, i)

            fe[BlockIndex((2,), (i,))] += Nᵢᵖ * (J - Θ̂) * dΩ

            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)

                Ke[BlockIndex((2, 3), (i, j))] -= Nᵢᵖ * NⱼΘ * dΩ
            end
        end

        # Block 3: Θ equation (∂Ψ/∂Θ = 0)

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
````

## Global assembly

The global routine loops over all cells, splits the cell DOFs into the displacement,
pressure and dilatation parts (Ferrite numbers the DOFs of a cell field by field, in
the order in which the fields were added to the `DofHandler`), computes the element
contributions and adds them to the global sparse matrix and residual vector.

````julia
function assemble_global!( K::SparseMatrixCSC, f, cvu, cvp , cvΘ, dh, mp, w, ρ, A, load_factor)

    nu = getnbasefunctions(cvu)
    np = getnbasefunctions(cvp)
    nΘ = getnbasefunctions(cvΘ)
    ntot = nu + np + nΘ

    fe = BlockedArray(zeros(ntot), [nu, np, nΘ])
    ke = BlockedArray(zeros(ntot, ntot), [nu, np, nΘ], [nu, np, nΘ])

    assembler = start_assemble(K, f)

    for cell in CellIterator(dh)

        global_dofs = celldofs(cell)

        global_dofs_u = global_dofs[1:nu]
        global_dofs_p = global_dofs[(nu + 1):(nu + np)]
        global_dofs_Θ = global_dofs[(nu + np + 1):end]

        @assert length(global_dofs) == ntot

        ue = w[global_dofs_u]
        pe = w[global_dofs_p]
        Θe = w[global_dofs_Θ]

        assemble_element!( ke, fe, cell, cvu, cvp, cvΘ, mp, ue, pe , Θe, ρ, A, load_factor)
        assemble!(assembler, global_dofs, ke, fe)
    end

    return
end
````

## Finite element setup

All three fields share a second-order tetrahedral quadrature rule. The displacement is
interpolated with continuous linear Lagrange functions, while pressure and dilatation use
discontinuous constant (P0) functions, i.e. one value per element. This
``P_1/P_0/P_0`` combination is the classical choice for avoiding volumetric locking in
nearly incompressible problems.

````julia
function create_values(ipu, ipp, ipΘ)
    qr = QuadratureRule{RefTetrahedron}(2)

    cvu = CellValues(qr, ipu)
    cvp = CellValues(qr, ipp)
    cvΘ = CellValues(qr, ipΘ)

    return cvu, cvp, cvΘ
end

function create_dofhandler(grid, ipu, ipp, ipΘ)
    dh = DofHandler(grid)

    add!(dh, :u, ipu)
    add!(dh, :p, ipp)
    add!(dh, :Θ, ipΘ)

    close!(dh)

    return dh
end
````

## Solver

`solve` sets up the material, interpolations, DOF handler and boundary conditions, and
then runs an incremental Newton-Raphson scheme. Before the first step the dilatation DOFs
are initialised to ``\Theta = 1`` (undeformed state), and the displacement and pressure
start at zero.

At each load step the load factor ``\lambda = \text{step}/\text{numSteps}`` scales the
gravity force. Newton iterations update the step increment `Δu` by solving
``\mathbf{K}\,\Delta\Delta\mathbf{u} = \mathbf{g}`` on the free DOFs until the residual
norm drops below `NEWTON_TOL`. After convergence, the nodal displacements are stored for
post-processing as `Point`s together with their magnitudes.

````julia
function solve(c1, c2, m1, m2, bulk, grid, load_time, numSteps, tissueDensity, gravityVector; NEWTON_TOL = 1.0e-8, NEWTON_MAXITER = 100)

    mp = Ogden(c1, c2, m1, m2, bulk)

    ipu = Lagrange{RefTetrahedron, 1}()^3
    ipp = DiscontinuousLagrange{RefTetrahedron, 0}()
    ipΘ = DiscontinuousLagrange{RefTetrahedron, 0}()

    dh = create_dofhandler(grid,  ipu, ipp, ipΘ)
    dbcs = create_bc(dh)
    cvu, cvp, cvΘ = create_values(ipu, ipp, ipΘ)

    nd = ndofs(dh)

    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)

    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)

    Tf = load_time
    Δt = Tf / numSteps

    # Initialize Θ DOFs to 1.0
    Θ_dof_range = dof_range(dh, :Θ)

    for cell in CellIterator(dh)
        gdofs = celldofs(cell)

        for d in gdofs[Θ_dof_range]
            un[d] = 1.0
        end
    end

    apply!(un, dbcs)
    u .= un

    # Store initial state
    u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))

    ux = getindex.(u_nodes, 1)
    uy = getindex.(u_nodes, 2)
    uz = getindex.(u_nodes, 3)

    disp_pts = [
        Point{3, Float64}((ux[j], uy[j], uz[j]))
        for j in eachindex(ux)
    ]

    UT[1] = disp_pts
    UT_mag[1] = norm.(disp_pts)
    ut_mag_max[1] = maximum(UT_mag[1])

    ρ = tissueDensity
    A = gravityVector

    for step in 1:numSteps

        t = step * Δt
        load_factor = step / numSteps

        println("\n=== Load step $step / $numSteps, t = $t, load_factor = $load_factor ===")

        Ferrite.update!(dbcs, t)

        Δu .= 0.0
        newton_itr = 0

        while true

            u .= un .+ Δu
            apply!(u, dbcs)

            Ksys = allocate_matrix(dh)
            g = zeros(nd)

            assemble_global!( Ksys, g, cvu, cvp, cvΘ, dh, mp, u, ρ, A, load_factor)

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

            ΔΔu[free] .= Ksys[free, free] \ g[free]

            α = 1.0
            Δu .-= α .* ΔΔu

            newton_itr += 1
        end

        un .= u

        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))

        ux = getindex.(u_nodes, 1)
        uy = getindex.(u_nodes, 2)
        uz = getindex.(u_nodes, 3)

        disp_pts = [
            Point{3, Float64}((ux[j], uy[j], uz[j]))
            for j in eachindex(ux)
        ]

        UT[step + 1] = disp_pts
        UT_mag[step + 1] = norm.(disp_pts)
        ut_mag_max[step + 1] = maximum(UT_mag[step + 1])
    end

    return UT, UT_mag, ut_mag_max
end
````

## Run the simulation

The function returns, for each of the `numSteps + 1` states (including the undeformed
one), the nodal displacement vectors, their magnitudes and the maximum magnitude.

````julia
UT, UT_mag, ut_mag_max = solve( c1, c2 , m1, m2, Kbulk, grid, load_time, numSteps, tissueDensity,  gravityVector)
````

## Visualization

The deformed configurations ``\mathbf{x} = \mathbf{X} + \mathbf{u}`` are built for all
steps, and fixed axis limits are chosen to enclose all of them. The boundary surface
`Fb` is plotted, coloured by displacement magnitude (mm), on a colour scale fixed to the
largest displacement over the whole load history. The slider steps through the load
increments. The figure opens at the final, fully loaded state.

````julia
numInc = length(UT)

scale = 1.0

VT = [
    V .+ scale .* UT[i]
    for i in 1:numInc
]

incRange = 0:1:(numInc - 1)

min_p = minp([minp(VT_i) for VT_i in VT])
max_p = maxp([maxp(VT_i) for VT_i in VT])

GLMakie.closeall()

fig_disp = Figure(size = (1000, 700))

stepStart = incRange[end]

ax3 = AxisGeom(
    fig_disp[1, 1],
    title = "Step: $stepStart",
    limits = (
        min_p[1],
        max_p[1],
        min_p[2],
        max_p[2],
        min_p[3],
        max_p[3],
    ),
)

hp = meshplot!(
    ax3,
    Fb,
    VT[stepStart + 1];
    strokewidth = 2,
    color = UT_mag[stepStart + 1],
    transparency = false,
    colormap = Reverse(:Spectral),
    colorrange = (0, maximum(ut_mag_max)),
)

Colorbar(
    fig_disp[1, 2],
    hp.plots[1],
    label = "Displacement magnitude [mm]",
)

hSlider = Slider(
    fig_disp[2, 1],
    range = incRange,
    startvalue = stepStart,
    linewidth = 30,
)

on(hSlider.value) do stepIndex
    i = stepIndex + 1

    hp[1] = GeometryBasics.Mesh(VT[i], Fb)
    hp.color = UT_mag[i]

    ax3.title = "Step: $stepIndex"
end

slidercontrol(hSlider, ax3)

display(GLMakie.Screen(), fig_disp)
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

