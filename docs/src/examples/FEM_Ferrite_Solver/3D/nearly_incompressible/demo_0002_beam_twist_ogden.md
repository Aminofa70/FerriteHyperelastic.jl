# Twisting a nearly incompressible Ogden beam (three-field formulation)

This example applies a full 360° twist to a rectangular beam made of a **nearly incompressible
two-term Ogden** material. One end of the beam is clamped, while the opposite end face is rotated
rigidly about the beam axis (the ``y``-axis). The large rotations and the near incompressibility make this a
demanding benchmark (similar to the GIBBON beam-twist demo).

- **Geometry / mesh:** a ``10 \times 40 \times 10`` beam meshed with ``5 \times 20 \times 5`` trilinear hexahedra.
- **Formulation:** three-field Hu–Washizu formulation with displacement ``\mathbf{u}`` (Q1),
  pressure ``p`` (P0) and volume dilatation ``\Theta`` (P0), which avoids volumetric locking.
- **Constitutive model:** Ogden strain energy written in principal stretches. Because the derivatives of
  eigenvalues are not smooth at repeated eigenvalues (e.g. in the undeformed state), the stress is
  obtained exactly by automatic differentiation and the tangent by automatic differentiation at a
  slightly perturbed deformation gradient (see the material section).
- **Solver:** incremental loading (25 steps) with full Newton–Raphson iterations.

The output is an interactive figure with the deformed beam coloured by displacement magnitude and the
reaction torque about the beam axis versus the load factor.

## Packages

````julia
using FerriteHyperelastic
using FerriteHyperelastic.Comodo
using FerriteHyperelastic.GLMakie
using FerriteHyperelastic.GLMakie.Colors
using FerriteHyperelastic.GeometryBasics
using FerriteHyperelastic.Statistics
using FerriteHyperelastic.ComodoFerrite
using FerriteHyperelastic.Ferrite
using FerriteHyperelastic.SparseArrays
using FerriteHyperelastic.BlockArrays
using FerriteHyperelastic.LinearAlgebra
using Random
````

Activate the GLMakie backend and close any windows left over from a previous run.

````julia
GLMakie.activate!()
GLMakie.closeall()
````

## Mesh

`create_grid` generates a box ``[0, L_x] \times [0, L_y] \times [0, L_z]`` of 8-node (linear) hexahedra.
Ferrite attaches the boundary facet sets `"left"`/`"right"` (``x = 0``/``x = L_x``),
`"front"`/`"back"` (``y = 0``/``y = L_y``) and `"bottom"`/`"top"` (``z = 0``/``z = L_z``).

````julia
function create_grid(Lx, Ly, Lz, nx, ny, nz)
    left = Ferrite.Vec(0.0, 0.0, 0.0)
    right = Ferrite.Vec(Lx, Ly, Lz)
    grid = generate_grid(Hexahedron, (nx, ny, nz), left, right)
    return grid
end
````

The beam is 40 long in the ``y``-direction with a ``10 \times 10`` cross-section.

````julia
Lx, Ly, Lz = 10.0, 40.0, 10.0
nx, ny, nz = 5, 20, 5
grid = create_grid(Lx, Ly, Lz, nx, ny, nz)
````

## Material and loading parameters

A two-term Ogden model with ``c_1 = c_2`` and exponents ``m_1 = 8``, ``m_2 = -8`` is used. The bulk
modulus is set to ``K = 100\,c_1``, which makes the material nearly incompressible.

````julia
c1 = 1e-3
m1 = 8
c2 = c1
m2 = -m1
k_factor = 1e2  #Bulk modulus factor
k = c1*k_factor #Bulk modulus
````

The load factor scales the twist angle; `load_factor = 1.0` corresponds to one full revolution, applied
in `numSteps` increments.

````julia
load_factor = 1.0      # 1.0 = full 360 degree twist
numSteps = 25
````

## Prescribed twist

The twisted end face is rotated rigidly in the ``x``–``z`` plane by the angle ``\theta = 2\pi t`` about
the beam axis through the centre ``(c_x, c_z) = (L_x/2, L_z/2)``:

```math
\begin{bmatrix} x' \\ z' \end{bmatrix} =
\begin{bmatrix} c_x \\ c_z \end{bmatrix} +
\begin{bmatrix} \cos\theta & \sin\theta \\ -\sin\theta & \cos\theta \end{bmatrix}
\begin{bmatrix} x - c_x \\ z - c_z \end{bmatrix} .
```

`rotation_front` returns the corresponding displacement ``(x' - x,\ 0,\ z' - z)``; the axial displacement is
zero. Note that `Lx` and `Lz` are keyword arguments with default 10.0, matching the beam used here.

````julia
function rotation_front(X, t; Lx = 10.0, Lz = 10.0)
    θ = 2π * t  # full 360° twist, like the GIBBON demo
    cx, cz = Lx / 2, Lz / 2
    x, y, z = X
    x_new = cx + (x - cx) * cos(θ) + (z - cz) * sin(θ)
    z_new = cz - (x - cx) * sin(θ) + (z - cz) * cos(θ)
    return Ferrite.Vec{3}((x_new - x, 0.0, z_new - z))
end
````

## Boundary conditions

The `"back"` face (``y = L_y``) is fully clamped and the `"front"` face (``y = 0``) follows the
prescribed rigid rotation, with the pseudo-time ``t`` acting as the load factor.

````julia
function create_bc(dh)
    ch = Ferrite.ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "back"), (x, t) -> [0.0, 0.0, 0.0], [1, 2, 3]))
    add!(ch, Dirichlet(:u, getfacetset(dh.grid, "front"), (x, t) -> rotation_front(x, t), [1, 2, 3]))
    Ferrite.close!(ch)
    Ferrite.update!(ch, 0.0)
    return ch
end
````

## Material model

The strain energy combines an isochoric Ogden part in terms of the modified principal stretches
``\tilde\lambda_a = J^{-1/3}\lambda_a`` (with ``\lambda_a^2`` the eigenvalues of
``\mathbf{C} = \mathbf{F}^T\mathbf{F}``), a volumetric part in the independent dilatation ``\Theta``, and a
coupling term that enforces ``J = \Theta`` weakly through the pressure ``p``:

```math
\Psi(\mathbf{F}, \Theta, p) = \sum_{k=1}^{2} \frac{c_k}{m_k^2}
  \left(\tilde\lambda_1^{m_k} + \tilde\lambda_2^{m_k} + \tilde\lambda_3^{m_k} - 3\right)
  + \frac{K}{2}(\ln\Theta)^2 + p\,(J - \Theta) .
```

The struct stores the Ogden constants ``c_1, c_2, m_1, m_2`` and the bulk modulus ``K``.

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

### Strain-energy function

`Ψ` implements the energy above. Inadmissible states (non-positive ``\Theta``, ``J`` or stretches, or
non-finite values) return a large penalty value `1.0e30` instead of throwing an error.

````julia
function Ψ(F_arg, Θ, p_field, mp::Ogden)

    c1, c2, m1, m2, K = mp.c1, mp.c2, mp.m1, mp.m2, mp.K

    if Θ <= 0.0 || !isfinite(Θ) || !isfinite(p_field)
        return 1.0e30
    end

    C = tdot(F_arg)
    Cmat = Matrix(C)

    eigC = eigvals(Symmetric(Cmat))

    # Check before sqrt.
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

## Element assembly

The element residual has one block per field,

```math
R_u = \int_{\Omega_0} \nabla N_i : \mathbf{P}\, \mathrm{d}V, \qquad
R_p = \int_{\Omega_0} N^p_i (J - \Theta)\, \mathrm{d}V, \qquad
R_\Theta = \int_{\Omega_0} N^\Theta_i \left(U'(\Theta) - p\right) \mathrm{d}V,
```

with ``U(\Theta) = \tfrac{K}{2}(\ln\Theta)^2``. The tangent contains ``K_{uu}``, the symmetric coupling
``K_{up} = K_{pu}^T`` from ``\delta J = J\,\mathbf{F}^{-T} : \nabla N_i``, the coupling
``K_{p\Theta} = K_{\Theta p}^T = -\int N^p N^\Theta \mathrm{d}V`` and ``K_{\Theta\Theta}`` from ``U''(\Theta)``;
``K_{pp}`` is zero. If the constitutive response or ``\mathbf{F}`` becomes non-finite, diagnostic information
is printed and the computation stops.

````julia
function assemble_element!(Ke, fe, cell, cvu, cvp, cvΘ,mp, ue, pe, Θe)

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

        # Current state at quadrature point
        ∇u = function_gradient(cvu, qp, ue)
        F_qp = one(∇u) + ∇u
        p̂ = function_value(cvp, qp, pe)
        Θ̂ = function_value(cvΘ, qp, Θe)

        # Constitutive evaluation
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
        # Block 1 — u-equation (equilibrium)
        # Rᵤ[i] = ∫ ∇Nᵢ : P dV,  P = ∂Ψ/∂F
        for i in 1:nu
            ∇Nᵢ = shape_gradient(cvu, qp, i)

            # Residual
            fe[BlockIndex((1,), (i,))] += (∇Nᵢ ⊡ ∂Ψ∂F) * dΩ

            # Kuu — material + geometric stiffness
            for j in 1:nu
                ∇Nⱼ = shape_gradient(cvu, qp, j)
                Ke[BlockIndex((1, 1), (i, j))] += (∇Nᵢ ⊡ ∂²Ψ∂F² ⊡ ∇Nⱼ) * dΩ
            end

            # δJ_i = J F⁻ᵀ : ∇Nᵢ  (variation of det F)
            δJ_i = J * tr(Finv ⋅ ∇Nᵢ)

            # Kup & Kpu — symmetric coupling
            for j in 1:np
                Nⱼᵖ = shape_value(cvp, qp, j)
                Ke[BlockIndex((1, 2), (i, j))] += δJ_i * Nⱼᵖ * dΩ
                Ke[BlockIndex((2, 1), (j, i))] += δJ_i * Nⱼᵖ * dΩ
            end
        end

        # Block 2 — p-equation (constraint J = Θ)
        # Rₚ[i] = ∫ Nᵢᵖ (J − Θ) dV
        for i in 1:np
            Nᵢᵖ = shape_value(cvp, qp, i)

            # Residual
            fe[BlockIndex((2,), (i,))] += Nᵢᵖ * (J - Θ̂) * dΩ

            # KpΘ — off-diagonal coupling
            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)
                Ke[BlockIndex((2, 3), (i, j))] -= Nᵢᵖ * NⱼΘ * dΩ
            end
        end

        # Block 3 — Θ-equation (volumetric constitutive)
        # RΘ[i] = ∫ NᵢΘ (U'(Θ) − p) dV
        # KΘΘ uses U''(Θ) = K(1 − ln Θ)/Θ²
        for i in 1:nΘ
            NᵢΘ = shape_value(cvΘ, qp, i)

            # Residual
            fe[BlockIndex((3,), (i,))] += NᵢΘ * ∂Ψ∂Θ * dΩ

            # KΘΘ — volumetric tangent
            for j in 1:nΘ
                NⱼΘ = shape_value(cvΘ, qp, j)
                Ke[BlockIndex((3, 3), (i, j))] += NᵢΘ * ∂²Ψ∂Θ² * NⱼΘ * dΩ
            end

            # KΘp — (= KpΘᵀ)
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

For each cell the global DOFs are split into displacement, pressure and dilatation parts (in that
order), the element contributions are computed and added to the global sparse matrix and residual.

````julia
function assemble_global!(K::SparseMatrixCSC, f, cvu, cvp, cvΘ, dh, mp, w)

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

        assemble_element!(ke, fe, cell, cvu, cvp, cvΘ, mp, ue, pe, Θe)

        assemble!(assembler, global_dofs, ke, fe)
    end
    return
end
````

## Finite element setup

All fields are integrated with a ``2 \times 2 \times 2`` Gauss rule; the DOF handler holds `:u`, `:p` and `:Θ`.

````julia
function create_values(ipu, ipp, ipΘ)
    qr = QuadratureRule{RefHexahedron}(2)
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

## Reaction torque

`get_front_nodes` collects the nodes of the twisted `"front"` face (``y = 0``). `compute_front_torque_y` evaluates the assembled
residual at these nodes (where it equals the reaction forces) and sums the torque about the beam axis,

```math
M_y = \sum_{\text{nodes}} \left( r_z F_x - r_x F_z \right), \qquad r_x = x - c_x,\ r_z = z - c_z ,
```

where ``x = X + u_x`` and ``z = Z + u_z`` are the current (deformed) nodal coordinates. Using the current
position as the lever arm is essential here: the twisted face rotates by up to 360°, so the reference
coordinates would give a wrong, oscillating torque. ``M_y`` is the ``y``-component of
``\mathbf{r}\times\mathbf{F}``, so it is positive for the positive (right-handed) rotation about ``+y`` applied
by `rotation_front`.

In Ferrite's `generate_grid` the `"front"` facet set lies at ``y = 0`` (where the rotation is prescribed)
and `"back"` at ``y = L_y`` (clamped), so the torque is measured at the end where the twist is applied.

````julia
function get_front_nodes(grid)
    nodes = getnodes(grid)
    return [i for i in eachindex(nodes) if nodes[i].x[2] ≈ 0.0]
end

function compute_front_torque_y(dh, grid, residual, u, front_nodes, Lx, Lz)
    f_nodes = vec(evaluate_at_grid_nodes(dh, residual, :u))
    u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))
    nodes = getnodes(grid)

    cx = Lx / 2
    cz = Lz / 2

    My = 0.0

    for node in front_nodes
        x = nodes[node].x + u_nodes[node]  # current position

        rx = x[1] - cx
        rz = x[3] - cz

        Fx = f_nodes[node][1]
        Fz = f_nodes[node][3]

        My += rz * Fx - rx * Fz  # y-component of r × F
    end

    return My
end
````

## Nonlinear solver

`solve` sets up the Q1/P0/P0 discretisation, initialises the dilatation DOFs to ``\Theta = 1``, and applies
the twist in `numSteps` increments of the load factor. Each increment is solved with Newton–Raphson
iterations on the free DOFs until the residual norm is below `NEWTON_TOL`. After convergence the residual
is re-assembled to compute the reaction torque, and the nodal displacements are stored for plotting.

````julia
function solve( c1, c2, m1, m2, bulk, grid, load_factor, numSteps; NEWTON_TOL = 1.0e-8, NEWTON_MAXITER = 100)

    # Material
    mp = Ogden(c1, c2, m1, m2, bulk)

    # Interpolations: Q1/P0/P0
    ipu = Lagrange{RefHexahedron, 1}()^3
    ipp = DiscontinuousLagrange{RefHexahedron, 0}()
    ipΘ = DiscontinuousLagrange{RefHexahedron, 0}()

    # FE setup
    dh = create_dofhandler(grid, ipu, ipp, ipΘ)
    dbcs = create_bc(dh)
    cvu, cvp, cvΘ = create_values(ipu, ipp, ipΘ)

    dbcs = create_bc(dh)
    nd = ndofs(dh)

    # Front nodes for torque
    front_nodes = get_front_nodes(grid)

    # Storage for visualization
    UT = Vector{Vector{Point{3, Float64}}}(undef, numSteps + 1)
    UT_mag = Vector{Vector{Float64}}(undef, numSteps + 1)
    ut_mag_max = zeros(Float64, numSteps + 1)

    # Storage for torque plot
    My_time = zeros(Float64, numSteps + 1)
    My_front = zeros(Float64, numSteps + 1)

    # Solution vectors
    un = zeros(nd)
    u = zeros(nd)
    Δu = zeros(nd)
    ΔΔu = zeros(nd)

    # Time/load parameters
    Tf = load_factor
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
        Point{3, Float64}([ux[j], uy[j], uz[j]])
        for j in eachindex(ux)
    ]

    UT[1] = disp_pts
    UT_mag[1] = norm.(disp_pts)
    ut_mag_max[1] = maximum(UT_mag[1])

    My_time[1] = 0.0
    My_front[1] = 0.0

    # Load stepping with Newton–Raphson iterations
    for step in 1:numSteps

        t = step * Δt
        My_time[step + 1] = t

        println("\n=== Time step $step / $numSteps,  t = $t ===")

        Ferrite.update!(dbcs, t)

        Δu .= 0.0
        newton_itr = 0

        while true

            u .= un .+ Δu
            apply!(u, dbcs)

            # Fresh system every Newton iteration
            Ksys = allocate_matrix(dh)
            g = zeros(nd)

            assemble_global!(Ksys, g,cvu, cvp, cvΘ,dh, mp, u)

            normg = norm(g[Ferrite.free_dofs(dbcs)])

            if normg < NEWTON_TOL
                println("  Converged in $newton_itr iterations  (‖g‖ = $normg)")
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

            # Optional damping. Keep 1.0 for full Newton.
            α = 1.0
            Δu .-= α .* ΔΔu

            newton_itr += 1
        end

        # Accept converged solution
        un .= u

        # Reaction torque from a freshly assembled residual (no constraints applied),
        # evaluated at the twisted face (y = 0)
        K_react = allocate_matrix(dh)
        g_react = zeros(nd)

        assemble_global!(K_react,g_react,cvu, cvp, cvΘ,dh, mp, u)

        My_front[step + 1] = compute_front_torque_y(dh, grid, g_react, u, front_nodes, Lx, Lz)

        println("  My_front = ", My_front[step + 1])

        # Post-processing displacement
        u_nodes = vec(evaluate_at_grid_nodes(dh, u, :u))
        ux = getindex.(u_nodes, 1)
        uy = getindex.(u_nodes, 2)
        uz = getindex.(u_nodes, 3)

        disp_pts = [
            Point{3, Float64}([ux[j], uy[j], uz[j]])
            for j in eachindex(ux)
        ]

        UT[step + 1] = disp_pts
        UT_mag[step + 1] = norm.(disp_pts)
        ut_mag_max[step + 1] = maximum(UT_mag[step + 1])
    end

    return UT, UT_mag, ut_mag_max, My_time, My_front
end
````

## Run the simulation

The load parameters are (re)defined and the problem is solved. Afterwards the Ferrite grid is converted
to Comodo's format to obtain the nodal coordinates `V` and boundary faces `Fb` for plotting.

````julia
load_factor = 1.0
numSteps = 25

UT, UT_mag, ut_mag_max, time_curve, My = solve( c1, c2, m1, m2, k,grid, load_factor, numSteps)

E , V, F, Fb, CFb_type   = FerriteToComodo(grid)

numInc = length(UT)
````

## Visualisation

Build the deformed node coordinates for every increment (`scale` amplifies the displacements if
desired) and compute axis limits that contain all deformed configurations.

````julia
scale = 1.0
VT = [V .+ scale .* UT[i] for i in 1:(numSteps + 1)]
incRange = 0:1:(numInc - 1)

min_p = minp([minp(V) for V in VT])
max_p = maxp([maxp(V) for V in VT])
````

The left panel shows the deformed beam coloured by displacement magnitude, the right panel the reaction
torque versus the load factor (twist angle divided by 360°). The slider steps through the increments and moves the
marker on the torque curve; the figure starts at the final, fully twisted state.

````julia
fig = Figure(size=(1100,500))
stepStart = incRange[end]
ax1 = AxisGeom(fig[1, 1], title = "Step: $stepStart", limits=(min_p[1], max_p[1], min_p[2], max_p[2], min_p[3], max_p[3]))
hp1 = meshplot!(ax1, Fb, VT[end]; strokewidth=2, color=UT_mag[end], transparency=false, colormap = Reverse(:Spectral),colorrange=(0,maximum(ut_mag_max)))
Colorbar(fig[1, 2],hp1.plots[1],label = "Displacement magnitude [mm]")

ax2 = Axis(fig[1, 3], title = "Step: $stepStart", xlabel="Load factor (twist angle / 360°)", ylabel="Reaction torque [Nmm]")
lines!(ax2, time_curve, My, color=:red, linewidth=3)
hp2 = scatter!(ax2, Point{2,Float64}(time_curve[stepStart+1], My[stepStart+1]), markersize=15, color=:red)

hSlider = Slider(fig[2, :], range = incRange, startvalue = stepStart,linewidth=30)
on(hSlider.value) do stepIndex
    hp1[1] = GeometryBasics.Mesh(VT[stepIndex+1],Fb)
    hp1.color = UT_mag[stepIndex+1]

    hp2[1] = Point{2,Float64}(time_curve[stepIndex+1], My[stepIndex+1])

    ax1.title = "Step: $stepIndex"
    ax2.title = "Step: $stepIndex"
end

slidercontrol(hSlider,ax1)

screen = display(GLMakie.Screen(), fig)
GLMakie.set_title!(screen, "FerriteHyperelastic example")
````

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

