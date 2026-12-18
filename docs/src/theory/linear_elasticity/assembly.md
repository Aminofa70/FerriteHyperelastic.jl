# Linear Elasticity: Assembly

Assembly evaluates the element integrals with numerical quadrature, adds the element contributions into
the global stiffness matrix and load vector, applies the Dirichlet boundary conditions and solves the
linear system.

## Numerical integration

Element integrals are evaluated with Gauss quadrature on the reference element:

```math
\int_{\Omega^e} g(\mathbf{x}) \, d\Omega \approx \sum_{q=1}^{n_q} g\big(\mathbf{x}(\boldsymbol{\xi}_q)\big)\, \det \mathbf{J}(\boldsymbol{\xi}_q)\, w_q ,
```

where ``\boldsymbol{\xi}_q`` and ``w_q`` are the quadrature points and weights. Surface integrals over
element facets on ``\Gamma_t`` are evaluated in the same way with a facet quadrature rule.

::: info
In Ferrite.jl:
- `CellValues` evaluates ``N_i``, ``\nabla N_i`` and ``\det\mathbf{J}\,w_q`` (`getdetJdV`) at the quadrature points of a cell.
- `FacetValues` does the same on a facet, for the traction integral.
:::

## Element stiffness and load vector

```math
K^e_{ij} \approx \sum_{q} \boldsymbol{\varepsilon}(\mathbf{N}_i) : \mathbb{C} : \boldsymbol{\varepsilon}(\mathbf{N}_j)\, d\Omega_q,
\qquad
f^e_i \approx \sum_{q} \mathbf{N}_i \cdot \mathbf{b}\, d\Omega_q + \sum_{q_f} \mathbf{N}_i \cdot \bar{\mathbf{t}}\, d\Gamma_{q_f} .
```

## Global assembly

Each element degree of freedom has a global number (the element's dof map, `celldofs` in Ferrite).
The global system is the sum of all element contributions placed at these global positions:

```math
\mathbf{K} = \mathop{\mathsf{A}}_{e=1}^{n_{el}} \mathbf{K}^e,
\qquad
\mathbf{f} = \mathop{\mathsf{A}}_{e=1}^{n_{el}} \mathbf{f}^e ,
```

where ``\mathsf{A}`` denotes the assembly operator (scatter-add by dof map).

## Dirichlet boundary conditions and solution

The prescribed displacements ``\bar{\mathbf{u}}`` are imposed on the global system, which is then solved:

```math
\mathbf{K}\,\mathbf{u} = \mathbf{f} .
```

## Ferrite.jl implementation

```julia
function assemble_global!(K, f, cellvalues, dh, C)
    n = ndofs_per_cell(dh)
    ke = zeros(n, n)
    fe = zeros(n)
    assembler = start_assemble(K, f)
    for cell in CellIterator(dh)
        reinit!(cellvalues, cell)
        fill!(ke, 0.0); fill!(fe, 0.0)
        for q in 1:getnquadpoints(cellvalues)
            dΩ = getdetJdV(cellvalues, q)
            for i in 1:n
                εi = shape_symmetric_gradient(cellvalues, q, i)
                for j in 1:n
                    εj = shape_symmetric_gradient(cellvalues, q, j)
                    ke[i, j] += (εi ⊡ C ⊡ εj) * dΩ
                end
            end
        end
        assemble!(assembler, celldofs(cell), ke, fe)
    end
    return K, f
end

K = allocate_matrix(dh)
f = zeros(ndofs(dh))
assemble_global!(K, f, cellvalues, dh, C)
# add traction contributions to f with FacetValues
apply!(K, f, ch)   # impose u = ū (ConstraintHandler ch)
u = K \ f
```
