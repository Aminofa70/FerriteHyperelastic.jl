# Hyperelasticity: Assembly

For hyperelasticity the global residual and tangent depend on the current displacement, so they are
re-assembled in every Newton–Raphson iteration. The load (or prescribed displacement) is applied
gradually in load steps.

## Numerical integration

Element integrals are evaluated with Gauss quadrature on the reference element:

```math
\int_{\Omega_0^e} g(\mathbf{X}) \, dV \approx \sum_{q=1}^{n_q} g\big(\mathbf{X}(\boldsymbol{\xi}_q)\big)\, \det \mathbf{J}_0(\boldsymbol{\xi}_q)\, w_q ,
\qquad
\int_{\Gamma_0^{t,e}} g \, dA \approx \sum_{q_f} g\big(\mathbf{X}(\boldsymbol{\xi}_{q_f})\big)\, dA_{q_f} .
```

::: info
In Ferrite.jl:
- `CellValues` provides ``\mathbf{N}_i``, ``\nabla_0 \mathbf{N}_i`` and ``dV_q = \det\mathbf{J}_0\, w_q`` (`getdetJdV`).
- `FacetValues` provides the same on facets, plus the reference normal ``\mathbf{N}`` (`getnormal`).
:::

## Element residual and tangent

At each quadrature point: compute ``\mathbf{F}``, evaluate ``\mathbf{P}`` and ``\mathbb{A}`` from ``\Psi``,
then accumulate

```math
r^e_i \mathrel{+}= \nabla_0 \mathbf{N}_i : \mathbf{P}\; dV_q ,
\qquad
K^e_{ij} \mathrel{+}= \nabla_0 \mathbf{N}_i : \mathbb{A} : \nabla_0 \mathbf{N}_j \; dV_q ,
```

and on loaded facets

:::tabs

== Dead Load

```math
r^e_i \mathrel{-}= \mathbf{N}_i \cdot \bar{\mathbf{T}}\; dA_q
```

== Follower Load

```math
r^e_i \mathrel{-}= \mathbf{N}_i \cdot \mathbf{T}(\mathbf{F})\; dA_q ,
\qquad
K^e_{ij} \mathrel{+}= K^{e,\text{load}}_{ij}\big|_q
```

with ``\mathbf{T}(\mathbf{F})`` and ``K^{e,\text{load}}`` from the [shape functions page](shape_functions.md).

:::

## Global assembly

```math
\mathbf{K}(\mathbf{u}) = \mathop{\mathsf{A}}_{e=1}^{n_{el}} \mathbf{K}^e,
\qquad
\mathbf{r}(\mathbf{u}) = \mathop{\mathsf{A}}_{e=1}^{n_{el}} \mathbf{r}^e ,
```

where ``\mathsf{A}`` adds each element contribution at the global dof numbers of the element (`celldofs`).

## Newton–Raphson solution with load stepping

For each load step ``n`` (load factor ``t_n \in [0, 1]``):

1. Update the prescribed displacements and loads to ``t_n``.
2. Iterate until convergence:
   - assemble ``\mathbf{K}(\mathbf{u}^k)`` and ``\mathbf{r}(\mathbf{u}^k)``;
   - stop if ``\lVert \mathbf{r}_{\text{free}} \rVert <`` tolerance (residual on the free dofs);
   - set the constrained rows/columns to zero (homogeneous Dirichlet conditions for the increment);
   - solve ``\mathbf{K}\, \Delta\mathbf{u} = -\mathbf{r}``;
   - update ``\mathbf{u}^{k+1} = \mathbf{u}^{k} + \Delta\mathbf{u}``.

::: info
The linear system is solved with a sparse direct solver (`K \ r` in Julia).
:::

## Ferrite.jl implementation

```julia
function assemble_global!(K, r, cellvalues, dh, material, u)
    n = ndofs_per_cell(dh)
    ke = zeros(n, n)
    re = zeros(n)
    assembler = start_assemble(K, r)
    for cell in CellIterator(dh)
        reinit!(cellvalues, cell)
        fill!(ke, 0.0); fill!(re, 0.0)
        ue = u[celldofs(cell)]
        for q in 1:getnquadpoints(cellvalues)
            dV = getdetJdV(cellvalues, q)
            F = one(Tensor{2, 3}) + function_gradient(cellvalues, q, ue)
            ∂²Ψ∂F², P = Tensors.hessian(y -> Ψ(y, material), F, :all)   # A and P
            for i in 1:n
                ∇Ni = shape_gradient(cellvalues, q, i)
                re[i] += (∇Ni ⊡ P) * dV
                for j in 1:n
                    ∇Nj = shape_gradient(cellvalues, q, j)
                    ke[i, j] += (∇Ni ⊡ ∂²Ψ∂F² ⊡ ∇Nj) * dV
                end
            end
        end
        # loaded facets: subtract ∫ Nᵢ·T dA from re (and add the load stiffness for follower loads)
        assemble!(assembler, celldofs(cell), ke, re)
    end
end

for t in load_steps
    Ferrite.update!(ch, t)          # prescribed displacements at this load factor
    apply!(u, ch)
    while true
        assemble_global!(K, r, cellvalues, dh, material, u)
        norm(r[Ferrite.free_dofs(ch)]) < tol && break
        apply_zero!(K, r, ch)
        Δu = -(K \ r)
        apply_zero!(Δu, ch)
        u .+= Δu
    end
end
```
