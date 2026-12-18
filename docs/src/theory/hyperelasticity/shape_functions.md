# Hyperelasticity: Shape Functions

In the Total Lagrangian formulation the shape functions are defined on the **reference** configuration
``\Omega_0``. Their gradients are taken with respect to ``\mathbf{X}`` and do not change during the
deformation, so they are computed once per element.

## Scalar shape functions and isoparametric mapping

The same Lagrange shape functions as in [linear elasticity](../linear_elasticity/shape_functions.md) are used:

```math
\mathbf{X}(\boldsymbol{\xi}) = \sum_{a=1}^{n_e} N_a(\boldsymbol{\xi})\, \mathbf{X}_a,
\qquad
\mathbf{J}_0 = \frac{\partial \mathbf{X}}{\partial \boldsymbol{\xi}},
\qquad
\nabla_0 N_a = \mathbf{J}_0^{-\top} \nabla_{\boldsymbol{\xi}} N_a .
```

## Displacement interpolation

With vector-valued shape functions ``\mathbf{N}_i = N_a\, \mathbf{e}_k`` (one per degree of freedom
``i = (a, k)``), the displacement and the test function are

```math
\mathbf{u}^h = \sum_{i=1}^{n_{\text{dof}}} \mathbf{N}_i\, u_i,
\qquad
\delta\mathbf{u}^h = \sum_{i=1}^{n_{\text{dof}}} \mathbf{N}_i\, \delta u_i .
```

::: info
- ``u_i``: scalar nodal degrees of freedom of the element
- ``\nabla_0 \mathbf{N}_i``: second-order tensor, `shape_gradient(cellvalues, q_point, i)` in Ferrite
:::

## Discrete kinematics

The deformation gradient at a quadrature point follows from the nodal displacements:

```math
\mathbf{F}^h = \mathbf{I} + \nabla_0 \mathbf{u}^h = \mathbf{I} + \sum_{i} u_i\, \nabla_0 \mathbf{N}_i ,
```

which Ferrite computes with `function_gradient(cellvalues, q_point, ue)`. From ``\mathbf{F}^h`` the stress
``\mathbf{P}`` and the tangent ``\mathbb{A}`` are evaluated with the material model.

## Discrete residual

Choosing ``\delta\mathbf{u} = \mathbf{N}_i`` in the [weak form](weak_form.md) gives the element residual vector

```math
r^e_i = \int_{\Omega_0^e} \nabla_0 \mathbf{N}_i : \mathbf{P} \, dV
- \int_{\Omega_0^e} \mathbf{N}_i \cdot \mathbf{B}_0 \, dV
- \int_{\Gamma_0^{t,e}} \mathbf{N}_i \cdot \mathbf{T} \, dA .
```

:::tabs

== Dead Load

```math
\mathbf{T} = \bar{\mathbf{T}}
```

== Follower Load

```math
\mathbf{T} = \bar{\mathbf{t}}\; J \sqrt{\mathbf{N} \cdot \mathbf{C}^{-1} \mathbf{N}}
\qquad \text{or} \qquad
\mathbf{T} = -p\, J\, \mathbf{F}^{-\top} \mathbf{N}
```

:::

## Discrete tangent stiffness

Choosing ``\Delta\mathbf{u} = \mathbf{N}_j`` in the linearization gives the element tangent matrix

```math
K^e_{ij} = \int_{\Omega_0^e} \nabla_0 \mathbf{N}_i : \mathbb{A} : \nabla_0 \mathbf{N}_j \, dV
+ K^{e,\text{load}}_{ij} .
```

:::tabs

== Dead Load

```math
K^{e,\text{load}}_{ij} = 0
```

== Follower Load

With ``D\left(J\,\mathbf{F}^{-\top}\right)[\mathbf{N}_j] = J \left[ \left(\mathbf{F}^{-\top} : \nabla_0 \mathbf{N}_j\right) \mathbf{F}^{-\top} - \mathbf{F}^{-\top} \left(\nabla_0 \mathbf{N}_j\right)^{\top} \mathbf{F}^{-\top} \right]``:

Pressure:

```math
K^{e,\text{load}}_{ij} = \int_{\Gamma_0^{t,e}} p\; \mathbf{N}_i \cdot \left( D\left(J\,\mathbf{F}^{-\top}\right)[\mathbf{N}_j]\; \mathbf{N} \right) dA
```

Traction per unit current area:

```math
K^{e,\text{load}}_{ij} = -\int_{\Gamma_0^{t,e}} \left(\bar{\mathbf{t}} \cdot \mathbf{N}_i\right)\; \mathbf{n} \cdot \left( D\left(J\,\mathbf{F}^{-\top}\right)[\mathbf{N}_j]\; \mathbf{N} \right) dA
```

:::

The element residuals and tangents are combined into the global Newton system in the [assembly](assembly.md) step.
