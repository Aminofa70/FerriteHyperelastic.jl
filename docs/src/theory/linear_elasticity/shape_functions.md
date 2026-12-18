# Linear Elasticity: Shape Functions

The domain is divided into elements ``\Omega^e``, and inside each element the displacement and the test
function are interpolated from nodal values with shape functions.

## Scalar shape functions

Each node ``a`` of an element carries a scalar shape function ``N_a(\boldsymbol{\xi})``, defined on the
reference element with local coordinates ``\boldsymbol{\xi}``. Lagrange shape functions satisfy

```math
N_a(\boldsymbol{\xi}_b) = \delta_{ab}, \qquad \sum_{a=1}^{n_e} N_a(\boldsymbol{\xi}) = 1 .
```

:::tabs

== Quadrilateral (Q1)

```math
N_a(\xi, \eta) = \frac{1}{4}\left(1 + \xi_a \xi\right)\left(1 + \eta_a \eta\right), \qquad a = 1, \dots, 4
```

== Hexahedron (Q1)

```math
N_a(\xi, \eta, \zeta) = \frac{1}{8}\left(1 + \xi_a \xi\right)\left(1 + \eta_a \eta\right)\left(1 + \zeta_a \zeta\right), \qquad a = 1, \dots, 8
```

:::

where ``(\xi_a, \eta_a, \zeta_a) \in \{-1, 1\}`` are the local coordinates of node ``a``.

## Isoparametric mapping

The same shape functions map the reference element to the physical element:

```math
\mathbf{x}(\boldsymbol{\xi}) = \sum_{a=1}^{n_e} N_a(\boldsymbol{\xi})\, \mathbf{x}_a,
\qquad
\mathbf{J} = \frac{\partial \mathbf{x}}{\partial \boldsymbol{\xi}},
\qquad
\nabla N_a = \mathbf{J}^{-\top} \nabla_{\boldsymbol{\xi}} N_a .
```

## Displacement interpolation

The displacement and the test function are interpolated with the same functions (Galerkin method):

```math
\mathbf{u}^h = \sum_{a=1}^{n_e} N_a\, \mathbf{u}_a,
\qquad
\delta\mathbf{u}^h = \sum_{a=1}^{n_e} N_a\, \delta\mathbf{u}_a .
```

::: info
- ``\mathbf{u}_a``: nodal displacement of node ``a``
- ``n_e``: number of nodes of element ``e``
- ``N_a``: scalar shape function of node ``a``
:::

## Vector-valued shape functions

Ferrite.jl works with vector-valued shape functions, one per degree of freedom. For node ``a`` and
direction ``k``,

```math
\mathbf{N}_i = N_a\, \mathbf{e}_k, \qquad i = (a, k),
\qquad
\mathbf{u}^h = \sum_{i=1}^{n_{\text{dof}}} \mathbf{N}_i\, u_i ,
```

with ``u_i`` the scalar degrees of freedom of the element. The strain of a single shape function is

```math
\boldsymbol{\varepsilon}(\mathbf{N}_i) = \nabla^{s} \mathbf{N}_i = \frac{1}{2}\left(\nabla \mathbf{N}_i + (\nabla \mathbf{N}_i)^\top\right),
```

which Ferrite returns as `shape_symmetric_gradient(cellvalues, q_point, i)`.

## Discrete equations

Inserting the interpolation into the [weak form](weak_form.md) and requiring it to hold for every
``\delta u_i`` gives, for each element,

```math
\mathbf{K}^e \mathbf{u}^e = \mathbf{f}^e ,
```

```math
K^e_{ij} = \int_{\Omega^e} \boldsymbol{\varepsilon}(\mathbf{N}_i) : \mathbb{C} : \boldsymbol{\varepsilon}(\mathbf{N}_j) \, d\Omega,
\qquad
f^e_i = \int_{\Omega^e} \mathbf{N}_i \cdot \mathbf{b} \, d\Omega + \int_{\Gamma_t^e} \mathbf{N}_i \cdot \bar{\mathbf{t}} \, d\Gamma .
```

The element contributions are combined into the global system in the [assembly](assembly.md) step.
