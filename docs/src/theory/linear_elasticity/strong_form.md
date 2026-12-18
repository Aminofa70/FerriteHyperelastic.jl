# Linear Elasticity: Strong Form

The strong form is the boundary value problem stated pointwise: the equilibrium equation must hold at
every point of the body, together with the constitutive law, the kinematics and the boundary conditions.

## Equilibrium equation

For a body occupying the domain ``\Omega`` with boundary ``\Gamma``, static equilibrium of every material
point requires

```math
\begin{equation}
\nabla \cdot \boldsymbol{\sigma} + \mathbf{b} = \mathbf{0} \quad \text{in } \Omega
\end{equation}
```

or, in index notation,

```math
\frac{\partial \sigma_{ij}}{\partial x_j} + b_i = 0 .
```

::: info
- ``\boldsymbol{\sigma}``: Cauchy stress tensor (symmetric, ``\boldsymbol{\sigma} = \boldsymbol{\sigma}^\top``)
- ``\mathbf{b}``: body force per unit volume (e.g. gravity, ``\mathbf{b} = \rho\,\mathbf{g}``)
:::

## Kinematics

Under the small-strain assumption the strain is the symmetric part of the displacement gradient:

```math
\boldsymbol{\varepsilon}(\mathbf{u}) = \nabla^{s} \mathbf{u}
= \frac{1}{2}\left(\nabla \mathbf{u} + (\nabla \mathbf{u})^\top\right),
\qquad
\varepsilon_{ij} = \frac{1}{2}\left(\frac{\partial u_i}{\partial x_j} + \frac{\partial u_j}{\partial x_i}\right).
```

## Constitutive law

For an isotropic linear elastic material (Hooke's law),

```math
\boldsymbol{\sigma} = \mathbb{C} : \boldsymbol{\varepsilon}
= \lambda\, \mathrm{tr}(\boldsymbol{\varepsilon})\, \mathbf{I} + 2\mu\, \boldsymbol{\varepsilon},
\qquad
\mathbb{C} = \lambda\, \mathbf{I} \otimes \mathbf{I} + 2\mu\, \mathbb{I}^{s} .
```

::: info
Lamé parameters from Young's modulus ``E`` and Poisson's ratio ``\nu``:

```math
\mu = \frac{E}{2(1+\nu)}, \qquad \lambda = \frac{\nu E}{(1+\nu)(1-2\nu)}
```

``\mathbb{I}^{s}`` is the symmetric fourth-order identity tensor.
:::

## Boundary conditions

The boundary is split into a Dirichlet part ``\Gamma_u`` and a Neumann part ``\Gamma_t``, with
``\Gamma_u \cup \Gamma_t = \Gamma`` and ``\Gamma_u \cap \Gamma_t = \emptyset``:

```math
\begin{aligned}
\mathbf{u} &= \bar{\mathbf{u}} && \text{on } \Gamma_u \quad \text{(prescribed displacement)} \\
\boldsymbol{\sigma}\,\mathbf{n} &= \bar{\mathbf{t}} && \text{on } \Gamma_t \quad \text{(prescribed traction)}
\end{aligned}
```

where ``\mathbf{n}`` is the outward unit normal. In linear elasticity the reference and current
configurations coincide, so there is no distinction between dead and follower loads.

## Summary of the strong form

::: details Boundary value problem
Find ``\mathbf{u}(\mathbf{x})`` such that

```math
\begin{aligned}
\nabla \cdot \boldsymbol{\sigma}(\mathbf{u}) + \mathbf{b} &= \mathbf{0} && \text{in } \Omega \\
\boldsymbol{\sigma}(\mathbf{u}) &= \mathbb{C} : \boldsymbol{\varepsilon}(\mathbf{u}) && \text{in } \Omega \\
\mathbf{u} &= \bar{\mathbf{u}} && \text{on } \Gamma_u \\
\boldsymbol{\sigma}(\mathbf{u})\,\mathbf{n} &= \bar{\mathbf{t}} && \text{on } \Gamma_t
\end{aligned}
```
:::

The strong form requires second derivatives of ``\mathbf{u}`` to exist. The
[weak form](weak_form.md) relaxes this requirement and is the starting point of the finite element method.
