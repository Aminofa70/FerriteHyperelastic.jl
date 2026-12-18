# Hyperelasticity: Strong Form

Hyperelastic problems involve large deformations, so the reference (undeformed) configuration
``\Omega_0`` and the current (deformed) configuration ``\Omega`` must be distinguished. FerriteHyperelastic
uses the **Total Lagrangian** formulation: all quantities are expressed on the reference configuration and
equilibrium is written with the first Piola–Kirchhoff stress ``\mathbf{P}``.

## Kinematics

A material point ``\mathbf{X} \in \Omega_0`` moves to ``\mathbf{x} = \boldsymbol{\varphi}(\mathbf{X}) = \mathbf{X} + \mathbf{u}(\mathbf{X})``.

```math
\mathbf{F} = \frac{\partial \mathbf{x}}{\partial \mathbf{X}} = \mathbf{I} + \nabla_0 \mathbf{u},
\qquad
J = \det \mathbf{F} > 0,
\qquad
\mathbf{C} = \mathbf{F}^\top \mathbf{F} .
```

::: info
- ``\mathbf{F}``: deformation gradient
- ``\nabla_0``: gradient with respect to the reference coordinates ``\mathbf{X}``
- ``J``: volume ratio, ``dv = J\, dV``
- ``\mathbf{C}``: right Cauchy–Green tensor
:::

## Equilibrium equation (Total Lagrangian)

In the current configuration, equilibrium reads ``\nabla \cdot \boldsymbol{\sigma} + \mathbf{b} = \mathbf{0}``.
Pulling it back to the reference configuration with ``\mathbf{P} = J\,\boldsymbol{\sigma}\,\mathbf{F}^{-\top}``
and ``\mathbf{B}_0 = J\,\mathbf{b}`` gives

```math
\begin{equation}
\nabla_0 \cdot \mathbf{P} + \mathbf{B}_0 = \mathbf{0} \quad \text{in } \Omega_0
\end{equation}
```

or, in index notation,

```math
\frac{\partial P_{iJ}}{\partial X_J} + B_{0,i} = 0 .
```

::: info
- ``\mathbf{P}``: first Piola–Kirchhoff stress (force in the current configuration per unit reference area; not symmetric)
- ``\mathbf{B}_0``: body force per unit reference volume (e.g. gravity, ``\mathbf{B}_0 = \rho_0\,\mathbf{g}``)
:::

## Constitutive law

A hyperelastic material is defined by a strain energy density ``\Psi(\mathbf{F})`` per unit reference volume.
The stress follows from it:

```math
\mathbf{P} = \frac{\partial \Psi}{\partial \mathbf{F}},
\qquad
\mathbf{S} = 2\,\frac{\partial \Psi}{\partial \mathbf{C}},
\qquad
\mathbf{P} = \mathbf{F}\,\mathbf{S} \quad \text{(for } \Psi = \Psi(\mathbf{C})\text{)} .
```

The strain energy functions available in the package are described in the
[Neo-Hookean](../neo_hookean.md), [Mooney–Rivlin](../mooney_rivlin.md) and [Ogden](../ogden.md) pages.

## Boundary conditions

The reference boundary is split into ``\Gamma_0^u`` and ``\Gamma_0^t``:

```math
\begin{aligned}
\mathbf{u} &= \bar{\mathbf{u}} && \text{on } \Gamma_0^u \quad \text{(prescribed displacement)} \\
\mathbf{P}\,\mathbf{N} &= \mathbf{T} && \text{on } \Gamma_0^t \quad \text{(prescribed traction)}
\end{aligned}
```

where ``\mathbf{N}`` is the outward unit normal in the reference configuration and ``\mathbf{T}`` is the
traction per unit **reference** area.

::: details
Under large deformation a surface load can be defined in two ways:
- **Dead load**: given per unit reference area with a fixed direction; it does not depend on the deformation.
- **Follower load**: defined on the deformed surface (per unit current area and/or along the current normal); it changes with the deformation.
:::

The current and reference area elements are related by Nanson's formula,

```math
\mathbf{n}\, da = J\,\mathbf{F}^{-\top} \mathbf{N}\, dA,
\qquad
da = J \sqrt{\mathbf{N} \cdot \mathbf{C}^{-1} \mathbf{N}}\; dA ,
```

and a load ``\mathbf{t}`` given on the current surface is converted with ``\mathbf{T}\, dA = \mathbf{t}\, da``:

:::tabs

== Dead Load

```math
\mathbf{T} = \bar{\mathbf{T}}
```

The traction is prescribed directly per unit reference area and does not depend on ``\mathbf{u}``.

== Follower Load

**Traction per unit current area** (fixed direction, magnitude scales with the deformed area):

```math
\mathbf{T} = \bar{\mathbf{t}}\; J \sqrt{\mathbf{N} \cdot \mathbf{C}^{-1} \mathbf{N}}
```

**Pressure** ``p`` acting along the current normal, ``\mathbf{t} = -p\,\mathbf{n}``:

```math
\mathbf{T} = -p\, J\, \mathbf{F}^{-\top} \mathbf{N}
```

:::

## Summary of the strong form

::: details Boundary value problem
Find ``\mathbf{u}(\mathbf{X})`` such that

```math
\begin{aligned}
\nabla_0 \cdot \mathbf{P}(\mathbf{F}) + \mathbf{B}_0 &= \mathbf{0} && \text{in } \Omega_0 \\
\mathbf{P} &= \partial \Psi / \partial \mathbf{F} && \text{in } \Omega_0 \\
\mathbf{u} &= \bar{\mathbf{u}} && \text{on } \Gamma_0^u \\
\mathbf{P}\,\mathbf{N} &= \mathbf{T} && \text{on } \Gamma_0^t
\end{aligned}
```
:::

The problem is nonlinear in ``\mathbf{u}`` (through ``\mathbf{P}(\mathbf{F})`` and, for follower loads,
through ``\mathbf{T}``). The [weak form](weak_form.md) and its linearization lead to a Newton–Raphson solution.
