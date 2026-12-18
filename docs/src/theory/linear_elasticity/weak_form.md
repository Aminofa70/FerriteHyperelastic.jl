# Linear Elasticity: Weak Form

The weak form is derived directly from the [equilibrium equation](strong_form.md) with the method of
weighted residuals (Galerkin method): the equilibrium equation is multiplied by a test function and
integrated over the domain.

## Test functions

The test function (virtual displacement) ``\delta\mathbf{u}`` is any sufficiently smooth vector field
that vanishes where the displacement is prescribed:

```math
\delta\mathbf{u} \in \mathcal{V}_0 = \left\{ \delta\mathbf{u} \;:\; \delta\mathbf{u} = \mathbf{0} \text{ on } \Gamma_u \right\}.
```

## Weighted residual of the equilibrium equation

Multiply the equilibrium equation by ``\delta\mathbf{u}`` and integrate over ``\Omega``:

```math
\begin{equation}
\int_\Omega \left(\nabla \cdot \boldsymbol{\sigma} + \mathbf{b}\right) \cdot \delta\mathbf{u} \, d\Omega = 0
\qquad \forall\, \delta\mathbf{u} \in \mathcal{V}_0 .
\end{equation}
```

## Integration by parts

::: info
Product rule and divergence theorem:

```math
\nabla \cdot \left(\boldsymbol{\sigma}\,\delta\mathbf{u}\right)
= \left(\nabla \cdot \boldsymbol{\sigma}\right) \cdot \delta\mathbf{u} + \boldsymbol{\sigma} : \nabla \delta\mathbf{u},
\qquad
\int_\Omega \nabla \cdot \left(\boldsymbol{\sigma}\,\delta\mathbf{u}\right) d\Omega
= \int_\Gamma \left(\boldsymbol{\sigma}\,\mathbf{n}\right) \cdot \delta\mathbf{u} \, d\Gamma
```
:::

Applying both to the stress term gives

```math
\int_\Omega \left(\nabla \cdot \boldsymbol{\sigma}\right) \cdot \delta\mathbf{u} \, d\Omega
= \int_\Gamma \left(\boldsymbol{\sigma}\,\mathbf{n}\right) \cdot \delta\mathbf{u} \, d\Gamma
- \int_\Omega \boldsymbol{\sigma} : \nabla \delta\mathbf{u} \, d\Omega .
```

On ``\Gamma_u`` the test function vanishes, and on ``\Gamma_t`` the traction is prescribed,
``\boldsymbol{\sigma}\,\mathbf{n} = \bar{\mathbf{t}}``. Because ``\boldsymbol{\sigma}`` is symmetric,
``\boldsymbol{\sigma} : \nabla \delta\mathbf{u} = \boldsymbol{\sigma} : \boldsymbol{\varepsilon}(\delta\mathbf{u})``.

## Weak form

Find ``\mathbf{u}`` with ``\mathbf{u} = \bar{\mathbf{u}}`` on ``\Gamma_u`` such that

```math
\begin{equation}
\int_\Omega \boldsymbol{\varepsilon}(\delta\mathbf{u}) : \mathbb{C} : \boldsymbol{\varepsilon}(\mathbf{u}) \, d\Omega
= \int_\Omega \mathbf{b} \cdot \delta\mathbf{u} \, d\Omega
+ \int_{\Gamma_t} \bar{\mathbf{t}} \cdot \delta\mathbf{u} \, d\Gamma
\qquad \forall\, \delta\mathbf{u} \in \mathcal{V}_0 .
\end{equation}
```

::: details Interpretation
- **Left-hand side:** internal virtual work, a bilinear form ``a(\delta\mathbf{u}, \mathbf{u})``.
- **Right-hand side:** external virtual work of body forces and tractions, a linear form ``\ell(\delta\mathbf{u})``.

The weak form only needs first derivatives of ``\mathbf{u}`` and ``\delta\mathbf{u}``. The traction
boundary condition is built into the equation (natural boundary condition), while the displacement
boundary condition is imposed on the trial functions (essential boundary condition).
:::

Because the problem is linear, ``a(\cdot,\cdot)`` does not depend on ``\mathbf{u}`` and no iteration is
needed. Discretizing with [shape functions](shape_functions.md) turns the weak form into a linear system.
