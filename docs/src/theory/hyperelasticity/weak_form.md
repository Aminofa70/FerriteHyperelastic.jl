# Hyperelasticity: Weak Form

The weak form is derived directly from the Total Lagrangian [equilibrium equation](strong_form.md) with the
method of weighted residuals (Galerkin method), and then linearized for the Newton–Raphson method.

## Test functions

```math
\delta\mathbf{u} \in \mathcal{V}_0 = \left\{ \delta\mathbf{u} \;:\; \delta\mathbf{u} = \mathbf{0} \text{ on } \Gamma_0^u \right\}
```

## Weighted residual of the equilibrium equation

Multiply the equilibrium equation by ``\delta\mathbf{u}`` and integrate over the reference domain:

```math
\begin{equation}
\int_{\Omega_0} \left(\nabla_0 \cdot \mathbf{P} + \mathbf{B}_0\right) \cdot \delta\mathbf{u} \, dV = 0
\qquad \forall\, \delta\mathbf{u} \in \mathcal{V}_0 .
\end{equation}
```

## Integration by parts

::: info
Product rule and divergence theorem on the reference configuration:

```math
\nabla_0 \cdot \left(\mathbf{P}^\top \delta\mathbf{u}\right)
= \left(\nabla_0 \cdot \mathbf{P}\right) \cdot \delta\mathbf{u} + \mathbf{P} : \nabla_0 \delta\mathbf{u},
\qquad
\int_{\Omega_0} \nabla_0 \cdot \left(\mathbf{P}^\top \delta\mathbf{u}\right) dV
= \int_{\Gamma_0} \left(\mathbf{P}\,\mathbf{N}\right) \cdot \delta\mathbf{u} \, dA
```
:::

With ``\delta\mathbf{u} = \mathbf{0}`` on ``\Gamma_0^u`` and ``\mathbf{P}\,\mathbf{N} = \mathbf{T}`` on
``\Gamma_0^t``, the residual is

```math
\begin{equation}
R(\mathbf{u}; \delta\mathbf{u}) =
\int_{\Omega_0} \mathbf{P}(\mathbf{F}) : \nabla_0 \delta\mathbf{u} \, dV
- \int_{\Omega_0} \mathbf{B}_0 \cdot \delta\mathbf{u} \, dV
- \int_{\Gamma_0^t} \mathbf{T} \cdot \delta\mathbf{u} \, dA = 0
\qquad \forall\, \delta\mathbf{u} \in \mathcal{V}_0 .
\end{equation}
```

::: info
``\nabla_0 \delta\mathbf{u} = \delta\mathbf{F}`` is the variation of the deformation gradient, so the first
term is the internal virtual work ``\int_{\Omega_0} \mathbf{P} : \delta\mathbf{F}\, dV``
(equivalently ``\int_{\Omega_0} \mathbf{S} : \delta\mathbf{E}\, dV``).
:::

The traction term depends on the load type:

:::tabs

== Dead Load

```math
R(\mathbf{u}; \delta\mathbf{u}) =
\int_{\Omega_0} \mathbf{P} : \nabla_0 \delta\mathbf{u} \, dV
- \int_{\Omega_0} \mathbf{B}_0 \cdot \delta\mathbf{u} \, dV
- \int_{\Gamma_0^t} \bar{\mathbf{T}} \cdot \delta\mathbf{u} \, dA
```

== Follower Load

Traction per unit current area:

```math
R(\mathbf{u}; \delta\mathbf{u}) =
\int_{\Omega_0} \mathbf{P} : \nabla_0 \delta\mathbf{u} \, dV
- \int_{\Omega_0} \mathbf{B}_0 \cdot \delta\mathbf{u} \, dV
- \int_{\Gamma_0^t} \bar{\mathbf{t}} \cdot \delta\mathbf{u}\; J \sqrt{\mathbf{N} \cdot \mathbf{C}^{-1} \mathbf{N}} \, dA
```

Pressure:

```math
R(\mathbf{u}; \delta\mathbf{u}) =
\int_{\Omega_0} \mathbf{P} : \nabla_0 \delta\mathbf{u} \, dV
- \int_{\Omega_0} \mathbf{B}_0 \cdot \delta\mathbf{u} \, dV
+ \int_{\Gamma_0^t} p\, J \left(\mathbf{F}^{-\top} \mathbf{N}\right) \cdot \delta\mathbf{u} \, dA
```

:::

## Linearization of the residual

The residual is nonlinear in ``\mathbf{u}``, so it is solved iteratively with the Newton–Raphson method.

::: info
Taylor series expansion in forward-shift form:

```math
f(x + h) = f(x) + h f'(x) + \frac{h^2}{2!} f''(x) + \dots
```
:::

At iteration ``k``, the update ``\mathbf{u}^{k+1} = \mathbf{u}^{k} + \Delta\mathbf{u}`` is found by
linearizing the residual with the directional derivative
``D R[\Delta\mathbf{u}] = \frac{d}{d\epsilon} R(\mathbf{u} + \epsilon \Delta\mathbf{u})\big|_{\epsilon=0}``:

```math
R(\mathbf{u}^{k} + \Delta\mathbf{u}; \delta\mathbf{u})
\approx R(\mathbf{u}^{k}; \delta\mathbf{u}) + D R(\mathbf{u}^{k}; \delta\mathbf{u})[\Delta\mathbf{u}] = 0 .
```

### Internal term

```math
D\left(\int_{\Omega_0} \mathbf{P} : \nabla_0 \delta\mathbf{u} \, dV\right)[\Delta\mathbf{u}]
= \int_{\Omega_0} \nabla_0 \delta\mathbf{u} : \mathbb{A} : \nabla_0 \Delta\mathbf{u} \, dV,
\qquad
\mathbb{A} = \frac{\partial \mathbf{P}}{\partial \mathbf{F}} = \frac{\partial^2 \Psi}{\partial \mathbf{F}\, \partial \mathbf{F}} .
```

::: details First elasticity tensor in terms of ``\mathbf{S}``
With ``\mathbf{P} = \mathbf{F}\mathbf{S}`` and ``\mathbb{C} = 2\, \partial \mathbf{S} / \partial \mathbf{C} = 4\, \partial^2 \Psi / \partial \mathbf{C}\, \partial \mathbf{C}``,

```math
\mathbb{A}_{iJkL} = \delta_{ik}\, S_{JL} + F_{iI}\, F_{kK}\, \mathbb{C}_{IJKL} .
```

The first term is the geometric (initial stress) stiffness, the second the material stiffness. In
FerriteHyperelastic both ``\mathbf{P}`` and ``\mathbb{A}`` are usually obtained by automatic
differentiation of ``\Psi`` (`Tensors.hessian`).
:::

### External term

:::tabs

== Dead Load

The traction does not depend on ``\mathbf{u}``:

```math
D\left(\int_{\Gamma_0^t} \bar{\mathbf{T}} \cdot \delta\mathbf{u} \, dA\right)[\Delta\mathbf{u}] = 0
```

== Follower Load

The follower load contributes a load stiffness. Using

```math
D\left(J\,\mathbf{F}^{-\top}\right)[\Delta\mathbf{u}]
= J \left[ \left(\mathbf{F}^{-\top} : \nabla_0 \Delta\mathbf{u}\right) \mathbf{F}^{-\top}
- \mathbf{F}^{-\top} \left(\nabla_0 \Delta\mathbf{u}\right)^{\top} \mathbf{F}^{-\top} \right] ,
```

**pressure** gives

```math
D\left(-\int_{\Gamma_0^t} p\, J \left(\mathbf{F}^{-\top}\mathbf{N}\right) \cdot \delta\mathbf{u} \, dA\right)[\Delta\mathbf{u}]
= -\int_{\Gamma_0^t} p\; \delta\mathbf{u} \cdot \left( D\left(J\,\mathbf{F}^{-\top}\right)[\Delta\mathbf{u}]\; \mathbf{N} \right) dA ,
```

and **traction per unit current area**, with ``\mathbf{n}`` the current unit normal, gives

```math
D\left(\int_{\Gamma_0^t} \bar{\mathbf{t}} \cdot \delta\mathbf{u}\; J \sqrt{\mathbf{N} \cdot \mathbf{C}^{-1} \mathbf{N}} \, dA\right)[\Delta\mathbf{u}]
= \int_{\Gamma_0^t} \left(\bar{\mathbf{t}} \cdot \delta\mathbf{u}\right)\; \mathbf{n} \cdot \left( D\left(J\,\mathbf{F}^{-\top}\right)[\Delta\mathbf{u}]\; \mathbf{N} \right) dA .
```

:::

### Newton–Raphson update

Collecting both terms, the linearized problem at iteration ``k`` is

```math
\int_{\Omega_0} \nabla_0 \delta\mathbf{u} : \mathbb{A} : \nabla_0 \Delta\mathbf{u} \, dV
- D\left(\int_{\Gamma_0^t} \mathbf{T} \cdot \delta\mathbf{u} \, dA\right)[\Delta\mathbf{u}]
= -R(\mathbf{u}^{k}; \delta\mathbf{u})
\qquad \forall\, \delta\mathbf{u} \in \mathcal{V}_0 ,
```

which after discretization becomes ``\mathbf{K}(\mathbf{u}^k)\,\Delta\mathbf{u} = -\mathbf{r}(\mathbf{u}^k)``
(see [Shape Functions](shape_functions.md) and [Assembly](assembly.md)).
