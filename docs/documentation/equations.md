@page equations Equations

# MFC: Comprehensive Equations Reference

This document catalogs every equation solved by MFC in sections that are organized by physical model. Each section notes the input
parameter(s) that activate the corresponding physics module and cross-references the relevant source files.

The models and algorithms described here are detailed in \cite Wilfong26 (MFC 5.0) and \cite Bryngelson21. Foundational references for each model are cited inline. See the \ref citelist "Bibliography" for full
details.

For parameter details and allowed values, see @ref case "Case Files" and the @ref parameters "Case Parameters" reference.

---

## 1. Overview

MFC solves the compressible Navier-Stokes equations (or Euler equations when viscosity is off) in a finite volume framework. The general semi-discrete form is

```math
\frac{\partial \mathbf{q}}{\partial t} + \nabla \cdot \mathbf{F}(\mathbf{q}) + \mathbf{h}(\mathbf{q})\,\nabla \cdot \mathbf{u} = \mathbf{s}(\mathbf{q})
```

where:
- $\mathbf{q}$ is the conservative variable vector,
- $\mathbf{F}$ is the flux tensor,
- $\mathbf{h}(\mathbf{q})\,\nabla \cdot \mathbf{u}$ contains non-conservative terms (volume fraction advection),
- $\mathbf{s}(\mathbf{q})$ is the source vector (bubbles, body forces, chemistry, etc.).

The parameter `model_eqns` (1, 2, or 3) selects the governing equation set.

**Key source files:** `src/simulation/m_rhs.fpp` (RHS evaluation), `src/common/m_eos.fpp` (equations of state), `src/common/m_variables_conversion.fpp` (variable conversion and mixture rules).

---

## 1b. Units, Dimensions, and Non-Dimensionalization {#sec-units-dimensions}

### General Users: Dimensional Handling {#sec-dimensional-handling}

#### Dimensions In = Dimensions Out {#sec-dimensions-in-out}

The main flow solver (Navier-Stokes equations, Riemann solvers, viscous stress, body forces, surface tension, etc.) is **unit-agnostic**. Whatever units the user provides for the initial and boundary conditions, the solver preserves them throughout the computation. If the user inputs SI units, the outputs are in SI units. If the user inputs CGS, the outputs are in CGS. No internal non-dimensionalization is performed by the flow solver.

Thus, for simulations **without** sub-grid bubble models, the user can work in any consistent unit system without additional effort.

#### Stored Parameter Conventions {#sec-stored-forms}

Several EOS and transport parameters use **transformed stored forms** that differ from the standard physical values. This is the most common source of input errors.

| Parameter | Physical quantity | What MFC expects (stored form) |
|---|---|---|
| `fluid_pp(i)%%gamma` | Heat capacity ratio $\gamma$ | $\Gamma = \frac{1}{\gamma - 1}$ |
| `fluid_pp(i)%%pi_inf` | Stiffness pressure $\pi_\infty$ [Pa] | $\Pi_\infty = \frac{\gamma\,\pi_\infty}{\gamma - 1}$ [Pa] |
| `fluid_pp(i)%%Re(1)` | Dynamic viscosity $\mu$ | $1/\mu$ (inverse viscosity) |
| `fluid_pp(i)%%Re(2)` | Bulk viscosity $\mu_b$ | $1/\mu_b$ (inverse bulk viscosity) |

These transformations arise because MFC internally solves the energy equation using the transformed variables $\Gamma$ and $\Pi_\infty$ (see Section 3.1), and the viscous stress is computed by dividing by `Re` instead of multiplying by $\mu$.

**Common mistake:** setting `fluid_pp(1)%%gamma = 1.4` for air. The correct value is `1.0 / (1.4 - 1.0) = 2.5`. Setting `gamma = 1.4` corresponds to a physical $\gamma \approx 1.71$, which is not a standard gas.

#### Common Material Values {#sec-material-values}

Pre-computed stored-form values for common fluids (SI units):

| Material | $\gamma$ | $\pi_\infty$ [Pa] | `gamma` (stored) | `pi_inf` (stored) [Pa] |
|---|---|---|---|---|
| Air | 1.4 | 0 | 2.5 | 0 |
| Helium | 5/3 | 0 | 1.5 | 0 |
| Water (Tait) | 4.4 | 6.0e8 | 0.2941 | 7.76e8 |
| Water (\cite LeMetayer04) | 6.12 | 3.43e8 | 0.1953 | 4.10e8 |

Example for an air-water simulation:

```python
# Air (fluid 1)
gam_a  = 1.4
"fluid_pp(1)%gamma":  1.0 / (gam_a - 1.0),   # = 2.5
"fluid_pp(1)%pi_inf": 0.0,

# Water (fluid 2)
gam_w  = 4.4
pi_w   = 6.0e8  # Pa
"fluid_pp(2)%gamma":  1.0 / (gam_w - 1.0),            # ~ 0.294
"fluid_pp(2)%pi_inf": gam_w * pi_w / (gam_w - 1.0),   # ~ 7.76e8
```

For viscous cases, provide the **reciprocal** of the dynamic viscosity:

```python
mu = 1.002e-3  # water viscosity [Pa*s]
"fluid_pp(1)%Re(1)": 1.0 / mu,  # ~ 998
```

#### Unit Consistency {#sec-unit-consistency}

The solver does not check or convert units. All inputs must use the **same consistent unit system** (e.g., all SI or all CGS). Mixing units, for example pressures in atmospheres with densities in kg/m^3, will produce silently incorrect results.

### Bubble Users: Non-Dimensional Framework {#sec-bubble-nondim}

#### Non-Dimensional Bubble Dynamics {#sec-nondim-bubble-dynamics}

The sub-grid bubble models (`bubbles_euler = .true.` or `bubbles_lagrange = .true.`) solve the bubble wall dynamics in **non-dimensional form**. The implemented bubble wall pressure equation is

```math
p_{bw} = \left(\text{Ca} + \frac{2}{\text{We}_b\,R_0}\right)\left(\frac{R_0}{R}\right)^{3\gamma} - \text{Ca} - \frac{4\,\text{Re}_{\text{inv}}\,\dot{R}}{R} - \frac{2}{R\,\text{We}_b}
```

Here, $R$ and $R_0$ are non-dimensional radii (scaled by $x_0$), and $\dot{R}$ is a non-dimensional wall speed (scaled by $u_0$). The entire bubble ODE is solved in non-dimensional
variables.

The dimensionless groups are:

| Dimensionless group | Definition | Code variable | Computed from |
|---|---|---|---|
| $\text{Ca}$ (Cavitation number) | $p_{0,\text{ref}} - p_v$ | `Ca` | `bub_pp%%p0ref - bub_pp%%pv` |
| $\text{Eu}$ (Euler number) | $p_{0,\text{ref}}$ | `Eu` | `bub_pp%%p0ref` |
| $\text{We}_b$ (bubble Weber number) | $1/\sigma$ | `Web` | `1 / bub_pp%%ss` |
| $\text{Re}_{\text{inv}}$ (inverse bubble Reynolds number) | $\mu_l$ | `Re_inv` | `bub_pp%%mu_l` |

Because the bubble equations use these dimensionless numbers directly, the code interprets all `bub_pp%` inputs as **already non-dimensional**. The code does **not** non-dimensionalize bubble quantities internally. Therefore, when bubbles are enabled, the simulation must be run in a **fully non-dimensional** form. **All** inputs, namely flow ICs/BCs, EOS parameters, domain lengths, `dt`, and `bub_pp%` values, must be scaled with the same $(x_0, p_0, \rho_0, u_0, t_0, T_0)$ reference quantities, or the coupled solution will be physically incorrect.

#### Reference Scales {#sec-reference-scales}

When using bubble models, the user must choose reference scales and non-dimensionalize **all** inputs (flow and bubble) consistently. The MFC examples use the following standard
convention.

| Reference quantity | Symbol | Typical choice |
|---|---|---|
| Length | $x_0$ | $R_{0,\text{ref}}$ (reference bubble radius) |
| Pressure | $p_0$ | $p_{0,\text{ref}}$ (reference bubble pressure) |
| Density | $\rho_0$ | $\rho_{0,\text{ref}}$ (reference liquid density) |
| Velocity | $u_0$ | $\sqrt{p_0 / \rho_0}$ (derived) |
| Time | $t_0$ | $x_0 / u_0$ (derived) |
| Temperature | $T_0$ | $T_{0,\text{ref}}$ (reference temperature) |

#### Non-Dimensionalization of Input Parameters {#sec-nondim-inputs}

The following table lists every `bub_pp%` parameter and its required non-dimensionalization:

| Parameter | Physical meaning | Non-dimensional form |
|---|---|---|
| `bub_pp%%R0ref` | Reference bubble radius | $R_{0,\text{ref}} / x_0$ |
| `bub_pp%%p0ref` | Reference bubble pressure | $p_{0,\text{ref}} / p_0$ |
| `bub_pp%%rho0ref` | Reference liquid density | $\rho_{0,\text{ref}} / \rho_0$ |
| `bub_pp%%T0ref` | Reference temperature | $T_{0,\text{ref}} / T_0$ (typically 1) |
| `bub_pp%%ss` | Surface tension $\sigma$ | $\sigma / (\rho_0\,x_0\,u_0^2)$ |
| `bub_pp%%pv` | Vapor pressure | $p_v / p_0$ |
| `bub_pp%%mu_l` | Liquid dynamic viscosity | $\mu_l / (\rho_0\,x_0\,u_0)$ |
| `bub_pp%%mu_v` | Vapor dynamic viscosity | $\mu_v / (\rho_0\,x_0\,u_0)$ |
| `bub_pp%%mu_g` | Gas dynamic viscosity | $\mu_g / (\rho_0\,x_0\,u_0)$ |
| `bub_pp%%vd` | Vapor diffusivity | $D / (x_0\,u_0)$ |
| `bub_pp%%k_v` | Vapor thermal conductivity | $k_v\,T_0 / (x_0\,\rho_0\,u_0^3)$ |
| `bub_pp%%k_g` | Gas thermal conductivity | $k_g\,T_0 / (x_0\,\rho_0\,u_0^3)$ |
| `bub_pp%%cp_v` | Vapor specific heat | $c_{p,v}\,T_0 / u_0^2$ |
| `bub_pp%%cp_g` | Gas specific heat | $c_{p,g}\,T_0 / u_0^2$ |
| `bub_pp%%R_v` | Vapor gas constant | $R_v\,T_0 / u_0^2$ |
| `bub_pp%%R_g` | Gas gas constant | $R_g\,T_0 / u_0^2$ |
| `bub_pp%%gam_v` | Vapor heat capacity ratio | Already dimensionless (no scaling) |
| `bub_pp%%gam_g` | Gas heat capacity ratio | Already dimensionless (no scaling) |
| `bub_pp%%M_v` | Vapor molar mass | Consistent units; only ratios are used (no scaling needed) |
| `bub_pp%%M_g` | Gas molar mass | Consistent units; only ratios are used (no scaling needed) |

When the reference scales match the bubble reference values (e.g., $x_0 = R_{0,\text{ref}}$, $p_0 = p_{0,\text{ref}}$, $\rho_0 = \rho_{0,\text{ref}}$), the reference parameters simplify to the unit values `bub_pp%%R0ref = 1`, `bub_pp%%p0ref = 1`, and `bub_pp%%rho0ref = 1`.

#### Flow Parameters with Bubbles {#sec-flow-params-bubbles}

When bubbles are enabled, the flow-level parameters must also be non-dimensionalized with the same reference scales:

| Parameter | Non-dimensional form |
|---|---|
| `x_domain%%beg`, `x_domain%%end` | Domain bounds divided by $x_0$ |
| `patch_icpp(i)%%pres` | Pressure divided by $p_0$ |
| `patch_icpp(i)%%alpha_rho(j)` | Partial density divided by $\rho_0$ |
| `patch_icpp(i)%%vel(j)` | Velocity divided by $u_0$ |
| `fluid_pp(i)%%gamma` | $1/(\gamma_i - 1)$ (dimensionless, same as without bubbles) |
| `fluid_pp(i)%%pi_inf` | $\gamma_i\,\pi_{\infty,i} / [(\gamma_i - 1)\,p_0]$ (scaled by reference pressure) |
| `fluid_pp(i)%%Re(1)` | $\rho_0\,x_0\,u_0 / \mu_i$ (Reynolds number, inverse viscosity) |
| `dt` | Time step divided by $t_0$ |

#### Two Different Viscosity Parameters {#sec-two-viscosities}

MFC has two conceptually distinct viscosity-related parameters that serve different physical roles:

1. **`fluid_pp(i)%%Re(1)`** - Used for the **macroscopic flow viscous stress tensor** (Navier-Stokes equations). This parameter, which is $1/\mu$ in dimensional simulations and $\rho_0 x_0 u_0 / \mu$ (a Reynolds number) when non-dimensionalized, appears as a **divisor** in the viscous stress computation:

```math
\tau_{ij} \propto \frac{\nabla u}{\text{Re}}
```

   Stored in the physical\_parameters derived type (`src/common/m_derived_types.fpp`).

2. **`bub_pp%%mu_l`** - Used for **microscale bubble wall viscous damping** (Rayleigh-Plesset / Keller-Miksis equations). This non-dimensional liquid viscosity $\mu_l / (\rho_0 x_0 u_0)$ appears as a **multiplier** in the bubble wall pressure:

```math
p_{bw} \ni -\frac{4\,\text{Re}_{\text{inv}}\,\dot{R}}{R}
```

   Stored in the subgrid\_bubble\_physical\_parameters derived type (`src/common/m_derived_types.fpp`).

These two parameters, which represent viscous effects at the fundamentally different scales of bulk flow dissipation and single-bubble-wall damping, are stored in separate derived types with separate code paths. The two parameters are **not** interchangeable. The parameter `fluid_pp%%Re(1)` is an inverse viscosity, whereas `bub_pp%%mu_l` is a viscosity (non-dimensionalized).

### Worked Examples {#sec-nondim-example}

#### Example: Non-Dimensionalizing a Bubble Case {#sec-bubble-example}

A typical bubble case setup in `case.py` follows this pattern:

```python
import math

# Physical properties (SI units)
rho_l  = 1.0e03     # liquid density [kg/m^3]
mu_l   = 1.002e-03  # liquid viscosity [kg/(m*s)]
ss     = 0.07275    # surface tension [kg/s^2]
pv     = 2.3388e03  # vapor pressure [Pa]
gam_l  = 7.15       # liquid stiffened gas gamma
pi_inf = 306.0e06   # liquid stiffened gas pi_inf [Pa]

# Bubble reference values (SI)
R0ref   = 10.0e-06  # reference bubble radius [m]
p0ref   = 112.9e03  # reference bubble pressure [Pa]
rho0ref = rho_l     # reference density [kg/m^3]

# Derived reference scales
x0   = R0ref
p0   = p0ref
rho0 = rho0ref
u0   = math.sqrt(p0 / rho0)
t0   = x0 / u0

# Non-dimensional inputs
params = {
    "bub_pp%R0ref":   R0ref / x0,                     # = 1.0
    "bub_pp%p0ref":   p0ref / p0,                      # = 1.0
    "bub_pp%rho0ref": rho0ref / rho0,                  # = 1.0
    "bub_pp%ss":      ss / (rho0 * x0 * u0**2),       # surface tension
    "bub_pp%pv":      pv / p0,                         # vapor pressure
    "bub_pp%mu_l":    mu_l / (rho0 * x0 * u0),        # liquid viscosity

    "fluid_pp(1)%gamma":  1.0 / (gam_l - 1.0),
    "fluid_pp(1)%pi_inf": gam_l * (pi_inf / p0) / (gam_l - 1.0),
    "fluid_pp(1)%Re(1)":  rho0 * x0 * u0 / mu_l,     # flow Re (inverse!)
}
```

When both parameters use the same reference scales and the same physical viscosity, note the inverse relationship `fluid_pp%%Re(1) = 1 / bub_pp%%mu_l`. This relationship is expected of two parameters that encode the same physical viscosity in reciprocal forms for their respective equations.

---

## 2. Governing PDEs

### 2.1 Five-Equation Model (`model_eqns = 2`)

The five-equation model is the primary workhorse model (\cite Allaire02; \cite Wilfong26 Sec. 2.1). The state vector is:

```math
\mathbf{q} = \bigl(\alpha_1 \rho_1,\;\alpha_2 \rho_2,\;\ldots,\;\rho u_1,\;\rho u_2,\;\rho u_3,\;\rho E,\;\alpha_1,\;\alpha_2,\;\ldots\bigr)^T
```

**Continuity** (one per component):

```math
\frac{\partial (\alpha_i \rho_i)}{\partial t} + \nabla \cdot (\alpha_i \rho_i\,\mathbf{u}) = 0
```

**Momentum:**

```math
\frac{\partial (\rho \mathbf{u})}{\partial t} + \nabla \cdot \bigl(\rho\,\mathbf{u} \otimes \mathbf{u} + p\,\mathbf{I} - \boldsymbol{\tau}^v\bigr) = 0
```

**Energy:**

```math
\frac{\partial (\rho E)}{\partial t} + \nabla \cdot \bigl[(\rho E + p)\,\mathbf{u} - \boldsymbol{\tau}^v \cdot \mathbf{u}\bigr] = 0
```

**Volume fraction advection:**

```math
\frac{\partial \alpha_i}{\partial t} + \mathbf{u} \cdot \nabla \alpha_i = K\,\nabla \cdot \mathbf{u}
```

where the $K$ term enforces interface conditions via the Wood sound speed

```math
K = \frac{\rho_2 c_2^2 - \rho_1 c_1^2}{\displaystyle\frac{\rho_1 c_1^2}{\alpha_1} + \displaystyle\frac{\rho_2 c_2^2}{\alpha_2}}
```

Setting `alt_soundspeed = .true.` enables the $K$ correction (\cite Kapila01, with Wood sound speed). Setting `alt_soundspeed = .false.` uses the Allaire variant without the $K$ correction, which is conservative but does not strictly obey the second law of thermodynamics.

**Mixture rules:**

```math
1 = \sum_i \alpha_i, \qquad \rho = \sum_i \alpha_i \rho_i, \qquad \rho e = \sum_i \alpha_i \rho_i e_i
```

### 2.2 Six-Equation Model (`model_eqns = 3`)

The six-equation model allows pressure disequilibrium between phases (\cite Saurel09; \cite Wilfong26 Sec. 2.1).

**Continuity and momentum:** Same as the five-equation model.

**Separate phasic internal energy:**

```math
\frac{\partial (\alpha_i \rho_i e_i)}{\partial t} + \nabla \cdot (\alpha_i \rho_i e_i\,\mathbf{u}) + \alpha_i p_i\,\nabla \cdot \mathbf{u} = -\mu\,p_I\,(p_2 - p_1) - \alpha_i\,\boldsymbol{\tau}_i^v : \nabla \mathbf{u}
```

**Volume fraction:**

```math
\frac{\partial \alpha_1}{\partial t} + \mathbf{u} \cdot \nabla \alpha_1 = \mu\,(p_1 - p_2)
```

**Interfacial pressure:**

```math
p_I = \frac{z_2\,p_1 + z_1\,p_2}{z_1 + z_2}, \qquad z_i = \rho_i\,c_i
```

Infinite pressure relaxation is applied at each Runge-Kutta stage to drive toward pressure equilibrium.
It solves $\sum_k \alpha_k \rho_k / \rho_k^s(p) = 1$ by Newton's method, where $\rho_k^s(p)$ is phase $k$'s density on its isentrope at $p$.
For a state-dependent equation of state (`mie_gruneisen`, `jwl`, `vinet`), $\rho_k^s$ is itself found by an inner Newton iteration on the isentrope (closed form for a reference curve that is an isentrope with constant $\Gamma_G$, RK4-integrated otherwise).
The inner iteration stops when a step changes the density by at most $10^4$ machine epsilon of itself, limits each step to a factor 1.5 in density, and is capped at 16 iterations.
A cell in which either iteration stops on its cap keeps the last iterate and is counted, and the run ends with one line giving the count and the worst residual.
A non-positive or non-finite phasic density stops the run.

**Mixture speed of sound:**

```math
c^2 = \sum_k Y_k\,c_k^2
```

When phase change is enabled (`relax = .true.`), additional source terms appear in the phasic energy and volume fraction
equations:
- **Pressure relaxation:** $\mu\,\delta p$ where $\delta p = p_1 - p_2$
- **Thermal transfer:** $Q = \theta\,(T_2 - T_1)$
- **Mass transfer:** $\dot{m} = \nu\,(g_2 - g_1)$ (Gibbs free energy difference)

See Section 8 (Phase Change) below for details.

### 2.3 Other Model Variants

- `model_eqns = 1`: **Gamma/pi_inf model** - simplified single-fluid formulation using mixture $\gamma$ and $\pi_\infty$ directly without tracking individual volume fractions (\cite Johnsen08).

---

## 3. Equations of State

### 3.1 Stiffened Gas EOS (\cite Menikoff89; \cite LeMetayer04; \cite Wilfong26 Sec. 2.2)

The stiffened gas EOS is the primary closure for each phase.

```math
p_k = (\gamma_k - 1)\,\rho_k\,e_k - \gamma_k\,\pi_{\infty,k}
```

Equivalently:

```math
e_k = \frac{p_k + \gamma_k\,\pi_{\infty,k}}{(\gamma_k - 1)\,\rho_k}
```

**Total energy relation:**

```math
\rho E = \Gamma\,p + \Pi_\infty + \frac{1}{2}\rho\,|\mathbf{u}|^2 + q_v
```

where MFC internally tracks the transformed thermodynamic quantities

```math
\Gamma_k = \frac{1}{\gamma_k - 1}, \qquad \Pi_{\infty,k} = \frac{\gamma_k\,\pi_{\infty,k}}{\gamma_k - 1}
```

and the mixture rules are arithmetic averages of these transformed quantities

```math
\Gamma = \sum_i \frac{\alpha_i}{\gamma_i - 1}, \qquad \Pi_\infty = \sum_i \frac{\alpha_i\,\gamma_i\,\pi_{\infty,i}}{\gamma_i - 1}, \qquad q_v = \sum_i \alpha_i\,\rho_i\,q_{v,i}
```

The pressure is recovered from the total energy as

```math
p = \frac{\rho E - \frac{1}{2}\rho\,|\mathbf{u}|^2 - \Pi_\infty - q_v}{\Gamma}
```

**Phasic speed of sound:**

```math
c_k = \sqrt{\frac{\gamma_k\,(p + \pi_{\infty,k})}{\rho_k}}
```

**Wood mixture sound speed:**

```math
\frac{1}{\rho\,c^2} = \sum_k \frac{\alpha_k}{\rho_k\,c_k^2}
```

Input parameters per fluid: `gamma` ($\Gamma_k = 1/(\gamma_k - 1)$), `pi_inf` ($\Pi_{\infty,k} = \gamma_k\,\pi_{\infty,k}/(\gamma_k - 1)$), `cv` ($c_{v,k}$), `qv` ($q_{v,k}$), `qvp` ($q'_{v,k}$). Note that `gamma` and `pi_inf` are stored in transformed form, not as the raw physical values (see Section 1b).

### 3.2 Ideal Gas EOS (Chemistry, `chemistry = .true.`)

For reacting gas mixtures:

```math
p = \frac{\rho\,R_u\,T}{W}, \qquad W = \left(\sum_m \frac{Y_m}{W_m}\right)^{-1}
```

Temperature is obtained from the internal energy by Newton iteration

```math
e_g - \sum_m e_m(T)\,Y_m = 0
```

**Species internal energy from enthalpy:**

```math
e_m(T) = \frac{\hat{h}_m(T) - R_u\,T}{W_m}
```

**NASA polynomial enthalpies** (\cite McBride93):

```math
\frac{\hat{h}_m}{R_u\,T} = \frac{C_0}{T} + \sum_{r=1}^{5} \frac{C_r\,T^{r-1}}{r}
```

---

## 4. Viscous Stress Tensor (`viscous = .true.`)

**Newtonian viscous stress (no bulk viscosity by default):**

```math
\boldsymbol{\tau}^v = 2\,\eta\left(\mathbf{D} - \frac{1}{3}\,\text{tr}(\mathbf{D})\,\mathbf{I}\right)
```

where the strain rate tensor is

```math
\mathbf{D} = \frac{1}{2}\bigl(\nabla \mathbf{u} + (\nabla \mathbf{u})^T\bigr)
```

**With bulk viscosity:**

```math
\tau_{ij} = \mu\left(\frac{\partial u_i}{\partial x_j} + \frac{\partial u_j}{\partial x_i}\right) + \left(\zeta - \frac{2\mu}{3}\right)\delta_{ij}\,\frac{\partial u_k}{\partial x_k}
```

**Cartesian components:**

```math
\tau_{xx} = \mu\left(2\,\frac{\partial u}{\partial x} - \frac{2}{3}\nabla\cdot\mathbf{u}\right), \qquad \tau_{xy} = \mu\left(\frac{\partial u}{\partial y} + \frac{\partial v}{\partial x}\right)
```

and similarly for all other components. Cylindrical coordinate formulations include additional $1/r$ terms.

**Viscosity averaging:**

```math
\frac{1}{\text{Re}_\text{mix}} = \sum_j \frac{\alpha_j}{\text{Re}_j}
```

Input parameters: `Re_inv` (shear and volume Reynolds numbers per fluid).

**Non-Newtonian viscosity (`fluid_pp(i)%%non_newtonian = .true.`):**

Per-fluid shear-dependent viscosity, recomputed from the local strain-rate tensor at every time step, with the model selected per fluid by `fluid_pp(i)%%non_newtonian_model`:

**[1] Herschel-Bulkley (default)** with Papanastasiou regularization (\cite Papanastasiou87):

```math
\mu_{\rm eff}(\dot\gamma) = \frac{\tau_0}{\dot\gamma}\left(1 - e^{-m\,\dot\gamma}\right) + K\,\dot\gamma^{\,n-1}, \qquad \dot\gamma = \sqrt{2\,\mathbf{D}:\mathbf{D}}
```

This covers power-law shear-thinning/thickening ($\tau_0 = 0$), Bingham plastic ($n = 1,\ \tau_0 > 0$), and general Herschel-Bulkley yield-stress fluids.

**[2] Carreau-Yasuda** (\cite Yasuda81):

```math
\mu_{\rm eff}(\dot\gamma) = \mu_\infty + (\mu_0 - \mu_\infty)\left[1 + (\lambda\,\dot\gamma)^a\right]^{(n-1)/a}
```

Smoothly interpolates between a zero-shear plateau $\mu_0$ (`cy_mu0`) and an infinite-shear plateau $\mu_\infty$ (`cy_muinf`, $< \mu_0$), with the relaxation time $\lambda$ (`cy_lambda`) setting the shear rate where thinning begins, the Yasuda exponent $a$ (`cy_a`) setting how sharp that transition is, and the power-law index $n$ (`cy_n`, $< 1$ for shear thinning) setting the slope in between. Unlike Herschel-Bulkley, this model has no yield stress and needs no Papanastasiou regularization or external viscosity clamps (`mu_min`/`mu_max`), since $\mu_{\rm eff}$ is already bounded between $\mu_\infty$ and $\mu_0$ for $n \le 1$.

Either model: the mixture rule above applies with $1/\text{Re}_j = \mu_{{\rm eff},j}$ evaluated at the local shear rate; Newtonian and non-Newtonian fluids can be mixed, and different non-Newtonian fluids in the same simulation may use different models. Supported with the HLL and HLLC Riemann solvers, including immersed boundaries. See @ref sec-non-newtonian "the case documentation" for parameters, constraints, and validated example cases.

---

## 4a. Fourier Heat Conduction (`fluid_pp(i)%%k_therm`)

**Source:** `src/simulation/m_conduction.fpp`

Setting `fluid_pp(i)%%k_therm > 0` on any fluid adds a Fourier conduction term to the energy equation

```math
\frac{\partial(\rho E)}{\partial t} + \nabla\cdot\bigl[(\rho E + p)\,\mathbf{u}\bigr] = \cdots + \nabla\cdot(k\,\nabla T)
```

The conduction term uses a single thermal-equilibrium mixture temperature $T$ (the same value carried in `q_T_sf` and written by `T_wrt`) and a volume-fraction-weighted
mixture conductivity, defined as

```math
k = \sum_i \alpha_i\,k_i, \qquad T = \frac{(\Gamma+1)\,p + \Pi_\infty}{\sum_i \alpha_i\rho_i\,c_{v,i}\,n_i}
```

The direction-split, face-centered flux is a two-point difference of $T$ across each face and is exact for this term, since the term has no cross-derivatives. In cylindrical coordinates, an axis-cell correction applies (see the limitation below). The closure is implemented for the stiffened-gas and ideal-gas equations of state only, and for `model_eqns = 2` (5-equation) or `model_eqns = 3` (6-equation). Both of these models carry the volume fractions $\alpha_i$ that weight $k$, whereas `model_eqns = 1` (gamma law) does not. Heat conduction is independent of `viscous` and can be active in an otherwise inviscid simulation. It is not supported together with `igr` or `chemistry`. See @ref sec-fluid-materials in the case documentation for the full set of input constraints.

A thermal diffusion CFL limit (`TCFL`), $k\,\Delta t\sum_d \Delta x_d^{-2}/(\rho c_v) \le$ `cfl_target`, is added to the adaptive time-step candidates alongside `ICFL`/`VCFL`/`CCFL`.

**Known limitation:** in cylindrical coordinates, the cell adjacent to the axis has a non-converging error of about 1-3% in the conduction term. The error is inherited from the two-point face-gradient that every MFC diffusive flux uses, applied across the coordinate singularity at the axis in the same pattern as the two-point gradient in the chemistry diffusion flux (`src/common/m_chemistry.fpp`).

---

## 5. Cylindrical Coordinates (`cyl_coord = .true.`) (\cite Wilfong26 Sec. 2.3)

Additional geometric source terms appear with $1/r$ factors in the continuity, momentum, and energy equations. Key modifications:

- **Radial momentum:** extra $p/r$ and $-\tau_{\theta\theta}/r$ terms. In 3D, the azimuthal momentum gets
  $+\tau_{r\theta}/r$
- **Viscous stress:** the divergence includes $v/r$ (and $(1/r)\,\partial w/\partial\theta$ in 3D), e.g.

```math
\tau_{yy} = \mu\left(\frac{4}{3}\frac{\partial v}{\partial r} - \frac{2}{3}\frac{\partial u}{\partial x} - \frac{2}{3}\frac{v}{r}\right)
```

- **Azimuthal direction (3D):** Because $z$ is $\theta$ in radians, every $\theta$ derivative has a factor $1/r$ that appears once in the face gradient of a diffusive flux and once in its divergence, $(1/r)\,\partial F_\theta/\partial\theta$ (verified in @ref validation_coordinates)
- **Axis singularity:** the axis is a cell face, and the rings next to it are filtered in the azimuthal direction (@ref sec-cyl-axis)

### 5.1 The radial direction and the axis in 3D {#sec-cyl-axis}

The grid is $(x_i, r_j, \theta_k)$ with $y = r$ and $z = \theta$ in radians. The Cartesian position of a cell is $(x, r\sin\theta, r\cos\theta)$. The velocity is stored in the local basis, $(u_x, u_r, u_\theta)$.

**Radial faces.** The radial faces are at $r_{j+1/2} = (j+1)\,\Delta r$ for a uniform grid, so the axis $r = 0$ is the inner face of ring $j = 0$ and no cell centre lies on it. That face has zero area and carries no flux. The radial part of the divergence is written as a flux difference plus a geometric source,

```math
-\frac{F_{j+1/2} - F_{j-1/2}}{\Delta r} - \frac{F_{j+1/2} + F_{j-1/2}}{2\,r_j},
```

which equals the finite-volume form $-(r_{j+1/2}F_{j+1/2} - r_{j-1/2}F_{j-1/2})/(r_j\,\Delta r)$ because $r_{j\pm1/2} = r_j \pm \Delta r/2$. The radial momentum equation also has the pressure term $p/r$ and, in 3D, the terms from the rotation of the basis ($\rho u_\theta^2/r$ in the radial equation and $-\rho u_r u_\theta/r$ in the azimuthal one).

**Ghost cells across the axis** (`bc_y%%beg = -14`). The radial stencil of a cell near the axis continues on the other side of it. Ghost cell $(i, -j, k)$ takes the state of cell $(i, j-1, k + N_\theta/2)$, the cell at the same radius half a turn away, where $N_\theta$ is the (even) number of azimuthal cells. Scalars and $u_x$ are copied. $u_r$ and $u_\theta$ change sign, because the basis vectors half a turn away point the opposite way.

**Azimuthal faces.** A cell's two azimuthal faces are planes through the axis at $\theta_k \pm \Delta\theta/2$, and their normals differ by the angle $\Delta\theta$. Summing the fluxes through the two faces in the cell's own basis gives, for a scalar equation,

```math
-\frac{F_{k+1/2} - F_{k-1/2}}{2\,r_j\sin(\Delta\theta/2)},
```

and for the $r$ and $\theta$ momentum equations the same difference over $2\,r_j\tan(\Delta\theta/2)$. The small-angle width $r_j\,\Delta\theta$ is not used: with it a uniform flow across the axis is not a steady state of the scheme. The advective (Riemann) fluxes use this form; the viscous and other diffusive fluxes keep $r_j\,\Delta\theta$, which differs at second order in $\Delta\theta$. The viscous stress is differenced in the polar components, so with viscosity a uniform flow across the axis is kept only to second order in $\Delta\theta$.

**Azimuthal reconstruction.** $u_r$ and $u_\theta$ of a uniform flow vary around a ring as $\sin\theta$ and $\cos\theta$, so reconstructing them directly has an error that grows toward the axis, where a ring has few cells per unit length. Before the azimuthal reconstruction, each ring's azimuthal mean of $(u_r, u_\theta)$ is set aside and the remainder is turned into Cartesian components, $(u_Y, u_Z) = (u_r\sin\theta + u_\theta\cos\theta,\; u_r\cos\theta - u_\theta\sin\theta)$. The face values are reconstructed from the remainder, turned into the face's basis, and the mean is added back. An axisymmetric flow (swirl included) is all mean, and a uniform flow across the axis is a constant remainder, so both are reconstructed exactly.

**Azimuthal filter.** The arc length of a cell, $r_j\,\Delta\theta$, goes to zero at the axis and would set the time step. After every Runge-Kutta stage the conservative variables on rings $j = 0, \dots, 5$ are transformed in $\theta$ and only the lowest Fourier coefficients are kept: 3 on ring 0 and $\min(\lfloor 2\pi j\rfloor,\, N_\theta/2 + 1)$ on ring $j \ge 1$. That leaves features about $\Delta r$ wide and removes finer ones. The time step then uses the width $2\pi\,r_{j-1/2}/N_{f}$ on those rings, with $N_f$ the number of coefficients kept ($2\pi\,\Delta r/3$ on ring 0), in place of $r_j\,\Delta\theta$. The momentum is filtered in Cartesian components $(m_Y, m_Z)$, for the reason given for the reconstruction. Only the rank that holds the axis filters.

**Limiter on the filter.** Truncating the Fourier series of a ring that holds a jump over- and undershoots, which can leave a negative density or a pressure below $-p_\infty$. Each filtered line (one ring at one $x$) is therefore pulled back toward a target $T$,

```math
q \leftarrow T + t\,(q - T), \qquad 0 \le t \le 1,
```

with one $t$ per line for all variables. $T$ is the unfiltered line averaged over chunks of cells about $\Delta r$ wide (at least 4 chunks per ring, each a power-of-two number of cells where that divides the ring evenly). It has the same sum as the line, so the limiter is conservative, and as a local average it cannot overshoot. $t$ is the largest value for which every partial density and volume fraction stays in the range it had on the line before filtering, and the energy $g = E - |\mathbf m|^2/(2\rho) - \Pi_\infty - q_v + \Gamma\,p_\infty = \Gamma\,(p + p_\infty)$ stays above its smallest value there, with $p_\infty$ of the stiffest fluid; for ideal gases $g$ is the internal energy. This form holds for stiffened-gas and ideal-gas fluids. With a state-dependent equation of state (`mie_gruneisen`, `jwl`, `vinet`), whose pressure is not linear in the volume fractions, $g$ is the internal energy $E - |\mathbf m|^2/(2\rho)$: the filter then creates no new minimum of the internal energy, which does not by itself bound the pressure of such a fluid. $g$ is concave in the conservative variables, so the bound holds along the whole segment from $T$. Each bound is widened by $10^{-4}$ of the line's smallest value (for a volume fraction, of its distance to the nearer of 0 and 1) and by $0.05\,(\min/\max)^2$ of its range: 5% of the range on a nearly uniform line, where truncating a smooth profile slightly overshoots its extremes, and nothing across a strong jump. A line whose truncation stays within the bounds has $t = 1$ and keeps the plain filter, which is the case in smooth flow.

**Refined blocks** (@ref amr). In 3D cylindrical coordinates a block spans the whole azimuth, and a block on the axis filters its own fine rings. Because the $(r, \theta)$ basis of a parent cell differs from that of its children, coarse-to-fine interpolation, fine-to-coarse averaging and the flux correction treat the momentum pair $(m_r, m_\theta)$ as a vector. A pair $\mathbf v$ of a cell at the angle $\varphi$ from the cell that receives it is mapped by $\mathbf v + \tan(\varphi/2)\,J\mathbf v$, with $J$ a quarter turn. That is the turn of the basis by $\varphi$ to second order, and with it both a pair that is the same around the ring and a uniform vector are transferred exactly, and a parent's children average to the parent. On a block's radial faces the fine fluxes are also scaled so that their sum matches the parent face under the azimuthal metric above, with their mean around the ring unchanged.

**What is exact, and what is not.** Without viscosity, a uniform flow in any direction, and a uniform flow through a refined block on the axis, are kept to round-off (tested by `Convergence -> Cylindrical -> uniform flow across the axis` and `Convergence -> 3D -> Cylindrical -> AMR -> uniform flow across the axis`). An axisymmetric flow with radial and swirl velocity stays axisymmetric to round-off, with or without a block (`Convergence -> 3D -> Cylindrical -> AMR -> axisymmetric radial and swirl flow`). Smooth flow across the axis converges at the order of the scheme away from the filtered rings; on them the accuracy is that of the retained modes. A strong shock (about Mach 10 and above) that grazes the axis can still fail in the reconstruction; `face_bound` limits the face states, and its option 2 checks the azimuthal sweep's states in the Cartesian form above, where its bound is approximate if the ring mean of $(u_r, u_\theta)$ is not zero.

---

## 6. Sub-Grid Bubble Dynamics (\cite Wilfong26 Sec. 4.1)

### 6.1 Euler-Euler Bubbles (`bubbles_euler = .true.`)

**Source:** `src/simulation/m_bubbles_EE.fpp`, `src/simulation/m_bubbles.fpp`

#### 6.1.1 Method of Classes (\cite Commander89; \cite Ando11)

**Modified mixture pressure:**

```math
p = (1 - \alpha)\,p_l + \alpha\left(\frac{R^3\,p_{bw}}{\bar{R}^3} + \frac{\rho\,R^3\,\dot{R}^2}{\bar{R}^3}\right)
```

**Modified stiffened gas for the liquid phase:**

```math
\Gamma_l\,p_l + \Pi_{\infty,l} = \frac{1}{1 - \alpha}\left(E - \frac{1}{2}\rho\,|\mathbf{u}|^2\right)
```

**Bubble wall pressure (polytropic):**

```math
p_{bw} = \left(p_0 + \frac{2\sigma}{R_0}\right)\left(\frac{R_0}{R}\right)^{3\gamma} - \frac{4\mu\,\dot{R}}{R} - \frac{2\sigma}{R}
```

**Void fraction transport:**

```math
\frac{\partial \alpha}{\partial t} + \mathbf{u} \cdot \nabla \alpha = \frac{3\,\alpha\,\bar{R}^2\,\dot{R}}{\bar{R}^3}
```

**Number density conservation:**

```math
\frac{\partial n_\text{bub}}{\partial t} + \nabla \cdot (n_\text{bub}\,\mathbf{u}) = 0
```

where $n = \frac{3}{4\pi}\,\frac{\alpha}{\bar{R}^3}$.

**Polydispersity** (`polydisperse = .true.`): Log-normal PDF discretized into $N_\text{bin}$ equilibrium radii with standard deviation `poly_sigma`, integrated via Simpson's rule.

#### 6.1.2 Rayleigh-Plesset (`bubble_model = 3`) (\cite Rayleigh17; \cite Plesset49)

```math
R\,\ddot{R} + \frac{3}{2}\,\dot{R}^2 = \frac{p_{bw} - p_\infty}{\rho_l}
```

#### 6.1.3 Keller-Miksis (`bubble_model = 2`) (\cite Keller80)

```math
R\,\ddot{R}\left(1 - \frac{\dot{R}}{c}\right) + \frac{3}{2}\,\dot{R}^2\left(1 - \frac{\dot{R}}{3c}\right) = \frac{p_{bw} - p_\infty}{\rho_l}\left(1 + \frac{\dot{R}}{c}\right) + \frac{R\,\dot{p}_{bw}}{\rho_l\,c}
```

#### 6.1.4 Gilmore (`bubble_model = 1`) (\cite Gilmore52)

Enthalpy-based formulation with compressibility corrections via the Tait EOS:

```math
R\,\ddot{R}\left(1 - \frac{\dot{R}}{C}\right) + \frac{3}{2}\,\dot{R}^2\left(1 - \frac{\dot{R}}{3C}\right) = H\left(1 + \frac{\dot{R}}{C}\right) + \frac{R\,\dot{H}}{C}\left(1 - \frac{\dot{R}}{C}\right)
```

where the enthalpy difference is:

```math
H = \frac{n_\text{tait}(1 + B)}{n_\text{tait} - 1}\left[\left(\frac{p_{bw}}{1+B} + 1\right)^{(n_\text{tait}-1)/n_\text{tait}} - \left(\frac{p_\infty}{1+B} + 1\right)^{(n_\text{tait}-1)/n_\text{tait}}\right]
```

and the local liquid sound speed is

```math
C = \sqrt{n_\text{tait}(1+B)\left(\frac{p_\infty}{1+B} + 1\right)^{(n_\text{tait}-1)/n_\text{tait}} + (n_\text{tait} - 1)\,H}
```

#### 6.1.5 Non-Polytropic Thermal Model (`polytropic = .false.`) (\cite Preston07)

**Internal bubble pressure ODE:**

```math
\dot{p}_b = \frac{3\gamma_b}{R}\left(-\dot{R}\,p_b + R_v\,T_{bw}\,\dot{m}_v + \frac{\gamma_b - 1}{\gamma_b}\,k_{bw}\left.\frac{\partial T}{\partial r}\right|_R\right)
```

**Vapor mass flux:**

```math
\dot{m}_v = \frac{D\,\rho_{bw}}{1 - \chi_{vw}}\left.\frac{\partial \chi_v}{\partial r}\right|_R
```

#### 6.1.6 QBMM Moment Transport (`qbmm = .true.`) (\cite Bryngelson20)

**Population balance equation:**

```math
\frac{\partial f}{\partial t} + \frac{\partial (f\,\dot{R})}{\partial R} + \frac{\partial (f\,\ddot{R})}{\partial \dot{R}} = 0
```

**Moment transport:**

```math
\frac{\partial (n_\text{bub}\,\mu_i)}{\partial t} + \nabla \cdot (n_\text{bub}\,\mu_i\,\mathbf{u}) = n_\text{bub}\,\dot{\mu}_i
```

where moments $\mu_{i_1,i_2} = \int R^{i_1}\,\dot{R}^{i_2}\,f\,dR\,d\dot{R}$.

**CHyQMOM inversion** recovers 4 quadrature nodes $(w_j, R_j, \dot{R}_j)$ from 6 moments via

```math
\bar{u} = \frac{\mu_{10}}{\mu_{00}}, \quad \bar{v} = \frac{\mu_{01}}{\mu_{00}}, \quad c_{20} = \frac{\mu_{20}}{\mu_{00}} - \bar{u}^2, \quad c_{11} = \frac{\mu_{11}}{\mu_{00}} - \bar{u}\bar{v}, \quad c_{02} = \frac{\mu_{02}}{\mu_{00}} - \bar{v}^2
```

### 6.2 Euler-Lagrange Bubbles (`bubbles_lagrange = .true.`) (\cite Maeda18)

**Source:** `src/simulation/m_bubbles_EL.fpp`

Volume-averaged carrier flow equations with bubble source terms:

**Continuity:**

```math
\frac{\partial \rho_l}{\partial t} + \nabla \cdot (\rho_l\,\mathbf{u}_l) = \frac{\rho_l}{1 - \alpha}\left[\frac{\partial \alpha}{\partial t} + \mathbf{u}_l \cdot \nabla \alpha\right]
```

**Momentum:**

```math
\frac{\partial (\rho_l\,\mathbf{u}_l)}{\partial t} + \nabla \cdot (\rho_l\,\mathbf{u}_l \otimes \mathbf{u}_l + p\,\mathbf{I} - \boldsymbol{\tau}_l) = \frac{\rho_l\,\mathbf{u}_l}{1 - \alpha}\left[\frac{\partial \alpha}{\partial t} + \mathbf{u}_l \cdot \nabla \alpha\right] - \frac{\alpha}{1 - \alpha}\,\nabla \cdot (p\,\mathbf{I} - \boldsymbol{\tau}_l)
```

**Energy:**

```math
\frac{\partial E_l}{\partial t} + \nabla \cdot \bigl[(E_l + p)\,\mathbf{u}_l - \boldsymbol{\tau}_l \cdot \mathbf{u}_l\bigr] = \frac{E_l}{1 - \alpha}\left[\frac{\partial \alpha}{\partial t} + \mathbf{u}_l \cdot \nabla \alpha\right] - \frac{\alpha}{1 - \alpha}\,\nabla \cdot (p\,\mathbf{u}_l - \boldsymbol{\tau}_l \cdot \mathbf{u}_l)
```

The left-hand side is the standard conservation law for the liquid phase. The right-hand side source terms capture the effect of the bubbles on the host
liquid.

**Void fraction via regularization kernel:**

```math
\alpha(\mathbf{x}) = \sum_n V_n\,\delta_\sigma(\mathbf{x} - \mathbf{x}_n)
```

where $\delta_\sigma$ is a Gaussian kernel:

```math
\delta_\sigma(\mathbf{r}) = \frac{1}{(2\pi\sigma^2)^{3/2}}\exp\!\left(-\frac{|\mathbf{r}|^2}{2\sigma^2}\right)
```

with $\sigma = \varepsilon_b \max(\Delta x^{1/3}_\text{cell},\;R_\text{bubble})$.

Each bubble is tracked individually with Keller-Miksis dynamics and 4th-order adaptive Runge-Kutta time integration.

**Translational motion (`vel_model > 0`):**

Bubbles may also translate through the carrier flow. Let $\mathbf{x}_b$ be the bubble position, $\mathbf{u}_b$ its velocity, $a$ its radius, and $\mathbf{u}_l(\mathbf{x}_b)$ the carrier velocity interpolated to the bubble location (a Lagrange polynomial of order `fd_order`, which must be set when `vel_model > 0`).

- **Tracer bubbles (`vel_model = 1`)** follow the local carrier velocity

```math
\frac{d\mathbf{x}_b}{dt} = \mathbf{u}_l(\mathbf{x}_b).
```

- **Newton's second law (`vel_model = 2`)** integrates the bubble momentum

```math
m_b\,\frac{d\mathbf{u}_b}{dt} = \mathbf{F}_D + \mathbf{F}_p + \mathbf{F}_g, \qquad \frac{d\mathbf{x}_b}{dt} = \mathbf{u}_b,
```

  with bubble mass $m_b$ and forces acting on the slip velocity $\mathbf{u}_\text{rel} = \mathbf{u}_b - \mathbf{u}_l$:

| Force | `case.py` control | Non-dimensional form |
|---|---|---|
| Drag $\mathbf{F}_D$ | `drag_model` | $-\,c_D\,\pi\,a\,\mathbf{u}_\text{rel} / \text{Re}$, with $c_D = 4$ free-slip (\cite Hadamard1911; \cite Rybczynski1911), $c_D = 6$ no-slip Stokes (\cite Stokes1851), $c_D = 12$ Levich (\cite Levich1962) |
| Pressure $\mathbf{F}_p$ | `pressure_force` | $-V_b\,\nabla p$, with bubble volume $V_b = \frac{4}{3}\pi a^3$ |
| Gravity $\mathbf{F}_g$ | `gravity_force` | $m_b\,\mathbf{g}$, with $\mathbf{g}$ the body-force acceleration |

Here, $\text{Re}$ is the mixture Reynolds number, which is the same `fluid_pp%%Re(1)` that scales the viscous stress tensor (@ref sec-two-viscosities), so the drag scales with the liquid viscosity. The magnitude of the three drag models increases in the order free-slip $<$ no-slip $<$ Levich. See \cite Magnaudet2000 for a review of these bubble-drag regimes.

---

## 7. Fluid-Structure Interaction

### 7.1 Hypoelastic Model (`hypoelasticity = .true.`) (\cite Rodriguez19; \cite Wilfong26 Sec. 4.1.6)

**Source:** `src/simulation/m_hypoelastic.fpp`

**Cauchy stress decomposition:**

```math
\sigma_{ij} = -p\,\delta_{ij} + \tau_{ij}^{(v)} + \tau_{ij}^{(e)}
```

**Elastic energy contribution to total energy:**

```math
E = e + \frac{|\mathbf{u}|^2}{2} + \frac{\boldsymbol{\tau}^e : \boldsymbol{\tau}^e}{4\,\rho\,G}
```

**Elastic stress evolution:**

```math
\frac{\partial (\rho\,\boldsymbol{\tau}^e)}{\partial t} + \nabla \cdot (\rho\,\boldsymbol{\tau}^e \otimes \mathbf{u}) = \mathbf{S}^e
```

**Source term:**

```math
\mathbf{S}^e = \rho\bigl(\mathbf{l} \cdot \boldsymbol{\tau}^e + \boldsymbol{\tau}^e \cdot \mathbf{l}^T - \boldsymbol{\tau}^e\,\text{tr}(\mathbf{D}) + 2G\,\mathbf{D}^d\bigr)
```

where $\mathbf{l} = \nabla \mathbf{u}$ is the velocity gradient and $\mathbf{D}^d = \mathbf{D} - \frac{1}{3}\text{tr}(\mathbf{D})\,\mathbf{I}$ is the deviatoric strain rate.

**Lie objective temporal derivative (Kelvin-Voigt):**

```math
\hat{\boldsymbol{\tau}}^e = \frac{D\boldsymbol{\tau}^e}{Dt} - \mathbf{l} \cdot \boldsymbol{\tau}^e - \boldsymbol{\tau}^e \cdot \mathbf{l}^T + \boldsymbol{\tau}^e\,\text{tr}(\mathbf{D}) = 2G\,\mathbf{D}^d
```

In 3D, this formulation adds 6 additional transport equations (symmetric stress tensor:
$\tau_{xx}^e, \tau_{xy}^e, \tau_{yy}^e, \tau_{xz}^e, \tau_{yz}^e, \tau_{zz}^e$).

### 7.2 Hyperelastic Model (`hyperelasticity = .true.`) (\cite Kamrin12; \cite Wilfong26 Sec. 4.1.6)

**Source:** `src/simulation/m_hyperelastic.fpp`

Built on the Reference Map Technique (`rmt = .true.`): rather than transporting the stress
itself, a field $\boldsymbol{\xi}$, the material point's position in its undeformed reference
configuration, is advected with the flow, and the stress is recovered algebraically from it every
time step.

**Reference map evolution:**

```math
\frac{\partial (\rho\,\boldsymbol{\xi})}{\partial t} + \nabla \cdot (\rho\,\boldsymbol{\xi} \otimes \mathbf{u}) = 0
```

**Deformation gradient from reference map:**

```math
\mathbf{F} = (\nabla \boldsymbol{\xi})^{-1}
```

**Left Cauchy-Green tensor:**

```math
\mathbf{b} = \mathbf{F}\,\mathbf{F}^T
```

**Neo-Hookean Cauchy stress (`hyper_model = 1`):**

```math
\boldsymbol{\tau}^e = \frac{G}{J}\left(\mathbf{b} - \frac{\text{tr}(\mathbf{b})}{3}\,\mathbf{I}\right)
```

where $J = \det(\mathbf{F})$.

**Mooney-Rivlin Cauchy stress (`hyper_model = 2`):**

```math
\boldsymbol{\tau}^e = \frac{1}{J}\left[G\,\mathrm{dev}(\mathbf{b}) - 2\,C_2\,\mathrm{dev}(\mathbf{b}^{-1})\right]
```

where $C_2$ is `fluid_pp(i)%%Ca_inv_2`, a second independent material constant (requires
`fluid_pp(i)%%Ca_inv_2` to be set); this reduces exactly to the Neo-Hookean stress above at
$C_2 = 0$. $\mathbf{b}^{-1}$ is computed from $\mathbf{b}$'s own adjugate and
determinant ($\det(\mathbf{b}) = J^2$), not by inverting the deformation gradient a second
time. Derived and verified in `misc/hyperelastic_acoustic_tensor.py`'s `mooney_rivlin()` (the
continuum form, objectivity, and the $C_2 = 0$ reduction) and
`mooney_rivlin_implementation_check()` (the discrete identities the implementation relies on).

**Hyperelastic energy:**

```math
e^e = \frac{G\bigl(I_{\mathbf{b}} - 3\bigr)/2 + C_2\bigl(I\!I_{\mathbf{b}} - 3\bigr)}{J}, \qquad
I_{\mathbf{b}} = \text{tr}(\mathbf{b}), \quad I\!I_{\mathbf{b}} = \frac{1}{2}\bigl(\text{tr}(\mathbf{b})^2 - \text{tr}(\mathbf{b}^2)\bigr)
```

($C_2 = 0$ for Neo-Hookean, recovering $e^e = G(I_{\mathbf{b}}-3)/(2J)$.) The strain-energy
functions themselves are per unit REFERENCE volume; the division by $J$ puts $e^e$ per unit
current volume, which is what the mixture energy $\rho E$ is measured in. The pressure and
total energy are corrected by $e^e$ (divided by $\gamma$ for the pressure, undivided for
the energy) after this update, the same way the hypoelastic model above corrects for its own
elastic energy.

**Initial condition.** The reference map is the input, and the stress follows from it, so a
deformed (pre-stressed) initial state is given by writing $\boldsymbol{\xi}$ itself rather than
a stress. pre_process evaluates the whole constitutive chain from that map before it converts to
conservative variables, so the $t = 0$ files carry the stress and the strain energy. See
@ref pre-stressed-initial-conditions "Pre-Stressed Initial Conditions" in the case guide for
how to specify one, what the map must satisfy, and why a pre-stretch is not held at a
non-periodic boundary.

**Direct wave speed (`wave_speeds = 1`, HLL only):** the flat hypoelastic correction
$4G/(3\rho)$ is replaced by the finite-strain acoustic-tensor correction

```math
c^2 \to c^2 + \frac{2\,G\,(\text{tr}(\mathbf{b}) - B_{nn})}{3\,J\,\rho}
+ \frac{4\,C_2\,(5\,B^{-1}_{nn} - \text{tr}(\mathbf{b}^{-1}))}{3\,J\,\rho},
```

which reduces to the hypoelastic constant at $\mathbf{b} = \mathbf{I}$, $J = 1$, and to
the Neo-Hookean-only correction above at $C_2 = 0$. $B_{nn}$ and $B^{-1}_{nn}$ are
the direction-aligned (sweep-direction) diagonal entries of $\mathbf{b}$ and
$\mathbf{b}^{-1}$, stashed by `m_hyperelastic.fpp` per cell (alongside their traces and
$J$) and read directly at the interface for whichever direction is swept -- exact for any
deformation state, not an isotropic or small-strain approximation, since neither tensor needs
reconstructing there. Derived and verified symbolically in
`misc/hyperelastic_acoustic_tensor.py`'s `mooney_rivlin()` (Step 5). Available with the HLL
and HLLC Riemann solvers, and not compatible with `cyl_coord`. In HLLC the elastic stress enters the
momentum and energy fluxes through the same contact-wave construction hypoelasticity uses --
the tangential-momentum jump relations it rests on are conservation statements, independent of
how the stress is constituted -- while the stress-equation fluxes are skipped, since a
hyperelastic stress is recomputed from the reference map every RHS call.

**1D and 2D:** directions beyond num_dims are frozen at an identity stretch (no
deformation) -- the same convention `hypoelasticity` uses when its own velocity components beyond
num_dims do not exist. In 2D, $\mathbf{F}$ is the 2x2 in-plane gradient with
$F_{33} = 1$; in 1D, $\mathbf{F}$ is the scalar $\partial \xi_x/\partial x$ with
$F_{22} = F_{33} = 1$. $J$, $\text{tr}(\mathbf{b})$, and the deviatoric stress all
reduce to the same formulas above with the frozen directions contributing exactly 1 to
$\text{tr}(\mathbf{b})$ per direction -- verified by embedding the reduced 1D/2D algebra into
the full 3x3 machinery and checking both give the same answer, in
`misc/hyperelastic_acoustic_tensor.py`'s plane_strain_reduction(). Branched on num_dims at
runtime (a module variable, the same way `hypoelasticity` branches its own dimension-dependent
code) rather than at Fypp preprocessing time: num_dims is only available as an Fypp constant
under case_optimization builds, so a runtime branch is required for this to compile in the
default build.

### 7.3 Continuum Damage (`cont_damage = .true.`) (\cite Cao19; \cite Spratt24 Sec. 4.1.2)

**Source:** `src/simulation/m_hypoelastic.fpp`

A scalar damage field $D \in [0,1]$ is transported with the damageable-solid partial mass
$m_s = \sum_{i:\,G_i > 0} \alpha_i \rho_i$

```math
\frac{\partial (m_s D)}{\partial t} + \nabla \cdot (m_s D\, \mathbf{u}) = m_s\,\dot{D}
```

Damage grows when the maximum principal Cauchy stress
$\sigma_1 = \lambda_{\max}(-p\mathbf{I} + \boldsymbol{\tau}^e)$ exceeds $\tau^*$

```math
\dot{D} = \bigl(\bar{\alpha}\,\max(\sigma_1 - \tau^*,\, 0)\bigr)^{s}
```

The damaged shear modulus is

```math
G = G_0(1-D),
```

and is used in the elastic stress evolution and HLL/HLLC wave speeds. The elastic energy uses the undamaged modulus
$G_0$.

## 8. Phase Change (`relax = .true.`) (\cite Wilfong26 Sec. 4.1.3)

**Source:** `src/common/m_phase_change.fpp`

### 8.1 pT-Relaxation (`relax_model = 5`) (\cite Saurel08)

The pT-relaxation model is an $N$-fluid pressure-temperature equilibrium. The equilibrium condition is

```math
f(p) = \sum_i \alpha_i - 1 = 0
```

**Temperature from energy conservation:**

```math
T = \frac{\rho e + p - \sum_i (\alpha_i \rho_i)\,q_{v,i}}{\sum_i (\alpha_i \rho_i)\,c_{v,i}\,\gamma_i}
```

**Newton residual:**

```math
g(p) = \sum_i \frac{(\gamma_i - 1)\,(\alpha_i \rho_i)\,c_{v,i}}{(p + \pi_{\infty,i})} \cdot \frac{\rho e + p - \sum_j (\alpha_j \rho_j)\,q_{v,j}}{\sum_j (\alpha_j \rho_j)\,c_{v,j}\,\gamma_j}
```

This equation is solved via Newton's method for the equilibrium pressure.

### 8.2 pTg-Relaxation (`relax_model = 6`) (\cite Zein10)

Two coupled equations for $(\alpha_1 \rho_1,\;p)$:

**Gibbs free energy equilibrium (Clausius-Clapeyron):**

```math
F_1 = T\left[(c_{v,l}\gamma_l - c_{v,v}\gamma_v)(1 - \ln T) - (q'_l - q'_v) + c_{v,l}(\gamma_l - 1)\ln(p + \pi_{\infty,l}) - c_{v,v}(\gamma_v - 1)\ln(p + \pi_{\infty,v})\right] + q_{v,l} - q_{v,v} = 0
```

**Energy conservation constraint:**

```math
F_2 = \rho e + p + m_l\,(q_{v,v} - q_{v,l}) - m_T\,q_{v,v} - m_{qD} + \frac{m_l\,(c_{v,v}\,\gamma_v - c_{v,l}\,\gamma_l) - m_T\,c_{v,v}\,\gamma_v - m_{cpD}}{m_l\left(\frac{c_{v,l}\,(\gamma_l - 1)}{p + \pi_{\infty,l}} - \frac{c_{v,v}\,(\gamma_v - 1)}{p + \pi_{\infty,v}}\right) + \frac{m_T\,c_{v,v}\,(\gamma_v - 1)}{p + \pi_{\infty,v}} + m_{cvgp}} = 0
```

where $m_T$ is the total mass, $m_l = \alpha_l \rho_l$ is the liquid partial density, and $m_{qD}$, $m_{cpD}$, $m_{cvgp}$ are auxiliary thermodynamic sums over additional fluids (beyond the phase-changing pair).

The two equations are solved via 2D Newton-Raphson.

---

## 9. Chemistry and Combustion (`chemistry = .true.`) (\cite Wilfong26 Sec. 4.1.7)

**Source:** `src/common/m_chemistry.fpp`

**Species transport:**

```math
\frac{\partial (\rho_g\,Y_m)}{\partial t} + \frac{\partial (\rho_g\,u_i\,Y_m)}{\partial x_i} = W_m\,\dot{\omega}_m
```

**Net production rate:**

```math
\dot{\omega}_m = \sum_n (\nu''_{mn} - \nu'_{mn})\,\mathcal{R}_n
```

**Reaction rate (law of mass action):**

```math
\mathcal{R}_n = k_n(T)\left[\prod_j \left(\frac{\rho_g\,Y_j}{W_j}\right)^{\nu'_{jn}} - \frac{1}{K_n}\prod_k \left(\frac{\rho_g\,Y_k}{W_k}\right)^{\nu''_{kn}}\right]
```

**Arrhenius rate:**

```math
k_n(T) = A_n\,T^{b_n}\exp\!\left(-\frac{T_{a,n}}{T}\right)
```

**Molecular diffusion** (`transport_model`):
- **Mixture-average:** Species-specific diffusion coefficients $D_m^\text{mix}$, mass flux: $\dot{m}_k = \rho\,D_k^\text{mix}\,(W_k / W_\text{mix})\,\partial X_k / \partial x$
- **Unity Lewis number:** $D_m = \lambda / (\rho\,c_p)$

Enthalpy flux with diffusion:

```math
q_\text{diff} = \lambda\,\frac{\partial T}{\partial x} + \sum_k h_k\,\dot{m}_k
```

MFC's own thermochemistry generator compiles reaction mechanisms into Fortran while using Cantera to load mechanism and transport data. The generator derives from the Fortran path of Pyrometheus (\cite Cisneros26), and its MIT attribution is retained. The generated routines support CPU, OpenACC, and OpenMP execution. MFC does not require Pyrometheus, JAX, or automatic differentiation. See @ref thermochemistry "Thermochemistry Implementation".

---

## 10. Surface Tension (`surface_tension = .true.`) (\cite Schmidmayer17; \cite Wilfong26 Sec. 4.1.8)

**Source:** `src/simulation/m_surface_tension.fpp`

**Color function advection:**

```math
\frac{\partial c}{\partial t} + \mathbf{u} \cdot \nabla c = 0
```

**Capillary stress tensor (CSF model):**

```math
\boldsymbol{\Omega} = -\sigma\left(\|\nabla c\|\,\mathbf{I} - \frac{\nabla c \otimes \nabla c}{\|\nabla c\|}\right)
```

In component form, with $\hat{w}_i = (\partial c / \partial x_i) / \|\nabla c\|$

```math
\Omega_{xx} = -\sigma\,(\hat{w}_y^2 + \hat{w}_z^2)\,\|\nabla c\|, \qquad \Omega_{xy} = \sigma\,\hat{w}_x\,\hat{w}_y\,\|\nabla c\|
```

The capillary stress divergence is added to the momentum equation, $\partial(\rho\mathbf{u})/\partial t + \nabla\cdot(\rho\mathbf{u}\otimes\mathbf{u} + p\mathbf{I} + \boldsymbol{\Omega} - \boldsymbol{\tau}^v) = 0$. In the model's total energy, which includes the capillary mixture energy

```math
\varepsilon_0 = \sigma\,\|\nabla c\|
```

the energy equation is

```math
\frac{\partial (\rho E + \varepsilon_0)}{\partial t} + \nabla \cdot \bigl[(\rho E + \varepsilon_0 + p)\,\mathbf{u} + (\boldsymbol{\Omega} - \boldsymbol{\tau}^v) \cdot \mathbf{u}\bigr] = 0
```

MFC's energy variable is $\rho E$ without $\varepsilon_0$ (the pressure is computed from it), and it takes the capillary force's work on the motion:

```math
\frac{\partial (\rho E)}{\partial t} + \nabla \cdot \bigl[(\rho E + p)\,\mathbf{u} - \boldsymbol{\tau}^v \cdot \mathbf{u}\bigr] = -(\nabla\cdot\boldsymbol{\Omega})\cdot\mathbf{u}
```

so the capillary terms leave the internal energy unchanged, as in the model. The work is evaluated with the cell velocity that receives the force. A face flux $\boldsymbol{\Omega}\cdot\mathbf{u}$ with the Riemann face velocities differs from it wherever the face and cell velocities differ, as across a diffuse interface at its Laplace pressure jump, and the difference heated or cooled the interface cells. The work term is non-conservative, so the jump conditions of a shock inside the interface band depend on the discretisation; the effect is small unless the Weber number is of order one.

---

## 11. Magnetohydrodynamics

### 11.1 Ideal MHD (`mhd = .true.`) (\cite Wilfong26 Sec. 4.1.9)

**Continuity:**

```math
\frac{\partial \rho}{\partial t} + \nabla \cdot (\rho\,\mathbf{u}) = 0
```

**Momentum:**

```math
\frac{\partial (\rho\,\mathbf{u})}{\partial t} + \nabla \cdot \left[\rho\,\mathbf{u} \otimes \mathbf{u} + \left(p + \frac{|\mathbf{B}|^2}{2}\right)\mathbf{I} - \mathbf{B} \otimes \mathbf{B}\right] = 0
```

**Energy:**

```math
\frac{\partial \mathcal{E}}{\partial t} + \nabla \cdot \left[\left(\mathcal{E} + p + \frac{|\mathbf{B}|^2}{2}\right)\mathbf{u} - (\mathbf{u} \cdot \mathbf{B})\,\mathbf{B}\right] = 0
```

**Induction:**

```math
\frac{\partial \mathbf{B}}{\partial t} + \nabla \cdot (\mathbf{u} \otimes \mathbf{B} - \mathbf{B} \otimes \mathbf{u}) = 0
```

**Total energy:**

```math
\mathcal{E} = \rho\,e + \frac{1}{2}\rho\,|\mathbf{u}|^2 + \frac{|\mathbf{B}|^2}{2}
```

**Fast magnetosonic speed:**

```math
c_f = \sqrt{\frac{1}{2}\left(c_s^2 + v_A^2 + \sqrt{(c_s^2 + v_A^2)^2 - 4\,c_s^2\,v_A^2\cos^2\theta}\right)}
```

**Alfven speed:**

```math
v_A = \sqrt{\frac{|\mathbf{B}|^2}{\rho}}
```

Ideal MHD uses the HLLD Riemann solver (`riemann_solver = 4`). Hyperbolic divergence cleaning (`hyper_cleaning = .true.`) uses the GLM
method (\cite Dedner02).

### 11.2 Relativistic MHD (`relativity = .true.`) (\cite Wilfong26 Sec. 4.1.10)

**Conserved variables:**

```math
\mathbf{U} = (D,\;\mathbf{m},\;\tau,\;\mathbf{B})^T
```

where:

```math
D = \Gamma\,\rho, \qquad \mathbf{m} = \Gamma^2\rho h\,\mathbf{u} + |\mathbf{B}|^2\mathbf{u} - (\mathbf{u} \cdot \mathbf{B})\,\mathbf{B}
```

```math
\tau = \Gamma^2\rho h - p + \frac{|\mathbf{B}|^2}{2} + \frac{|\mathbf{u}|^2|\mathbf{B}|^2 - (\mathbf{B} \cdot \mathbf{u})^2}{2} - \Gamma\,\rho
```

Primitive recovery uses Newton-Raphson on the nonlinear conserved-to-primitive relation.

---

## 12. Information Geometric Regularization (`igr = .true.`) (\cite Wilfong25a)

**Source:** `src/simulation/m_igr.fpp`

<b>Modified momentum with entropic pressure $\Sigma$:</b>

```math
\frac{\partial (\rho\,\mathbf{u})}{\partial t} + \nabla \cdot \bigl[\rho\,\mathbf{u} \otimes \mathbf{u} + (p + \Sigma)\,\mathbf{I} - \boldsymbol{\tau}\bigr] = 0
```

<b>Elliptic PDE for $\Sigma$:</b>

```math
\alpha\left[\text{tr}(\nabla \mathbf{u})^2 + \text{tr}^2(\nabla \mathbf{u})\right] = \frac{\Sigma}{\rho} - \alpha\,\nabla \cdot \left(\frac{\nabla \Sigma}{\rho}\right)
```

where $\alpha \sim \Delta x^2$ (regularization strength proportional to mesh spacing squared)

```math
\alpha_\text{IGR} = \alpha_\text{factor} \cdot \max(\Delta x,\;\Delta y,\;\Delta z)^2
```

**RHS strain-rate source (3D):**

```math
\text{RHS} = \alpha\left[2\left(\frac{\partial u}{\partial y}\frac{\partial v}{\partial x} + \frac{\partial u}{\partial z}\frac{\partial w}{\partial x} + \frac{\partial v}{\partial z}\frac{\partial w}{\partial y}\right) + \left(\frac{\partial u}{\partial x}\right)^2 + \left(\frac{\partial v}{\partial y}\right)^2 + \left(\frac{\partial w}{\partial z}\right)^2 + (\nabla \cdot \mathbf{u})^2\right]
```

**Iterative solver:** Jacobi (`igr_iter_solver = 1`) or Gauss-Seidel (`igr_iter_solver = 2`), up to `num_igr_iters` iterations (default 5).

IGR uses the Lax-Friedrichs flux (replaces WENO + Riemann solver).

---

## 13. Body Forces (`bf_x`, `bf_y`, `bf_z`)

**Source:** `src/simulation/m_body_forces.fpp`

**Time-dependent acceleration:**

```math
a_i(t) = g_i + k_i\sin(\omega_i\,t - \phi_i)
```

**Momentum source:**

```math
\frac{\partial (\rho\,u_i)}{\partial t}\bigg|_\text{bf} = \rho\,a_i(t)
```

**Energy source:**

```math
\frac{\partial E}{\partial t}\bigg|_\text{bf} = \rho\,\mathbf{u} \cdot \mathbf{a}(t)
```

**Mean pressure gradient** (`mean_dpdx`, `mean_mflux`), $f_i = -\partial\bar p/\partial x_i$:

```math
\frac{\partial (\rho\,u_i)}{\partial t}\bigg|_\text{mpg} = f_i, \qquad \frac{\partial E}{\partial t}\bigg|_\text{mpg} = \mathbf{u}\cdot\mathbf{f}
```

For a target bulk mass flux $Q_i^\ast$, $f_i^{n+1} = f_i^n + (G/\Delta t)(Q_i^\ast - 2Q_i^n + Q_i^{n-1})$.

**Mean gas temperature source** (`mean_qdot`, `mean_temp`):

```math
\frac{\partial E}{\partial t}\bigg|_\text{mts} = \dot q, \qquad \dot q^{n+1} = \dot q^n + \frac{G\,\overline{\rho c_v}}{\Delta t}\left(T_b^\ast - 2T_b^n + T_b^{n-1}\right),
```

with $T_b$ the mass-averaged fluid temperature. For `mean_temp_wall` $= T_s$, $\dot q$ becomes the local $\beta[\rho c_p u_1 \psi - \partial_x(\lambda\psi) - \lambda\partial_x\psi + \beta\lambda\psi]$, $\psi = T - T_s$, with $\beta$ from $\dot q V_f = \beta(\sum\rho c_p u_1\psi\,dV + \beta\sum\lambda\psi\,dV)$ and the controller on the mixing-cup $T_m$: the periodic part of the thermally developed $T = T_s + \psi e^{-\beta x}$. When viscosity is on, the dissipation $\tau : \nabla u$ is removed from the energy equation of the fluid cells in this mode, since the developed state excludes it (\cite Patankar1977).

---

## 14. Acoustic Sources (`acoustic_source = .true.`)

**Source:** `src/simulation/m_acoustic_src.fpp`

Acoustic source terms are added to the RHS of the governing equations.

The formulation follows \cite Maeda17.

**Discrete delta function (spatial support):**

```math
\delta_h(r) = \frac{1}{(2\pi\sigma^2)^{d/2}}\exp\!\left(-\frac{r^2}{2\sigma^2}\right)
```

**Forcing form (added to conservative variables):**

```math
\mathbf{s}_\text{ac} = \Omega_\Gamma\,f(t)\left[\frac{1}{c_0},\;\cos\theta,\;\sin\theta,\;\frac{c_0^2}{\gamma - 1}\right]^T
```

**Temporal profiles:**
- **Sine** (`pulse = 1`): $S(t) = M\sin(\omega(t - t_\text{delay}))$
- **Gaussian** (`pulse = 2`): $S(t) = M\exp\!\bigl(-\frac{1}{2}((t - t_\text{delay})/\sigma_t)^2\bigr)$
- **Square** (`pulse = 3`): $S(t) = M\,\text{sign}(\sin(\omega(t - t_\text{delay})))$
- **Broadband** (`pulse = 4`): superposition of multiple frequencies across a bandwidth

**Spatial supports:** planar, spherical transducer, cylindrical transducer, transducer array (arcuate, annular, circular).

---

## 15. Numerical Methods

### 15.1 Spatial Reconstruction

#### WENO (`weno_order = 3, 5, 7`)

**Source:** `src/simulation/m_weno.fpp`

Weighted sum of candidate polynomials at cell interfaces:

```math
f_{i+1/2} = \sum_r \omega_r\,f_{i+1/2}^{(r)}
```

**WENO-JS** (\cite Jiang96, default):

```math
\alpha_r = \frac{d_r}{(\beta_r + \varepsilon)^2}, \qquad \omega_r = \frac{\alpha_r}{\sum_s \alpha_s}
```

where $d_r$ are ideal weights, $\beta_r$ are smoothness indicators, and $\varepsilon$ is a small regularization parameter (`weno_eps`).

**WENO-M** (`mapped_weno = .true.`): \cite Henrick05 mapped weights for improved accuracy at critical points:

```math
\omega_M^{(r)} = \frac{d_r\bigl(1 + d_r - 3\omega_0^{(r)} + (\omega_0^{(r)})^2\bigr)\,\omega_0^{(r)}}{d_r^2 + \omega_0^{(r)}(1 - 2d_r)}, \qquad \omega^{(r)} = \frac{\omega_M^{(r)}}{\sum_s \omega_M^{(s)}}
```

**WENO-Z** (`wenoz = .true.`): \cite Borges08 improved weights with global smoothness measure:

```math
\alpha_r = d_r\left(1 + \left(\frac{\tau}{\beta_r + \varepsilon}\right)^q\right), \qquad \tau = |\beta_0 - \beta_{k-1}|
```

The parameter $q$ controls the convergence rate at critical points (typically $q = 1$ for fifth-order reconstruction, as used in MFC).

**TENO** (`teno = .true.`): \cite Fu16 targeted ENO with smoothness threshold $C_T$ (`teno_CT`):

```math
\gamma_r = 1 + \frac{\tau}{\beta_r}, \qquad \xi_r = \frac{\gamma_r}{\sum_s \gamma_s}
```

If $\xi_r < C_T$, set $\alpha_r = 0$ (stencil excluded).

Primitive variables are reconstructed, which keeps material interfaces in pressure and velocity equilibrium (no spurious oscillations). The cell values are converted from the conserved averages cell by cell and treated as averages of the primitives. Because that conversion is exact only where the primitives are linear in the conserved variables (uniform u and p), the spatial order on nonlinear smooth flows is two for every `weno_order`. In multiple dimensions, the single-point (midpoint) face flux of the dimension-by-dimension scheme is a second such limit \cite ZhangZhangShu2011. The reconstruction order still sets the error at moderate resolution and the shock capturing. See @ref validation_vortex_order.

#### MUSCL (`muscl_order = 2`)

**Source:** `src/simulation/m_muscl.fpp`

```math
q_L(j) = q(j) - \frac{1}{2}\,\phi(r)\,\Delta q, \qquad q_R(j) = q(j) + \frac{1}{2}\,\phi(r)\,\Delta q
```

**Five slope limiters** (`muscl_lim`):
1. **Minmod:** $\phi = \text{sign}(a)\,\min(|a|,\;|b|)$ if $ab > 0$, else $0$
2. **MC (Monotonized Central):** $\phi = \text{sign}(a)\,\min(2|a|,\;2|b|,\;\frac{1}{2}(|a|+|b|))$ if $ab > 0$
3. **OSPRE (Van Albada):** $\phi = (a^2 b + a b^2)/(a^2 + b^2)$
4. **Van Leer:** $\phi = 2ab/(a + b)$ if $ab > 0$
5. **Superbee:** $\phi = \text{sign}(a)\,\max(\min(2|a|,|b|),\;\min(|a|,2|b|))$ if $ab > 0$

where $a$ and $b$ are the left and right slope differences.

**THINC interface compression** (`int_comp = .true.`): applies hyperbolic tangent compression near material interfaces

```math
q_\text{THINC} = q_{\min} + \frac{q_{\max}}{2}\left(1 + \text{sign}(s)\,\frac{\tanh(\beta) + A}{1 + A\,\tanh(\beta)}\right)
```

where

```math
A = \frac{\exp(\text{sign}(s)\,\beta\,(2C - 1))\,/\,\cosh(\beta) - 1}{\tanh(\beta)}
```

and $\beta$ controls compression steepness.

#### IGR Reconstruction

IGR uses 5th-order or 3rd-order polynomial interpolation without WENO nonlinear weights, together with the Lax-Friedrichs numerical flux.
Stencil coefficients:

**5th-order:** $\text{coeff}_L = [-3/60,\;27/60,\;47/60,\;-13/60,\;2/60]$

**3rd-order:** $\text{coeff}_L = [2/6,\;5/6,\;-1/6]$

### 15.2 Riemann Solvers

**Source:** `src/simulation/m_riemann_solvers.fpp`

#### HLL (`riemann_solver = 1`) (\cite Harten83)

```math
\mathbf{F}^\text{HLL} = \frac{S_R\,\mathbf{F}_L - S_L\,\mathbf{F}_R + S_L\,S_R\,(\mathbf{q}_R - \mathbf{q}_L)}{S_R - S_L}
```

with wave speed estimates $S_L = \min(u_L - c_L,\;u_R - c_R)$, $S_R = \max(u_R + c_R,\;u_L + c_L)$.

#### HLLC (`riemann_solver = 2`) (\cite Toro94)

HLLC is a four-state solver that resolves the contact discontinuity. The star-state satisfies

```math
p_L^* = p_R^* = p^*, \qquad u_L^* = u_R^* = u^*
```

#### Lax-Friedrichs (`riemann_solver = 5`)

Lax-Friedrichs flux, an HLL-type flux with symmetric wave speeds $S_R = -S_L = \max(|\mathbf{u}_L|, |\mathbf{u}_R|) + \max(c_L, c_R)$.

#### HLLD (`riemann_solver = 4`, MHD or hypoelasticity)

**MHD HLLD.** This seven-state solver for ideal MHD resolves fast magnetosonic, Alfven, and contact waves (\cite Miyoshi05). The Riemann fan is divided by outer wave speeds $S_L$, $S_R$, Alfven speeds $S_L^*$, $S_R^*$, and a middle contact $S_M$

```math
S_M = \frac{(S_R - u_R)\rho_R u_R - (S_L - u_L)\rho_L u_L - p_{T,R} + p_{T,L}}{(S_R - u_R)\rho_R - (S_L - u_L)\rho_L}
```

```math
S_L^* = S_M - \frac{|B_x|}{\sqrt{\rho_L^*}}, \qquad S_R^* = S_M + \frac{|B_x|}{\sqrt{\rho_R^*}}
```

where $p_T = p + |\mathbf{B}|^2/2$ is the total (thermal + magnetic) pressure. Continuity of normal velocity and total pressure is enforced across the Riemann fan.

**Hypoelastic HLLD.** This solver shares the five-wave Riemann fan structure with MHD HLLD but differs substantially in formulation. Elastic shear waves play the role of Alfven waves. The total pressure is $p_T = p - \tau_{nn}$, and the shear wave impedance is $C = \hat{\rho}(\hat{G} + \hat{\tau}_{nn})$. However, the non-conservative multi-component elastic stress equations require a dedicated treatment distinct from the MHD solver, particularly at material interfaces where $G$ is discontinuous.

The solver uses an **anchored dual-pass** formulation. Each Riemann solve at interface $j{+}1/2$ requires cell-centered quantities for the non-conservative products. These are taken as cell-centered values from the cell that the flux will update instead of from the reconstructed interface states.

```math
\mathbf{F}_{j+1/2}^{\text{left}} = \text{HLLD}\!\left(\mathbf{q}_{j+1/2}^L,\;\mathbf{q}_{j+1/2}^R;\;\mathbf{q}_{\text{cell},\,j}\right), \qquad \mathbf{F}_{j-1/2}^{\text{right}} = \text{HLLD}\!\left(\mathbf{q}_{j-1/2}^L,\;\mathbf{q}_{j-1/2}^R;\;\mathbf{q}_{\text{cell},\,j}\right)
```

```math
\frac{d\mathbf{U}_j}{dt} = \frac{1}{\Delta x}\!\left(\mathbf{F}_{j-1/2}^{\text{right}} - \mathbf{F}_{j+1/2}^{\text{left}}\right)
```

This formulation enables HLLD to be used with the non-conservative terms that affect the eigenstructure of the quasi-linear Jacobian. Volume fraction advection is built into the HLLD flux and is not treated as a separate non-conservative step.

#### Developer Notes on Non-Conservative Term Implementation

For details on how the Riemann solvers discretize non-conservative terms (volume fraction advection, Kapila $K\,\nabla\!\cdot\!\mathbf{u}$, and hypoelastic velocity gradients) and hand off interface quantities to the RHS, see the notes in `misc/dev_notes/`:

- `HLL_HLLC_non_conservative_terms_derivations.md`  - Mathematical derivation of HLL Method 1 (alpha-interface), Method 2 (u-interface), and HLLC transport traces, including the $S_M\zeta_K$ star-branch construction and ADC blending.
- `Riemann_and_RHS_source_terms_explanations.md`  - Code dataflow: which arrays carry what between m_riemann_solvers and m_rhs, overloading of flux_src, the three NC advection modes (adv_src_mode_alpha_iface, adv_src_mode_vel_iface, adv_src_mode_none), and the nc_iface_vel second export channel.

### 15.3 Time Integration

**Source:** `src/simulation/m_time_steppers.fpp`

#### TVD Runge-Kutta (`time_stepper = 1, 2, 3`) (\cite Gottlieb98)

**RK1 (Forward Euler):**

```math
\mathbf{q}^{n+1} = \mathbf{q}^n + \Delta t\,\mathbf{L}(\mathbf{q}^n)
```

**RK2:**

```math
\mathbf{q}^{(1)} = \mathbf{q}^n + \Delta t\,\mathbf{L}(\mathbf{q}^n)
```

```math
\mathbf{q}^{n+1} = \frac{1}{2}\mathbf{q}^n + \frac{1}{2}\mathbf{q}^{(1)} + \frac{1}{2}\Delta t\,\mathbf{L}(\mathbf{q}^{(1)})
```

**RK3 (SSP):**

```math
\mathbf{q}^{(1)} = \mathbf{q}^n + \Delta t\,\mathbf{L}(\mathbf{q}^n)
```

```math
\mathbf{q}^{(2)} = \frac{3}{4}\mathbf{q}^n + \frac{1}{4}\mathbf{q}^{(1)} + \frac{1}{4}\Delta t\,\mathbf{L}(\mathbf{q}^{(1)})
```

```math
\mathbf{q}^{n+1} = \frac{1}{3}\mathbf{q}^n + \frac{2}{3}\mathbf{q}^{(2)} + \frac{2}{3}\Delta t\,\mathbf{L}(\mathbf{q}^{(2)})
```

#### Adaptive Time Stepping (`adap_dt = .true.`)

Adaptive time stepping uses embedded RK pairs for error estimation and the Hairer-Norsett-Wanner algorithm for the
initial step size.

#### Strang Splitting (\cite Strang68) (for stiff bubble dynamics)

For equations of the form $\partial \mathbf{q}/\partial t = -\nabla \cdot \mathbf{F}(\mathbf{q}) + \mathbf{s}(\mathbf{q})$, the Strang splitting scheme integrates three sub-equations per time step

```math
\frac{\partial \mathbf{q}'}{\partial t} = \mathbf{s}(\mathbf{q}'), \quad t \in [0,\,\Delta t/2], \quad \mathbf{q}'(0) = \mathbf{q}^n
```

```math
\frac{\partial \mathbf{q}''}{\partial t} = -\nabla \cdot \mathbf{F}(\mathbf{q}''), \quad t \in [0,\,\Delta t], \quad \mathbf{q}''(0) = \mathbf{q}'(\Delta t/2)
```

```math
\frac{\partial \mathbf{q}'''}{\partial t} = \mathbf{s}(\mathbf{q}'''), \quad t \in [0,\,\Delta t/2], \quad \mathbf{q}^{n+1} = \mathbf{q}'''(\Delta t/2)
```

The stiff bubble source terms are integrated using an adaptive embedded Runge-Kutta scheme with error control.

### 15.4 CFL Condition

**Inviscid:**

```math
\Delta t = \text{CFL} \cdot \min_{i,j,k}\left(\frac{\Delta x_\text{cell}}{|u| + |v| + |w| + c}\right)
```

**Viscous:**

```math
\Delta t_v = \text{CFL} \cdot \min\left(\frac{\Delta x^2}{\nu}\right)
```

where $c$ is the mixture sound speed and $\nu$ is the kinematic viscosity.

### 15.5 Finite Differences (`fd_order = 1, 2, 4`)

**Source:** `src/common/m_finite_differences.fpp`

Finite differences are used for viscous fluxes and velocity gradients.

**1st-order:**

```math
f'_i = \frac{f_{i+1} - f_i}{x_{i+1} - x_i}
```

**2nd-order centered:**

```math
f'_i = \frac{f_{i+1} - f_{i-1}}{x_{i+1} - x_{i-1}}
```

**4th-order centered:**

```math
f'_i = \frac{-f_{i+2} + 8f_{i+1} - 8f_{i-1} + f_{i-2}}{-x_{i+2} + 8x_{i+1} - 8x_{i-1} + x_{i-2}}
```

**Boundary-adjusted one-sided stencils (3rd-order):**

```math
f'_i\big|_\text{left} = \frac{-3f_i + 4f_{i+1} - f_{i+2}}{x_{i+2} - x_i}
```

```math
f'_i\big|_\text{right} = \frac{3f_i - 4f_{i-1} + f_{i-2}}{x_i - x_{i-2}}
```

### 15.6 All-Mach Pressure Projection (`proj_method = .true.`)

**Source:** `src/simulation/m_projection.fpp`, `src/simulation/m_projection_helpers.fpp` (projection); `src/simulation/m_multigrid.fpp`, `src/simulation/m_multigrid_levels.fpp`, `src/simulation/m_multigrid_exchange.fpp`, `src/simulation/m_multigrid_bottom.fpp` (multigrid pressure solve)

Following \cite Fuster18, the five-equation (`model_eqns = 2`) or six-equation (`model_eqns = 3`) model is advanced with the pressure implicit, so the time step is limited by the flow speed rather than the sound speed. Each Runge-Kutta stage, of effective step $\tau$, has four parts.

**Advection.** Partial densities, volume fractions and momentum are transported by a face velocity $u_f$ kept between stages and upwinded on its sign; the momentum flux is the summed mass flux times the upwind velocity. The pressure is advected, $\partial_t p = -\mathbf{u}_f\cdot\nabla p$, giving $p_\text{adv}$. Energy is not transported.

**Face predictor.** From the advected (star) state,

```math
u^*_f = \frac{1}{2}\left[\left(\frac{\rho u}{\rho}\right)_L + \left(\frac{\rho u}{\rho}\right)_R\right] + \tau\,a_f
```

where $a_f$ is the body-force and, with `surface_tension_model = 2`, capillary acceleration on the face.

**Pressure equation.**

```math
p - \rho c^2\tau^2\,\nabla\cdot\left(\frac{1}{\rho_f}\nabla p\right) = p_\text{adv} - \rho c^2\tau\,\nabla\cdot\mathbf{u}^*_f
```

discretized as a symmetric positive-definite seven-point system with face conductances $A_f/(\rho_f d_f)$, $\rho_f$ the arithmetic face density. It is solved by flexible preconditioned CG, with one V- or K-cycle (\cite Notay08) of geometric multigrid per iteration; see @ref sec-projection-solve-tuning.

**Correction.** The faces take the solved pressure gradient,

```math
u_f = u^*_f - \frac{\tau}{\rho_f}\frac{p_R - p_L}{d_f}
```

so $\nabla\cdot u_f$ matches the solved pressure exactly. Each cell's momentum gains $\rho$ times the mean of its faces' net acceleration (body force and capillary force less the pressure gradient, zero on walls), so a hydrostatic balance on the faces leaves the cells at rest. The energy is rebuilt from the solved pressure, $\rho E = \Gamma p + \Pi_\infty + \rho q_v + \frac{1}{2}\rho|\mathbf{u}|^2$. With `proj_lag_corr` the transported variables are then moved by $u_f - u^\text{old}_f$, the change of the face velocity they were transported with.

Viscous stresses, capillary stresses and heat conduction are explicit; conduction enters the pressure equation as $\partial_t p \mathrel{+}= -\nabla\cdot\mathbf{q}/\Gamma$. Viscous heating does not: the kinetic energy that viscosity removes is not returned to the pressure as heat.

**Six-equation model.** The same four parts apply, with $\rho c^2$ in the pressure equation replaced by a mixture modulus built from the phase moduli $K_k = \rho_k c_k^2$ at the stage's starting pressure: the frozen modulus by default, or Wood's with `proj_woods_modulus`,

```math
K_\text{frozen} = \sum_k \alpha_k K_k, \qquad \frac{1}{K_\text{Wood}} = \sum_k \frac{\alpha_k}{K_k}
```

The phase internal energies are not transported. Each is rebuilt from the equation of state of its phase at the phase pressure

```math
p_k = p + (K - K_k)\,\tau\,\nabla\cdot u_f
```

the solved pressure plus that phase's share of the stage's compression, and the total energy is their sum plus the kinetic energy. With the frozen modulus the phase pressures average back to the solved one, $\sum_k \alpha_k p_k = p$. The stage then ends with the usual pressure relaxation of the six-equation model. Interface compression (`int_comp`) is allowed here, because no phase energy is transported.

**Time step.** `ICFL` becomes the advective $\Delta t\max_d |u_d|/\Delta x_d$ (reported as `AdvCFL`), and `proj_max_acfl` optionally caps the acoustic CFL (`AcCFL`); the viscous, capillary and thermal limits are unchanged.

**Limitations:** `model_eqns = 2` or `3`, stiffened- or ideal-gas fluids, Cartesian coordinates; no AMR, immersed boundaries, chemistry, bubbles, elasticity or MHD. With the five-equation model a mixed interface cell compresses with the advected mixture's modulus, so gas bubbles barely expand or contract with pressure; the six-equation model captures that volume change.

---

## 16. Boundary Conditions

**Source:** `src/simulation/m_cbc.fpp`, `src/simulation/m_compute_cbc.fpp`, `src/common/m_constants.fpp`

### 16.1 Simple BCs

| BC Code | Type |
|---------|------|
| `-1`  | Periodic |
| `-2`  | Reflective |
| `-3`  | Ghost cell extrapolation |
| `-4`  | Riemann extrapolation |
| `-14` | Axis symmetry |
| `-15` | Slip wall |
| `-16` | No-slip wall |

### 16.2 Characteristic BCs (\cite Thompson87, \cite Thompson90; `bc_x%%beg = -5` to `-12`)

**Characteristic decomposition:**

```math
\frac{\partial \mathbf{q}_c}{\partial t} + \mathbf{R}_x\,\boldsymbol{\Lambda}_x\,\mathbf{L}_x\,\frac{\partial \mathbf{q}_c}{\partial x} = 0
```

**Characteristic amplitudes** $\mathcal{L}_1$ through $\mathcal{L}_5$ define wave interactions at boundaries

```math
\mathcal{L}_1 = (u - c)\left(\frac{\partial p}{\partial x} - \rho\,c\,\frac{\partial u}{\partial x}\right), \qquad \mathcal{L}_2 = u\left(c^2\,\frac{\partial \rho}{\partial x} - \frac{\partial p}{\partial x}\right)
```

```math
\mathcal{L}_3 = u\,\frac{\partial v}{\partial x}, \qquad \mathcal{L}_4 = u\,\frac{\partial w}{\partial x}, \qquad \mathcal{L}_5 = (u + c)\left(\frac{\partial p}{\partial x} + \rho\,c\,\frac{\partial u}{\partial x}\right)
```

For non-reflecting boundaries, the incoming wave amplitudes are set to zero.

**GRCBC (incoming wave from ghost point):**

```math
\mathcal{L} = -\boldsymbol{\Lambda}^o\,\mathbf{L}_x\,\frac{\partial \mathbf{q}_c}{\partial x} + n_x\,\lambda^i\,\mathbf{L}_x\,\frac{\mathbf{P}\,(\mathbf{q}_p^{(g)} - \mathbf{q}_p)}{\Delta}
```

**8 types:** slip wall (`-5`), non-reflecting buffer (`-6`), non-reflecting sub. inflow (`-7`), non-reflecting sub. outflow (`-8`), force-free sub. outflow (`-9`), constant-pressure sub. outflow (`-10`), supersonic inflow (`-11`), supersonic outflow (`-12`).

### 16.3 Immersed Boundary Method (`ib = .true.`) (\cite Tseng03; \cite Mittal05; \cite Wilfong26 Sec. 4.1.1)

**Source:** `src/simulation/m_ibm.fpp`

MFC uses a ghost-cell IBM with a level set field $\phi$.

**Image point:**

```math
\mathbf{x}_{ip} = \mathbf{x}_{gp} + 2\,\phi(\mathbf{x}_{gp})\,\hat{\mathbf{n}}
```

**Velocity boundary conditions:**
- **No-slip:** $\mathbf{u}_{gp} = \mathbf{0}$
- **Slip:** $\mathbf{u}_{gp} = \mathbf{u}_{ip} - (\hat{\mathbf{n}} \cdot \mathbf{u}_{ip})\,\hat{\mathbf{n}}$

**Neumann BC** for pressure, density, and volume fractions.

The method supports STL/OBJ geometry import with ray tracing for inside/outside determination.

---

## 17. Low Mach Number Corrections (\cite Wilfong26 Sec. 4.2.4)

**Chen correction** (`low_Mach = 1`, \cite Chen22): anti-dissipation pressure correction (APC) added to the HLLC flux:

```math
p_d = \frac{\rho_L\,\rho_R\,(S_R - u_R)(S_L - u_L)}{\rho_R(S_R - u_R) - \rho_L(S_L - u_L)}
```

```math
\text{APC}_{p\mathbf{u}} = (z - 1)\,p_d\,\hat{\mathbf{n}}, \qquad \text{APC}_{pE} = (z - 1)\,p_d\,S_*
```

The corrected HLLC flux in the star region becomes $\mathbf{F}^{*} + \text{APC}$.

**Thornber correction** (`low_Mach = 2`, \cite Thornber08): modifies the reconstructed velocities at cell interfaces

```math
u'_L = \frac{u_L + u_R}{2} + z\,\frac{u_L - u_R}{2}, \qquad u'_R = \frac{u_L + u_R}{2} - z\,\frac{u_L - u_R}{2}
```

```math
z = \min\!\left(\max\!\left(\frac{|u_L|}{c_L},\;\frac{|u_R|}{c_R}\right),\;1\right)
```

This correction reduces numerical dissipation at low Mach numbers while recovering the standard scheme at high Mach
numbers.

The **artificial Mach number** technique (`pi_fac`) also modifies $\pi_\infty$ to artificially increase the local Mach number.

---

## 18. Flux Limiting

**Volume fraction limiting:** enforces $0 \le \alpha_k \le 1$ and rescales as

```math
\alpha_k \leftarrow \frac{\alpha_k}{\sum_j \alpha_j}
```

**Advective flux limiting** is based on the local volume fraction gradient $\chi$ and is used to prevent spurious oscillations near
material interfaces.
