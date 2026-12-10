# Vanadis v2026.3.1 — full residual SUPG comparison variant

This directory contains a **comparison implementation** of full residual-based
streamline-upwind/Petrov–Galerkin (SUPG) stabilization for Vanadis v2026.3.1.
The primary solver in [`../VANADIS.FOR`](../VANADIS.FOR) uses Directional
Residual (DR) stabilization; it remains the reference implementation for this
development line. This variant is intended for numerical verification and
controlled DR–SUPG comparisons, **not as a replacement for DR**.

To compile the SUPG variant with the standard Vanadis build, copy
`VANADIS_SUPG_3_1.FOR` into the normal working directory as `VANADIS.FOR`
(replacing the DR source there). The build and run procedure is otherwise
identical to that of the original Vanadis v2026.3.1. Keep a copy of the
original DR file before replacing it.

## What differs from DR?

Both variants use the same local weight and the same stabilization parameter:

```math
W_i=N_i+\tau_{\rm DR}\,\mathbf v\cdot\nabla N_i.
```

In DR, the physical diffusion term retains standard Galerkin gradients, while
time, advection, reaction and volume sources use the DR weight. The full SUPG
comparison variant **adds** the strong diffusion residual to the stabilized
volume operator:

```math
H_{ij}^{\rm SUPG}=H_{ij}^{\rm DR}
-\int_{\Omega_e}(W_i-N_i)
  \nabla\cdot(\Lambda\nabla N_j)\,d\Omega.
```

This addition is evaluated at **both** time levels (`n` and `n+1`). The code
calculates physical-space second derivatives for isoparametric, potentially
distorted HEX8 elements. When diagonal diffusion coefficients vary smoothly
inside an element, their spatial gradients are estimated by centered
differences of `diffusion_field`. The current default test has constant,
isotropic diffusion (`Kx=Ky=Kz=K_CFG`), so these gradients are zero.

The same `tau_DR` is deliberately retained rather than switching to another
SUPG tau formula: the comparison isolates the influence of the previously
omitted diffusion-residual term. The mass matrix, time integration (`theta=2/3`),
reaction/source weighting, standard-Galerkin Robin boundary terms, 27-point
HEX8 and 9-point Q4 integration, and EbE/DBCG/CUDA architecture remain the same.

### Exact equivalence on rectangular elements

For axis-aligned rectangular HEX8 elements, the trilinear shape functions
satisfy the following identities in **physical Cartesian coordinates**:

```math
\frac{\partial^2 N_j}{\partial x^2}
=\frac{\partial^2 N_j}{\partial y^2}
=\frac{\partial^2 N_j}{\partial z^2}=0.
```

These identities concern the *pure* second derivatives; mixed second
derivatives need not vanish. If, in addition, the diffusion tensor is diagonal
and its coefficients `Kx`, `Ky` and `Kz` are constant **within each element**,
then

```math
\nabla\cdot(\Lambda\nabla N_j)
=K_x\frac{\partial^2 N_j}{\partial x^2}
+K_y\frac{\partial^2 N_j}{\partial y^2}
+K_z\frac{\partial^2 N_j}{\partial z^2}=0.
```

Thus the strong element-interior diffusion residual vanishes exactly, and
**DR and this SUPG variant have identical element operators** (subject to
equal boundary/time discretization and numerical roundoff). This statement
concerns the element-interior residual; diffusion flux jumps across element
interfaces are a separate issue.

For distorted HEX8 elements, or spatially varying diffusion coefficients, the
strong diffusion residual generally does not vanish, so the two variants need
not be identical.

## Initial DR vs SUPG comparison (10 December 2026)

A user-executed test of both variants used the v3.1 terrain-following test mesh
(2,166 HEX8 elements; 2,800 nodes), a 0/1/4/7 m terrain patch over a 50 m x
50 m cell, and matching model settings:

| Setting | Value |
| --- | ---: |
| Source rate Q | 1 kg/s |
| Diffusion K | 40 m^2/s (isotropic) |
| Horizontal velocity component V2 | -5 m/s |
| Reaction P0 | 0.0007 1/s |
| Robin coefficient alpha | 0.01 m/s |
| Time step | 100 s |
| Final time | 2,000 s |

At `t=2000 s` the reported results were:

| Diagnostic | DR | Full SUPG |
| --- | ---: | ---: |
| Total domain mass | approx. 410.75556 kg | approx. 410.75272 kg |
| Upper concentration-scale value on the plotted bitmap | 9.663 mg/m^3 | 9.654 mg/m^3 |

The relative total-mass difference is approximately **0.00069%** (DR higher),
and the relative difference in upper bitmap scale values is approximately
**0.093%**. The bitmap scale values are **not a substitute for a pointwise
error norm**; the comparison does not establish accuracy against an analytical
or independently validated solution. Both solver runs reported convergence
and small mass-balance closure residuals.

The initial result indicates that the omitted strong diffusion residual has
little influence **for this particular geometry and parameter set**. It does
not establish that DR and full SUPG are equally close to the exact solution or
that their differences remain small on strongly distorted meshes.

## Conclusions and practical implications

**Rectangular HEX8 meshes.** For axis-aligned rectangular elements with a
piecewise-constant diagonal diffusion tensor
`Lambda_e = diag(Kx_e, Ky_e, Kz_e)`, the strong diffusion residual is exactly
zero inside every element. Consequently, **Vanadis DR and the full SUPG variant
are algebraically equivalent on this class of meshes**, provided they use the
same stabilization parameter, element integration, time discretization and
boundary terms. The values `Kx_e`, `Ky_e` and `Kz_e` need not be equal and may
differ from element to element.

**Buildings represented as voids.** This property makes a rectangular HEX8
mesh attractive for representing block-shaped buildings by *excluding the
corresponding elements from the computational fluid domain*: the remaining
rectangular elements preserve the DR–SUPG equivalence. Such a model also
requires correct mesh connectivity and explicit boundary handling on the newly
exposed walls and roof. For impermeable surfaces, the normal advective flux
must vanish (`v . n = 0`) and the appropriate diffusive no-flux or deposition
condition must be imposed; otherwise pollutant could cross a wall numerically.
In particular, the wind field must be supplied or computed so that air flows
*around and over* the building. **Simply deleting elements does not calculate
building-induced wind deflection, nor does the current test code implement
automatic building removal and all associated internal boundaries.**

**Mild terrain deformation.** The 10 December 2026 comparison supports a
more limited empirical conclusion: for the specific slightly warped terrain
mesh and transport parameters reported above, DR and full SUPG yielded very
similar results (approximately **0.093%** difference in the upper bitmap
concentration-scale values and **0.00069%** in total mass at `t = 2000 s`).
This is evidence that the extra SUPG diffusion-residual term had only a small
impact **in this test**, not a general guarantee for all mildly deformed
meshes, local concentration extrema or more complex terrain.

## Scope and limitations

- This is a **comparison/development** variant of v2026.3.1, not the CMAS 2026
  reference release v2026.2.1.
- The SUPG term is the element-interior strong diffusion residual; the code
  does not add interelement flux-jump stabilization.
- The spatial derivative approximation for variable `K` assumes smooth fields
  locally. Discontinuous coefficients need separate treatment and testing.
- Nonzero prescribed Robin influx `q_s` is not yet independently validated.
- Further verification should compare nodal fields, convergence under mesh
  refinement, sensitivity to stronger element distortion, and runtime costs.

For the derivation and broader Vanadis description, see the
[repository README](../../README.md).
