# Vanadis 3.1 — DR-R

**Reaction-aware Directional Residual Stabilisation**  
Author: Marek Chodorski  
Status: experimental extension of DR  
Initial comparative test: 24 December 2026

## 1. Purpose

DR-R extends the Vanadis-specific Directional Residual (DR) formulation, closely related to SUPG, by incorporating the local reaction coefficient into the stabilisation parameter. The original selective residual formulation and standard Galerkin diffusion operator are retained.

## 2. Mathematical formulation

The original DR test function is

$$W_i=N_i+\tau_{DR}\mathbf v\cdot\nabla N_i.$$

The original parameter is calculated from the local streamline length, velocity and directional diffusion:

$$h_s=2/\|J^{-1}\mathbf e\|,\qquad \lambda_s=\mathbf e^T\Lambda\mathbf e,\qquad \mathbf e=\mathbf v/\|\mathbf v\|,$$

$$Pe_s=\frac{\|\mathbf v\|h_s}{2\lambda_s},\qquad \tau_{DR}=\frac{h_s}{2\|\mathbf v\|}\left(\coth Pe_s-\frac{1}{Pe_s}\right).$$

DR-R replaces this parameter with

$$\tau_{DR,R}=\frac{\tau_{DR}}{\sqrt{1+[\tau_{DR}P(S)]^2}}.$$

For positive $\tau_{DR}$ this is equivalent to $(\tau_{DR}^{-2}+P(S)^2)^{-1/2}$. The dimensionless reaction measure is $Da=\tau_{DR}P(S)$.

- For $P(S)=0$, the original DR is recovered exactly.
- For small $Da$, the relative correction is of order $Da^2$.
- For large positive $Da$, the corrected parameter approaches $1/P(S)$ asymptotically.
- The existing zero-velocity branch ($\tau=0$) remains unchanged.

The reaction coefficient is frozen within each Picard iteration. The correction uses $P(S)$, not the derivative of the nonlinear reaction $R(S)=P(S)S$.

## 3. Implementation

In `gauss_point_hex8DR`, after computing the original parameter and before constructing the test functions:

```fortran
      tau_dr=tau_dr/dsqrt(1.0d0+(tau_dr*p_react)**2)
```

The existing HEX8 interpolation, local Jacobian metric, Galerkin diffusion, selective residual, theta scheme ($\theta=2/3$), and element-by-element solver architecture are retained according to the method specification. The source files themselves were not independently audited for this README.

## 4. Directory structure

```text
DR-R/
├── README.md
├── VANADIS.FOR
├── cudatest.cu
├── Makefile
├── vanadis.cfg
└── validation/
    ├── MASS_BALANCE_tau_P.TXT
    ├── tau_P.log
    └── X_02000_001_tau_P.bmp
```

The `validation/` directory contains the initial DR-R test results. For a self-contained comparison, it is recommended to also archive the original DR results as `MASS_BALANCE_DR.TXT`, `DR.log` and `X_02000_001_DR.bmp` (proposed names, not existing files in the directory shown).

## 5. Build and execution

On the Linux/CUDA environment used in the test:

```bash
make
./vanadis
```

The DR-R log records compilation with GNU Fortran, OpenMP and NVIDIA CUDA (`sm_61`). Adjust the CUDA architecture in the Makefile if required by the target GPU.

## 6. Initial comparative test: DR vs DR-R

Both supplied logs report the same configuration:

| Parameter | Value |
|---|---:|
| HEX8 elements | 2166 |
| Nodes | 2800 |
| Time step | 100 s |
| Final time | 2000 s |
| Source Q | 1 kg/s |
| Diffusion K | 40 m²/s |
| Base reaction P | 0.0007 s⁻¹ |
| Velocity | (0, -5, 0) m/s |
| Alpha | 0.01 m/s |
| Linear solver tolerance | 1e-8 |

### Results

| Quantity | Original DR | DR-R |
|---|---:|---:|
| Final domain mass [kg] | 410.755562 | 411.897202 |
| Cumulative emission [kg] | 2000 | 2000 |
| Cumulative reaction term [kg] | 695.312663 | 696.508070 |
| Cumulative alpha term [kg] | 39.235918 | 39.296968 |
| Cumulative DIR term [kg] | 854.695857 | 852.297761 |
| Maximum absolute step balance residual [kg] | 1.94949e-6 | 1.94537e-6 |
| Final cumulative numerical residual [kg] | -3.17460e-7 | -3.43481e-8 |
| Successful linear solves | 71 | 71 |
| Total linear solver iterations | 1580 | 1571 |
| Maximum reported linear residual | 9.788e-9 | 9.951e-9 |

The final mass increases by approximately 1.142 kg (+0.278%). Both runs complete all 20 time steps and all reported linear solves satisfy the requested tolerance. The small numerical balance residuals include the DIR contribution and do not establish physical conservation independently of that term.

The supplied concentration maps at 2000 s have the same displayed colour scale (0–9.663 mg/m³) and virtually identical plume appearance. Direct RGB comparison finds only 45 differing pixels out of 427,500 (0.0105%). This is a comparison of rendered images, not a norm of the underlying concentration fields.

![DR-R concentration map at 2000 s](validation/X_02000_001_tau_P.bmp)

### Interpretation

The initial test demonstrates successful execution and closely comparable results for the tested configuration. It does not establish improved accuracy, positivity, general stability or performance. The single-run timings are not treated as a performance benchmark.

## 7. Further validation

- Compare against analytical or independently converged reference solutions.
- Vary reaction intensity, mesh resolution, element deformation, Peclet number and time step.
- Record local ranges of $Da$ and the correction ratio.
- Compare raw nodal concentration fields, extrema, oscillations and mass-balance components.
- Test the zero-reaction limit and strongly reaction-dominated regimes.

DR-R remains a separate experimental variant until broader verification and validation are completed. The reaction-dependent parameter is a dimensionally consistent heuristic extension; no claim of historical priority or optimality is made.

## 8. Reference

Brooks, A. N. and Hughes, T. J. R. (1982). Streamline upwind/Petrov–Galerkin formulations for convection dominated flows with particular emphasis on the incompressible Navier–Stokes equations. *Computer Methods in Applied Mechanics and Engineering*, 32, 199–259. https://doi.org/10.1016/0045-7825(82)90071-8
