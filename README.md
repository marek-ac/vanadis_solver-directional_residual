# Vanadis Solver

[![CMAS 2026](https://img.shields.io/badge/CMAS_2026-Oral_Presentation-blue)](https://www.cmascenter.org/conference/2026/agenda.cfm)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.21352013-blue)](https://doi.org/10.5281/zenodo.21352013)
[CMAS 2026 extended abstract (Open Access)](https://doi.org/10.5281/zenodo.23611117)

**Project website:** [marek-ac.meri.pl](https://marek-ac.meri.pl)

**Try the Windows demo:** available from the project website.

---

## Overview

**Vanadis 3D** is a three-dimensional finite-element model for atmospheric pollutant transport and dispersion. The numerical formulation is based on **Directional Residual (DR) stabilization** and uses 8-node hexahedral finite elements (HEX8).

Vanadis is built around an **Element-by-Element (EbE)** architecture. Element matrices are retained locally and used directly by the iterative solver, avoiding the construction of a conventional global sparse matrix. CPU matrix assembly is parallelized with **OpenMP**, while the linear solution stage can be executed on the CPU or accelerated on NVIDIA GPUs using **CUDA**.

The CUDA implementation supports both atomic Element-by-Element operations and a graph-coloring variant for conflict-free processing of independent element groups. The solver uses DBCG with lightweight diagonal preconditioning.

Vanadis **v2026.3.1** is the current development line. It extends the model toward **terrain-following meshes**, spatially and temporally variable physical fields, **27-point HEX8 volume integration**, **9-point Q4 boundary integration**, and full mass-balance diagnostics. A separate [full-SUPG reference implementation](src_v2026_3_1/SUPG/) is provided to enable direct numerical comparison with the main DR formulation.

An experimental [DR-R (Reaction-aware Directional Residual) extension](src_v2026_3_1/DR-R/) incorporates the local reaction coefficient P(S) into the stabilization parameter. The original DR formulation is recovered when P(S) = 0. Preliminary numerical comparison results are included.

Vanadis **v2026.3.0** introduced a **nonlinear concentration-dependent reaction/decay coefficient P(S)**, solved by **Picard iteration**, together with generalized **time-dependent source handling Q(t)**.

Here, `S` denotes the local or element-representative concentration used to evaluate the nonlinear reaction/decay coefficient `P(S)`.

Vanadis **v2026.2.1** remains the final reference release for the CMAS 2026 study.

<p align="center">
  <img src="docs/media/vanadis_city2.gif"
       alt="Vanadis transient atmospheric transport simulation over Warsaw"
       width="780">
</p>

---

## Windows Demo

A precompiled Windows demonstration of Vanadis v2026.2.1
is available without the need to compile the source code.

[Download Vanadis Demo v2026.2.1](https://github.com/marek-ac/vanadis_solver-directional_residual/releases/download/v2026.2.1/Vanadis_demo_v2026_2_1.zip)

---

## ANSI C Port — Windows 10, OpenMP and CUDA

Vanadis **v2026.3.1** also includes a directly translated **ANSI C implementation** of the Fortran solver. It retains **Directional Residual (DR)** stabilization, `theta = 2/3` time integration, **Element-by-Element (EbE)** matrix operations, nonlinear Picard iterations, and mass-balance diagnostics. The original Fortran implementation remains the reference.

The C port has been compiled and executed on **Windows 10 x64** with **Microsoft Visual Studio 2019**, **OpenMP**, and an external **CUDA BiCG kernel** (`cudatest.cu`). The CUDA kernel is compiled separately and linked with the C application.

In the documented test case (**2166 HEX8 elements, 2800 nodes, 20 time steps of 100 s**), the C + CUDA implementation reproduced the Fortran + CUDA results:

- Final mass: **410.75556184800430 kg** (C) versus **410.75556184800433 kg** (Fortran).
- Total BiCG iterations: **1580** in both runs.
- Mass-balance diagnostics agree to floating-point precision.
- The compared final concentration-map BMP files were pixel-identical.

These results establish **numerical agreement for the tested configuration**, not a claim of exhaustive validation across all settings. The runs used different CPU thread counts for matrix assembly (Fortran: one; C: two), so the observed execution-time difference should not be attributed to the programming language alone.

**Source and test inputs:** [C port directory](src_v2026_3_1/port_C/)  
**Verification and Windows build details:** [C port validation](src_v2026_3_1/port_C/VALIDATION.md)

---

## Key features

- three-dimensional atmospheric advection-diffusion-reaction modeling
- finite-element discretization with HEX8 elements
- Directional Residual (DR) stabilization
- Element-by-Element matrix operations without a conventional global sparse matrix
- OpenMP parallel CPU assembly
- CPU and CUDA iterative DBCG solution paths
- diagonal/Jacobi preconditioning
- CUDA atomic and graph-coloring Element-by-Element variants
- implicit `theta = 2/3` transient time integration
- Dirichlet and flux-type boundary conditions
- nonlinear concentration-dependent reaction/decay handling P(S)
- Picard iteration for the nonlinear problem
- generalized time-dependent source handling Q(t)
- locally evaluated physical fields `v(x,y,z,t)`, `K(x,y,z,t)`, and `alpha(x,y,z,t)`
- terrain-following HEX8 meshes
- terrain-consistent test velocity fields
- 27-point (`3 x 3 x 3`) Gauss integration for HEX8 volume terms
- 9-point (`3 x 3`) Gauss integration for Q4 boundary terms
- full mass-balance diagnostics
- full-SUPG reference variant for controlled DR–SUPG comparisons in v2026.3.1
- verified ANSI C port with Windows 10, OpenMP, and CUDA execution support (v2026.3.1)
- buffered result output and post-processing support

---

## Numerical architecture at a glance

Vanadis separates the **physical description of the atmospheric problem**, the **local FEM / Directional Residual formulation**, and the **linear-algebra backend**. For problems that remain within the present three-dimensional advection-diffusion-reaction model, the numerical core is intended to remain unchanged while the case-specific geometry, boundary conditions, sources, reaction parameters, and transport fields are supplied through the corresponding data and field routines.

In compact form, the v2026.3.1 computation path is:

**physical data -> HEX8 / 27-point Gauss integration -> local Jacobian and transport fields -> Directional Residual stabilization -> `theta = 2/3` transient FEM -> OpenMP element assembly -> Element-by-Element DBCG/Jacobi -> CPU or CUDA solution -> mass-balance diagnostics**

### Physical quantities and their spatial resolution

| Quantity | Representation in v2026.3.1 |
| --- | --- |
| mesh geometry | 8-node hexahedral elements (HEX8) |
| volume integration | 27 Gauss points (`3 x 3 x 3`) per HEX8 element |
| boundary integration | 9 Gauss points (`3 x 3`) per Q4 face |
| velocity `v(x,y,z,t)` | evaluated locally at physical Gauss points |
| diffusion `K(x,y,z,t)` / diagonal `Lambda(x,y,z,t)` | evaluated locally at physical Gauss points |
| Robin/deposition field `alpha(x,y,z,t)` | evaluated locally at boundary Gauss points |
| source `Q(t)` | assigned at element level by `source_term`; the routine also receives the element number |
| nonlinear reaction/decay `P(S)` | evaluated from an element-representative concentration and updated by Picard iteration |
| Directional Residual parameter `tau_DR` | evaluated locally at each volume Gauss point |

The use of 27 Gauss points **does not mean that Vanadis uses a 27-node element**. The interpolation remains HEX8; the `3 x 3 x 3` rule provides higher-order numerical integration of geometry-dependent and spatially varying terms.

### Directional Residual stabilization

At every volume Gauss point, Vanadis evaluates the physical position, the local velocity and diffusion fields, and the HEX8 Jacobian

```math
J =
\frac{\partial (x,y,z)}
     {\partial (\xi,\eta,\zeta)} .
```

For non-zero velocity,

```math
\mathbf{e} =
\frac{\mathbf{v}}
     {\left\|\mathbf{v}\right\|} ,
```

which defines the local streamline direction. For zero or numerically negligible velocity, the directional perturbation is disabled and `W_i = N_i`.

The characteristic element length used by DR is obtained directly from the actual element mapping:

```math
h_{\mathrm{stream}} =
\frac{2}
     {\left\|J^{-1}\mathbf{e}\right\|} .
```

For the diagonal diffusion tensor

```math
\Lambda =
\mathrm{diag}
\left(\lambda_1,\lambda_2,\lambda_3\right) ,
```

the diffusion acting in the streamline direction is

```math
\lambda_s =
\mathbf{e}^{T}\Lambda\mathbf{e} .
```

The local Peclet number is

```math
Pe =
\frac{\left\|\mathbf{v}\right\|\,h_{\mathrm{stream}}}
     {2\lambda_s} .
```

The Directional Residual parameter is

```math
\tau_{\mathrm{DR}} =
\frac{h_{\mathrm{stream}}}
     {2\left\|\mathbf{v}\right\|}
\left[
\mathrm{coth}(Pe)-\frac{1}{Pe}
\right] .
```

The implementation includes numerically safe limiting forms for small and large Peclet numbers. In the pure-advection limit,

```math
\lambda_s \rightarrow 0
\qquad\Longrightarrow\qquad
\tau_{\mathrm{DR}}
\rightarrow
\frac{h_{\mathrm{stream}}}
     {2\left\|\mathbf{v}\right\|} .
```

The perturbed test weight is

```math
W_i =
N_i +
\tau_{\mathrm{DR}}
\left(\mathbf{v}\cdot\nabla N_i\right) .
```

Consequently, the stabilization responds automatically to:

- the local velocity direction,
- the local size and distortion of the HEX8 element,
- the element orientation relative to the flow,
- anisotropic diagonal diffusion,
- spatially and temporally varying `v` and `K`.

For isotropic diffusion,

```math
\Lambda = K I ,
\qquad
\lambda_s = K .
```

### Weak-form structure

The diffusion part intentionally remains the standard Galerkin contribution

```math
\nabla N_i^{T}\Lambda\nabla N_j .
```

The Directional Residual perturbation enters the transient, advective, reaction, and volumetric source terms through `W_i`. Robin boundary contributions use the standard Galerkin test functions `N_i`.

In simplified volume form, the element operator is

```math
H_{ij} =
\int_{\Omega_e}
\left[
\nabla N_i^{T}\Lambda\nabla N_j
+
W_i\left(\mathbf{v}\cdot\nabla N_j\right)
+
W_i P N_j
\right]
\,d\Omega .
```

For the diagonal diffusion tensor

```math
\Lambda=\mathrm{diag}(\lambda_1,\lambda_2,\lambda_3),
```

the same volume operator, expanded into Cartesian components, is

```math
\begin{aligned}
H_{ij}=\int_{\Omega_e}\Bigg[
&\lambda_1\frac{\partial N_i}{\partial x}\frac{\partial N_j}{\partial x}
+\lambda_2\frac{\partial N_i}{\partial y}\frac{\partial N_j}{\partial y}
+\lambda_3\frac{\partial N_i}{\partial z}\frac{\partial N_j}{\partial z}\\
&+W_i\left(
 v_x\frac{\partial N_j}{\partial x}
+v_y\frac{\partial N_j}{\partial y}
+v_z\frac{\partial N_j}{\partial z}
\right)\\
&+W_i P N_j
\Bigg] \, d\Omega .
\end{aligned}
```

The DR test weight in the same Cartesian notation is

```math
W_i=N_i+\tau_{\mathrm{DR}}\left(
 v_x\frac{\partial N_i}{\partial x}
+v_y\frac{\partial N_i}{\partial y}
+v_z\frac{\partial N_i}{\partial z}
\right).
```

This component-wise form corresponds directly to the volume assembly in
`VANADIS.FOR`. The Robin boundary terms are assembled separately using
standard Galerkin weights `N_i`, as described below.

The DR-weighted mass matrix is

```math
M_{ij} =
\int_{\Omega_e}
W_i N_j
\,d\Omega .
```

For the element volumetric source `q_e`, the load-vector contribution is

```math
F_i =
\int_{\Omega_e}
W_i q_e
\,d\Omega .
```

The corresponding boundary contributions are added separately.

### Robin boundary condition (v2026.3.1, updated 9 December 2026)

With outward unit normal `n`, the prescribed diffusive boundary flux is written as

```math
-\mathbf{n}^{T}\Lambda\nabla S = \alpha S - q_s ,
```

where `alpha` is the surface-exchange/deposition coefficient and **positive `q_s` is a prescribed influx into the computational domain**. The Robin terms use standard Galerkin weighting, consistently with the diffusion operator:

```math
H_{ij}^{R} =
\int_{\Gamma_R} \alpha N_i N_j \,d\Gamma ,
```

```math
F_i^{R} =
\int_{\Gamma_R} q_s N_i \,d\Gamma .
```

The Robin matrix contribution is added to `H`, and the prescribed influx is added to the load vector `F`. At each boundary Gauss point, `alpha`, `q_s`, and the surface geometry are evaluated for the relevant time level; both the `n` and `n+1` contributions are assembled in the transient formulation. The 9-point (`3 x 3`) Q4 surface quadrature is unchanged.

Earlier v2026.3.1 development code applied DR weighting `W_i` to the Robin matrix and surface flux and used a negative sign for the prescribed `q_s` load. The 9 December 2026 correction replaces these with `N_i` and a positive influx load. A regression comparison with `alpha = 0.01 m/s` and `q_s = 0` preserved solver convergence and numerical mass-balance closure; the nonzero-`q_s` case remains to be validated separately. This correction belongs to the v2026.3.1 development line and does not retroactively change the CMAS 2026 reference release v2026.2.1.

This distinction is deliberate. Vanadis does **not** replace the Galerkin diffusion gradient by

```math
\nabla W_i .
```

The diffusion operator and its Robin boundary terms retain standard Galerkin weighting, while the volume transient and transport-related terms use Petrov-Galerkin test weighting by `W_i`. Consequently, derivatives of `W_i` or `tau_DR` are not required by the present formulation.

### DR and full SUPG comparison (v2026.3.1)

The development tree includes a separate [full residual-based SUPG reference implementation](src_v2026_3_1/SUPG/) using the same stabilization parameter as DR. The comparison isolates the contribution of the **strong diffusion residual** omitted from the DR perturbation:

```math
H_{ij}^{\mathrm{SUPG}} - H_{ij}^{\mathrm{DR}}
= -\int_{\Omega_e}
\tau_{\mathrm{DR}}(\mathbf{v}\cdot\nabla N_i)
\,\nabla\cdot(\Lambda\nabla N_j)\,d\Omega .
```

For **axis-aligned rectangular HEX8 elements**, the trilinear shape functions satisfy, in physical coordinates,

```math
\frac{\partial^2 N_j}{\partial x^2}
=\frac{\partial^2 N_j}{\partial y^2}
=\frac{\partial^2 N_j}{\partial z^2}=0 .
```

Consequently, if the diffusion tensor is diagonal and its coefficients `Kx`, `Ky`, and `Kz` are **constant within each element**, then

```math
\nabla\cdot(\Lambda\nabla N_j)=0
```

in each element interior. In this case, DR and the full residual-based SUPG reference variant produce **algebraically identical element operators**, provided that they use the same stabilization parameter, remaining discretization terms, quadrature, and boundary treatment. The diffusion coefficients may differ from one element to another. This is an element-interior result; it does not, by itself, eliminate flux jumps across element interfaces.

Axis-aligned rectangular meshes may also represent solid buildings by **excluding the elements occupied by obstacles**, without disturbing this elementwise equivalence in the remaining regular elements. However, such a simulation requires explicit handling of the new obstacle boundaries and an **obstacle-consistent velocity field** with no flow through solid walls. Removing elements alone does not calculate the airflow around a building or automatically prevent transport through incorrectly specified boundaries; the current code should not be interpreted as providing a complete obstacle-handling workflow without further mesh and boundary-condition implementation.

A **mildly deformed terrain-following HEX8 test** performed in December 2026 showed close agreement between the two variants at `t = 2000 s`:

| Comparison quantity | DR | Full SUPG | Relative difference |
| --- | ---: | ---: | ---: |
| Upper concentration-scale value on the displayed bitmap (mg/m³) | 9.663 | 9.654 | approximately 0.093% |
| Total pollutant mass (kg) | 410.75556 | 410.75272 | approximately 0.00069% |

These are results for **one specific test configuration**, not a general error bound for deformed HEX8 meshes or a demonstration of accuracy relative to an analytical or measured reference. The concentration numbers refer to the bitmap **scale endpoints**, not a separately verified nodewise concentration-error norm.

The alternative source, detailed mathematical description, and numerical evidence are available in [`src_v2026_3_1/SUPG/`](src_v2026_3_1/SUPG/), including its [`README.md`](src_v2026_3_1/SUPG/README.md) and [`validation/`](src_v2026_3_1/SUPG/validation/) subdirectory.

### Transient formulation

Vanadis v2026.3.1 uses an implicit time-integration scheme with

```math
\theta = \frac{2}{3} .
```

Because the velocity, diffusion, boundary fields, and therefore the DR-weighted operator may vary with time, both the element operator `H` and the DR-weighted mass matrix `M` are evaluated at the old and new time levels.

For `theta = 2/3`, the DR-weighted mass matrix used in the transient term is evaluated at the theta time level by linear interpolation:

```math
M_\theta =
\frac{1}{3}M^n
+
\frac{2}{3}M^{n+1} .
```

The assembled time-discrete equation is

```math
\left(
2H^{n+1}
+
\frac{3}{\Delta t}M_\theta
\right)C^{n+1}
=
\left(
\frac{3}{\Delta t}M_\theta
-
H^n
\right)C^n
+
2F^{n+1}
+
F^n .
```

Equivalently,

```math
\left[
2H^{n+1}
+
\frac{M^n+2M^{n+1}}{\Delta t}
\right]C^{n+1}
=
\left[
\frac{M^n+2M^{n+1}}{\Delta t}
-
H^n
\right]C^n
+
2F^{n+1}
+
F^n .
```

The same theta-weighted DR mass matrix is used on both sides of the time-discrete equation, avoiding an artificial `dM/dt * C` contribution when the DR weights vary in time.

For nonlinear concentration-dependent reaction/decay,

```math
P = P(S) ,
```

the new-time-level problem is solved by Picard iteration while `C^n` remains fixed during the nonlinear iterations.

### Parallel and GPU architecture

Element matrices are stored and processed in **Element-by-Element (EbE)** form rather than assembled into a conventional global sparse matrix. For HEX8 this gives regular local `8 x 8` blocks.

The computational work is divided as follows:

- **OpenMP / CPU** — parallel construction of element matrices and vectors,
- **EbE DBCG with diagonal/Jacobi preconditioning** — iterative linear solution,
- **CUDA / GPU** — accelerated EbE matrix-vector operations and DBCG solution,
- **atomic or graph-coloring CUDA variants** — alternative handling of shared-node updates.

When the EbE data and solver vectors fit in GPU memory, the linear iterations can be performed on a single GPU without repeatedly transferring a conventional global sparse matrix between CPU and GPU.

### Design consequence

For atmospheric transport problems covered by the present model, a new application normally changes the **data and physical-field definitions**, not the FEM/DR core.

Typical case-specific inputs include:

- mesh and terrain geometry,
- boundary-condition assignment,
- element source histories,
- reaction/decay parameters,
- velocity fields,
- diffusion fields,
- deposition/Robin fields,
- time-step and simulation parameters.

The same local HEX8/DR formulation, transient assembly, OpenMP parallelization, and EbE CPU/CUDA solver can then be reused without redesigning the numerical method.

---

## Project structure

- `src_v2026_1_1/` — historical v2026.1.1 source snapshot, supporting files, sample results, and corrections specific to that version
- `src_v2026_2_1/` — source snapshot corresponding to the CMAS 2026 reference release
- `src_v2026_3_0/` — v2026.3.0 released development snapshot with nonlinear `P(S)` and generalized `Q(t)`
- `src_v2026_3_1/` — current v2026.3.1 development baseline, including terrain-following meshes, local physical fields, higher-order Gauss integration, full mass-balance diagnostics, documentation, and validation cases
- [`src_v2026_3_1/SUPG/`](src_v2026_3_1/SUPG/) — alternative full-SUPG source, mathematical description, and DR–SUPG comparison material
- [`src_v2026_3_1/SUPG/validation/`](src_v2026_3_1/SUPG/validation/) — results and logs for the SUPG comparison case
- [`src_v2026_3_1/DR-R/`](src_v2026_3_1/DR-R/) — experimental reaction-aware DR extension, mathematical description, and numerical comparison results
- `docs/v2026_3_0/` — technical documentation and architectural comparison material for v2026.3.0
- `tools/` — standalone post-processing utilities for bitmap rendering, animation-frame generation, and NetCDF-4 conversion
- `source_code.txt` — guide to key source files and release structure
- **Releases** — complete distributable archives for published Vanadis versions

The source directories in `main` are intended for inspection, development tracking, documentation, and validation. Complete packaged distributions for published versions are provided through GitHub Releases.

---

## Post-processing tools

Standalone post-processing utilities are available under [`tools/`](tools/). They operate on standard Vanadis text output and do not require changes to the solver itself.

- [`tools/bitmap/`](tools/bitmap/) — lightweight renderer for a single 2-D Vanadis output plane. It uses bilinear Q4 interpolation of nodal concentration values and writes a BMP image. The included example contains the source `X_02000_001.TXT`, a raw bitmap, and an annotated version with a concentration scale.
- [`tools/animation_frames/`](tools/animation_frames/) — batch generator for annotated BMP frames from `X_?????_???.TXT`, `Y_?????_???.TXT`, and `Z_?????_???.TXT` plane-output sequences. It supports `global`, `family`, and `local` color-scale modes and is intended for producing time-series frames that can be assembled into animations with external tools.
- [`tools/netcdf/`](tools/netcdf/) — Fortran converter for combining Vanadis `T_XXXXX.TXT` time-series output into a compressed NetCDF-4 dataset. The grid dimensions are inferred automatically from the structured Vanadis coordinates. The resulting file can be inspected with standard NetCDF-aware software such as NASA Panoply or processed with tools such as xarray.

Each tool directory contains its own `README.md` with build instructions, usage examples, assumptions, and example data where applicable.

A typical set of post-processing paths is:

```text
single X-plane TXT     -> bitmap renderer       -> BMP
X/Y/Z plane sequences  -> animation-frame tool  -> BMP frame sequences
T_XXXXX.TXT series     -> NetCDF converter      -> NetCDF-4 -> Panoply / xarray
```

---

## Download / Installation

### Fastest way to run Vanadis

The easiest way to run Vanadis is to download a complete packaged distribution from the **Releases** section. Release packages contain the solver sources, configuration files, documentation, input datasets, and sample results.

For inspection of the latest development work, the repository also contains versioned source snapshots, including the current `src_v2026_3_1/` development baseline.

### CMAS 2026 reference release — v2026.2.1

**Directional_Residual_stabilization_Vanadis.zip**  
https://github.com/marek-ac/vanadis_solver-directional_residual/releases/tag/v2026.2.1

Vanadis v2026.2.1 is the final reference release for the CMAS 2026 study. Numerical results reported in the CMAS 2026 extended abstract and presentation were obtained using this and earlier compatible Vanadis releases. Later releases and development lines may contain additional model developments that were not part of the CMAS 2026 study.

### Released development snapshot — v2026.3.0

Vanadis **v2026.3.0** extends the model with a **nonlinear concentration-dependent reaction/decay coefficient P(S)** and generalized **time-dependent source handling Q(t)**. The nonlinear problem is solved using **Picard iteration** within each time step, while preserving the existing Directional Residual stabilization, Element-by-Element formulation, OpenMP CPU assembly, and CPU/CUDA iterative solution architecture.

The source-term formulation supports constant, switched, pulsed, and otherwise time-varying emission profiles.

**Release:**  
https://github.com/marek-ac/vanadis_solver-directional_residual/releases/tag/v2026.3.0

This development was introduced after the CMAS 2026 reference version and was **not part of the CMAS 2026 study**.

The release ZIP archive includes:

- complete directory structure with Vanadis source files
- example configuration files
- documentation
- input datasets
- sample results

### Current development baseline — v2026.3.1

The current **v2026.3.1 development baseline** is available in:

`src_v2026_3_1/`

The v3.1 line extends Vanadis toward:

- terrain-following meshes
- spatially and temporally variable physical fields
- terrain-consistent test velocity fields
- 27-point HEX8 volume integration
- 9-point Q4 boundary integration
- full mass-balance diagnostics
- validation on distorted terrain-following meshes
- a separate full-SUPG comparison implementation and test results

A development snapshot tagged **`v2026.3.1-dev1`** was previously published. The subsequent **`v2026.3.1-dev1b`** package is prepared for release; its final availability should be checked in [GitHub Releases](https://github.com/marek-ac/vanadis_solver-directional_residual/releases). The archive filename and declared SHA-256 checksum are listed in [`SHA256SUM.txt`](SHA256SUM.txt). The checksum must be checked against the exact release archive before distribution.

v2026.3.1 remains a **development version**, not the final v3.1 release.

---

## Documentation

### v2026.3.0

Detailed technical documentation and architectural comparison materials for Vanadis 3D v2026.3.0 are available directly in the repository.

The technical description is based directly on the Fortran and CUDA source code of Vanadis v2026.3.0.

#### Technical description

- [English](docs/v2026_3_0/Vanadis_3D_v2026.3.0_full_technical_description_EN.pdf)

#### Model architecture comparison

- [English](docs/v2026_3_0/Vanadis_model_architecture_comparison_EN.pdf)

The architecture comparison discusses Vanadis in relation to Fluidity-Atmosphere, MFEM, CMAQ and FLEXPART. It is intended as a comparison of numerical and software architecture, not as a ranking of scientific accuracy or model capability.

### v2026.3.1 development documentation

Documentation for the current v2026.3.1 development baseline is stored in:

`src_v2026_3_1/DOC/`

It includes guides for:

- input data and model tailoring
- full mass-balance analysis
- terrain-following geometry
- terrain-consistent and externally supplied velocity fields

The current v3.1 baseline also includes reproducible validation material under:

`src_v2026_3_1/validation/`

A separate DR–SUPG comparison, with the alternative source code and supporting test data, is documented in [`src_v2026_3_1/SUPG/README.md`](src_v2026_3_1/SUPG/README.md).

---

## Community development and independent forks

Vanadis is intended as a **numerical transport engine** that research groups can use as the basis for independent domain-specific models and forks.

Users are encouraged to download a complete release, study the reference implementation, and develop specialized variants in their own repositories. Examples may include extensions for particular atmospheric processes, source types, deposition mechanisms, particle classes, chemistry, or application domains.

The main Vanadis repository is maintained as the **reference implementation, documentation source, and release archive**.

Vanadis follows a **maintainer-authored development model**. External source-code contributions and pull requests are not incorporated into the reference implementation. Community discussions, bug reports, validation results, scientific ideas, feature proposals, and interoperability work are welcome. Ideas selected for the reference Vanadis line are independently implemented and validated by the maintainer.

Independent forks are encouraged and may evolve separately from the reference Vanadis implementation.

GitHub Discussions may be used to share ideas, results, extensions, validation experience, and interoperability proposals with the wider Vanadis community.

---

## Historical development

Vanadis has a documented numerical-development history dating back to the 1990s, including published 3-D FEM atmospheric-transport work and preserved source code from 1997.

See [Historical publications and project history](docs/history/README.md).

---

## Conference presentations

### CMAS 2026 — Oral presentation

**25th Annual CMAS Conference**, Chapel Hill, North Carolina, USA, 20 October 2026.

**Directional Residual Stabilisation for High-Péclet-Number Advection–Diffusion Problems: GPU-Accelerated Implementation in the Vanadis System**

- [Extended abstract (PDF)](docs/publications/CMAS_2026_extended_abstract.pdf)
- [Presentation slides (PowerPoint)](docs/publications/CMAS_2026_presentation.pptx)
- [Extended abstract on Zenodo — DOI: 10.5281/zenodo.23611117](https://doi.org/10.5281/zenodo.23611117)
- [Official conference programme](https://www.cmascenter.org/conference/2026/agenda.cfm)

Vanadis **v2026.2.1** is the reference software release for the CMAS 2026 study. Numerical results reported in the extended abstract and presentation were obtained using this and earlier compatible Vanadis releases. Later releases and development lines, including v2026.3.0 and v2026.3.1, document work that was not part of the CMAS 2026 study.

### Prague 2026 — Conference poster

**15th International Conference on Air Quality – Science and Application**, Prague, Czech Republic, 1–5 June 2026.

- [Conference poster (PDF)](docs/publications/Prague_2026_poster.pdf)
- [Poster DOI: 10.13140/RG.2.2.22631.41124](https://doi.org/10.13140/RG.2.2.22631.41124)

---

## Licensing

Vanadis and the software implementation of Directional-Residual Stabilization are distributed under a dual-licensing model:

### 1. Open-source license: GPL-3.0

The open-source edition of Vanadis and its implementation of Directional-Residual Stabilization is released under the  
GNU General Public License, Version 3 (GPL-3.0).

This license allows:

- academic and research use
- educational use
- commercial use under GPL-3.0
- independent open-source development and forks
- modification and redistribution subject to GPL-3.0 requirements

If software incorporating or linking to Vanadis or its implementation of Directional-Residual Stabilization is distributed, the resulting combined or derivative work must comply with the applicable GPL-3.0 requirements, including provision of the corresponding source code where required.

The GPL-3.0 license therefore preserves copyleft obligations for distributed derivative and combined works.

See: **[GNU GPL-3.0](https://www.gnu.org/licenses/gpl-3.0.html)**

---

### 2. Commercial license

A commercial license is available for organizations that wish to:

- use Vanadis or its implementation of Directional-Residual Stabilization in closed-source or proprietary software
- integrate Vanadis or its implementation of Directional-Residual Stabilization into commercial products without GPL-3.0 copyleft obligations
- distribute proprietary derivative or combined works
- obtain professional support or custom development

The commercial license grants, subject to the applicable commercial license agreement:

- rights to use Vanadis or its implementation of Directional-Residual Stabilization in proprietary applications
- the ability to keep derivative or combined works closed-source
- alternative licensing terms that do not impose GPL-3.0 copyleft requirements on the commercially licensed use
- optional support and consulting

Commercial licensing inquiries:  
**Marek Chodorski — marek_ac@wp.pl**

See: `LICENSE_COMMERCIAL.txt`

---

### 3. License files included in this repository

- `LICENSE_GPL3.txt` — GPL-3.0 notice and link to the full license text
- `LICENSE_COMMERCIAL.txt` — terms and contact information for commercial licensing

---

### 4. Summary

Vanadis and its implementation of Directional-Residual Stabilization may be used, modified, and distributed under GPL-3.0, including for commercial purposes, provided that the GPL-3.0 requirements are met.

Users who wish to incorporate Vanadis or its implementation of Directional-Residual Stabilization into proprietary or closed-source software without complying with GPL-3.0 copyleft requirements must obtain a commercial license.

This dual-licensing model protects the intellectual property embodied in Vanadis and its DR implementation while enabling both open scientific collaboration and commercial deployment.
