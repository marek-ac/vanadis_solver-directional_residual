# Vanadis 3.1 — ANSI C Port Validation

## Scope

This document reports numerical equivalence checks between the reference Fortran implementation of **Vanadis 3.1** and its **direct ANSI C90 translation**. The C port preserves the Directional Residual (DR) formulation, the **θ = 2/3** time discretization, HEX8 element-by-element (EbE) assembly, nonlinear Picard iterations, and the BiCG solver interface. The CUDA kernel is external and was **not rewritten**.

The conclusions below apply to the **tested configuration**, not to every possible model setup. Numerical equivalence is distinct from independent validation of physical accuracy.

## Test configuration

| Parameter | Value |
|---|---|
| Finite elements | 2,166 HEX8 |
| Nodes | 2,800 |
| Simulation time | 2,000 s |
| Time step | 100 s (20 steps) |
| Source strength, `Q` | 1 kg/s |
| Diffusion coefficient, `K` | 40 m²/s |
| Reference reaction parameter, `P` | 0.0007 s⁻¹ |
| Velocity components, `V1`, `V2`, `V3` | (0, −5, 0) m/s |
| Robin coefficient, `ALPHA` | 0.01 m/s |
| Spatial discretization | Terrain-following HEX8 mesh, DR stabilization |
| Time integration | θ = 2/3 |
| Linear solver | BiCG, tolerance 1 × 10⁻⁸ |

## 1. Native Windows 10 + CUDA test

The C port was compiled and linked on **Windows 10 x64** with **Microsoft Visual Studio 2019 Build Tools**, **OpenMP**, and **NVIDIA CUDA**, using the existing `cudatest.cu` source as an external kernel. The CUDA compile target was `sm_60`. The recorded C run used `OMP_NUM_THREADS=2`.

Build commands used for the C version:

```bat
call "C:\Program Files (x86)\Microsoft Visual Studio\2019\BuildTools\VC\Auxiliary\Build\vcvars64.bat"

cl.exe /nologo /O2 /W4 /openmp /std:c11 /D_CRT_SECURE_NO_WARNINGS /c VANADIS_3_1.c /Fo:VANADIS_3_1.obj

nvcc -ccbin cl.exe -I../../common/inc -m64 -O3 -arch=sm_60 -allow-unsupported-compiler -c cudatest.cu -o cudatest.obj

nvcc -ccbin cl.exe -m64 -allow-unsupported-compiler cudatest.obj VANADIS_3_1.obj -Xcompiler "/openmp" -o vanadis_3_1_cuda.exe

set OMP_NUM_THREADS=2
vanadis_3_1_cuda.exe
```

The compilation, CUDA compilation, linking, and full 20-step execution succeeded. The C run reported **status 0** for its CUDA BiCG solves, with no failed convergence reports.

### Results against the reference Fortran run

| Metric | Fortran 3.1 + CUDA | C 3.1 + CUDA |
|---|---:|---:|
| Mass at 2,000 s | 410.75556184800433 kg | 410.75556184800430 kg |
| Total BiCG iterations | 1,580 | 1,580 |
| BiCG invocations / element assemblies | 71 | 71 |
| Final cumulative mass-balance residual | −3.1746019 × 10⁻⁷ kg | −3.1746080 × 10⁻⁷ kg |
| Reported main simulation time | 4.316 s | 3.650 s |
| Summed element assembly time | 2.396 s | 1.439 s |
| Summed BiCG solver time | 0.824 s | 1.125 s |
| Post-processing / 2D file splitting | 0.675 s | 0.858 s |

The difference in final mass is about **3 × 10⁻¹⁴ kg**, at the level of floating-point roundoff. The final cumulative mass-balance residuals differ by approximately **6 × 10⁻¹³ kg**. All 20 time steps completed, and the total number of BiCG iterations and solver calls matched.

### Image comparison

The final cross-section bitmap `X_02000_001_C.bmp` was compared with the reference `X_02000_001.bmp` after conversion to RGB. Both images are **750 × 570 pixels**. Every RGB pixel matched: **0 differing pixels out of 427,500**.

This confirms equality of the rendered images for the selected cross-section and time. It does **not** substitute for comparing the underlying floating-point fields at all nodes.

### Performance interpretation

These timings **are not a controlled language benchmark**. The reference Fortran matrix assembly used **one OpenMP thread**, whereas the Windows C matrix assembly used **two OpenMP threads**. The differing runtimes may also be affected by the operating system, compiler, host environment, GPU launch overhead, and run-to-run variation.

In particular, the shorter C assembly time **must not be attributed to C itself**. Repeated same-machine tests with matched thread counts would be required for a meaningful performance comparison.

## 2. Independent CPU regression comparison

Before the Windows CUDA test, the C port was checked against a separately compiled Fortran 3.1 reference on the CPU. For this comparison only, the original Fortran GPU solver call was replaced by the existing Fortran `dbcg_simple` CPU routine; the C port used its corresponding CPU test path. The Fortran and C programs were compiled with GNU Fortran and GNU C respectively, with one OpenMP thread used for the primary comparison.

The two CPU implementations produced a final mass of approximately **410.7555618480044 kg**, and both converged. The comparison covered all **20 time-step solution files**, a total of **56,000 nodal output records** (2,800 nodes × 20 steps): only **8 printed rows** differed, and those differences were limited to the last printed digit of extremely small concentrations. The maximum difference in the printed concentration values was approximately **10⁻¹⁵ mg/m³**. The printed coordinates agreed.

The `heatmap.ppm` files had identical RGB/numeric tokens, although their whitespace formatting differed.

## 3. What has and has not been demonstrated

**Demonstrated for the tested case:**

- Native Windows compilation and successful linking of the direct C port with the unchanged external CUDA kernel.
- Successful end-to-end CUDA execution of 20 time steps.
- Agreement of the final mass to double-precision roundoff, and close agreement of the mass-balance diagnostics.
- Identical total BiCG iteration counts (1,580) and number of solver invocations (71).
- Pixel-identical final cross-section visualization.
- Very close full nodal-output agreement in a separate CPU/CPU regression test.

**Not established by these tests:**

- Bitwise identity of every nodal concentration in the Windows CUDA runs (full-precision field files were not directly compared).
- Identical behavior for all mesh dimensions, variable meteorological inputs, extreme Peclet numbers, alternative boundary conditions, or longer simulations.
- General performance superiority of C over Fortran.
- Independent experimental/physical validation of Vanadis predictions.

## Conclusion

The direct ANSI C port of Vanadis 3.1 **successfully runs on Windows 10 with OpenMP and the existing CUDA BiCG kernel**. The tested run reproduces the Fortran DR + θ = 2/3 reference with extremely close numerical agreement, including the final mass and discrete mass balance. The original Fortran implementation remains the **reference**; the C implementation is a separately buildable, cross-checkable option.

### Reproducibility inputs

- Source: `src_v2026_3_1/VANADIS.FOR` and the direct C translation `VANADIS_3_1.c`.
- Fortran reference directory: `src_v2026_3_1/validation/terrain_0_1_4_7/`.
- Reference output (in that directory): `vanadis.log`, `MASS_BALANCE.TXT`, `X_02000_001.bmp`.
- Windows C output: `C.log`, `MASS_BALANCE_C.TXT`, `X_02000_001_C.bmp`.

Validation performed on **10 December 2026**.
