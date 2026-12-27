#include <cuda_runtime.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>

#define imin(a, b) (a < b ? a : b)

// GeForce GTX 1060 (Pascal, compute capability 6.1) launch configuration.
// The actual SM count is detected at runtime, so this also adapts to both
// common GTX 1060 variants (6 GB and 3 GB) without hard-coding 10 or 9 SMs.
// All affected kernels use grid-stride loops.
const int GTX1060_VECTOR_THREADS = 256;
const int GTX1060_VECTOR_BLOCKS_PER_SM = 8;

// MATVEC/MTTVEC are heavy per thread: each element performs 64 FP64
// multiply/atomic-add contributions.  A 256-thread block and four blocks
// per SM is a conservative starting point for GP106/CC 6.1: enough warps
// to hide latency without creating an unnecessarily large atomic workload.
const int GTX1060_MATVEC_THREADS = 256;
const int GTX1060_MATVEC_BLOCKS_PER_SM = 4;

// Reduction kernels use a static shared-memory array, therefore the block
// size is a compile-time constant and must remain a power of two.
// Four 512-thread blocks per SM can expose up to 2048 threads/SM on CC 6.1,
// useful for the GTX 1060's relatively slow FP64 path, while still using
// fewer final lock acquisitions than the original fixed 64-block launch.
const int threadsPerBlock = 512;
const int GTX1060_REDUCE_BLOCKS_PER_SM = 4;

__device__ double atomicAddD(double *address, double val) {
  unsigned long long int *address_as_ull = (unsigned long long int *)address;
  unsigned long long int old = *address_as_ull, assumed;

  do {
    assumed = old;
    old = atomicCAS(address_as_ull, assumed,
                    __double_as_longlong(val + __longlong_as_double(assumed)));

    // Note: uses integer comparison to avoid hang in case of NaN (since NaN !=
    // NaN)
  } while (assumed != old);

  return __longlong_as_double(old);
}

__global__ void PIERWSZA_cu(int N, double *R, double *B, double *RR) {
  int tid = threadIdx.x + blockIdx.x * blockDim.x;
  while (tid < N) {
    R[tid] = B[tid] - R[tid];
    RR[tid] = R[tid];
    tid += blockDim.x * gridDim.x;
  }
}

__global__ void PIATA_cu(int N, double *BK, double *P, double *Z, double *PP,
                         double *ZZ) {
  int tid = threadIdx.x + blockIdx.x * blockDim.x;
  while (tid < N) {
    P[tid] = Z[tid] + BK[0] * P[tid];
    PP[tid] = ZZ[tid] + BK[0] * PP[tid];
    tid += blockDim.x * gridDim.x;
  }
}

__global__ void SIODMA_cu(int N, double *AK, double *RR, double *ZZ) {
  int tid = threadIdx.x + blockIdx.x * blockDim.x;
  while (tid < N) {
    RR[tid] = RR[tid] - AK[0] * ZZ[tid];
    tid += blockDim.x * gridDim.x;
  }
}

__global__ void SZOSTA_cu(int N, double *AK, double *X, double *P, double *R,
                          double *Z) {
  int tid = threadIdx.x + blockIdx.x * blockDim.x;
  while (tid < N) {
    X[tid] = X[tid] + AK[0] * P[tid];
    R[tid] = R[tid] - AK[0] * Z[tid];
    tid += blockDim.x * gridDim.x;
  }
}

__global__ void TRZECIA_cu(int N, double *P, double *Z, double *PP,
                           double *ZZ) {
  int tid = threadIdx.x + blockIdx.x * blockDim.x;
  while (tid < N) {
    P[tid] = Z[tid];
    PP[tid] = ZZ[tid];
    tid += blockDim.x * gridDim.x;
  }
}

__global__ void DRUGA_cu(int N, double *a, double *b, double *c) {
  __shared__ double cache[threadsPerBlock];
  int tid = threadIdx.x + blockIdx.x * blockDim.x;
  int cacheIndex = threadIdx.x;

  double temp = 0;
  while (tid < N) {
    temp += a[tid] * b[tid];
    tid += blockDim.x * gridDim.x;
  }

  // Store the partial sum in shared memory
  cache[cacheIndex] = temp;

  // Synchronize threads in this block
  __syncthreads();

  // For this reduction threadsPerBlock must be a power of two,
  // as required by the reduction loop below
  int i = blockDim.x / 2;
  while (i != 0) {
    if (cacheIndex < i)
      cache[cacheIndex] += cache[cacheIndex + i];
    __syncthreads();
    i /= 2;
  }

  if (cacheIndex == 0) {
    atomicAddD(c, cache[0]);
  }
}

__global__ void DNRM2_C_cu(int N, double *a, double *b) {
  __shared__ double cache[threadsPerBlock];
  int tid = threadIdx.x + blockIdx.x * blockDim.x;
  int cacheIndex = threadIdx.x;

  double temp = 0;
  while (tid < N) {
    temp += a[tid] * a[tid];
    tid += blockDim.x * gridDim.x;
  }

  // Store the partial sum in shared memory
  cache[cacheIndex] = temp;

  // Synchronize threads in this block
  __syncthreads();

  // For this reduction threadsPerBlock must be a power of two,
  // as required by the reduction loop below
  int i = blockDim.x / 2;
  while (i != 0) {
    if (cacheIndex < i)
      cache[cacheIndex] += cache[cacheIndex + i];
    __syncthreads();
    i /= 2;
  }

  if (cacheIndex == 0) {
    atomicAddD(b, cache[0]);
  }
}

__global__ void msolve(int N, double *R, double *Z, double *DIAG) {
  int tid = threadIdx.x + blockIdx.x * blockDim.x;
  while (tid < N) {
    Z[tid] = R[tid] / DIAG[tid];
    tid += blockDim.x * gridDim.x;
  }
}

__global__ void MATVEC_C_cu(double *XIN, double *XOUT, int *ISSp,
                            double *BB, int NAX, int NAY, int NAZ) {

  int ILOSC_EL = (NAX - 1) * (NAY - 1) * (NAZ - 1);
  int I, J;

  int tid = threadIdx.x + blockIdx.x * blockDim.x;

  while (tid < ILOSC_EL)

  {
    for (I = 0; I < 8; I++)
      for (J = 0; J < 8; J++) {
        //           Fp[0] = XOUT[ISSp[I*ILOSC_EL+tid]-1];
        atomicAdd(&XOUT[ISSp[I * ILOSC_EL + tid] - 1],
                  BB[J + 8 * I + 64 * tid] * XIN[ISSp[J * ILOSC_EL + tid] - 1]);
      }
    tid += blockDim.x * gridDim.x;
  }

  return;
}

__global__ void MTTVEC_C_cu(double *XIN, double *XOUT, int *ISSp,
                            double *BB, int NAX, int NAY, int NAZ) {

  int ILOSC_EL = (NAX - 1) * (NAY - 1) * (NAZ - 1);
  int I, J;

  int tid = threadIdx.x + blockIdx.x * blockDim.x;

  while (tid < ILOSC_EL)

  {
    for (I = 0; I < 8; I++)
      for (J = 0; J < 8; J++)
        atomicAdd(&XOUT[ISSp[I * ILOSC_EL + tid] - 1],
                  BB[I + 8 * J + 64 * tid] * XIN[ISSp[J * ILOSC_EL + tid] - 1]);

    tid += blockDim.x * gridDim.x;
  }

  return;
}

__global__ void apply_dirichlet_border(
    const int* __restrict__ bc_dirichlet,
    double* __restrict__ xin,
    int n)
{
    for (int j = blockIdx.x * blockDim.x + threadIdx.x;
         j < n;
         j += blockDim.x * gridDim.x)
    {
        if (bc_dirichlet[j] == 1)
            xin[j] = 0.0;
    }
}


__global__ void apply_dirichlet(
    const int* __restrict__ bc_dirichlet,
    double* __restrict__ xout,
    int n)
{
    for (int j = blockIdx.x * blockDim.x + threadIdx.x;
         j < n;
         j += blockDim.x * gridDim.x)
    {
        if (bc_dirichlet[j] == 1)
            xout[j] = 0.0;
    }
}


__global__ void apply_dirichlet_gstride(
    const int* __restrict__ bc_dirichlet,
    double* __restrict__ xout,
    int n)
{
    for (int j = blockIdx.x * blockDim.x + threadIdx.x;
         j < n;
         j += blockDim.x * gridDim.x)
    {
        if (bc_dirichlet[j] == 1)
            xout[j] = 0.0;
    }
}



__global__ void apply_dirichlet_branchless(
    const int* __restrict__ bc_dirichlet,
    double* __restrict__ xout,
    int n)
{
    int j = blockIdx.x * blockDim.x + threadIdx.x;
    if (j < n) {
        int mask = (bc_dirichlet[j] == 1);
        xout[j] *= (1 - mask);   // jesli mask=1 ? xout=0
    }
}

__global__ void apply_dirichlet_ldg(
    const int* bc_dirichlet,
    double* xout,
    int n)
{
    int j = blockIdx.x * blockDim.x + threadIdx.x;
    if (j < n) {
        int bc = __ldg(&bc_dirichlet[j]);
        if (bc == 1)
            xout[j] = 0.0;
    }
}


// RELATIVE RESTART MODIFICATION: one reduction and one scalar transfer
// for the dot product and both squared norms (rho or sigma).
__global__ void DOT_NORMS_cu(int N, const double *a, const double *b,
                             double *result) {
  __shared__ double cache[3][threadsPerBlock];
  int lane = threadIdx.x;
  int i = lane + blockIdx.x * blockDim.x;
  double dot = 0.0, aa = 0.0, bb = 0.0;
  while (i < N) {
    double av = a[i], bv = b[i];
    dot += av * bv;
    aa += av * av;
    bb += bv * bv;
    i += blockDim.x * gridDim.x;
  }
  cache[0][lane] = dot;
  cache[1][lane] = aa;
  cache[2][lane] = bb;
  __syncthreads();
  for (int s = blockDim.x / 2; s != 0; s /= 2) {
    if (lane < s) {
      cache[0][lane] += cache[0][lane + s];
      cache[1][lane] += cache[1][lane + s];
      cache[2][lane] += cache[2][lane + s];
    }
    __syncthreads();
  }
  if (lane == 0) {
    atomicAddD(result,     cache[0][0]);
    atomicAddD(result + 1, cache[1][0]);
    atomicAddD(result + 2, cache[2][0]);
  }
}

// RELATIVE RESTART MODIFICATION: exceptional-path stable norm.
// Squared norm reduction is the fast path. For zero, subnormal or
// overflowed squares, find a scale before summing normalized squares.
// NaN/Inf components map to +Inf and are rejected by the caller.
__global__ void NORM_MAXABS_cu(int N, const double *a,
                               unsigned long long *max_bits) {
  __shared__ double cache[threadsPerBlock];
  int lane = threadIdx.x;
  int i = lane + blockIdx.x * blockDim.x;
  double mx = 0.0;
  while (i < N) {
    double v = fabs(a[i]);
    if (!isfinite(v))
      v = __longlong_as_double(0x7ff0000000000000LL);
    mx = fmax(mx, v);
    i += blockDim.x * gridDim.x;
  }
  cache[lane] = mx;
  __syncthreads();
  for (int s = blockDim.x / 2; s != 0; s /= 2) {
    if (lane < s) cache[lane] = fmax(cache[lane], cache[lane + s]);
    __syncthreads();
  }
  if (lane == 0)
    atomicMax(max_bits, (unsigned long long)__double_as_longlong(cache[0]));
}

__global__ void NORM_SCALED_SQUARES_cu(int N, const double *a,
                                       double scale, double *result) {
  __shared__ double cache[threadsPerBlock];
  int lane = threadIdx.x;
  int i = lane + blockIdx.x * blockDim.x;
  double acc = 0.0;
  while (i < N) {
    double v = a[i] / scale;
    acc += v * v;
    i += blockDim.x * gridDim.x;
  }
  cache[lane] = acc;
  __syncthreads();
  for (int s = blockDim.x / 2; s != 0; s /= 2) {
    if (lane < s) cache[lane] += cache[lane + s];
    __syncthreads();
  }
  if (lane == 0) atomicAddD(result, cache[0]);
}

static cudaError_t norm_from_squares(int N, double *a, double squared,
                                     double *scalar_cu,
                                     unsigned long long *max_bits_cu,
                                     int blocks, int threads, double *norm) {
  cudaError_t rc;
  double scale = 0.0, scaled_sum = 0.0;

  if (isnan(squared) || squared < 0.0) {
    *norm = HUGE_VAL;
    return cudaSuccess;
  }
  if (isfinite(squared) && squared >= DBL_MIN) {
    *norm = sqrt(squared);
    return cudaSuccess;
  }
  // Also distinguish an exactly zero vector from underflowed squares.
  rc = cudaMemset(max_bits_cu, 0, sizeof(unsigned long long));
  if (rc != cudaSuccess) return rc;
  NORM_MAXABS_cu<<<blocks, threads>>>(N, a, max_bits_cu);
  rc = cudaGetLastError();
  if (rc != cudaSuccess) return rc;
  // Positive double bit pattern, copied without numeric conversion.
  rc = cudaMemcpy(&scale, max_bits_cu, sizeof(double),
                  cudaMemcpyDeviceToHost);
  if (rc != cudaSuccess) return rc;
  if (!isfinite(scale)) {
    *norm = HUGE_VAL;
    return cudaSuccess;
  }
  if (scale == 0.0) {
    *norm = 0.0;
    return cudaSuccess;
  }
  rc = cudaMemset(scalar_cu, 0, sizeof(double));
  if (rc != cudaSuccess) return rc;
  NORM_SCALED_SQUARES_cu<<<blocks, threads>>>(N, a, scale, scalar_cu);
  rc = cudaGetLastError();
  if (rc != cudaSuccess) return rc;
  rc = cudaMemcpy(&scaled_sum, scalar_cu, sizeof(double),
                  cudaMemcpyDeviceToHost);
  if (rc != cudaSuccess) return rc;
  *norm = scale * sqrt(scaled_sum);
  return cudaSuccess;
}

static cudaError_t gpu_vector_norm(int N, double *a, double *scalar_cu,
                                  unsigned long long *max_bits_cu,
                                  int blocks, int threads, double *norm) {
  cudaError_t rc;
  double squared = 0.0;
  rc = cudaMemset(scalar_cu, 0, sizeof(double));
  if (rc != cudaSuccess) return rc;
  DNRM2_C_cu<<<blocks, threads>>>(N, a, scalar_cu);
  rc = cudaGetLastError();
  if (rc != cudaSuccess) return rc;
  rc = cudaMemcpy(&squared, scalar_cu, sizeof(double),
                  cudaMemcpyDeviceToHost);
  if (rc != cudaSuccess) return rc;
  return norm_from_squares(N, a, squared, scalar_cu, max_bits_cu,
                           blocks, threads, norm);
}

static cudaError_t gpu_dot_norms(int N, double *a, double *b,
                                double *stats_cu, double *scalar_cu,
                                unsigned long long *max_bits_cu,
                                int blocks, int threads,
                                double *dot, double *norm_a,
                                double *norm_b) {
  cudaError_t rc;
  double stats[3];
  rc = cudaMemset(stats_cu, 0, 3 * sizeof(double));
  if (rc != cudaSuccess) return rc;
  DOT_NORMS_cu<<<blocks, threads>>>(N, a, b, stats_cu);
  rc = cudaGetLastError();
  if (rc != cudaSuccess) return rc;
  rc = cudaMemcpy(stats, stats_cu, 3 * sizeof(double),
                  cudaMemcpyDeviceToHost);
  if (rc != cudaSuccess) return rc;
  *dot = stats[0];
  rc = norm_from_squares(N, a, stats[1], scalar_cu, max_bits_cu,
                         blocks, threads, norm_a);
  if (rc != cudaSuccess) return rc;
  return norm_from_squares(N, b, stats[2], scalar_cu, max_bits_cu,
                           blocks, threads, norm_b);
}

static double relative_dot(double dot, double na, double nb) {
  if (!isfinite(dot) || !isfinite(na) || !isfinite(nb))
    return HUGE_VAL;
  if (na == 0.0 || nb == 0.0)
    return 0.0;
  return fabs(dot) / fmax(na, nb) / fmin(na, nb);
}

extern "C" void kernel_dbcg_simple_(int *Np, double *B, double *X,
                                    double *TOLp, int *ITMAXp,
                                    int *ITERp, double *ERRp,
                                    double *BB, int *ISS, double *DIAG,
                                    int *NAXp, int *NAYp, int *NAZp,
                                    int *bc_dirichlet, int *ISTATp) {

  const int N = *Np;
  const double TOL = *TOLp;
  const int ITMAX = *ITMAXp;
  const int NAX = *NAXp;
  const int NAY = *NAYp;
  const int NAZ = *NAZp;
  const int ILE = (NAX - 1) * (NAY - 1) * (NAZ - 1);
  const int ILW = NAX * NAY * NAZ;
  // RELATIVE RESTART MODIFICATION: same parameters as tested CPU.
  const double diag_tol = 1.0e-30;
  const double breakdown_rel = DBL_EPSILON;
  const int max_restart = 10;

  int status = 0;
  int ITER = 0;
  int nrestart = 0;
  bool first_iter = true;
  double ref_norm = 0.0, norm_a = 0.0, norm_b = 0.0;
  double rel_dot = 0.0;
  double ERR = 0.0;
  double RNORM = 0.0, BNRM = 0.0;
  double BKNUM = 0.0, BKDEN = 0.0, BK = 0.0;
  double AKDEN = 0.0, AK = 0.0;

  double *P_cu = NULL, *PP_cu = NULL, *R_cu = NULL;
  double *RR_cu = NULL, *Z_cu = NULL, *ZZ_cu = NULL;
  double *X_cu = NULL, *B_cu = NULL, *BB_cu = NULL, *DIAG_cu = NULL;
  double *DNRM2_cu = NULL;
  double *AK_cu = NULL, *BK_cu = NULL, *DOT_STATS_cu = NULL;
  unsigned long long *NORM_MAX_cu = NULL;
  int *ISS_cu = NULL, *bc_dirichlet_cu = NULL;

  // All function-scope locals that may be crossed by a forward goto
  // must be declared before the first possible `goto cleanup` in C++.
  int cuda_device = 0;
  cudaDeviceProp cuda_prop;
  int sm_count = 1;
  int Vthreads = GTX1060_VECTOR_THREADS;
  int Vblocks = 1;
  int Mthreads = GTX1060_MATVEC_THREADS;
  int Mblocks = 1;
  int Dthreads = GTX1060_VECTOR_THREADS;
  int Dblocks = 1;
  int Rthreads = threadsPerBlock;
  int Rblocks = 1;

  *ITERp = 0;
  *ERRp = 0.0;
  *ISTATp = 0;

#define CUDA_CHECK(call) do {                                                   \
    cudaError_t _e = (call);                                                    \
    if (_e != cudaSuccess) {                                                    \
      fprintf(stderr, "CUDA error at %s:%d: %s\n", __FILE__, __LINE__,        \
              cudaGetErrorString(_e));                                          \
      status = 5;                                                               \
      ERR = HUGE_VAL;                                                           \
      goto cleanup;                                                             \
    }                                                                           \
  } while (0)

#define CUDA_LAUNCH_CHECK() do {                                                \
    cudaError_t _e = cudaGetLastError();                                        \
    if (_e != cudaSuccess) {                                                    \
      fprintf(stderr, "CUDA kernel launch error at %s:%d: %s\n",              \
              __FILE__, __LINE__, cudaGetErrorString(_e));                      \
      status = 5;                                                               \
      ERR = HUGE_VAL;                                                           \
      goto cleanup;                                                             \
    }                                                                           \
  } while (0)

  // RELATIVE RESTART MODIFICATION: validate dimensions/tolerance.
  if (N <= 0 || NAX < 2 || NAY < 2 || NAZ < 2 ||
      ILE <= 0 || ILW <= 0 || N != ILW ||
      !isfinite(TOL) || TOL < 0.0 || ITMAX < 0) {
    fprintf(stderr, "DBCG error: invalid mesh/system dimensions or tolerance.\n");
    status = 5;
    ERR = HUGE_VAL;
    goto cleanup;
  }

  // Validate the host-side linear system before any GPU work.
  for (int i = 0; i < N; ++i) {
    if (!isfinite(B[i]) || !isfinite(X[i])) {
      fprintf(stderr, "DBCG error: non-finite B/X at index %d\n", i + 1);
      status = 4;
      ERR = HUGE_VAL;
      goto cleanup;
    }
    if (!isfinite(DIAG[i]) || fabs(DIAG[i]) <= diag_tol) {
      fprintf(stderr, "DBCG error: invalid Jacobi diagonal at index %d: %.17e\n",
              i + 1, DIAG[i]);
      status = 2;
      ERR = HUGE_VAL;
      goto cleanup;
    }
  }

  CUDA_CHECK(cudaGetDevice(&cuda_device));
  CUDA_CHECK(cudaGetDeviceProperties(&cuda_prop, cuda_device));
  sm_count = cuda_prop.multiProcessorCount;
  if (sm_count < 1) sm_count = 1;

  Vblocks = imin(sm_count * GTX1060_VECTOR_BLOCKS_PER_SM,
                 (N + Vthreads - 1) / Vthreads);
  if (Vblocks < 1) Vblocks = 1;

  Mblocks = imin(sm_count * GTX1060_MATVEC_BLOCKS_PER_SM,
                 (ILE + Mthreads - 1) / Mthreads);
  if (Mblocks < 1) Mblocks = 1;

  Dblocks = imin(sm_count * GTX1060_VECTOR_BLOCKS_PER_SM,
                 (ILW + Dthreads - 1) / Dthreads);
  if (Dblocks < 1) Dblocks = 1;

  Rblocks = imin(sm_count * GTX1060_REDUCE_BLOCKS_PER_SM,
                 (N + Rthreads - 1) / Rthreads);
  if (Rblocks < 1) Rblocks = 1;

  CUDA_CHECK(cudaMalloc((void **)&P_cu, sizeof(double) * N));
  CUDA_CHECK(cudaMalloc((void **)&R_cu, sizeof(double) * N));
  CUDA_CHECK(cudaMalloc((void **)&Z_cu, sizeof(double) * N));
  CUDA_CHECK(cudaMalloc((void **)&PP_cu, sizeof(double) * N));
  CUDA_CHECK(cudaMalloc((void **)&RR_cu, sizeof(double) * N));
  CUDA_CHECK(cudaMalloc((void **)&ZZ_cu, sizeof(double) * N));
  CUDA_CHECK(cudaMalloc((void **)&X_cu, sizeof(double) * ILW));
  CUDA_CHECK(cudaMalloc((void **)&B_cu, sizeof(double) * ILW));
  CUDA_CHECK(cudaMalloc((void **)&BB_cu, sizeof(double) * ILE * 64));
  CUDA_CHECK(cudaMalloc((void **)&ISS_cu, sizeof(int) * ILE * 8));
  CUDA_CHECK(cudaMalloc((void **)&DIAG_cu, sizeof(double) * ILW));
  CUDA_CHECK(cudaMalloc((void **)&bc_dirichlet_cu, sizeof(int) * ILW));
  CUDA_CHECK(cudaMalloc((void **)&DNRM2_cu, sizeof(double)));
  CUDA_CHECK(cudaMalloc((void **)&AK_cu, sizeof(double)));
  CUDA_CHECK(cudaMalloc((void **)&BK_cu, sizeof(double)));
  CUDA_CHECK(cudaMalloc((void **)&DOT_STATS_cu, 3 * sizeof(double)));
  CUDA_CHECK(cudaMalloc((void **)&NORM_MAX_cu, sizeof(unsigned long long)));

  CUDA_CHECK(cudaMemcpy(X_cu, X, sizeof(double) * ILW,
                        cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(B_cu, B, sizeof(double) * ILW,
                        cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(BB_cu, BB, sizeof(double) * ILE * 64,
                        cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(ISS_cu, ISS, sizeof(int) * ILE * 8,
                        cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(DIAG_cu, DIAG, sizeof(double) * ILW,
                        cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(bc_dirichlet_cu, bc_dirichlet,
                        sizeof(int) * ILW, cudaMemcpyHostToDevice));

  CUDA_CHECK(cudaMemset(P_cu, 0, sizeof(double) * N));
  CUDA_CHECK(cudaMemset(R_cu, 0, sizeof(double) * N));
  CUDA_CHECK(cudaMemset(Z_cu, 0, sizeof(double) * N));
  CUDA_CHECK(cudaMemset(PP_cu, 0, sizeof(double) * N));
  CUDA_CHECK(cudaMemset(RR_cu, 0, sizeof(double) * N));
  CUDA_CHECK(cudaMemset(ZZ_cu, 0, sizeof(double) * N));

  // RELATIVE RESTART MODIFICATION: explicit initial residual.
  CUDA_CHECK(cudaMemset(R_cu, 0, sizeof(double) * (size_t)N));
  apply_dirichlet_border<<<Dblocks, Dthreads>>>(bc_dirichlet_cu, X_cu, ILW);
  CUDA_LAUNCH_CHECK();
  MATVEC_C_cu<<<Mblocks, Mthreads>>>(X_cu, R_cu, ISS_cu, BB_cu,
                                     NAX, NAY, NAZ);
  CUDA_LAUNCH_CHECK();
  apply_dirichlet<<<Dblocks, Dthreads>>>(bc_dirichlet_cu, R_cu, ILW);
  CUDA_LAUNCH_CHECK();
  PIERWSZA_cu<<<Vblocks, Vthreads>>>(N, R_cu, B_cu, RR_cu);
  CUDA_LAUNCH_CHECK();
  CUDA_CHECK(gpu_vector_norm(N, B_cu, DNRM2_cu, NORM_MAX_cu,
                            Rblocks, Rthreads, &BNRM));
  CUDA_CHECK(gpu_vector_norm(N, R_cu, DNRM2_cu, NORM_MAX_cu,
                            Rblocks, Rthreads, &RNORM));
  if (!isfinite(BNRM) || !isfinite(RNORM)) {
    status = 4;
    ERR = HUGE_VAL;
    goto cleanup;
  }
  // A homogeneous system uses the initial residual as reference.
  ref_norm = BNRM > 0.0 ? BNRM : RNORM;
  ERR = ref_norm > 0.0 ? RNORM / ref_norm : 0.0;
  if (!isfinite(ERR)) {
    status = 4;
    ERR = HUGE_VAL;
    goto cleanup;
  }
  if (ERR <= TOL)
    goto copy_solution;

start_recurrence:
  // On entry, R and RR both contain the true residual.
  // X, BB, ISS, DIAG and coloring are retained in device memory.
  BKDEN = 0.0;
  first_iter = true;
  msolve<<<Vblocks, Vthreads>>>(N, R_cu, Z_cu, DIAG_cu);
  CUDA_LAUNCH_CHECK();
  msolve<<<Vblocks, Vthreads>>>(N, RR_cu, ZZ_cu, DIAG_cu);
  CUDA_LAUNCH_CHECK();

  while (ITER < ITMAX) {
    ++ITER;
    // rho = (M^-1 r, rr), relative near-breakdown test.
    CUDA_CHECK(gpu_dot_norms(N, Z_cu, RR_cu, DOT_STATS_cu,
                            DNRM2_cu, NORM_MAX_cu, Rblocks, Rthreads,
                            &BKNUM, &norm_a, &norm_b));
    rel_dot = relative_dot(BKNUM, norm_a, norm_b);
    if (!isfinite(rel_dot)) {
      status = 4;
      ERR = HUGE_VAL;
      goto cleanup;
    }
    if (rel_dot <= breakdown_rel) {
      printf("CUDA BiCG rho near breakdown: %d %.17e\n", ITER, rel_dot);
      status = 3;
      goto check_true_residual;
    }

    if (first_iter) {
      TRZECIA_cu<<<Vblocks, Vthreads>>>(N, P_cu, Z_cu, PP_cu, ZZ_cu);
      CUDA_LAUNCH_CHECK();
    } else {
      // Previous rho was checked when it was computed.
      if (BKDEN == 0.0) {
        status = 3;
        goto check_true_residual;
      }
      BK = BKNUM / BKDEN;
      if (!isfinite(BK)) {
        status = 4;
        ERR = HUGE_VAL;
        goto cleanup;
      }
      CUDA_CHECK(cudaMemcpy(BK_cu, &BK, sizeof(double),
                            cudaMemcpyHostToDevice));
      PIATA_cu<<<Vblocks, Vthreads>>>(N, BK_cu, P_cu, Z_cu, PP_cu, ZZ_cu);
      CUDA_LAUNCH_CHECK();
    }
    BKDEN = BKNUM;
    first_iter = false;

    CUDA_CHECK(cudaMemset(Z_cu, 0, sizeof(double) * (size_t)N));
    apply_dirichlet_border<<<Dblocks, Dthreads>>>(bc_dirichlet_cu, P_cu, ILW);
    CUDA_LAUNCH_CHECK();
    MATVEC_C_cu<<<Mblocks, Mthreads>>>(P_cu, Z_cu, ISS_cu, BB_cu,
                                       NAX, NAY, NAZ);
    CUDA_LAUNCH_CHECK();
    apply_dirichlet<<<Dblocks, Dthreads>>>(bc_dirichlet_cu, Z_cu, ILW);
    CUDA_LAUNCH_CHECK();

    // sigma = (A p, pp), relative near-breakdown test.
    CUDA_CHECK(gpu_dot_norms(N, Z_cu, PP_cu, DOT_STATS_cu,
                            DNRM2_cu, NORM_MAX_cu, Rblocks, Rthreads,
                            &AKDEN, &norm_a, &norm_b));
    rel_dot = relative_dot(AKDEN, norm_a, norm_b);
    if (!isfinite(rel_dot)) {
      status = 4;
      ERR = HUGE_VAL;
      goto cleanup;
    }
    if (rel_dot <= breakdown_rel) {
      printf("CUDA BiCG sigma near breakdown: %d %.17e\n", ITER, rel_dot);
      status = 3;
      goto check_true_residual;
    }

    AK = BKNUM / AKDEN;
    if (!isfinite(AK)) {
      status = 4;
      ERR = HUGE_VAL;
      goto cleanup;
    }
    CUDA_CHECK(cudaMemcpy(AK_cu, &AK, sizeof(double),
                          cudaMemcpyHostToDevice));
    SZOSTA_cu<<<Vblocks, Vthreads>>>(N, AK_cu, X_cu, P_cu, R_cu, Z_cu);
    CUDA_LAUNCH_CHECK();

    CUDA_CHECK(cudaMemset(ZZ_cu, 0, sizeof(double) * (size_t)N));
    apply_dirichlet_border<<<Dblocks, Dthreads>>>(bc_dirichlet_cu, PP_cu, ILW);
    CUDA_LAUNCH_CHECK();
    MTTVEC_C_cu<<<Mblocks, Mthreads>>>(PP_cu, ZZ_cu, ISS_cu, BB_cu,
                                       NAX, NAY, NAZ);
    CUDA_LAUNCH_CHECK();
    apply_dirichlet<<<Dblocks, Dthreads>>>(bc_dirichlet_cu, ZZ_cu, ILW);
    CUDA_LAUNCH_CHECK();

    SIODMA_cu<<<Vblocks, Vthreads>>>(N, AK_cu, RR_cu, ZZ_cu);
    CUDA_LAUNCH_CHECK();

    CUDA_CHECK(gpu_vector_norm(N, R_cu, DNRM2_cu, NORM_MAX_cu,
                              Rblocks, Rthreads, &RNORM));
    ERR = RNORM / ref_norm;
    if (!isfinite(ERR)) {
      status = 4;
      ERR = HUGE_VAL;
      goto cleanup;
    }
    if (ERR <= TOL) {
      status = 1; // provisional convergence: check explicit residual
      goto check_true_residual;
    }

    msolve<<<Vblocks, Vthreads>>>(N, R_cu, Z_cu, DIAG_cu);
    CUDA_LAUNCH_CHECK();
    msolve<<<Vblocks, Vthreads>>>(N, RR_cu, ZZ_cu, DIAG_cu);
    CUDA_LAUNCH_CHECK();
  }

  status = 1;

check_true_residual:
  // RELATIVE RESTART MODIFICATION: explicit b - A*x on the GPU.
  // PIERWSZA resets RR = R; reset the directions at the next recurrence.
  CUDA_CHECK(cudaMemset(R_cu, 0, sizeof(double) * (size_t)N));
  apply_dirichlet_border<<<Dblocks, Dthreads>>>(bc_dirichlet_cu, X_cu, ILW);
  CUDA_LAUNCH_CHECK();
  MATVEC_C_cu<<<Mblocks, Mthreads>>>(X_cu, R_cu, ISS_cu, BB_cu,
                                     NAX, NAY, NAZ);
  CUDA_LAUNCH_CHECK();
  apply_dirichlet<<<Dblocks, Dthreads>>>(bc_dirichlet_cu, R_cu, ILW);
  CUDA_LAUNCH_CHECK();
  PIERWSZA_cu<<<Vblocks, Vthreads>>>(N, R_cu, B_cu, RR_cu);
  CUDA_LAUNCH_CHECK();
  CUDA_CHECK(gpu_vector_norm(N, R_cu, DNRM2_cu, NORM_MAX_cu,
                            Rblocks, Rthreads, &RNORM));
  ERR = RNORM / ref_norm;
  if (!isfinite(ERR)) {
    status = 4;
    ERR = HUGE_VAL;
    goto cleanup;
  }
  if (ERR <= TOL) {
    status = 0;
    goto copy_solution;
  }
  if (ITER >= ITMAX || nrestart >= max_restart) {
    printf("CUDA BiCG true residual above tolerance: %.17e\n", ERR);
    printf("CUDA BiCG restarts used: %d\n", nrestart);
    goto copy_solution;
  }
  ++nrestart;
  printf("CUDA BiCG restart %d at iter %d true residual = %.17e\n",
         nrestart, ITER, ERR);
  status = 0;
  goto start_recurrence;

copy_solution:
  CUDA_CHECK(cudaMemcpy(X, X_cu, sizeof(double) * N,
                        cudaMemcpyDeviceToHost));

cleanup:
  *ITERp = ITER;
  *ERRp = ERR;
  *ISTATp = status;

  if (P_cu) cudaFree(P_cu);
  if (R_cu) cudaFree(R_cu);
  if (Z_cu) cudaFree(Z_cu);
  if (PP_cu) cudaFree(PP_cu);
  if (RR_cu) cudaFree(RR_cu);
  if (ZZ_cu) cudaFree(ZZ_cu);
  if (X_cu) cudaFree(X_cu);
  if (B_cu) cudaFree(B_cu);
  if (BB_cu) cudaFree(BB_cu);
  if (ISS_cu) cudaFree(ISS_cu);
  if (DIAG_cu) cudaFree(DIAG_cu);
  if (bc_dirichlet_cu) cudaFree(bc_dirichlet_cu);
  if (DNRM2_cu) cudaFree(DNRM2_cu);
  if (AK_cu) cudaFree(AK_cu);
  if (BK_cu) cudaFree(BK_cu);
  if (DOT_STATS_cu) cudaFree(DOT_STATS_cu);
  if (NORM_MAX_cu) cudaFree(NORM_MAX_cu);

#undef CUDA_CHECK
#undef CUDA_LAUNCH_CHECK
  return;
}

