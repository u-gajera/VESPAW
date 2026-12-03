# VESPAW Algorithmic & GPU Optimization Guide (Cycles 1–6)

This document explains **in plain, practical terms** how VESPAW's core DFT/PAW algorithms were redesigned across six optimization cycles (`branch: gpu-cuda-optimization`) to scale efficiently on **any NVIDIA GPU** (data-center A100/H100 as well as integrated-memory systems such as DGX Spark GB10) and multi-core CPUs, **without changing physical results**.

For low-level CUDA implementation notes and profiling metrics, see [GPU_OPTIMIZATION.md](GPU_OPTIMIZATION.md).

---

## 1. The Big Picture: Why It Was Slow & What Changed

Before these changes, using a GPU only accelerated isolated FFTs and matrix multiplies, while the solver kept copying wavefunctions back and forth between CPU and GPU on almost every mathematical operation. Even worse, once the plane-wave part got faster, single-threaded CPU routines (`WAVES$SPHERE`, `POTENTIAL_HARTREE`, `POTENTIAL_PAIRP`, `WAVES$FORCE`, and complex `ZHEEV` eigensolves) became the bottleneck.

```mermaid
flowchart LR
    subgraph Before["Before: CPU-Orchestrated Loop (430.7 GB copied on Si64)"]
        B1["Host PSI / HPSI / D<br/>(Copy H2D every call)"] --> B2["GPU FFT / GEMM<br/>(Tiny chunks, 1x sync/call)"]
        B2 --> B3["Copy D2H after every<br/>HPSI, Dot, Precond, Ortho"]
        B3 --> B4["Single-thread Fortran<br/>MATMUL / ZHEEV / PAIRP / SPHERE"]
    end

    subgraph After["After Cycles 1–6: Device-Resident Loop (6.4 GB copied on Si64)"]
        A1["5-Buffer GPU Davidson<br/>(PB, HB, D, HD, W stay on GPU)"] --> A2["Fused Batched GPU Kernels<br/>+ Real DGEMM/DSYRK/DSYEVD"]
        A2 --> A3["Transfer only tiny NxN<br/>subspace matrices & projectors"]
        A3 --> A4["OpenMP 8-thread CPU<br/>SPHERE / HARTREE + Sparse PAIRP"]
    end
```

**Net result on 64-atom bulk Silicon (`si64`, 19 SCF steps, DGX Spark GB10):**
- **Wall time:** **`180.66 s`** (original CPU) → **`35.57 s`** (**`5.08x` overall speedup**, **`4.30x`** faster than the already-optimized CPU path at `152.94 s`).
- **CPU-GPU data copies:** **`430.7 GB`** (Cycle 2) → **`6.41 GB`** (**`67.2x` less memory traffic**).
- **GPU utilization (`nsys`):** **`78.4%`** of the active GPU span is pure kernel compute, and **`87.8%`** of kernel time is cuBLAS FP64 `GEMM` running near the GB10 hardware ceiling (~460 GFLOP/s FP64).

---

## 2. Algorithmic Improvements Explained

### 2.1 Keeping Iterative Wavefunctions on the GPU (5-Buffer Davidson Workspace)
- **What the old code did:** Inside `DAVIDSON_BLOCK_SWEEP` (`src/vespaw_cg.f90`), every step copied the large plane-wave coefficient arrays `PB`, `HB`, `D`, `HD`, and residuals `W` from CPU to GPU and back inside `WAVES_HPSI_OPSI`, preconditioning, orthogonalization, scalar products, and Ritz rotation.
- **Why it was slow:** Moving `NGL x NB` arrays (`~21 MB` each on `si64`) over memory buses dozens of times per SCF iteration generated **`430.7 GB`** of transfers and forced `cudaStreamSynchronize` stalls between every step.
- **How we improved the algorithm:**
  1. Initialized a persistent **5-buffer GPU workspace** (`PB`, `HB`, `D`, `HD`, `W` in `src/vespaw_gpu_backend.cu`), cut down from an initial 7-buffer prototype (removing `OB` and `OD` by overwriting `H|PSI>`/`O|PSI>` slots in place and updating `DD` + `HH` in 2 slots — `-29%` VRAM and `-99.1%` D2D copies: `25.8 GB` → `0.23 GB`).
  2. Moved all vector algebra (`kernel_dav_residual_axpy`, `kernel_dav_precond_teter`, `dav_precond_compact` band locking, `dav_subtract` two-pass Gram-Schmidt, `dav_contract_ritz`) to custom GPU kernels + cuBLAS.
  3. Merged the initial `CG_SUBSPACEROTATE_EX` directly into `TDAV_GPU` and algebraically folded the canonical orthogonalization matrix `CMAT` into the small `N x N` subspace matrices `SUBH` and `T2C` instead of transforming large plane-wave columns on GPU.
  4. **Result:** Only the small projector arrays (`PD`, `HPROJ`, `OPROJ`) and tiny `NACT x NACT` overlap/Hamiltonian matrices move between CPU and GPU.

### 2.2 Automatic Real-Matrix & Half-Sphere Exploits (2x Throughput at Gamma / Time-Reversal)
- **Physical property exploited:** At the $\Gamma$ point or whenever time-reversal symmetry holds (`TREALSUB` / Hermitian symmetry $c_{-G} = c_G^*$), wavefunctions can be represented in real form, and overlap/Hamiltonian matrices have zero imaginary parts.
- **How we improved the algorithm:**
  1. **Real GEMM & SYRK (`is_matrix_real_c8` + `VESPAW$GPU_SET_REAL_WF`):** When imaginary parts are identically zero, complex `ZGEMM`/`ZHERK` (`4` real multiplies per entry) is replaced via pinned staging by real **`cublasDgemm` / `cublasDsyrk`** (cutting FLOPs and matrix bandwidth by **2x–4x**).
  2. **Half-Sphere `TSUPER` GPU `VPSI`:** When `GSET%TSUPER` is active, two real bands are packed into one complex 3D FFT grid (`Z = P1 + i*P2`), halving the number of 3D cuFFT transforms per application.
  3. **Zero-copy `CG_PROJ_OVERLAP` (`NDIM=1`) & BLAS3 `CG_MATMUL_C8` (`src/vespaw_cg.f90`):** Replaced 4 single-threaded Fortran `MATMUL` calls in Davidson with `DGEMM`/`ZGEMM` (`CG_MATMUL_C8`), and eliminated host array packing in `CG_PROJ_OVERLAP` by calling `ZGEMM('N','C', ...)` directly and taking `CONJG`.

### 2.3 Divide-and-Conquer Real/Complex Eigensolvers on CPU & GPU
- **What was wrong:** Calling complex QR `ZHEEV` (`O(N^3)` with large constant factor) on CPU whenever `N` fell below the GPU cuSOLVER crossover (`g_min_eig_n = 384`) caused a `5.35 s` CPU bottleneck on `si64` (`N = 144..288`), because GPU cuSOLVER is slower than multi-core CPU OpenBLAS for `N < 384`.
- **How we improved the algorithm (`src/vespaw_library.f90`):**
  - Added a real-matrix check (`MAXVAL(ABS(AIMAG(H))) == 0`) to `LIB_LAPACK_ZHEEV`, `LIB_LAPACK_ZHEGV`, and `LIB_LAPACK_ZHEGVD` so CPU fallbacks use divide-and-conquer **`DSYEVD` / `DSYGVD`**, and switched complex CPU fallbacks from `ZHEEV` → **`ZHEEVD`** (plus upgraded `LIB_LAPACK_DSYEV`/`DSYGV` to `DSYEVD`/`DSYGVD`).
  - Calibrated `g_min_eig_n = 384` dynamically: OpenBLAS `DSYEVD` handles small subspaces (`N < 384`), while GPU `cusolverDnDsyevd`/`Zheevd` handles larger systems automatically.

### 2.4 Persistent Multi-k Projector, FFT Plan, G-Set & Potential Caching
- **Algorithmic problem:** Every SCF step previously rebuilt cuFFT plans and recomputed full `NPRO x NGL` atomic projectors and structure factors from scratch (216× per step on `si_pbe`).
- **Fix (`src/vespaw_gpu_backend.cu`, `src/vespaw_fft.f90`, `src/vespaw_waves1.f90`):**
  - 256-slot LRU cuFFT plan cache + dynamic VRAM-aware batch sizing (`nfft_blk_bands`).
  - 256-slot multi-k-point LRU GPU projector cache (`PRO_CACHE_MAX_SLOTS`), holding projectors resident in VRAM (`232 MB` for `si64`, `927 MB` for `si128`) with position-hash invalidation.
  - Per-`GSET` static map cache (`d_idx3d`, `d_g2`, `d_bucket`, `d_gvec_soa`, `d_ig1`/`d_ig2`) and content-verified shadow caches for `pot`/`vtau`.

### 2.5 Fused Operator Application & Batched Nonlocal GPU Forces (with `TINV`)
- **Fused `WAVES_HPSI_OPSI` & `addpro_pair` (`src/vespaw_gpu_backend.cu`, `src/vespaw_waves1.f90`):** Computes `H|PSI>` and `O|PSI>` in a single pass sharing kinetic energy and `[H_proj | O_proj]` contraction, halving `ADDPRO` projector reads.
- **Batched `vespaw_gpu_force_nonlocal` (`src/vespaw_waves1.f90`, `src/vespaw_fft.f90`):** Previously, nonlocal forces ran atom-by-atom on CPU via `1,216` separate `WAVES_DEDPRO` calls (`27.2 GB` H2D + `4.6 GB` D2H on `si64`), and skipped GPU completely when `TINV=.TRUE., TSUPER=.FALSE.`. Adding `PLANEWAVE$GET_MINUSG` and in-kernel time-inversion symmetrization inside `kernel_force_pro_reduce` eliminated **`30.2 GB`** of force-step copies and accelerated `W:FORCE` from **`3.46 s` → `0.76 s`** on `si64` (`12.65 s` → `2.34 s` on `si32`).

### 2.6 Sparse Gaunt & Dipole Caching in `POTENTIAL_PAIRP` (and Symmetry in `AUGMENTATION_EXPECT`)
- **What the old code did (`src/vespaw_pairpotential.f90`):** Inside an $O(N_{\text{atoms}}^2 \times N_{\text{images}})$ triple loop (`PAIRP_PAIRP`), the code walked four nested $(L_1, M_1, L_2, M_2, L_3, M_3, L_4, M_4)$ loops and invoked cross-file `CALL CLEBSCH(...)` ~13,000 times per neighbor pair — taking **`21.29 s`** on `si32` (`18.5%` of total runtime) and **`2.06 s`** on `si64`.
- **How we improved the algorithm:**
  1. Added `PAIRP_CACHE_MODULE` (`PAIRP_ENSURE_TABLES`) to precompute two flat sparse arrays once serially before the OpenMP loop: all non-zero $(LM_1, LM_2, LM_3, N_3)$ multipole couplings with pre-combined radial prefactors, and all non-zero dipole force couplings $(LM_3 \rightarrow LM_4)$.
  2. Evaluated radial/angular combinations `HY(LM3, N3)` and `FY(1:3, LM3, N3)` once per neighbor vector $\mathbf{R}$, turning the inner computation into a tight flat multiply-accumulate over only non-zero Gaunt entries, and replaced `LIB$ERFR8` with Fortran intrinsic `ERF`.
  3. **Symmetry & direct table lookup (`src/vespaw_augmentation.f90`):** In `AUGMENTATION_EXPECT`, exploited exact $(LMN_1, LMN_2)$ symmetry (`IF(LMN2 < LMN1) CYCLE`) to cut radial integrations in half and replaced `CALL CLEBSCH` with direct `SPHERICAL_MODULE::GAUNTMAT` array indexing.
  4. **Result:** `VOFRHO: PAIRP` dropped from **`21.29 s` → `< 1%`** on `si32` (total `POTENTIAL`: `26.63 s` → `6.84 s`) and **`2.06 s` → `< 0.3 s`** on `si64`.

### 2.7 Genuine Multi-Core OpenMP Parallelism + Eliminating Silent Preprocessor & Data-Race Bugs
- **The `f90pp` directive discovery:** VESPAW's custom preprocessor `f90pp` rewrote uppercase `!$OMP` directives into `!__OMP`, silently turning OpenMP directives in `vespaw_waves1.f90`, `vespaw_potential.f90`, and `vespaw_augmentation.f90` into ignored comments while keeping lowercase `!$omp` active. Switching all directives to lowercase `!$omp` immediately unlocked real 8-thread OpenMP scaling (`W:SPHERE`: **`41.36 s` → `10.09 s`** on `si32`, **`5.03 s` → `0.97 s`** on `si64`).
- **Merged projector contractions (`WAVES_HPROJ_ALL`, `WAVES_OPROJ_ALL`):** Replaced `NAT` (`64×`) tiny serial `ZGEMM` calls (each incurring an OpenBLAS thread barrier) with one `!$omp parallel do` over atoms using sparse non-zero `REAL(8)` overlap weights `RDO_ALL`.
- **Thread-safety fixes unlocked:**
  - `PLANEWAVE_STRUCTUREFACTOR` (`src/vespaw_fft.f90`): replaced shared `POINTER, SAVE :: DCWORK(:,:)` with a stack-local automatic array.
  - `SHLOGRADIAL_MODULE` & `LOGRADIAL_MODULE` (`src/vespaw_radial.f90`): added `!$omp threadprivate(R1,DEX,NR,XEXP)` (`TLS GLOBAL`) and double-checked `!$omp critical` guards around lazy `GRIDARRAY(GID)%R` allocation.
  - `TRACE$PUSH`/`POP`/`PASS` (`src/vespaw_trace.f90`): added `IF(OMP_IN_PARALLEL()) RETURN`.

---

## 3. What Was Wrong in Original `PAIRP_PAIRP` (`FOFR` Variable-Reuse Bug)

While refactoring `PAIRP_PAIRP` in [src/vespaw_pairpotential.f90](../src/vespaw_pairpotential.f90), our sanity tests caught a subtle **pre-existing bug** in the original Fortran code:

Look at lines 500–516 of original `PAIRP_PAIRP`:
```fortran
DO L3=L3BO,L3UP,2
  N3=(L1+L2-L3)/2
  FOFR=FAC*(HS(L3,N3)-HB(L3,N3))        ! <-- (A) Energy/potential prefactor for L3
  LM3=L3**2
  DO M3=-L3,L3
    LM3=LM3+1
    CALL CLEBSCH(LM1,LM2,LM3,CG123)
    IF(ABS(CG123).GT.1.D-5) THEN
      SVAR=CG123*FOFR*YLM(LM3)          ! <-- (B) Uses FOFR!
      EPAIR=EPAIR+SVAR*QLMT1*QLMT2
      ...
      L4MIN=MAX0(0,L3-1)
      DO L4=L3+1,L4MIN,-2
        N4=(L1+L2+1-L4)/2
        FOFR=FAC*(HS(L4,N4)-HB(L4,N4))*QLMT1*QLMT2   ! <-- (C) OVERWRITES FOFR!
        ...
      ENDDO
    END IF
  ENDDO
ENDDO
```

### In Simple Words
1. Outside the `M3` loop **(A)**, the code computes `FOFR` for the **energy and potential** (`EPAIR`, `VQLM1`, `VQLM2`).
2. Inside the `M3` loop **(B)**, it uses `FOFR` for the **first** non-zero `M3` value — **correctly**.
3. Immediately below that, inside the force loop **(C)**, it **reuses and overwrites the same variable `FOFR`** with a different value meant only for **forces** (which also includes an extra `* QLMT1 * QLMT2` and uses `L4` instead of `L3`).
4. When `DO M3` moves to the **second or later** non-zero `M3` component of the same `L3` shell (which happens in `L3 >= 1` shells, e.g., $L=2$ quadrupoles or $L=3$ tetrahedral octupoles in diamond Silicon), line **(B)** reads the **corrupted `FOFR`** left behind by **(C)** from the previous `M3` step!
   - The `FORCE` calculation itself is **never** corrupted because **(C)** always recomputes `FOFR` before computing forces.
   - Only `EPAIR` and `VQLM` (self-consistent potential derivatives `dE/dQLM`) get slightly shifted on subsequent `M3` terms (`+1.42e-6 Ha` on `si8`, shifting `si_forces` atomic force indirectly by `7.7e-7 Ha/bohr` through `VQLM`).

### Why We Kept `PC_FIRST` Compatibility
All existing VESPAW regression baselines (`testsuite/*/expected.json`, e.g. `si_forces` with `2e-09 Ha` energy tolerance and `2e-07` force tolerance) were generated against that original behavior. Using `PC_FIRST(IT)` in `PAIRP_CACHE_MODULE` gives us the full sparse-Gaunt speedup while reproducing the original numerics bit-for-bit (`0.00e+00 Ha` diff on `si8..si64` and `1e-11 Ha` match on `si_forces`). If you ever decide to fix that formula upstream and update `expected.json`, removing the `IF(PC_FIRST(IT))` branch is a 1-line change.

---

## 4. Verified Results Summary (Cycle 6)

### 4.1 Scaling Across Unit Cell Sizes (DGX Spark GB10, `OMP_NUM_THREADS=8`)

| System | Grid / Bands | Orig CPU | C6 CPU (`VESPAW_USE_GPU=0`) | C6 GPU (`gpu_def`) | Speedup vs C6 CPU (vs Orig CPU) | Energy Diff | GPU Telemetry (`SM avg/peak`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`si8`** (8 at, 15 it) | `24^3`, `NB=24` | `3.82 s` | `2.97 s` | `3.10 s` | `0.96x` | `0.00e+00 Ha` | `7.4 / 37.0%`, `10.4 W` |
| **`si16`** (16 at, 300 it) | `48x24x24`, `NB=40` | `110.97 s` | `86.68 s` | **`40.29 s`** | **`2.15x`** | `0.00e+00 Ha` | `46.9 / 66.0%`, `15.8 W` |
| **`si32`** (32 at, 300 it) | `48x48x24`, `NB=76` | `506.02 s` | `331.10 s` | **`99.97 s`** | **`3.31x`** (**`5.06x`**) | `0.00e+00 Ha` | `61.1 / 84.0%`, `20.1 W` |
| **`si64`** (64 at, 19 it) | `48^3`, `NB=144` | `180.66 s` | `152.94 s` | **`35.57 s`** | **`4.30x`** (**`5.08x`**) | `0.00e+00 Ha` | `73.2 / 94.0%`, `22.5 W` |
| **`si128`** (128 at, 10 st) | `48x48x96`, `NB=280` | — | `437.71 s` | **`107.12 s`** | **`4.09x`** | `3.67e-10 Ha` | `85.9 / 96.0%`, `21.8 W` |

### 4.2 Physics Regression Suites (After Final Cycle 6 Code Edits)
- **Suite 2 (`VESPAW_GPU_FORCE=1`, `OMP_NUM_THREADS=8`):** `si8_gamma`, `si_soc` — **`2/2 PASS`**.
- **Suite 1 (Default Hybrid, `OMP_NUM_THREADS=8`):** `pbe_atom`, `si8_gamma`, `si_pbe`, `si_tscan`, `si_soc`, `symmetry_si`, `si_relax`, `h2o_dipole` — **`8/8 PASS`**.
- **`si_forces` A/B verification:** `VESPAW_USE_GPU=0`, default hybrid, and `VESPAW_GPU_FORCE=1` agree to `1e-11 Ha` (`-216.77734448 eV`, `force:SI2:x = -0.01383385416`).
- **`si64` forces:** CPU `Maximum force = 0.00211331 eV/A` == GPU `0.00211331 eV/A`.

---

## 5. Post-Cycle-6 Extensions (PR 7–9), Audit Fixes, Multi-GPU Scaling & System Capacity

See [GPU_OPTIMIZATION.md](GPU_OPTIMIZATION.md#74-smart-device-class--startup-auto-tuner-vespaw_gpu_autotune) (Sections `7.4–7.7`) for full engineering details and benchmarks. Summary:

- **PR 7 (`pr7-smart-gpu-autotuner`, `e913ca2`):** Startup device classification (`datacenter_fp64`, `integrated`, `discrete_lowfp64`) + ~50 ms cached `DSYEVD`/`ZGEMM` micro-benchmark (`$HOME/.vespaw/gpu_autotune_v1.cache`), with MPI local-rank GPU binding and rank-0 threshold broadcast (`vespaw.f90`).
- **PR 8 (`pr8-opt-mgga-tscan`, `47f2b51`):** Orbital-tau meta-GGA (`TSCANDELOC`) inside 5-buffer GPU Davidson + thread-local `VTAU` in `AUGMENTATION$SPHERE` + OpenMP `WAVES$SPHERE` (`si_tscan` `1/1 PASS`, `dav_sweeps=1792`, exact `-216.08975081 eV`; `si_r2scan` `1/1 PASS`).
- **PR 9 (`pr9-opt-fock-gpu-openmp`, `a4f6688`, `e1740bf`, `20ecc73`):** Precomputed compensation matrix `CG` + BLAS3 `ZGEMM`, GPU ACE inside `TDAV_GPU`, GPU-batched exact exchange (`FOCK_APPLYEXACT` `6.26 s -> 1.65 s` on `si_hybrid/pbe0_sym`), work-size-guarded OpenMP (`FOCK__FORCE` bare-shell CPU `48.55 s -> 4.85 s`, `si_hybrid` `1/1 PASS`), plus async H2D ACE sync (`compute-sanitizer --tool memcheck`: `0 errors`), small-cell `TSCANDELOC` `WAVES$SPHERE` threshold tuning (`nio_tscan` `2.35 s -> 1.24 s/step`), and `16/16` extended regression cases + 2-rank MPI parity verified.
- **4×H100 Scaling & Atom Capacity:** Multi-k-point runs (`NKPT >= 4`) scale near-linearly (~3.5×–4×) via 1 GPU per `'K'`-group with zero custom load-balancer overhead needed; single-Gamma supercells (`NKPT = 1`) run on 1 GPU today (~64–200 atoms practical on GB10, ~200–400 atoms on 80 GB H100, and up to ~400–600 light-atom cells by VRAM limit) until a distributed CUDA-aware/NCCL single-Gamma backend is added.
