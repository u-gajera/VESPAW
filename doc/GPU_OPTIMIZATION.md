# VESPAW GPU Optimization Roadmap

> **Scope:** General NVIDIA GPU acceleration guide for VESPAW's CUDA backend (applicable across Ampere A100, Ada L40S/RTX 4090, Hopper H100, Blackwell RTX 5090/B200, and unified-memory Grace-Blackwell GB10 — single- and multi-GPU).
>
> **Status of this document:** Architectural audit and step-by-step optimization blueprint derived from inspecting VESPAW's CUDA backend (`src/vespaw_gpu_backend.cu`, `src/vespaw_gpu.f90`), Fortran SCF/FFT/BLAS callers, and empirical benchmarks comparing an optimized Apple Silicon CPU build against a CUDA build on NVIDIA GB10 (`gx10-cb69`, CUDA 13.0).

---

## 1. Executive Summary & Current State

VESPAW already has a functional first-generation CUDA backend (`b0ec073`) built around `cuFFT`, `cuBLAS`, `cuSOLVER`, and custom CUDA kernels bound to Fortran via `ISO_C_BINDING`. However, the current backend operates as a **stateless, synchronous per-call offloader**:

1. Nearly every GPU entry point receives **pageable Fortran host pointers**, allocates/reuses a flat arena, copies inputs Host-to-Device (`H2D`), runs kernels, copies outputs Device-to-Host (`D2H`), and calls **`cudaStreamSynchronize(g_stream)` before returning** (23 `cudaStreamSynchronize` call sites in `src/vespaw_gpu_backend.cu`).
2. Only a few operations have minimum problem-size thresholds (`GPU_MAT_THRESHOLD = 32768`, `GPU_EIG_CUTOFF = 64`); all FFT, `VPSI`, `DENSITY`, `TAU`, `PROJECTIONS`, `ADDPRO`, and `EXPANDPRO` calls unconditionally run on the GPU regardless of array size.
3. Major compute kernels in the Davidson/RMM-DIIS/EDFT inner loops (`LIB$MATMULC8`, `LIB$ADDPRODUCTC8`, `CG_PRECONDITION_FULL`, `WAVES_HPROJ_ALL`, `WAVES_OPROJ_ALL`, and `TSUPER` `WAVES_VPSI`) still execute on the CPU, forcing constant host-device ping-pong.
4. Roughly half of Davidson's `PLANEWAVE$SCALARPRODUCT` and eigensolver work is algebraically redundant (`SUBO = I` is rebuilt from scratch every sweep, Hermitian symmetry in `SUBH` is unused, and `cublasZgemm` is used instead of `cublasZherk`).

### 1.1 Empirical Baseline Comparison (MacBook Optimized CPU vs. DGX Spark GB10 GPU)

Even with an optimized BLAS3/FFTW3 CPU path on Apple Silicon vs. the current CUDA backend on NVIDIA GB10:

| Test Case | Sub-runs | MacBook Opt CPU | GB10 CUDA GPU | Spark vs. MacBook | Primary Bottleneck on GPU |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `si8_gamma` *(8-atom Si, Gamma)* | `dav` / `rmm` / `cg` / `md` | 6 / 6 / 6 / 50 s (**68 s**) | **5 / 5 / 8 / 41 s (59 s)** | **1.15x faster** | Launch/sync overhead limits small cells |
| `si_soc` *(2-atom Si, 6x6x6 k, `NSPIN=3`)* | `nc_dav` / `so_dav` / `so_md` | 122 / 129 / 207 s (**458 s**) | **127 / 127 / 181 s (435 s)** | **1.05x faster** | 216 k-points × tiny matrices; `SCALARPRODUCT` = 51% |
| `si_tscan`\* *(2-atom Si, 6x6x6 k, TSCAN)* | `dav` / `rmm` / `md` | **87 / 68 / 198 s (353 s)** | 160 / 97 / 191 s (448 s) | **1.27x slower** | `W:SPHERE` = 57% CPU + small-array GPU sync |
| `symmetry_si`\* *(displaced Si, forces+stress)* | `full` / `sym` / `sym_rmm` | **12 / 7 / 6 s (25 s)** | 52 / 27 / 16 s (95 s) | **3.8x slower** | Small grid (`18^3`), `SCALARPRODUCT` = 50% |
| `si_pbe`\* *(2-atom Si, 6x6x6 k, 6 solvers)* | `dav`/`rmm`/`cg`/`edft`/`pulay`/`md` | **22/18/18/8/34/28 s (128 s)** | 111/75/32/33/166/86 s (503 s) | **3.9x slower** | **84% of wall time blocked in GPU sync/copy** |

*\*`si_tscan`, `symmetry_si`, and `si_pbe` were timed immediately prior to the `NDIM=2`-only spinor density fix in `kernel_accum_rho_ndim2`; `si8_gamma` and `si_soc` ran after the final rebuild.*

Key internal profile observations from VESPAW logs:
- **`si_pbe:dav_var`**: Wall time **109.37 s** (`si.prot`) vs. process CPU time **17.3 s** (`si.log`) — **~92 s (84%)** is pure CUDA launch/H2D/D2H/`cudaStreamSynchronize` blocking on tiny arrays (`18x18x18` grid = 5,832 pts, `NGL ≈ 564`, `NB = 8`, `NPRO = 26` across 216 k-points).
- **Subspace dot products**: `PLANEWAVE__SCALARPRODUCT` takes **48%–51%** of active solver time in `si_pbe` (`8.2 s / 17.3 s`) and `si_soc` (`428.5 s / 824 s` CPU clock).
- **Meta-GGA PAW spheres**: In `si_tscan:dav_var`, CPU-only `W:SPHERE` takes **46.3 s (57%)** of recorded CPU time.

---

## 2. Current GPU Architecture Map & Known Gaps

### 2.1 File & Routine Inventory

| File | Key GPU / Offload Symbols | Current Role & Behavior |
| :--- | :--- | :--- |
| `src/vespaw_gpu_backend.cu`, `.h` | `vespaw_gpu_init`, `vespaw_gpu_shutdown`, `vespaw_gpu_sync`, `vespaw_gpu_fft_{1d,slabs,3d,3d_mu}`, `vespaw_gpu_vpsi_serial`, `vespaw_gpu_density_serial`, `vespaw_gpu_tau_serial`, `vespaw_gpu_procache_upload`, `vespaw_gpu_projections`, `vespaw_gpu_addpro`, `vespaw_gpu_scalarproduct`, `vespaw_gpu_dotdiag`, `vespaw_gpu_zgemm`, `vespaw_gpu_zhegvd`, `vespaw_gpu_zheevd`, `vespaw_gpu_precondition_teter`, `vespaw_gpu_expandpro_all`, `vespaw_gpu_dev_{alloc,free}`, `vespaw_gpu_{h2d,d2h}` | C ABI + CUDA runtime, `g_stream`, `g_cublas`, `g_cusolver`, 24-slot `g_arena_ptr`, 32-slot LRU `g_plan_cache`, 1-slot `g_procache_dev` |
| `src/vespaw_gpu.f90` | `VESPAW_GPU_MODULE` (`VESPAW$GPU_*`) | `ISO_C_BINDING` wrappers; compiles to pure-Fortran no-ops without `-DCPPVAR_GPU_CUDA` |
| `src/vespaw_fft.f90` | `PLANEWAVE_FFTGTOR_MU` (L2408), `PLANEWAVE_FFTRTOG_MU` (L2613), `PLANEWAVE$SCALARPRODUCT` (L2794), `PLANEWAVE$DOTDIAG` (L2874), `PLANEWAVE$GPU_VPSI_TRY` (L3376), `PLANEWAVE$GPU_DENSITY_TRY` (L3415), `PLANEWAVE$GPU_TAU_TRY` (L3476), `PLANEWAVE$SUPFFT` (L1772) | Dispatches serial (`NTASKS == 1`) 3D FFTs, VPSI, density, tau, and `SCALARPRODUCT`/`DOTDIAG` to GPU; `NTASKS > 1` falls back to CPU 1D slab FFTs |
| `src/vespaw_waves1.f90` | `WAVES$HPSI` (L5070), `WAVES_HPSI` (L5340), `WAVES_VPSI` (L5486), `WAVES_DENSITY` (L5876), `WAVES_FULLPRO` (L6272), `WAVES_PROJECTIONS` (L6416), `WAVES_ADDPRO` (L6488), `WAVES_HPROJ_ALL` (L5301), `WAVES_HPROJ_STRIDED` (L5242), `WAVES$SPHERE` (L4649) | GPU used in `WAVES_VPSI` (unless `TSUPER`), `WAVES_DENSITY`, `WAVES_FULLPRO`, `WAVES_PROJECTIONS`, `WAVES_ADDPRO`; `WAVES_HPROJ_ALL` runs per-atom CPU `ZGEMM`s; `WAVES$SPHERE` is serial/MPI CPU |
| `src/vespaw_waves2.f90` | `WAVES_OPROJ_ALL` (L580), `WAVES_ADDOPSI` (L634), `WAVES_ADDPSI` (L705), `WAVES_OVERLAP` (L848) | `WAVES_OPROJ_ALL` runs per-atom CPU `ZGEMM`s; `WAVES_ADDOPSI`/`WAVES_ADDPSI` call CPU `LIB$ADDPRODUCTC8`; `WAVES_OVERLAP` calls `PLANEWAVE$SCALARPRODUCT` |
| `src/vespaw_cg.f90` | `CG_SUBSPACEROTATE` (L238), `DAVIDSON$STATE_BY_BLOCK` (L448), `DAVIDSON_BLOCK_SWEEP` (L1900), `DAVIDSON_SUBTRACT` (L2408), `DAVIDSON_TRANSFORM` (L2431), `DAVIDSON_SUBMATRIX` (L2447), `RMM$STATE_BY_BLOCK` (L2480), `RMM_DIIS_BLOCK_SWEEP` (L2581), `RMM_DIIS_COEFF` (L2773), `CG_PRECONDITION_FULL` (L3248) | All wave-space `ZGEMM`s (`DAVIDSON_SUBTRACT`, `DAVIDSON_TRANSFORM`, Rayleigh-Ritz rotation) and Teter preconditioning execute on CPU; subspace `ZHEGVD`/`ZHEEVD` uses GPU for `N >= 64` |
| `src/vespaw_scankinden.f90` | `WAVES_KINETICDENSITY` (L35), `WAVES_TAUHPSI` (L131) | Calls `PLANEWAVE$GPU_TAU_TRY` (`NDIM == 1` and `.NOT.TINV .AND. .NOT.TSUPER`) |
| `src/vespaw_library.f90` | `LIB$DIAGC8` (L2375), `LIB$GENERALEIGENVALUEC8` (L2555, L2677), `LIB$MATMULC8` (L2840), `LIB$ADDPRODUCTC8` (L2867), `LIB$FFTC8` (L3185), `LIB$FFTC8_SLABS` (L3241), `LIB$3DFFTC8` (L3292), `LIB_FFTW3` (L3778), `LIB_CUFFT` (L4029) | GPU hooks for `ZHEEVD`/`ZHEGVD` and cuFFT; `LIB$MATMULC8`/`LIB$ADDPRODUCTC8` never call `vespaw_gpu_zgemm`; `#IF DEFINED(CPPVAR_FFT_FFTW3)` blocks `CPPVAR_FFT_CUFFT` |
| `src/vespaw_mpelib.f90` | `MPE$TRANSPOSE_DEVC8` (L1740), `MPE$COMBINE_DEVC8` (L1773) | CUDA-aware MPI wrappers (`CPPVAR_MPI_CUDA_AWARE`), currently unused |

### 2.2 Existing Bugs & Dead GPU Code Found During Audit

| Category | Location | Issue | Status |
| :--- | :--- | :--- | :--- |
| Link failure with `-DCPPVAR_FFT_CUFFT` | `src/vespaw_kpoints.f90:675,682,691` (`SYMMETRY_FFT3D`) | Hardcoded `CALL LIB_FFTW3(...)` instead of dispatcher `CALL LIB$FFTC8(...)` | **Fixed locally** (uncommitted) |
| Wrong spinor density (`NDIM=2`) on GPU | `src/vespaw_gpu_backend.cu:505-516` (`kernel_accum_rho_ndim2`) | Accumulated `(upup, Re(up*dn*), Im(up*dn*), dndn)` without Pauli transform to `(total, mx, my, mz)`, halving total charge in `rho(:,1)` | **Fixed locally** (uncommitted) |
| **Unfixed spinor bug in RMM-DIIS** | `src/vespaw_cg.f90:2710-2713` (`RMM_DIIS_BLOCK_SWEEP`) | `CG_PRECONDITION_FULL` only updates `PHI(:,1,K)`, leaving `PHI(:,2,K)` uninitialized when `NDIM=2` (currently masked because `RMM$STATE_BY_BLOCK` rejects `NDIM /= 1` at L2507, but reachable via `VESPAW_EDFT_RMM_STEP`) | **Open bug** |
| **Dead GPU code (0 callers)** | `src/vespaw_gpu_backend.cu:1474,1587`; `src/vespaw_mpelib.f90:1740,1773` | `vespaw_gpu_zgemm`, `vespaw_gpu_precondition_teter`, `MPE$TRANSPOSE_DEVC8`, `MPE$COMBINE_DEVC8` are never called | **Unused** |
| **Broken CPU fallback (`VESPAW_USE_GPU=0`)** | `src/vespaw_library.f90:3220-3335, 4061-4113` | `-DCPPVAR_FFT_FFTW3` precedes `#ELIF DEFINED(CPPVAR_FFT_CUFFT)`; with `-DCPPVAR_FFT_CUFFT`, `VESPAW_USE_GPU=0` falls into uncached `cudaMalloc`/`cufftPlanMany` per call in `LIB_CUFFT` (~20x slower than CPU FFTW3) | **Design flaw** |
| **Parallel `make -j` module race** | `build/Makefile_bare.in:800-1178` | `vespaw_protreport.o` lacks `PERIODICTABLE_MODULE.mod` dependency (`make -j8` fails on clean builds) | **Build bug** |
| Truncated `--version` GPU string | `src/vespaw_version.f90:100` (`PROVENANCE_MODULE`) | `CHARACTER(16) :: PGPU` truncates `'CUDA (cuFFT + cuBLAS + cuSOLVER + kernels)'` to `'CUDA (cuFFT + cu'` | **Cosmetic** |

---

## 3. GPU Performance Model & Correctness Invariants

### 3.1 Workload Regimes on Any GPU

Every DFT calculation in VESPAW falls into one of three performance regimes:

1. **Regime A — Small unit cells with dense k-meshes** (e.g., 2–8 atoms, `18^3–32^3` grids, `NGL ≈ 500–2,000`, `NB ≈ 8–24`, `NKPT = 64–512`):
   - **GPU kernel time per call:** 2–15 µs.
   - **Host launch + H2D/D2H + `cudaStreamSynchronize` overhead per call:** 40–150 µs.
   - **Result:** Without batching across k-points or device-resident loops, a discrete or integrated GPU spends 75–90% of wall time waiting on synchronization, and CPU L1/L2 cache wins easily. **Fix:** Size thresholds + true CPU FFTW3 fallback (Phase 1.1), multi-k-point caching (Phase 1.3), and/or MPI k-point parallelism across CPU cores.

2. **Regime B — Medium/large supercells & high cutoffs** (e.g., 32–256+ atoms, `64^3–192^3` grids, `NGL ≈ 20,000–250,000`, `NB ≈ 64–1,000+`, `NPRO ≈ 300–4,000`):
   - **Compute & bandwidth profile:** `ZGEMM` (`O(NGL * NB^2)` and `O(NGL * NB * NPRO)`), 3D cuFFTs (`O(NB * NRL log NRL)`), and `ZHEGVD`/`ZHEEVD` (`O(NB^3)`) scale strongly onto GPU tensor/FP64 cores and HBM/GDDR bandwidth.
   - **Primary bottlenecks right now:**
     - `TSUPER` (or large `VPSI` / `DENSITY`) host-device transfers of `O(NGL * NB)` complex arrays (`100–500 MB` per call) over PCIe Gen4/Gen5 (`25–55 GB/s` vs. `900–3,350 GB/s` on A100/H100 HBM).
     - Un-offloaded `LIB$MATMULC8` / `LIB$ADDPRODUCTC8` / `CG_PRECONDITION_FULL` / `WAVES_HPROJ_ALL` keeping CPU busy between GPU calls.
     - Redundant `SUBO` / `SUBH` / `HPSI` computations inside Davidson.

3. **Regime C — Multi-GPU & Multi-Node MPI**:
   - **k-point parallel (`NKPT >= N_GPU`):** Near-linear scaling with 1 MPI rank per GPU and independent k-point sets; only small `NRL` density/potential reductions (`MPE$COMBINE`) cross ranks.
   - **Single-k / Γ-point supercell across `N_GPU` GPUs:** Requires G-vector / real-space slab decomposition (`NTASKS > 1`), which currently forces every FFT, `VPSI`, and `DENSITY` back to CPU (`IF(NTASKS.NE.1) RETURN`).

### 3.2 Physical & Numerical Invariants to Preserve

Every optimization below **must** preserve these exact invariants:
- **FP64 convergence parity:** Total energies within `< 1e-8 Ha`, band gaps within `< 1e-4 eV`, forces within `< 1e-6 Ha/bohr`, and stress within `< 1e-6 Ha` against CPU reference runs.
- **Exact Hermiticity:** `SUBH = 0.5 * (SUBH + SUBH^H)` and `SUBO = 0.5 * (SUBO + SUBO^H)` before `ZHEEVD`/`ZHEGVD` (`LIB$GENERALEIGENVALUEC8` and `LIB$DIAGC8` hard-stop on asymmetry or non-positive definiteness).
- **`TSUPER` Γ-point reality:** At `NGAMMA`, `Im(PSI(NGAMMA, 1, IB)) = 0` and `Im(HPSI(NGAMMA, 1, IB)) = 0` after `|P>DH<P|PSI>` (`vespaw_waves1.f90:5434-5442`).
- **`TINV` time-reversal symmetry:** For `TINV=.TRUE. .AND. .NOT.TSUPER`, MD stores packed pairs (`NBH = (NB+1)/2`) and multiplies `RHO` using `EI2KR` (`vespaw_waves1.f90:6027-6046`); Davidson/RMM/CG unpack to `NB` via `CG_UNPACKSUPER` and set `TREALSUB = (NB /= NBH)`.
- **`NDIM=2` spinor conventions:** `V(1:NRL, 1:4)` is `(V0, Bx, By, Bz)` giving `V_upup = V0+Bz`, `V_dndn = V0-Bz`, `V_updn = Bx - i*By`; `RHO(1:NRL, 1:4)` is `(rho_tot, m_x, m_y, m_z) = (|pu|^2+|pd|^2, 2*Re(pu*pd*), -2*Im(pu*pd*), |pu|^2-|pd|^2)`.

---

## 4. Step-by-Step Optimization Plan

The roadmap is organized into **5 phases (14 steps)**. Phases 0–1 deliver immediate cross-regime speedups and eliminate small-cell slowdowns; Phase 2 accelerates large supercells and kernels; Phase 3 eliminates PCIe transfers via GPU residency; Phase 4 scales across GPUs and removes residual CPU bottlenecks.

---

### Phase 0: Correctness & Build Hygiene (Prerequisites)

#### Step 0.1 — Finalize Existing Fixes & Patch `RMM_DIIS_BLOCK_SWEEP` Spinor Bug

- **Problem & Evidence:**
  - `SYMMETRY_FFT3D` (`src/vespaw_kpoints.f90:675,682,691`) failed to link with `-DCPPVAR_FFT_CUFFT` due to hardcoded `LIB_FFTW3` calls (locally fixed to `LIB$FFTC8`).
  - `kernel_accum_rho_ndim2` (`src/vespaw_gpu_backend.cu:505-516`) omitted the Pauli transform `(total, mx, my, mz)` (locally fixed).
  - `RMM_DIIS_BLOCK_SWEEP` (`src/vespaw_cg.f90:2710-2713`) preconditions only spinor index `1`:
    ```fortran
    DO K=1,NACT
      CALL CG_PRECONDITION_FULL(NGL,G2,XDIIS(:,1,K),RDIIS(:,1,K) &
    &                           ,PHI(:,1,K))
    END DO
    ```
  - `PGPU` in `src/vespaw_version.f90:100` is `CHARACTER(16)`, truncating the GPU provenance string in `.prot` and HDF5 outputs.
- **Files & Symbols:** `src/vespaw_kpoints.f90` (`SYMMETRY_FFT3D`), `src/vespaw_gpu_backend.cu` (`kernel_accum_rho_ndim2`), `src/vespaw_cg.f90` (`RMM_DIIS_BLOCK_SWEEP`), `src/vespaw_version.f90` (`PROVENANCE_MODULE`).
- **Implementation:**
  1. Commit the `LIB$FFTC8` and `kernel_accum_rho_ndim2` fixes.
  2. In `src/vespaw_cg.f90:2710-2713`, wrap `CG_PRECONDITION_FULL` in `DO IDIMP=1,NDIM` matching `DAVIDSON_BLOCK_SWEEP` (`L2169-2172`).
  3. Widen `CHARACTER(48) :: PGPU='UNKNOWN'` in `src/vespaw_version.f90:100` (and update `GPUSTR` length if needed).
- **Pitfalls:** None; pure bugfixes.
- **Verification:** Run `testsuite/run.py pbe_atom si8_gamma si_soc symmetry_si`.

---

#### Step 0.2 — Decouple `-DCPPVAR_GPU_CUDA` from `-DCPPVAR_FFT_CUFFT` & Fix `Makefile_bare.in`

- **Problem & Evidence:**
  - In `src/vespaw_library.f90:3220-3335`, `#IF DEFINED(CPPVAR_FFT_FFTW3)` precedes `#ELIF DEFINED(CPPVAR_FFT_CUFFT)`, making FFTW3 and cuFFT mutually exclusive at compile time.
  - Consequently, building with `-DCPPVAR_FFT_CUFFT` forces **even `VESPAW_USE_GPU=0`** and small sub-threshold 1D/slabs FFTs (`PLANEWAVE_FFTGTOR_MU` when `NTASKS > 1`, `SYMMETRY_FFT3D`, `VOFRHO`) into `LIB_CUFFT` (`src/vespaw_library.f90:4061-4113`), which allocates/destroys single-use `cudaMalloc` + `cufftPlanMany` buffers per call (~3140 s on `si_soc:nc_dav` vs. ~125 s on true FFTW3!).
  - Additionally, `build/Makefile_bare.in` lacks `${OBJDIR}/vespaw_protreport.o : PERIODICTABLE_MODULE.mod`, breaking parallel `make -j8`.
- **Files & Symbols:** `src/vespaw_library.f90` (`LIB$FFTC8`, `LIB$FFTC8_SLABS`, `LIB$3DFFTC8`, `LIB_CUFFT`, `LIB_FFTW3`), `arch/parms.linux_gfortran_cuda`, `build/Makefile_bare.in`.
- **Implementation:**
  1. Support compiling **both** `-DCPPVAR_GPU_CUDA` and `-DCPPVAR_FFT_FFTW3` in the same binary (`LIBS` includes `-lcudart -lcufft -lcublas -lcusolver -lstdc++ -lfftw3 ...`):
     - Compile `LIB_FFTW3`, `LIB_FFTW3_SLABS`, `LIB_3DFFTW3` whenever `CPPVAR_FFT_FFTW3` is defined.
     - In `LIB$FFTC8`, `LIB$FFTC8_SLABS`, and `LIB$3DFFTC8`: if `CPPVAR_GPU_CUDA` (or `CPPVAR_FFT_CUFFT`) is defined **and** `VESPAW$GPU_ENABLED()` is `.TRUE.` **and** the transform size exceeds the GPU FFT threshold (Step 1.1), call `VESPAW$GPU_FFT_*`; otherwise fall through to `LIB_FFTW3*` when `CPPVAR_FFT_FFTW3` is defined!
  2. Update `src/vespaw_version.f90:242-267` so `FFT: FFTW3 + cuFFT (auto)` / `GPU: CUDA (cuFFT + cuBLAS + cuSOLVER + kernels)` displays cleanly when both are enabled.
  3. Add `${OBJDIR}/vespaw_protreport.o : PERIODICTABLE_MODULE.mod` to `build/Makefile_bare.in` (under `src/vespaw_protreport.f90` dependencies) so `make -j` works reliably.
- **Pitfalls:** Ensure `LIB_FFTW3_SLABS` in `src/vespaw_library.f90` has an explicit Fortran interface if `C_LOC`/target attributes are used, and link `-lfftw3` in `arch/parms.linux_gfortran_cuda` and `parms.spark_cuda`.
- **Verification:** Build cleanly with `make -j8 fast_new && make -j8 fast_parallel_new`. Verify `VESPAW_USE_GPU=0` runs at full CPU FFTW3 speed and matches `VESPAW_USE_GPU=1` to `< 1e-8` Ha.

---

### Phase 1: Immediate Wins (Small & Large Cells — Overhead & Redundant Math)

#### Step 1.1 — Calibrated Problem-Size Offload Thresholds

- **Problem & Evidence:**
  - Currently, `vespaw_gpu_vpsi_serial`, `vespaw_gpu_density_serial`, `vespaw_gpu_projections`, `vespaw_gpu_addpro`, `vespaw_gpu_expandpro_all`, and `vespaw_gpu_fft_*` have **zero minimum size check**.
  - On `si_pbe` (`NGL ≈ 564`, `NB = 8`, `NRL = 5832`), each `VPSI` or `PROJECTIONS` call transfers ~72 KB and pays ~50–100 µs of kernel-launch + `cudaStreamSynchronize` latency, making GPU 3.9×–5.0× slower than CPU.
  - Meanwhile, `GPU_MAT_THRESHOLD = 32768` (`src/vespaw_gpu_backend.cu:111`) corresponds to only `512 × 8 × 8` complex elements (~500 KB), too small to beat CPU `ZHERK`/`ZGEMM` on discrete PCIe GPUs until Phase 3 residency is active.
- **Files & Symbols:** `src/vespaw_gpu_backend.cu`, `src/vespaw_fft.f90`, `src/vespaw_waves1.f90`, `src/vespaw_library.f90`.
- **Implementation:**
  1. Introduce a central policy struct in `vespaw_gpu_backend.cu` (initialized once in `vespaw_gpu_init`, overridable via env vars for tuning):
     - Query `cudaDeviceGetAttribute(&is_integrated, cudaDevAttrIntegrated, dev)` to distinguish unified/integrated SoCs (e.g., GB10, Jetson Orin) from discrete PCIe GPUs (A100/H100/RTX):
       - **Unpinned / non-resident H2D+D2H thresholds (default starting points):**
         - `VESPAW_GPU_MIN_FFT_ELEMS`: `262144` (total complex grid points `nrl * nfft` across the batch; e.g., `18^3 × 8 = 46,656` stays on CPU FFTW3, while `64^3 × 8 = 2.1M` or `18^3 × 64 = 373k` runs on GPU).
         - `VESPAW_GPU_MIN_VPSI_WORK`: `262144` (`(size_t)nrl * ndim * nbh`; `si_pbe` `5832*8 = 46,656` stays CPU; `32^3 * 32 = 1.05M` runs GPU).
         - `VESPAW_GPU_MIN_PROJ_OPS`: `131072` (`(size_t)ngl * ndim * nb * npro`; `564*8*26 = 117k` stays CPU; supercells `20000*64*500 = 640M` run GPU).
         - `VESPAW_GPU_MIN_MAT_OPS`: `1048576` (`(size_t)ngl * ndim * n1 * n2` for non-resident `SCALARPRODUCT`/`ZGEMM`; lower to `131072` once vectors are device-resident in Phase 3).
         - `VESPAW_GPU_MIN_DOT_ELEMS`: `131072` (`(size_t)ngl * ndim * n`).
         - `VESPAW_GPU_MIN_EIG_N`: keep `64`–`96` (`GPU_EIG_CUTOFF`) for `ZHEEVD`/`ZHEGVD` (cuSOLVER beats CPU LAPACK cleanly for `N >= 96`).
       - Set `VESPAW_GPU_FORCE=1` to bypass thresholds when benchmarking/debugging GPU kernels on small cases.
  2. Return `done_out = 0` cleanly from `vespaw_gpu_vpsi_serial`, `vespaw_gpu_density_serial`, `vespaw_gpu_projections`, `vespaw_gpu_addpro`, and `vespaw_gpu_expandpro_all` when below threshold so Fortran callers seamlessly execute the OpenMP/FFTW3/OpenBLAS CPU path.
  3. **Important coupling check:** In `WAVES_FULLPRO` (`src/vespaw_waves1.f90:6365`), if `expandpro_all` runs on CPU (below threshold) while `projections`/`addpro` runs on GPU, `PROCACHEPRO` must still be uploaded if GPU `projections` could run; conversely, if `NPRO * NGL` is below `VESPAW_GPU_MIN_PROJ_OPS`, skip `vespaw_gpu_procache_upload` too! Better yet, gate `PROCACHE` GPU upload/expand cleanly on `ngl * npro` or lazy-upload inside `vespaw_gpu_projections`/`addpro`.
- **Pitfalls:** Never mix GPU-only `g_procache_dev` state with CPU `WAVES_FULLPRO` updates (always invalidate or version-tag `g_procache_dev` when `WAVES_FULLPRO` rebuilds `PROCACHEPRO`, even if GPU upload was deferred).
- **Verification:** Small dense-k tests (`si_pbe`, `symmetry_si`, `si_tscan`) should immediately drop to or below CPU FFTW3 wall times while large-grid tests (`> 32^3` or `NB >= 32`) still route to GPU.

---

#### Step 1.2 — Eliminate Redundant `SCALARPRODUCT`, `SUBO`, `HPSI`/`OPSI`, and Hermitian FLOPs in Davidson (~50% Cost)

- **Problem & Evidence:**
  - `PLANEWAVE__SCALARPRODUCT` is **48%–51%** of total time in `si_pbe` and `si_soc`.
  - In `DAVIDSON_SUBMATRIX` (`src/vespaw_cg.f90:2447-2477`):
    ```fortran
    CALL PLANEWAVE$SCALARPRODUCT('',NGL,NDIM,NA,PA,NA,XA,BLK(1:NA,1:NA))
    SUB(1:NA,1:NA)=BLK(1:NA,1:NA)
    IF(ND.GT.0) THEN
      CALL PLANEWAVE$SCALARPRODUCT('',NGL,NDIM,NA,PA,ND,XD(:,:,1:ND),BLK(1:NA,1:ND))
      SUB(1:NA,NA+1:NA+ND)=BLK(1:NA,1:ND)
      CALL PLANEWAVE$SCALARPRODUCT('',NGL,NDIM,ND,PD(:,:,1:ND),NA,XA,BLK(1:ND,1:NA))
      SUB(NA+1:NA+ND,1:NA)=BLK(1:ND,1:NA)
      CALL PLANEWAVE$SCALARPRODUCT('',NGL,NDIM,ND,PD(:,:,1:ND),ND,XD(:,:,1:ND),BLK(1:ND,1:ND))
      SUB(NA+1:NA+ND,NA+1:NA+ND)=BLK(1:ND,1:ND)
    END IF
    ```
    1. For `SUBH` (`X = H|psi>`), `H` is Hermitian: `PD^H * HA == (PA^H * HD)^H` (up to `1e-15` roundoff). Computing the `(2,1)` block (`PD^H * HA`) is **100% redundant** (`SUBH(NA+1:NTOT, 1:NA) = CONJG(TRANSPOSE(SUBH(1:NA, NA+1:NTOT)))`), and the diagonal blocks `(1,1)` and `(2,2)` can use `ID='='` (Hermitian self-product `ZHERK`).
    2. For `SUBO` (`X = O|psi>`), lines `2246-2318` in `DAVIDSON_BLOCK_SWEEP` **already O-orthonormalize `[PB(1:NACT), D(1:NGOOD)]` by twice-is-enough Gram-Schmidt + canonical orthogonalization!** Therefore `[PB, D]^H O [PB, D] = I` by construction when `SUBOREGFAC == 0.D0`. Yet lines `2326-2328` still run **4 full `SCALARPRODUCT` calls** to compute `SUBO` and call the 2×-slower generalized eigensolver `LIB$GENERALEIGENVALUEC8` (`ZHEGVD`) instead of `LIB$DIAGC8` (`ZHEEVD`).
    3. Furthermore, at the start of `DAVIDSON_BLOCK_SWEEP` (`L2106`), `CG_SUBSPACEROTATE` computes `HPSI` and `OPSI` for all `NB` bands, solves the `NB×NB` eigenproblem for `SUBVEC`, rotates `PSI` and `PROJ`, and **discards `HPSI` and `OPSI`** (`src/vespaw_cg.f90:360-361`) — then `ISWEEP = 1` (`L2132-2137`) immediately recomputes `HPSI` and `OPSI` from scratch!
    4. Inside `vespaw_gpu_scalarproduct` (`src/vespaw_gpu_backend.cu:1418-1433`):
       - `cublasZgemm` computes the full `n1×n1` matrix even when `is_hermitian == 1` (double FLOPs vs. `cublasZherk`).
       - `kernel_adjust_tsuper_gweight` is launched unconditionally even when `tsuper == 0` (when `tsuper == 0`, passing `alpha = make_cuDoubleComplex(gweight1, 0.0)` into `cublasZgemm` / `cublasZherk` eliminates an extra kernel launch and memory pass!).
- **Files & Symbols:** `src/vespaw_cg.f90` (`DAVIDSON_SUBMATRIX`, `DAVIDSON_BLOCK_SWEEP`, `CG_SUBSPACEROTATE`), `src/vespaw_gpu_backend.cu` (`vespaw_gpu_scalarproduct`), `src/vespaw_library.f90` (`LIB$SCALARPRODUCTC8`).
- **Implementation:**
  1. Add `LOGICAL(4), INTENT(IN) :: THERM` to `DAVIDSON_SUBMATRIX` (or pass `TSKIP_LOWER=.TRUE.` for `SUBH`):
     - Use `'='` (or `cublasZherk` path) for `PA^H * XA` and `PD^H * XD` when `THERM=.TRUE.` (note: `'='` in `PLANEWAVE$SCALARPRODUCT` assumes `F1 == F2`, whereas here `XA = H*PA != PA` — so for `PA^H * H*PA`, only the upper triangle needs to be computed if a symmetric/Hermitian BLAS/cuBLAS wrapper exists, OR keep `Zgemm` for `PA^H * HA` and mirror `(1,2) -> (2,1)`! Mirroring `(1,2) -> (2,1)` alone cuts `SUBH` off-diagonal work in half and applies cleanly because `H` is Hermitian: `<PD|H|PA> = <PA|H|PD>^H`).
  2. When `SUBOREGFAC == 0.D0 .AND. .NOT.TDAVCONDDIAG`:
     - Skip `CALL DAVIDSON_SUBMATRIX(..., SUBO)` (`L2326-2328`) completely (**4 `SCALARPRODUCT` calls saved per sweep**!).
     - Call `LIB$DIAGC8(NTOT, SUBH(1:NTOT,1:NTOT), SUBEPS(1:NTOT), SUBVEC(1:NTOT,1:NTOT))` (`ZHEEVD` on CPU/GPU) instead of `LIB$GENERALEIGENVALUEC8` (`ZHEGVD`, which does Cholesky + 2 triangular solves + `ZHEEVD` + back-transform!).
     - Note: Check `CG_SUBSPACEROTATE` (`L2106`) guaranteed `PB` was already O-orthonormal entering `ISWEEP=1`, and each `ZHEEVD` rotation `U^H U = I` preserves O-orthonormality of `PB(1:NACT)` across sweeps! Keep an env var toggle `VESPAW_DAV_EXACT_SUBO=1` to fall back to `SUBO` + `ZHEGVD` if debugging numerical edge cases.
  3. In `CG_SUBSPACEROTATE` (`src/vespaw_cg.f90:238`): add optional outputs `HPSI_OUT, OPSI_OUT` (or internal helper `CG_SUBSPACEROTATE_WITH_HO`), computing `HPSI_OUT = HPSI * SUBVEC` and `OPSI_OUT = OPSI * SUBVEC` via `LIB$MATMULC8`, and pass them into `DAVIDSON_BLOCK_SWEEP` so `ISWEEP = 1` skips `WAVES_HPSI` and `WAVES_OPSI` on `PB`!
     - *(Advanced extension)*: In `DAVIDSON_BLOCK_SWEEP` (`L2380-2392`), you can also rotate `[HB, HD] * SUBVEC(:,1:NACT)` and `[OB, OD] * SUBVEC(:,1:NACT)` for `ISWEEP = 2..NSWEEPX` — saving `PB`'s `WAVES_HPSI`/`WAVES_OPSI` on *every* sweep (re-evaluating exact `HPSI`/`OPSI` only once on exit or when residual < `10*CONV` to prevent floating-point drift).
  4. In `vespaw_gpu_scalarproduct` (`src/vespaw_gpu_backend.cu:1418-1433`):
     - When `tsuper == 0`: pass `cuDoubleComplex alpha = make_cuDoubleComplex(gweight1, 0.0)` to `cublasZgemm` (or `double alpha_r = gweight1` to `cublasZherk`), and **skip launching `kernel_adjust_tsuper_gweight` completely**.
     - When `is_hermitian == 1` (`n1 == n2`): call `cublasZherk(g_cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_C, n1, ng, &alpha_r, d_f1, ng, &zero_r, d_prod, n1)` + a tiny `kernel_hermitian_mirror_upper(n1, d_prod)` (and adjust gamma point in upper triangle if `tsuper`). This halves FLOPs on every `WAVES_OVERLAP('=')`, `RMM_DIIS_COEFF`, and self-Gram matrix!
- **Pitfalls:**
  - In `LIB$SCALARPRODUCTC8` (`src/vespaw_library.f90:3017-3025`), `ZHERK` only sets the upper triangle and Fortran fills lower triangle (`OVERLAP(J,I) = CONJG(OVERLAP(I,J))`), so `cublasZherk` **must** mirror upper-to-lower (and enforce zero imaginary diagonal) before `D2H` copy!
  - In `DAVIDSON_BLOCK_SWEEP`, verify `CG_SUBSPACEROTATE`'s `SUBO` in `CG_SUBSPACEROTATE` was well-conditioned (it runs `ZHEGVD` on incoming `PSI` before sweep 1, which enforces `PB^H O PB = I` exact to ~1e-15).
- **Verification:** Run all 20 physics regression cases (`si_pbe`, `si_tscan`, `si_soc`, `symmetry_si`, `symmetry_al`, `nio_*`, `mgo_pbesl0r`) and verify energy/gap/force/stress differences are `< 1e-8` Ha with 25%–45% wall-time reduction in Davidson.

---

#### Step 1.3 — Multi-k-Point LRU Device Caches for Projectors & Static Grid Maps

- **Problem & Evidence:**
  - `g_procache_dev` (`src/vespaw_gpu_backend.cu:128-133`) holds only **1 k-point**. On any multi-k-point job (e.g., 216 k-points in `si_pbe`/`si_soc`), `WAVES_FULLPRO` misses 216 times per SCF iteration, re-evaluating `kernel_expandpro_all` and **copying `PROCACHEPRO` back to host (`L1699`)** every single k-point, even when atomic positions `R` have not moved!
  - `vespaw_gpu_vpsi_serial`, `vespaw_gpu_density_serial`, and `vespaw_gpu_fft_3d_mu` re-upload `igtostripe`, `istripetoyz`, `g2`, `bucket`, and `v` on every call, and `kernel_scatter_stripes_to_3d` / `kernel_gather_3d_vpsi_kin` recompute `s % nr1`, `s / nr1`, and `istripetoyz[istripel] - 1` inside every thread for every band.
  - `vespaw_gpu_density_serial` (`L1065-1121`) calls host `malloc`/`free` and builds `h_ig1/h_ig2/h_idx3d` on the CPU on **every single `TSUPER` density call**.
- **Files & Symbols:** `src/vespaw_gpu_backend.cu`, `src/vespaw_waves1.f90` (`WAVES_FULLPRO`), `src/vespaw_fft.f90` (`PLANEWAVE$GPU_*`).
- **Implementation:**
  1. **Multi-slot VRAM LRU cache for `PROCACHE` (`PRO_CACHE_SLOTS`, bounded by VRAM budget, e.g. max 512 MB or 25% free VRAM):**
     - Cache key: `(gset_id[16], ngl, npro, nat, hash(R[0..3*nat-1]))`.
     - If `R` matches and `gset_id` is in cache, **skip `kernel_expandpro_all` AND `H2D`/`D2H` completely** (zero bytes transferred, zero compute!).
     - Even on a cache miss when `VESPAW_GPU_SKIP_PRO_D2H` (or when `WAVES_FULLPRO` caller only uses GPU `projections`/`addpro` — e.g., check if `PROCACHEPRO` is needed on CPU!), avoid downloading `g_procache_dev` to host unless CPU path needs it. Note: if atoms move (MD/L-BFGS), `hash(R)` / exact `memcmp(R)` invalidates stale entries automatically.
  2. **Per-`GSET` static device cache (keyed by `(gset_id, ngl, nr1, nr2, nr3, nstripelx)`):**
     - On first encounter of a k-point's `GSET`: launch a tiny 1D kernel (or upload once) to precompute flat `int *d_idx3d` of length `ngl`:
       ```cpp
       idx3d[ig] = (igtostripe[ig] - 1) % nr1 + nr1 * (istripetoyz[(igtostripe[ig] - 1) / nr1] - 1);
       ```
       Replace `d_ig2s` + `d_is2yz` indirect lookups in `kernel_scatter_stripes_to_3d`, `kernel_gather_3d_to_stripes_scaled`, and `kernel_gather_3d_vpsi_kin` with a single coalesced `int idx3d = d_idx3d[ig];`.
     - Cache `d_g2[ngl]`, `d_bucket[ngl]` (when `tbucket`), SoA `d_gvec_x/y/z[ngl]`, and for `TSUPER` cache `d_ig1[nhalf]`, `d_ig2[nhalf]` in the same per-`GSET` cache struct (eliminating host `malloc`/`free` inside `vespaw_gpu_density_serial`).
  3. **Potential cache (`d_pot`, `d_vtau`):** Hash or version-counter `v` / `vtau` (in Fortran, `WAVES_VPSI` is called with the exact same `V(:,ISPIN)` across all 216 k-points and all Davidson sweeps of one outer SCF step!). Only upload `d_pot` when `(pot_ptr, v_bytes, pot_seq_id)` changes (saves `216 × NSWEEPX` redundant H2D transfers of `V` per SCF step!).
- **Pitfalls:**
  - Be careful with `pot_seq_id`! Fortran callers (`V`, `V(1,ISPIN)`) may reuse the same buffer address across SCF iterations or line-search steps when values change — do **not** key solely by pointer address! Either pass an explicit monotonic `version_id` from Fortran (incremented whenever `V` is computed/updated in `WAVES$HPSI` / `DAVIDSON$STATE_BY_BLOCK` / `EDFT`) or run a quick 64-bit hash/memcmp check on CPU (or cache explicitly per-SCF-outer-step via `vespaw_gpu_set_pot(ispin, ...)`).
  - Ensure `WAVES_UPDATEGSET` (during cell relaxation `si_relax` / variable-cell MD) invalidates the `GSET` cache when `GVEC`/`G2`/`NR` change!
- **Verification:** Re-run `si_relax` (verifies cache invalidation on cell change), `si_forces` (verifies cache invalidation on atom moves), and `si_pbe` / `si_soc`.

---

#### Step 1.4 — Fix cuFFT Plan Cache Thrashing & Dynamic VRAM Batch Sizing

- **Problem & Evidence:**
  - `FFT_PLAN_CACHE_SIZE = 32` (`src/vespaw_gpu_backend.cu:109`). With Davidson band locking (`nact` shrinks from `NB` down to `1`) across multiple k-points/grids (`WAVE` vs `RHO`), >32 distinct `(rank, nr, batch)` plans exist simultaneously. Evicting a plan triggers `cudaStreamSynchronize` + `cufftDestroy` + `cufftMakePlanMany`, costing milliseconds per miss.
  - `nfft_blk_bands` is hardcoded to `32` (`16` for `NDIM=2`) at lines `957` and `1135`, and `vespaw_gpu_tau_serial` (`L1197`) attempts to allocate all `nbh` 3D grids at once (`nrl * nbh * 16 B`, risking OOM on large supercells with 200+ bands!).
- **Files & Symbols:** `src/vespaw_gpu_backend.cu` (`FFT_PLAN_CACHE_SIZE`, `get_cached_cufft_plan`, `vespaw_gpu_vpsi_serial`, `vespaw_gpu_density_serial`, `vespaw_gpu_tau_serial`).
- **Implementation:**
  1. Increase `FFT_PLAN_CACHE_SIZE` to `256` (or use a lightweight `std::vector` / hash map up to 256 plans; plan metadata is tiny because all plans share `SLOT_CUFFT_WORK` via `cufftSetAutoAllocation(plan, 0)`!).
  2. Optional plan-batch bucketing for locked Davidson sweeps: for small `nblk_fft` (`< 32`), either keep exact plans (256 slots easily covers `1..32` × several grids) or bucket `batch` to `next_pow2` / multiples of 4 when `d_grid3d` is zero-padded.
  3. Compute `nfft_blk_bands` dynamically from `cudaMemGetInfo(&free_mem, &total_mem)` (queried once or cached): target workspace up to e.g. `min(nbh, max(1, target_bytes / (ndim * nrl * 16)))` where `target_bytes = min(512 MB, free_mem / 4)`. On a 24–80 GB GPU, a 128-band supercell runs in **1–2 batched cuFFT calls** instead of 4–8!
  4. Apply the same dynamic `nfft_blk_bands` chunking inside `vespaw_gpu_tau_serial` (`L1197`) so large `nbh × nrl` meta-GGA runs never OOM.
- **Pitfalls:** `cufftPlanMany` workspace size (`work_size`) grows linearly with `batch`; verify `d_grid3d` + `SLOT_CUFFT_WORK` together fit comfortably inside `free_mem / 2`.
- **Verification:** Instrument `get_cached_cufft_plan` miss count on `si_pbe` and a 64-atom Si supercell; misses should drop to startup-only (`0` evictions after step 1).

---

### Phase 2: Large Supercell & Kernel-Level GPU Throughput

#### Step 2.1 — Fused GPU `VPSI` for `TSUPER` (Γ-Point Half-Sphere Supercells)

- **Problem & Evidence:**
  - `src/vespaw_waves1.f90:5548` explicitly disables GPU VPSI when `GSET%TSUPER` is `.TRUE.`.
  - When `TSUPER=.TRUE.` (the half-sphere Γ-point representation), `WAVES_VPSI` falls back to `PLANEWAVE$SUPFFT` (`src/vespaw_fft.f90:1772-1932`), which packs real orbital pairs on CPU, transfers `G`-space to GPU, downloads the entire `NRL × NFFT2` real-space grid to CPU, multiplies `V(IR,1)` on CPU, re-uploads `NRL × NFFT2` to GPU, downloads `G`-space, unpacks on CPU, and adds kinetic energy on CPU.
  - Even though `doc/KNOWN_ISSUES.md` marks `GAMMASUPER=T` experimental today, `TSUPER` (`vespaw_gpu_density_serial` already implements `TSUPER`!) is VESPAW's intended fast path for Γ-only supercells (2× fewer G-vectors, 2× fewer 3D FFTs via real-pair packing).
- **Files & Symbols:** `src/vespaw_gpu_backend.cu`, `src/vespaw_gpu_backend.h`, `src/vespaw_gpu.f90`, `src/vespaw_fft.f90` (`PLANEWAVE$GPU_VPSI_TRY`), `src/vespaw_waves1.f90` (`WAVES_VPSI`).
- **Implementation:**
  1. Remove `.AND..NOT.GSET%TSUPER` from `src/vespaw_waves1.f90:5548` and `.OR.TSUPER` from `src/vespaw_fft.f90:3395`.
  2. In `vespaw_gpu_vpsi_serial`, branch on `if (tsuper)` (`ndim == 1`, `ngl == nhalf`, `ngl_full` passed in, plus cached `d_ig1`, `d_ig2`, `d_idx3d` from Step 1.3):
     - Pair bands `(ib1 = 2*p, ib2 = 2*p+1)` for `p = 0 .. (nbh+1)/2 - 1`:
       - **Scatter (reuse `kernel_scatter_tsuper_mapped`):**
         - `f1 = a + i*b`, `f2 = a* + i*b*` at `idx3d[ig1]` and `idx3d[ig2]` (when `ig1 != ig2`! Handle self-conjugate `ig1 == ig2`, i.e. `G = 0`, carefully so `grid3d[idx3d[ig1]] = a + i*b`, where `Im(a)=Im(b)=0` at `G=0`).
       - **3D Inverse cuFFT (`CUFFT_INVERSE`, `batch = np`):** transforms two real wavefunctions simultaneously into `Re(z)` and `Im(z)`.
       - **Local potential multiplication (`kernel_vpsi_mul_tsuper_r`):** multiply both `Re(z)` and `Im(z)` by real `v[ir]`.
       - **3D Forward cuFFT (`CUFFT_FORWARD`, `batch = np`).**
       - **Unpack + kinetic/bucket (`kernel_gather_tsuper_vpsi_kin`):** matching `PLANEWAVE$SUPFFT('RTOG')` (`src/vespaw_fft.f90:1905-1920`) and `WAVES_VPSI` (`src/vespaw_waves1.f90:5655-5660`):
         ```cpp
         cuDoubleComplex f1 = cuCmul(grid3d[base + i1], scale);
         cuDoubleComplex f2 = cuConj(cuCmul(grid3d[base + i2], scale));
         double kin = 0.5 * g2[igh] + (tbucket ? bucket[igh] : 0.0);
         h1 = 0.5 * (f1 + f2) + kin * a;
         // if ib2 < nbh:
         h2 = make_cuDoubleComplex(0.0, 0.5) * (f2 - f1) + kin * b;
         ```
- **Pitfalls:** Verify exact `G = 0` (`ig1 == ig2` / `NGAMMA`) behavior: `f1 == grid3d[i1]`, `f2 == conj(grid3d[i1])`, so `0.5*(f1 + f2) = Re(grid3d[i1])` and `0.5*i*(f2 - f1) = Im(grid3d[i1])` — both automatically real! Also ensure `g2` and `bucket` are passed at length `ngl` (`nhalf`), matching `PSI(NGL, 1, NBH)`.
- **Verification:** Compare `vespaw_gpu_vpsi_serial(tsuper=1)` bit-for-bit (within `< 1e-13`) against CPU `PLANEWAVE$SUPFFT` + `V*PSI` + `0.5*G^2*PSI` on an 8-atom and 64-atom Si Γ-point test with `GAMMASUPER=T`.

---

#### Step 2.2 — Wire Up `vespaw_gpu_zgemm`, `vespaw_gpu_precondition_teter`, and Batched `DOTDIAG` in RMM

- **Problem & Evidence:**
  - `vespaw_gpu_zgemm` (`src/vespaw_gpu_backend.cu:1474`) is dead code: `LIB$MATMULC8` and `LIB$ADDPRODUCTC8` (`src/vespaw_library.f90:2840-2896`) never call `VESPAW$GPU_ZGEMM`, keeping `DAVIDSON_SUBTRACT` (3 calls × 2 passes = 6 `O(NG * NACT^2)` GEMMs per sweep!), `DAVIDSON_TRANSFORM` (3 calls per sweep), Rayleigh-Ritz `W = PB*TMAT + D*CMAT`, and MD `WAVES_ADDOPSI`/`WAVES_ADDPSI` on the CPU.
  - `vespaw_gpu_precondition_teter` (`src/vespaw_gpu_backend.cu:1587`) is dead code: `DAVIDSON_BLOCK_SWEEP` (`src/vespaw_cg.f90:2169-2172`) and `RMM_DIIS_BLOCK_SWEEP` (`L2710-2713`) loop band-by-band on the CPU.
  - `RMM_DIIS_BLOCK_SWEEP` (`src/vespaw_cg.f90:2679-2682, 2733-2736`) computes residual norms via NBL separate `1×1` `PLANEWAVE$SCALARPRODUCT` calls instead of one batched `PLANEWAVE$DOTDIAG`.
- **Files & Symbols:** `src/vespaw_library.f90` (`LIB$MATMULC8`, `LIB$ADDPRODUCTC8`), `src/vespaw_cg.f90` (`DAVIDSON_BLOCK_SWEEP`, `RMM_DIIS_BLOCK_SWEEP`), `src/vespaw_gpu_backend.cu` (`vespaw_gpu_precondition_teter`, `vespaw_gpu_zgemm`).
- **Implementation:**
  1. In `LIB$MATMULC8` and `LIB$ADDPRODUCTC8` (`TID == .FALSE.`): when `VESPAW$GPU_ENABLED()` and `(size_t)N * M * L >= VESPAW_GPU_MIN_ZGEMM_OPS` (calibrate threshold carefully — for non-resident matrices, `N*M*L` must beat PCIe transfer time of `A`, `B`, `C`, e.g. `>= 16M–64M` ops on PCIe, lower on unified memory; once Phase 3 keeps `PB, HB, OB, D, HD, OD` on GPU, `Zgemm` runs at **any** size with zero transfer!).
  2. Enhance `vespaw_gpu_precondition_teter` so it computes `EKIN(col) = 0.5 * sum_ig g2(ig) * |PSI(ig, col)|^2` **on the GPU** (eliminating a separate CPU pass over `PB` to fill `h_ekin`), and wire it into `DAVIDSON_BLOCK_SWEEP` (`L2164-2174`) and `RMM_DIIS_BLOCK_SWEEP` (`L2710-2713`, after fixing `NDIM=2`!).
     - Note: in `DAVIDSON_BLOCK_SWEEP`, pass only the `NSURV` surviving columns (compacted first, or indexed by a small `surv_idx[NSURV]` array on device) so converged/locked bands are skipped.
  3. Replace the `DO L=1,NBL` / `DO K=1,NACT` single-band `PLANEWAVE$SCALARPRODUCT` calls in `RMM_DIIS_BLOCK_SWEEP` (`L2679-2683` and `L2733-2736`) with one batched `PLANEWAVE$DOTDIAG(NGL, NDIM, NBL/NACT, ..., RNORM)` + `MPE$COMBINE('K', '+', ...)`.
- **Pitfalls:** On `TINV=.TRUE.` / `TSUPER=.TRUE.`, verify whether `EKIN` in `CG_PRECONDITION_FULL` uses raw `sum(0.5*g2*|psi|^2)` without `gweight` (yes — `L3268-3272` sums raw `0.5 * G2(IG) * |EIGVEC(IG)|^2` directly!). Also ensure `VESPAW$GPU_ZGEMM` only offloads when `C` does not alias `A` or `B` (`TID == .FALSE.`).
- **Verification:** Benchmark 64-atom and 216-atom Si supercells with Davidson and RMM-DIIS; verify `RMM_DIIS` matches baseline within `< 1e-8` Ha.

---

#### Step 2.3 — Kernel-Level Optimizations Inside `src/vespaw_gpu_backend.cu` & Batched `HPROJ`/`OPROJ`

- **Problem & Evidence:**
  1. **Naive `kernel_transpose_c8` (`L550-559`):** Called in `vespaw_gpu_projections` (`L1350`) with uncoalesced strided global writes (`out[c + r*cols] = in[r + c*rows]`) and a separate pass after `cublasZgemm`.
  2. **`vespaw_gpu_tau_serial` (`L1181-1284`):** Loops `for (int idir = 0; idir < 3; ++idir)` doing 3 separate `nbh`-sized scatter/FFT/gather launches, reads AoS `gvec[idir + 3*ig]` with stride 3, and launches separate `kernel_accum_ig_htaupsi` after `kernel_gather_3d_to_stripes_scaled`.
  3. **`kernel_dotdiag_c8` (`L586-627`):** Launches exactly `n` thread blocks (`N = 8` blocks on an 8-band cell!), leaving 90%+ of SMs idle on modern GPUs, and reduces with `__syncthreads()` instead of `__shfl_down_sync`.
  4. **Per-atom CPU `WAVES_HPROJ_ALL` (`src/vespaw_waves1.f90:5301-5337`) & `WAVES_OPROJ_ALL` (`src/vespaw_waves2.f90:580-631`):**
     - `WAVES_HPROJ_STRIDED` (`L5268-5295`) allocates/deallocates `DH2`, `PBUF`, `HBUF` **on every atom** when `NDIM=2`!
     - Both routines execute `NAT` small sequential `ZGEMM`s on CPU (`M = NBH, N = LMNX ~ 8..18, K = LMNX`), causing memory thrashing and blocking future device residency.
- **Files & Symbols:** `src/vespaw_gpu_backend.cu`, `src/vespaw_waves1.f90` (`WAVES_HPROJ_ALL`, `WAVES_HPROJ_STRIDED`), `src/vespaw_waves2.f90` (`WAVES_OPROJ_ALL`).
- **Implementation:**
  1. **Eliminate or tile `kernel_transpose_c8` in `vespaw_gpu_projections`:**
     - Option A (zero transpose!): Note `PROPSI(nb_eff, npro) = PSI^T * conj(PROCACHEPRO)`. Since `PROPSI` is `(nb_eff, npro)` column-major, `cublasZgemm(CUBLAS_OP_T, CUBLAS_OP_N, nb_eff, npro, ngl, ...)` on `conj(PSI)` would need `conj`, OR compute `PROPSI^H = PROCACHEPRO^H * PSI` (`npro × nb_eff`) and use a **shared-memory tiled transpose (`__shared__ cuDoubleComplex tile[32][33]`) fused with `gweight1` scaling** (eliminating both uncoalesced writes and `kernel_adjust_tsuper_gweight` when `tsuper == 0`).
  2. **Batch all 3 Cartesian directions in `vespaw_gpu_tau_serial`:**
     - Chunk bands dynamically (`nbh_blk`), pack all 3 directions `(3 * nbh_blk)` into one `d_grid3d` buffer, launch **one** 3D scatter (`3 * nbh_blk`), **one** batched cuFFT (`batch = 3 * nbh_blk`), **one** fused multiply-or-accumulate kernel, and fuse `kernel_accum_ig_htaupsi` directly into the RTOG gather kernel using SoA `d_gx, d_gy, d_gz` (from Step 1.3).
  3. **Multi-block + warp-shuffle `kernel_dotdiag_c8`:**
     - Use warp-level reduction (`__shfl_down_sync(0xffffffff, val, offset)`) requiring only 1 `__syncthreads()` across warps, and for small `n` (`n < 4 * sm_count`) split `vec_len` across multiple blocks per band with `atomicAdd` into zeroed `diag[n]` (FP64 `atomicAdd` is hardware-supported since Pascal `sm_60`).
  4. **Batched GPU `WAVES_HPROJ_ALL` / `WAVES_OPROJ_ALL`:**
     - Pre-expand `DH2` / `ZDO` blocks (or group atoms by species / `LMNX`) and launch **`cublasZgemmBatched`** (1 kernel launch for all `NAT` atoms!) directly on device `d_proj` when GPU is active; on CPU for `NDIM=2`, reuse a single preallocated `DH2`/`PBUF`/`HBUF` outside the `DO IAT=1,NAT` loop instead of allocating per atom.
- **Verification:** Unit-check `vespaw_gpu_projections`, `vespaw_gpu_dotdiag`, `WAVES_HPROJ_ALL`, `WAVES_OPROJ_ALL`, and `si_tscan` (`tau`/`htaupsi`) against CPU to `< 1e-12`.

---

#### Step 2.4 — Pinned Staging Arena & 2-Stream Async Overlap (Discrete PCIe GPUs)

- **Problem & Evidence:**
  - Any `cudaMemcpyAsync(..., pageable_ptr, ..., g_stream)` silently falls back to synchronous driver-internal bounce buffers, serializing PCIe DMA with kernel execution and capping H2D/D2H bandwidth below peak.
  - Band batches (`for (int ib0 = 0; ib0 < nbh; ib0 += nfft_blk_bands)` in `vespaw_gpu_vpsi_serial` and `vespaw_gpu_density_serial`) currently execute sequentially on a single `g_stream`, while copying the whole `nbh` array up front.
- **Files & Symbols:** `src/vespaw_gpu_backend.cu`.
- **Implementation:**
  1. Allocate reusable pinned host staging buffers (`cudaHostAlloc(&h_pin_in, cap, cudaHostAllocDefault)` / `cudaHostAllocPortable`) for non-resident transfers (or register large Fortran workspace arrays temporarily with `cudaHostRegister` when size >= 4 MB and `cudaHostRegister` succeeds — gracefully falling back on unified-memory / unsupported allocations).
  2. Create 2 compute/copy streams (`g_stream`, `g_stream_aux`) + lightweight `cudaEvent_t` synchronization so batch `ib0 + 1` H2D overlaps with batch `ib0` cuFFT/kernels and batch `ib0 - 1` D2H.
- **Pitfalls:** Never leak pinned allocations on `vespaw_gpu_shutdown()`; cap pinned arena size (e.g. `<= 256 MB`) to avoid exhausting host OS locked pages (`RLIMIT_MEMLOCK`). And note that once Phase 3 keeps arrays GPU-resident, PCIe overlap matters mostly for the initial/final sweeps and density pass.
- **Verification:** Measure H2D/D2H throughput with `nsys` (`> 20 GB/s` on PCIe Gen4, `> 45 GB/s` on PCIe Gen5) and confirm speedup on non-resident calls.

---

### Phase 3: Full Device-Resident Iterative Solvers (Maximum Single-GPU Speedup)

#### Step 3.1 — Device-Resident Workspace Manager & Fused Device `HPSI` / `OPSI`

- **Problem & Evidence:**
  - Even with Steps 1.1–2.4, calling `WAVES_VPSI` → `HPROJ` → `WAVES_ADDPRO` across separate Fortran-C boundaries copies `PSI` (`H2D`), `HPSI` (`D2H`), `HPSI` (`H2D`), `HPSI` (`D2H`) on every application of `H`, and similarly `PSI`/`OPSI` on every `O`!
  - In a single Davidson sweep (`NACT` bands), `PSI`, `D`, `PB`, `HB`, `OB`, `HD`, `OD`, `W` cross Host↔Device **20+ times**.
- **Files & Symbols:** New device-buffer manager in `src/vespaw_gpu_backend.cu` / `.h`, `src/vespaw_gpu.f90`, `src/vespaw_waves1.f90` (`WAVES_HPSI`, `WAVES_OPSI`, `WAVES$HPSI`).
- **Implementation:**
  1. Expose opaque integer/64-bit buffer handles (or `TYPE(C_PTR)` device handles) from `vespaw_gpu_backend.cu`:
     - `vespaw_gpu_buf_alloc`, `vespaw_gpu_buf_free`, `vespaw_gpu_buf_h2d`, `vespaw_gpu_buf_d2h`, `vespaw_gpu_buf_copy`.
     - **Important:** Do **not** call `cudaStreamSynchronize` on pure device-to-device calls (`vpsi_dev`, `projections_dev`, `hproj_dev`, `addpro_dev`, `zgemm_dev`, `teter_dev`); synchronize **only** when copying a scalar/small matrix or final output back to host!
  2. Implement fused device-side `vespaw_gpu_hpsi_dev(gset_handle, pot_handle, dh_handle, ndim, nbh, d_psi, d_proj, d_hpsi)` and `vespaw_gpu_opsi_dev(gset_handle, do_handle, ndim, nbh, d_psi, d_proj, d_opsi)`:
     - `d_psi` and `d_proj` are already on GPU.
     - `HPSI`: `vpsi_dev(d_psi -> d_hpsi)` + (if `LTSCANDELOC`: `tauhpsi_dev(d_psi -> d_hpsi)`) + `hproj_dev(dh, d_proj -> d_hproj)` + `addpro_dev(gset, d_hproj -> d_hpsi)` — **0 host copies, 0 syncs**.
     - `OPSI`: `d_opsi = d_psi` (`cudaMemcpyAsync` D2D) + `oproj_dev(do, d_proj -> d_oproj)` + `addpro_dev(gset, d_oproj -> d_opsi)` — **0 host copies, 0 syncs**.
     - Handle `TSUPER` `Im(HPSI(NGAMMA)) = 0` (`vespaw_waves1.f90:5434-5442`) via a 1-thread/band kernel directly on `d_hpsi`.
     - If hybrid `THYBRID` (`LMTO$APPLYHAMILOP`, `vespaw_waves1.f90:5407-5416`) is active, either keep `d_proj` synced for that small `NDIM*NBH*NPRO` array or fall back seamlessly to host `HPROJ` upload.
- **Pitfalls:** Respect VRAM limits (`cudaMemGetInfo`): compute the exact footprint (`7 * ngl * ndim * nb * 16` bytes for Davidson's `PB, HB, OB, D, HD, OD, W` + `3 * ndim * nb * npro * 16` + FFT workspace). If total footprint exceeds e.g. `80%` of free VRAM, automatically fall back to the Phase 2 streaming path!
- **Verification:** Validate `vespaw_gpu_hpsi_dev` and `vespaw_gpu_opsi_dev` against `WAVES_HPSI` and `WAVES_OPSI` on `si_pbe`, `si_soc`, `si_tscan`, `nio_afm`, and a 64-atom Si cell.

---

#### Step 3.2 — Device-Resident `DAVIDSON_BLOCK_SWEEP`, `RMM_DIIS_BLOCK_SWEEP`, and `CG_SUBSPACEROTATE`

- **Problem & Evidence:**
  - `DAVIDSON_BLOCK_SWEEP` (`src/vespaw_cg.f90:2086-2404`) and `RMM_DIIS_BLOCK_SWEEP` (`L2648-2769`) allocate 7 wave-sized arrays on host (`PB, HB, OB, D, HD, OD, W`) and loop `ISWEEP = 1..NSWEEPX` on CPU.
- **Files & Symbols:** `src/vespaw_cg.f90` (`CG_SUBSPACEROTATE`, `DAVIDSON_BLOCK_SWEEP`, `RMM_DIIS_BLOCK_SWEEP`), `src/vespaw_gpu_backend.cu`.
- **Implementation:**
  Keep all 7 wave arrays (`d_PB, d_HB, d_OB, d_D, d_HD, d_OD, d_W`) and projection arrays (`d_PRB, d_PD, d_PWORK`) GPU-resident across the entire sweep loop:

  ```
  Host Entry (once per k-point & outer SCF step)
    ├─ H2D: PSI(NGL,NDIM,NB) -> d_PSI,  (and cached d_V, d_DH, d_DO, d_GSET)
    ├─ projections_dev(d_PSI -> d_PROJ)
    ├─ CG_SUBSPACEROTATE on GPU:
    │    ├─ hpsi_dev(d_PSI, d_PROJ -> d_HB)
    │    ├─ opsi_dev(d_PSI, d_PROJ -> d_OB)
    │    ├─ SUBH = d_PSI^H * d_HB, SUBO = d_PSI^H * d_OB  ──> D2H tiny (NB x NB)
    │    ├─ ZHEGVD(SUBH, SUBO -> SUBEPS, SUBVEC)
    │    └─ Rotate d_PB = d_PSI*SUBVEC, d_HB = d_HB*SUBVEC, d_OB = d_OB*SUBVEC, d_PRB = d_PROJ*SUBVEC
    │
    ▼ Loop ISWEEP = 1 .. NSWEEPX (ZERO wave-sized H2D/D2H transfers!)
    ├─ Residuals on GPU: d_W = d_HB - eps * d_OB; dotdiag_dev(d_W -> rnorm)  ──> D2H NB reals
    ├─ Lock converged bands (GPU column gather/scatter via pointer/index map, or D2D copy)
    ├─ Precondition survivors: teter_dev(d_PB, d_W -> d_D)
    ├─ projections_dev(d_D -> d_PD); hpsi_dev(d_D -> d_HD); opsi_dev(d_D -> d_OD)
    ├─ dotdiag_dev(d_D, d_OD -> dnorm0)  ──> D2H NACT reals
    ├─ 2x Gram-Schmidt on GPU: cublasZgemm(PB^H * OD) -> (if MPI: MPE$COMBINE on tiny NACTxNACT)
    │                          -> cublasZgemm subtract on D, HD, OD, PD
    ├─ Canonical ortho: cublasZgemm/Zherk(D^H * OD) ──> D2H tiny (NACT x NACT) -> ZHEEVD on CPU/GPU
    │                   -> H2D TMAT -> transform D, HD, OD, PD on GPU
    ├─ Build SUBH on GPU (upper blocks only; mirror lower; SKIP SUBO) ──> D2H (NTOT x NTOT)
    ├─ ZHEEVD(SUBH -> SUBEPS, SUBVEC) ──> H2D SUBVEC
    └─ Contract on GPU: d_PB_new = d_PB*SUBVEC_1 + d_D*SUBVEC_2 (+ d_HB, d_OB, d_PRB)
    ▲ End Loop
    │
    └─ D2H (once per k-point): d_PSI -> PSI, d_PROJ -> PROJ (plus EPS)
  ```

  - Notice what crosses PCIe per sweep: **only tiny `(NACT × NACT)` / `(NTOT × NTOT)` matrices and `NACT`-length norm vectors** (~10–200 KB total instead of hundreds of MB!).
  - Notice also that `MPE$COMBINE('K', '+', ...)` (`MPI_ALLREDUCE` over k-point-band-parallel ranks) only ever reduces those tiny `(NACT × NACT)` matrices and `RNORM(NACT)` scalars, so this resident solver works identically under both `NTASKS == 1` and multi-rank k-point MPI (`NKPT >= 1`).
- **Pitfalls:**
  - Check residual drift when rotating `d_HB` and `d_OB` across sweeps vs. recomputing `hpsi_dev`/`opsi_dev` on `PB`: perform a final exact `hpsi_dev` check (or force exact `hpsi_dev` if `max_resid < 10 * CONV` or `ISWEEP == NSWEEPX`) to guarantee locked residuals match exact `H|psi> - eps*O|psi>`.
  - `TINV=.TRUE. .AND. .NOT.TSUPER`: remember `CG_UNPACKSUPER` / `CG_PACKSUPER` (`src/vespaw_cg.f90:181-235`) unpacks/repacks `(NBH -> NB)` at the entry/exit of `DAVIDSON$STATE_BY_BLOCK` and `RMM$STATE_BY_BLOCK`. Moving `CG_UNPACKSUPER`/`CG_PACKSUPER` onto GPU kernels eliminates two host `NGL * NB` copies on Γ-point supercells!
- **Verification:** Full 20-case regression suite + 64-atom and 216-atom Si supercell benchmarks comparing wall time and exact convergence trajectory against CPU.

---

#### Step 3.3 — Optional Mixed Precision (FP32 Trial Sweeps / Preconditioning with FP64 Correction)

- **Problem & Evidence:**
  - Consumer/prosumer NVIDIA GPUs (RTX 4090/5090, L40S) have **1:64 or 1:32 FP64:FP32 throughput**, and even data-center GPUs (A100/H100/B200) have 2× higher memory bandwidth in FP32 (`cufftExecC2C` + `cublasCgemm`) than FP64 (`Z2Z`/`ZGEMM`).
- **Files & Symbols:** `src/vespaw_gpu_backend.cu`, gated by opt-in env var `VESPAW_GPU_MIXED_PREC=1` (off by default).
- **Implementation:**
  1. Never downgrade `SUBH`/`SUBO`, `ZHEEVD`/`ZHEGVD`, `DENSITY`, or the final residual/Rayleigh-Ritz pass — keep all energy evaluations in **FP64**.
  2. Cast `D` (trial correction vectors) to FP32 during `ISWEEP = 1 .. NSWEEPX - 1` when `max_resid > 1e-4` for `teter_dev`, `vpsi_c2c` (`CUFFT_C2C`), and `cublasCgemm` on `(D, HD, OD)`, upcasting back to FP64 before Rayleigh-Ritz contraction (`SUBH` and `PB` remain FP64).
  3. Automatically switch to full FP64 once SCF `dE < 1e-3` eV or `max_resid < 1e-4` (exact variational minimum preserved!).
- **Pitfalls:** FP32 FFT/VPSI can stall convergence if left active near the variational minimum (`EDIFF ~ 1e-6` Ha) or on ill-conditioned `PBE-SL0r`/`TSCAN` cells; strict switching back to FP64 below threshold is mandatory.
- **Verification:** Compare total energy (`< 1e-8` Ha), forces (`< 1e-6` Ha/bohr), and SCF iteration count (`delta_it <= 1`) on `si_pbe`, `si8_gamma`, and 64-atom Si.

---

### Phase 4: Multi-GPU Scaling, CUDA-Aware MPI & CPU Amdahl Bottlenecks

#### Step 4.1 — Multi-GPU k-Point Scaling & CUDA-Aware MPI for Distributed 3D FFTs

- **Problem & Evidence:**
  - Currently, `vespaw_gpu_init` assigns `dev = mpirank % ndev` (`src/vespaw_gpu_backend.cu:765`), which works for k-point MPI when `NKPT >= N_GPU`, **except**:
    1. When `NTASKS > 1` within a single k-point group (band/G-vector parallelization), `PLANEWAVE$GPU_VPSI_TRY` (`src/vespaw_fft.f90:3397`), `PLANEWAVE$GPU_DENSITY_TRY` (`L3438`), `PLANEWAVE$GPU_TAU_TRY` (`L3499`), `PLANEWAVE_FFTGTOR_MU` (`L2408`), and `PLANEWAVE_FFTRTOG_MU` (`L2613`) all immediately abort GPU acceleration (`IF(NTASKS.NE.1) RETURN`).
    2. `MPE$TRANSPOSE_DEVC8` and `MPE$COMBINE_DEVC8` (`src/vespaw_mpelib.f90:1740-1796`) were added under `-DCPPVAR_MPI_CUDA_AWARE` but have zero callers.
- **Files & Symbols:** `src/vespaw_fft.f90`, `src/vespaw_mpelib.f90`, `src/vespaw_gpu_backend.cu`, `src/vespaw_waves1.f90`.
- **Implementation:**
  1. **Multi-GPU via k-point MPI (zero code change, immediate scaling):** Run `mpirun -np N_GPU vespaw file.cntl` with `OMP_NUM_THREADS=1` when `NKPTL >= 1` per rank. Note: if running multiple MPI ranks on **1** GPU (e.g., 2–4 k-point ranks sharing 1 GPU), enable **NVIDIA MPS** (`nvidia-cuda-mps-control -d`) so contexts share SMs without time-slicing!
  2. **Multi-GPU single-k / Γ-point supercells (wire up `MPE$TRANSPOSE_DEVC8` + `cuFFTMp` option):**
     - In `PLANEWAVE_FFTGTOR_MU` and `PLANEWAVE_FFTRTOG_MU` (`src/vespaw_fft.f90:2408, 2613`): when `NTASKS > 1` and `CPPVAR_MPI_CUDA_AWARE` is defined:
       - Keep `FOFG -> FOFG1 -> 1D cuFFT (NR1)` on GPU, pack `UIU` via a CUDA kernel on device, call **`MPE$TRANSPOSE_DEVC8(CID, ..., d_UIU_send, d_UIU_recv)`** (GPUDirect RDMA / NVLink P2P, zero host staging!), unpack + 1D slab cuFFT (`NR2`) + GPU transpose + 1D cuFFT (`NR3`) + GPU unpack on device!
       - Also support **NVIDIA `cuFFTMp`** (`cufftMpMakePlan3d`) as a direct single-call distributed 3D FFT when built with NVSHMEM on NVLink nodes.
     - Wire `MPE$COMBINE_DEVC8` into `WAVES_OVERLAP` / `DAVIDSON` reductions when vectors are device-resident.
- **Pitfalls:** Ensure `cudaStreamSynchronize(g_stream)` runs immediately **before** `MPI_Alltoall` / `MPI_Allreduce` on device pointers (`MPE$TRANSPOSE_DEVC8` / `MPE$COMBINE_DEVC8`) unless using MPI-CUDA stream integration, otherwise MPI reads stale GPU data! Check `arch/parms.linux_gfortran_cuda` note on adding `-DCPPVAR_MPI_CUDA_AWARE`.
- **Verification:** Test 2-GPU and 4-GPU runs on `si_pbe` (k-parallel) and a 64/216-atom Γ-point supercell (G-parallel), comparing against 1-GPU/CPU results to `< 1e-8` Ha.

---

#### Step 4.2 — Attacking Remaining CPU Amdahl Bottlenecks (`W:SPHERE`, PAW Grid XC, & `VOFRHO`)

- **Problem & Evidence:**
  - By Amdahl's Law, once plane-wave `VPSI`, `PROJECTIONS`, `ADDPRO`, `DENSITY`, and `SCALARPRODUCT` are accelerated by 10x–30x on GPU, **CPU-only sections become the runtime floor**.
  - Specifically, in `si_tscan:dav_var`, `W:SPHERE` (`src/vespaw_waves1.f90:4649-4793`) takes **46.3 s (57% of CPU time)**. In `si_pbe` and `symmetry_si`, `POTENTIAL` (`VOFRHO: PAIRP`, `XC-POTENTIAL`) takes **2%–5%**.
- **Files & Symbols:** `src/vespaw_waves1.f90` (`WAVES$SPHERE`), `src/vespaw_augmentation.f90` (`AUGMENTATION$SPHERE`), `src/vespaw_potential.f90`.
- **Implementation:**
  1. **OpenMP atom-level parallelism in `WAVES$SPHERE` (`src/vespaw_waves1.f90:4736-4772`):**
     - Currently `DO IAT=THISTASK,NAT,NTASKS` runs serially on 1 CPU thread per MPI rank (`SETUP$ISELECT` uses global module state, blocking multithreading!).
     - Refactor `AUGMENTATION$SPHERE` to accept read-only setup structs by species index `ISP` (eliminating mutable global `SETUP$ISELECT` state inside the atom loop), then add `!$OMP PARALLEL DO SCHEDULE(DYNAMIC)` across `IAT = 1..NAT` (and/or across `(IR, ITHETA)` Lebedev points for single-species heavy cells). That gives an immediate ~8x–16x speedup on `W:SPHERE` on multi-core hosts!
  2. **Overlap CPU `W:SPHERE` with GPU plane-wave work:** Launch async GPU plane-wave kinetic/local work before waiting on `W:SPHERE`, or once `AUGMENTATION$SPHERE` is thread-safe, run it concurrently on host threads while GPU finishes plane-wave tasks.
  3. **Optional GPU XC & `PAIRP` potential evaluation:** For very dense real-space grids (`CDUAL >= 2.0`, high cutoff `NRL >= 512^3`), port `VOFRHO` PBE/SCAN grid kernels and `PAIRP` Ewald/Gaussian summation to CUDA so the entire density→potential loop stays on GPU without `D2H`/`H2D` of `RHO` and `V`.
- **Pitfalls:** Thread-safety in `AUGMENTATION$SPHERE` (`SAVE` variables, `COMMON` blocks, shared scratch buffers, `TRACE$PUSH` / `TIMING$CLOCKON` inside parallel regions) must be audited thoroughly before adding `!$OMP PARALLEL DO`.
- **Verification:** Run `si_tscan`, `nio_tscan`, `nio_pbesl0r`, and `nio_dftu` with `OMP_NUM_THREADS=1,4,8` verifying bit-level/numerical parity (`< 1e-10` Ha) and `W:SPHERE` scaling.

---

## 5. Profiling, Benchmarking & Verification Playbook

### 5.1 Standardized Benchmark Matrix

Measure **every** optimization phase across all five regimes (both `VESPAW_USE_GPU=1` and CPU FFTW3+OpenBLAS baseline):

| Benchmark | Grid / Basis Size | Bands (`NB`) | k-Points | Regime Tested |
| :--- | :--- | :---: | :---: | :--- |
| `testsuite/si_pbe` | `18^3` (`NGL ≈ 564`) | 8 | 216 | Regime A: small-cell dense-k launch/sync overhead |
| `testsuite/si_soc` | `18^3` (`NGL ≈ 564`, `NDIM=2`) | 16 | 216 | Spinor `NDIM=2` density/VPSI/SOC correctness & speed |
| `testsuite/si_tscan` | `18^3` (`NGL ≈ 564`, meta-GGA) | 8 | 216 | `W:SPHERE` + `WAVES_TAU` / `TAUHPSI` |
| **64-atom Si supercell (PBE, Γ)** | `~64^3` (`NGL ≈ 16k`) | ~136 | 1 | Regime B: crossover where GPU kernels & `ZHEGVD` dominate |
| **216-atom Si supercell (PBE, Γ, `RMM` warm-started)** | `~96^3` (`NGL ≈ 55k`) | ~440 | 1 | Regime B/C: full VRAM/compute saturation & PCIe residency |

### 5.2 NVIDIA Nsight Profiling Commands & Target KPIs

```bash
# 1. Timeline: check CPU sync stalls, H2D/D2H gaps, and cuFFT plan creation spikes
nsys profile --trace=cuda,nvtx,osrt --cuda-memory-usage=true \
  -o vespaw_profile ./bin/linux_gfortran_cuda/vespaw_fast.x si.cntl

# Summarize CUDA API time vs GPU kernel time
nsys stats --report cuda_api_sum,cuda_gpu_kern_sum,cuda_gpu_mem_time_sum vespaw_profile.nsys-rep

# 2. Kernel micro-profiling (run on a 2-iteration test deck)
ncu --target-processes all --set full -k "regex:kernel_.*" \
  -o vespaw_kernels ./bin/linux_gfortran_cuda/vespaw_fast.x si.cntl
```

*(Tip: add lightweight NVTX ranges `nvtxRangePushA`/`Pop` around `WAVES$HPSI`, `DAVIDSON_BLOCK_SWEEP`, `SCALARPRODUCT`, and `WAVES$SPHERE` so `nsys` aligns directly with `si.log` timers.)*

| KPI | Current Baseline (`si_pbe` / 64-at Si) | Target After Phase 1–2 | Target After Phase 3 |
| :--- | :---: | :---: | :---: |
| Wall time blocked in `cudaStreamSynchronize` | ~84% (`si_pbe`) | < 15% (small cells CPU) | **< 3%** (sync once per k-pt) |
| PCIe H2D+D2H volume per Davidson sweep | `> 20 × size(PB)` | `~8 × size(PB)` | **~0** (only `SUBH`/`SUBVEC`) |
| `cufftMakePlanMany` calls after SCF step 1 | Frequent if `NB > 32` | **0** | **0** |
| `PLANEWAVE__SCALARPRODUCT` share of solver | 48%–51% | ~20%–28% | **< 15%** (all GPU `ZHERK`) |
| `WAVES_FULLPRO` GPU misses after step 1 | `NKPT` per step | **0** (fixed atoms) | **0** (fixed atoms) |

### 5.3 Regression Verification Checklist

After each step/phase:
1. Run the full physics regression suite (`python3 testsuite/run.py`) with `VESPAW_USE_GPU=1`.
2. Run A/B check (`VESPAW_USE_GPU=0` CPU FFTW3 vs. `VESPAW_USE_GPU=1` GPU) on at least `pbe_atom`, `si8_gamma`, `si_pbe`, `si_tscan`, `si_soc`, `symmetry_si`, `nio_afm`, and a 64-atom Si cell:
   - Total energy agreement: `|E_GPU - E_CPU| < 1e-8 Ha`
   - Forces agreement: `max|F_GPU - F_CPU| < 1e-6 Ha/bohr`
   - Band gap agreement: `|gap_GPU - gap_CPU| < 1e-4 eV`
3. Run 2-rank and multi-GPU MPI test (`VESPAW_REGRESSION_NP=2`) on `si8_gamma` and `si_pbe`.

---

## 6. Master Priority Matrix

| Step | Optimization | Primary Files | Effort | Risk | Primary Target | Expected Impact |
| :---: | :--- | :--- | :---: | :---: | :--- | :--- |
| **0.1** | Lock in `SYMMETRY_FFT3D`, `NDIM=2` density, fix `RMM` `NDIM=2` precond, widen `PGPU` | `vespaw_kpoints.f90`, `vespaw_gpu_backend.cu`, `vespaw_cg.f90`, `vespaw_version.f90` | Low | Low | Correctness | Required baseline |
| **0.2** | Dual `-DCPPVAR_GPU_CUDA -DCPPVAR_FFT_FFTW3` + `Makefile_bare.in` `.mod` fix | `vespaw_library.f90`, `build/Makefile_bare.in`, `arch/parms.*` | Low | Low | Small cells / fallback | Fixes 20x CPU fallback penalty |
| **1.1** | Calibrated size thresholds (integrated vs. discrete GPU) | `vespaw_gpu_backend.cu`, `vespaw_fft.f90`, `vespaw_waves1.f90` | Low | Low | Small/dense-k cells | **2x–5x** on small k-mesh cells |
| **1.2** | Eliminate `SUBO` rebuild (`ZHEGVD->ZHEEVD`), Hermitian `SUBH`, `SUBSPACEROTATE` `H/O` reuse, `cublasZherk`, `alpha=gweight1` | `vespaw_cg.f90`, `vespaw_gpu_backend.cu` | Medium | Low-Med | **All cells (CPU & GPU)** | **1.5x–2.2x** Davidson speedup |
| **1.3** | Multi-k-point LRU `g_procache_dev` + cached `d_idx3d`, `d_g2`, `d_pot` | `vespaw_gpu_backend.cu`, `vespaw_waves1.f90` | Medium | Medium | Multi-k & MD/SCF | Eliminates 216x rebuilds/step |
| **1.4** | `FFT_PLAN_CACHE_SIZE = 256` + VRAM-aware `nfft_blk_bands` + `tau` chunking | `vespaw_gpu_backend.cu` | Low | Low | Large `NB` / supercells | Prevents thrashing & OOM |
| **2.1** | Fused `vespaw_gpu_vpsi_tsuper` for Γ half-sphere | `vespaw_gpu_backend.cu`, `vespaw_waves1.f90`, `vespaw_fft.f90` | Medium | Medium | Γ supercells (`TSUPER`) | **2x–4x** on `TSUPER` VPSI |
| **2.2** | Wire `vespaw_gpu_zgemm`, GPU `precondition_teter`, batched `RMM` `DOTDIAG` | `vespaw_library.f90`, `vespaw_cg.f90`, `vespaw_gpu_backend.cu` | Low-Med | Low | Medium/large cells | **1.3x–1.8x** inner sweeps |
| **2.3** | Tiled transpose, 3-dir batched `tau`, warp-shuffle `dotdiag`, `cublasZgemmBatched` `HPROJ`/`OPROJ` | `vespaw_gpu_backend.cu`, `vespaw_waves1.f90`, `vespaw_waves2.f90` | Medium | Low-Med | Large supercells / TSCAN | **1.3x–2x** kernel throughput |
| **2.4** | Pinned host staging + 2-stream async H2D/compute/D2H pipelining | `vespaw_gpu_backend.cu` | Medium | Low | Discrete PCIe GPUs | **1.5x–2x** PCIe BW utilization |
| **3.1** | Device buffer handles + fused device-resident `HPSI`/`OPSI` | `vespaw_gpu_backend.cu`, `vespaw_gpu.f90`, `vespaw_waves1.f90` | High | Medium | Medium/large cells | Cuts wave PCIe copies by 50%+ |
| **3.2** | Full GPU-resident `DAVIDSON_BLOCK_SWEEP` / `RMM_DIIS_BLOCK_SWEEP` / `SUBSPACEROTATE` | `vespaw_cg.f90`, `vespaw_gpu_backend.cu` | High | Medium | **64–500+ atom supercells** | **3x–10x+** vs. current GPU path |
| **3.3** | Optional FP32 trial sweeps / Teter (`VESPAW_GPU_MIXED_PREC=1`) | `vespaw_gpu_backend.cu`, `vespaw_cg.f90` | Medium | Med-High | GeForce/Ada/L40S/B200 | **1.5x–1.9x** on low-FP64 GPUs |
| **4.1** | Multi-GPU k-point MPS + CUDA-aware MPI (`MPE$*_DEVC8` / `cuFFTMp`) | `vespaw_fft.f90`, `vespaw_mpelib.f90`, `vespaw_gpu_backend.cu` | High | Medium | Multi-GPU clusters | Multi-GPU weak/strong scaling |
| **4.2** | OpenMP `WAVES$SPHERE` + async overlap + GPU grid XC/PAIRP | `vespaw_waves1.f90`, `vespaw_augmentation.f90`, `vespaw_potential.f90` | High | Medium | Meta-GGA / TM supercells | Removes 57% CPU floor |

---

## 7. Implemented Optimization Cycles & Verified Results (Cycles 1–6)

Following the roadmap above, six incremental optimization & profiling cycles were implemented on branch `gpu-cuda-optimization`, targeting **all CUDA-capable NVIDIA GPUs** (both data-center GPUs such as **A100/H100** and integrated unified-memory architectures such as **DGX Spark GB10**), while preserving full CPU OpenMP/OpenBLAS parity for fallback/small cells.

### 7.1 Summary of Implemented Optimizations (Cycles 1–6)

1. **Cycle 1 — Static Device Caching & cuFFT Plan Reuse:**
   - Expanded cuFFT plan LRU cache to 256 slots (`FFT_PLAN_CACHE_SIZE = 256`) and added dynamic VRAM-aware batched FFT/VPSI execution (`nfft_blk_bands`).
   - Added multi-k-point LRU GPU projector cache (`PRO_CACHE_MAX_SLOTS = 256`, wrapping `WAVES_FULLPRO_GPU` across `216+` k-points with zero per-step host rebuilds).
   - Cached per-`GSET` static index/geometry arrays (`d_idx3d`, `d_g2`, `d_bucket`, `d_gvec_soa`, `d_ig1`/`d_ig2` for `TSUPER`) and content-verified shadow-checked `pot`/`vtau` caches.
2. **Cycle 2 — Real Fast Paths, Fused `WAVES_HPSI_OPSI`, & Half-Sphere `TSUPER` GPU `VPSI`:**
   - Added `VESPAW$GPU_SET_REAL_WF` + `is_matrix_real_c8` detection with pinned-host staging (`cublasDgemm`/`cublasDsyrk` and `cusolverDnDsyevd`/`cusolverDnDsygvd`), delivering **2x** throughput on Gamma/time-reversal systems (`real_gemm` counters).
   - Fused `vespaw_gpu_addpro_pair` (`[D_0|D_1] * P`) and `WAVES_HPSI_OPSI`, halved projector/wave H2D/D2H transfers, GPU-offloaded `LIB$MATMULC8` and `LIB$ADDPRODUCTC8`, and added half-sphere Hermitian `TSUPER` GPU `VPSI`.
3. **Cycle 3 — Device-Resident GPU `DAVIDSON_BLOCK_SWEEP` & OpenMP Pair Potential:**
   - Moved the entire inner Davidson loop onto GPU device-resident column workspaces (`vespaw_gpu_dav_begin`, `dav_projections`, `dav_residual_norm`, `dav_precond_compact`, `dav_scalarproduct`, `dav_subtract`, `dav_contract_ritz`, `dav_finish`), cutting `si64` H2D+D2H transfer volume by **8.36x** (`430.7 GB` -> `51.5 GB`).
   - Enabled OpenMP `!$omp parallel do` in `POTENTIAL_PAIRP` (`src/vespaw_pairpotential.f90`) with `CLEBSCH` pre-warming, and real-WF fast path in `CG_PROJECTIONS`.
4. **Cycle 4 — 5-Buffer Davidson Workspace, `CMAT` Folding, & Subspace Merge:**
   - Shrunk Davidson GPU workspace from 7 -> **5 buffers** (`PB, HB, D, HD, W`, `-29%` VRAM) and eliminated `25.5 GB` D2D copies (`-99.1%` D2D in `nsys`), folding `CG_SUBSPACEROTATE_EX` into `TDAV_GPU` and folding `CMAT` into `SUBH`/`T2C`.
   - Raised default GPU eigensolver threshold `g_min_eig_n` (`def_eig`) to `384` (where cuSOLVER beats multi-core CPU `DSYEVD`), added batched GPU `vespaw_gpu_force_nonlocal`, and added OpenMP parallelism to `WAVES$SPHERE`, `WAVES$MOMENTS`, and `POTENTIAL_HARTREE`.
5. **Cycle 5 — `f90pp` OpenMP Activation, CPU `DSYEVD`/`DSYGVD`/`ZHEEVD`, & `TINV` GPU Forces:**
   - Discovered and fixed `f90pp` rewriting uppercase `!$OMP` into ignored `!__OMP` comments (using lowercase `!$omp`), activating real 8-thread OpenMP in `WAVES$SPHERE` (`si32`: `41.36 s -> 6.92 s`; `si64`: `5.03 s -> 0.74 s`), `WAVES$MOMENTS`, `POTENTIAL_HARTREE`, `WAVES_HPROJ_ALL`, and `WAVES_OPROJ_ALL`.
   - Fixed latent OpenMP data races discovered during regression verification: stack-local `DCWORK` in `PLANEWAVE_STRUCTUREFACTOR` (`src/vespaw_fft.f90`), `!$omp threadprivate(R1,DEX,NR,XEXP)` + critical-guarded lazy grid setup in `SHLOGRADIAL_MODULE`/`LOGRADIAL_MODULE` (`src/vespaw_radial.f90`), and `OMP_IN_PARALLEL()` guard in `TRACE$PUSH/POP/PASS` (`src/vespaw_trace.f90`).
   - Added CPU real `DSYEVD`/`DSYGVD` + complex `ZHEEVD` fast paths in `src/vespaw_library.f90` (eliminating `5.35 s` `ZHEEV` gap on `si64` below `N=384` and speeding up CPU/small-k solves), replaced Fortran `MATMUL` with BLAS3 `DGEMM`/`ZGEMM` (`CG_MATMUL_C8`) and zero-copy `NDIM=1` `CG_PROJ_OVERLAP` in `src/vespaw_cg.f90`.
   - Extended `vespaw_gpu_force_nonlocal` to `TINV .AND. .NOT. TSUPER` via `PLANEWAVE$GET_MINUSG` and `kernel_force_pro_reduce` (`-30.2 GB` H2D+D2H and `W:FORCE 3.46 s -> 0.74 s` on `si64`; `12.65 s -> 2.39 s` on `si32`).
6. **Cycle 6 — Sparse Gaunt `POTENTIAL_PAIRP` Cache & Symmetric `AUGMENTATION_EXPECT`:**
   - Precomputed `PAIRP_CACHE_MODULE` sparse Gaunt/dipole coupling tables in `src/vespaw_pairpotential.f90` (replacing `~13,000` per-pair cross-file `CLEBSCH` lookups and using intrinsic `ERF`), slashing `VOFRHO: PAIRP` from `21.29 s` -> `< 1%` on `si32` and `2.06 s` -> `< 0.3 s` on `si64` (preserving exact bit-for-bit numerical equivalence with baseline).
   - Exploited `(LMN1, LMN2)` symmetry and direct `SPHERICAL_MODULE::GAUNTMAT` lookup in `AUGMENTATION_EXPECT` and `AUGMENTATION_RHO` (`src/vespaw_augmentation.f90`), halving radial integrations.

### 7.2 Nsight Systems (`nsys`) Profiling Progression (`si64`, 64 atoms, `OMP_NUM_THREADS=8`)

| Profile Metric | Cycle 2 | Cycle 3 | Cycle 4 | Cycle 5 | Cycle 6 |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Total H2D + D2H Memcpy (MB)** | `430,700` | `51,530` | `36,227` | **`6,411`** (`4.12 GB` H2D + `2.30 GB` D2H) | **`6,411`** (`0.257 s` total copy) |
| **Total D2D Memcpy (MB)** | — | `25,765` | `229` | **`229`** | **`229`** |
| **GPU Kernel Compute Sum (s)** | — | `33.99` | `26.88` | `26.80` | **`26.83`** (`6,155` kernels) |
| **GPU Span / Kernel Utilization (%)** | — | — | `49.49 s` (`54.3%`) | `36.39 s` (`73.7%`) | **`34.22 s` (`78.4%`)** |
| **`DAV` % of `TIMESTEP` (`.prot`)** | — | — | `70.5%` | `82.1%` | **`86.7%`** (`26.92 s / 31.03 s`) |

Inside `si64_nsys_c6`, **87.8%** (`23.56 s`) of all GPU kernel time is cuBLAS FP64 GEMM (`Kernel2`) running near GB10's hardware FP64 ceiling (`~400–430 GFLOP/s` of ~460 GFLOP/s peak), **8.8%** (`2.35 s`) is cuFFT (`regular_fft`), and non-kernel host gaps across the entire 19-iteration SCF solve + forces total only `~7.4 s`. On higher-FP64 discrete GPUs (A100/H100), both the `26.8 s` compute term and `7.4 s` host floor scale proportionally.

### 7.3 Verified Scaling & Accuracy Results (DGX Spark GB10, 20 ARM cores, `OMP_NUM_THREADS=8`, Cycle 6)

| System | Grid / Bands | CPU Time (C6 / Orig) | GPU Default (`gpu_def`) | Speedup vs C6 CPU (vs Orig CPU) | Energy Diff vs CPU | Telemetry (`GPU_SM` / `Pwr`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **`si8`** (8 atoms, 15 it) | `24^3`, `NB=24` | `2.97 s` | `3.10 s` | `0.96x` (crossover < 16 at) | `0.00e+00 Ha` | `7.4 / 37.0%`, `10.4 W` |
| **`si16`** (16 atoms, 300 it) | `48x24x24`, `NB=40` | `86.68 s` | **`40.29 s`** | **`2.15x`** | `0.00e+00 Ha` | `46.9 / 66.0%`, `15.8 W` |
| **`si32`** (32 atoms, 300 it) | `48x48x24`, `NB=76` | `331.10 s` (`506.02 s`) | **`99.97 s`** | **`3.31x`** (**`5.06x`**) | `0.00e+00 Ha` | `61.1 / 84.0%`, `20.1 W` |
| **`si64`** (64 atoms, 19 it) | `48^3`, `NB=144` | `152.94 s` (`180.66 s`) | **`35.57 s`** | **`4.30x`** (**`5.08x`**) | `0.00e+00 Ha` | `73.2 / 94.0%`, `22.5 W` |
| **`si128`** (128 atoms, 10 steps) | `48x48x96`, `NB=280` | `437.71 s` (C6 CPU) | **`107.12 s`** | **`4.09x`** (C6 CPU) | `3.67e-10 Ha` | `85.9 / 96.0%`, `21.8 W` |

- **`si64` Forces:** CPU `Maximum force = 0.00211331 eV/A` == GPU `0.00211331 eV/A` (exact match to printed precision).
- **Regression Verification (after final Cycle 6 edits):**
  - **Suite 2 (`VESPAW_GPU_FORCE=1`, `OMP_NUM_THREADS=8`):** `si8_gamma` & `si_soc` **`2/2 PASS`** (`si8_gamma` `3s/4s/11s/10s`; `si_soc` `nc_dav -216.95911289 eV, 14 it`, `so_dav -216.95950111 eV, 14 it`).
  - **Suite 1 (Default Hybrid, `OMP_NUM_THREADS=8`):** `pbe_atom`, `si8_gamma`, `si_pbe`, `si_tscan`, `si_soc`, `symmetry_si`, `si_relax`, `h2o_dipole` **`8/8 PASS`**.
  - **`si_forces` (CPU vs GPU A/B):** `VESPAW_USE_GPU=0`, default hybrid, and `VESPAW_GPU_FORCE=1` all agree to `1e-11 Ha` (`-216.77734448 eV`, `force:SI2:x = -0.01383385416`, passing finite-difference force & stress checks).

### 7.4 Smart Device-Class & Startup Auto-Tuner (`VESPAW_GPU_AUTOTUNE`)

At `vespaw_gpu_init`, VESPAW classifies the active CUDA device via `cudaDevAttrIntegrated` and `cudaDevAttrSingleToDoublePrecisionPerfRatio` into three architecture profiles (`datacenter_fp64` e.g. A100/H100/B200 with larger HBM caches & `min_eig=192`, `integrated` e.g. DGX Spark GB10 with `min_eig=384`, and `discrete_lowfp64` e.g. RTX/L40S with `min_eig=512`), then calibrates CPU-vs-GPU `DSYEVD` and `ZGEMM` crossovers via a cached startup micro-benchmark (~50 ms on first run per `<GPU>|sm=<SMs>|mem=<MB>|omp=<threads>` key stored in `$HOME/.vespaw/gpu_autotune_v1.cache`):
- `VESPAW_GPU_AUTOTUNE=1` (default): load cached thresholds or run first-time micro-benchmark and save.
- `VESPAW_GPU_AUTOTUNE=0`: use static device-class heuristics only.
- `VESPAW_GPU_AUTOTUNE=2`: force fresh calibration and print tuned `min_eig` / `min_gemm`.
- Explicit `VESPAW_GPU_MIN_*` and `VESPAW_GPU_FORCE=1` always take precedence.

### 7.5 Meta-GGA (`TSCANDELOC`) & Plane-Wave Fock (`PBE0`/`HSE06`) Acceleration (PR 8 & PR 9)

1. **PR 8 (`pr8-opt-mgga-tscan`, `47f2b51`) — Orbital-Tau Meta-GGA GPU & OpenMP:**
   - Enabled `TSCANDELOC=T` (`SCAN`/`r2SCAN`) inside the 5-buffer device-resident Davidson loop via `vespaw_gpu_dav_set_tau` / `VESPAW$GPU_DAV_SET_TAU` and `kernel_gather_div3_htaupsi_add` (`src/vespaw_gpu_backend.cu`, `src/vespaw_gpu.f90`, `src/vespaw_cg.f90`).
   - Eliminated shared-module `XCTAU`/`XCVTAU` races by refactoring `AUGMENTATION$SPHERE`, `AUGMENTATION_XC_TSCANDELOC`, and `TSCANDELOC_ADDC` (`src/vespaw_augmentation.f90`) to use explicit thread-local `VTAU` arrays, unlocking safe `WAVES$SPHERE` OpenMP with serial `SCANTAU_BUILDTABLES` pre-initialization (`src/vespaw_waves1.f90`).
   - Verified on `si_tscan` (`1/1 PASS`, `dav_var = -216.08975081 eV`, `dav_sweeps=1792` under `VESPAW_GPU_FORCE=1`, exact agreement with default/CPU runs) and `si_r2scan` (`1/1 PASS`).
2. **PR 9 (`pr9-opt-fock-gpu-openmp`, `a4f6688`) — Plane-Wave Fock Exchange (`PBE0`/`HSE06`):**
   - Precomputed compensation charge basis matrices `QS(IQ)%CG(NGL, LMXCTOT)` in `FOCK$SNAPSHOTRESET` and replaced inner per-atom/per-LM loops in `FOCK_ADDQL`, `FOCK_ADDCOMP`, and `FOCK_COMPPROJ` (`src/vespaw_fock.f90`) with BLAS3 `ZGEMM`; increased FFT band batch size `NBLK` from `16` -> `32`.
   - Routed large `FOCK$APPLY` (ACE) and `FOCK$WBUILD` (`<PSI|W>`) dense contractions through `VESPAW$GPU_ZGEMM`.
   - Added GPU ACE inside 5-buffer `TDAV_GPU` (`vespaw_gpu_dav_set_ace`, `vespaw_gpu_dav_ace_project`, `vespaw_gpu_dav_ace_apply` + `FOCK$QUERY_ACE`/`FOCK$GET_ACE`).
   - Added GPU-batched exact exchange in `FOCK_APPLYEXACT` (`vespaw_gpu_fock_begin`, `vespaw_gpu_fock_qbatch`, `vespaw_gpu_fock_end`, CUDA pair-density/kernel/accumulation kernels, `PLANEWAVE$GET_FFT_DIMS`, `PLANEWAVE$GET_FFT_MAPS`), keeping `PSIR` and `ACC` GPU-resident across occupied orbitals `M=1..NOCC`.
   - **Verified on `si_hybrid`:** `pbe0_sym` converged to exact `-214.35270965 eV` in both default (`13 s` wall vs `18.99 s` prior baseline) and `VESPAW_GPU_FORCE=1` (`dav_sweeps=100`, `FOCK_APPLYEXACT` `6.26 s -> 1.65 s`, `FOCK__WBUILD` `6.73 s -> 2.46 s`, `FOCK__FORCE` `3.84 s -> 2.29 s`).

### 7.6 Bugs Found & Fixed During Post-Implementation Audit (PR 8 & PR 9)

Extended testing (`16/16` unique regression cases: `si_hybrid`, `si_tscan`, `si8_gamma`, `si_forces`, `si_relax`, `symmetry_si`, `si_pbe`, `si_r2scan`, `si_soc`, `nio_afm`, `nio_dftu`, `nio_pbe0r`, `al_hot`, `symmetry_al`, `h2o_dipole`, `mgo_pbesl0r`, plus `nio_tscan`, `compute-sanitizer`, CPU-only, and 2-rank MPI parity) caught and fixed five subtle issues:

1. **Per-`IQ` FFT Stripe Count (`NSTRIPELX`) Mismatch in `FOCK_APPLYEXACT` (`e1740bf` base -> `a4f6688`):** Q-shifted pair-density sets `QS(IQ)` can have distinct `MAXVAL(THIS%NSTRIPELARR)` stripe counts; querying `NSTRX_Q` only once from `QS(1)` caused `gset_cache_get` to read past `QS(IQ)%IS2YZ` (`compute-sanitizer` `-48 B` out-of-bounds read in `kernel_gather_idx3d_scaled`). Fixed by storing per-set `QS(IQ)%NSTRX` and checking `NSTRIPELX` inside `PLANEWAVE$GET_FFT_MAPS`.
2. **OpenMP / OpenBLAS Thread Oversubscription & Unused Imports in `vespaw_fock.f90` (`e1740bf`):** Bare-shell CPU-only `pbe0_sym` (`VESPAW_GPU=0`, `OMP_NUM_THREADS`/`OPENBLAS_NUM_THREADS` unset) initially ran `FOCK__FORCE` at `48.55 s` (`62.91 s` total) because 20 `libgomp` threads on small loops thrashed with 20-thread OpenBLAS `ZGEMM`. Guarded all 9 OpenMP loops with work-size `if(...)` thresholds (`NGQ>=32768`, `NRLF>=32768`, `NB1*NGLF>=65536`, `NB1*NRLF>=65536`, `NAT/NATF>=8`), cutting bare-shell CPU `FOCK__FORCE` from **`48.55 s -> 4.85 s`** (`62.91 s -> 16.58 s` total), and removed 8 unused `VESPAW_GPU_MODULE` imports.
3. **Async Host Use-After-Free in GPU ACE (`20ecc73`):** `vespaw_gpu_dav_set_ace` and `vespaw_gpu_dav_ace_apply` copied directly from Fortran allocatable arrays `ACE_XIG` and `ACE_A` using `cudaMemcpyAsync` immediately before Fortran `DEALLOCATE`. Added stream sync in `set_ace` and pinned-buffer staging (`pinned_get` + `g_dav_h2d_ev`) in `ace_apply`; re-verified with `compute-sanitizer --tool memcheck` under `VESPAW_GPU_FORCE=1` (`ERROR SUMMARY: 0 errors`).
4. **Small-Cell `TSCANDELOC` Outer OpenMP Contention (`20ecc73`):** In `WAVES$SPHERE`, `NAT/NTASKS >= 4` enabled outer-atom OpenMP on 4-atom `nio_tscan`, starving the inner 8-thread 336-point angular quadrature loops inside `AUGMENTATION_SCAN_NSPH`/`SCANC_ONECENTER` (`2.35 s/step`). Raised the `TTSCANDELOC` outer threshold to `NAT/MAX(NTASKS,1) >= 16` (`1.24 s/step` on `nio_tscan`) and removed unused `LXCH_MAX,LMXCOM_MAX` from `WAVES$MOMENTS`.
5. **Multi-Node GPU Binding & Cross-Rank Threshold Sync (`20ecc73`):** Added local-rank env detection (`OMPI_COMM_WORLD_LOCAL_RANK`, `SLURM_LOCALID`, `PMI_LOCAL_RANK`, `MV2_COMM_WORLD_LOCAL_RANK`) in `vespaw_gpu_init` and MPI broadcast (`MPE$BROADCAST('~', 1, IGPU_THRESH)`) in `src/vespaw.f90` so multi-node/multi-GPU runs bind local GPUs cleanly and share identical `(min_eig, min_gemm)` cutoffs across all ranks.

### 7.7 Multi-GPU (`4xH100`) Scaling, Load Distribution, & Atom-Count Capacity

- **Current Multi-GPU Architecture (`src/vespaw_waves1.f90`, `src/vespaw_mpelib.f90`):**
  - VESPAW uses **static two-level MPI distribution**: `'KX'` distributes k-points (forced to equal-size `'K'` groups when Fock is enabled) and `'K'` distributes plane waves/x-planes across ranks inside each k-point group. Each MPI rank binds one GPU via `local_rank % ndev`.
  - **Dense k-point meshes (`NKPT >= 4`, e.g., metals, Brillouin-zone SCF, multi-k hybrids):** `mpirun -np 4` puts each GPU in its own `NTASKS_K = 1` group, so all 4 H100s independently run full 5-buffer Davidson, LRU projector cache, and GPU `FOCK_APPLYEXACT` with **near-linear ~3.5x–4x scaling** (good as-is; keep `OMP_NUM_THREADS = physical_cores / 4`, `OPENBLAS_NUM_THREADS=1`).
  - **Single Gamma / supercells (`NKPT = 1`):** Inside a 4-rank `'K'` group (`NTASKS_K = 4`), single-GPU kernels guarded by `NTASKS == 1` (`TDAV_GPU`, `PLANEWAVE$GPU_VPSI_TRY`, `PLANEWAVE$GPU_DENSITY_TRY`, `VESPAW$GPU_FOCK_BEGIN`) fall back to host MPI FFTs + CPU Davidson/forces. Thus 1 H100 runs faster per job on `NKPT = 1` than splitting 1 Gamma point across 4 GPUs today; multi-GPU single-Gamma scaling requires a future CUDA-aware/NCCL distributed Davidson & FFT backend (Roadmap Step 4.1).
  - **Dynamic Load Balancer Recommendation:** Adding a complex dynamic GPU work-stealing runtime is **not warranted** for DFT k-meshes (`NKPT` is known statically at startup and Fock requires uniform `'K'`-group sizes); only **1)** enforcing `NTASKS` compatibility (choosing `NP` that divides/matches `NKPT * NSPIN` or `2*k` workloads) and **2)** optionally splitting spin channels or implementing Roadmap Step 4.1 (single-Gamma multi-GPU) would meaningfully improve 4-GPU efficiency.
- **Estimated System-Size (Atom-Count) Capacity (`TDAV_GPU`, ~4 electrons/atom, Si-like valence, ~15–25 Ry):**
  Memory scales approximately as $5 \times N_G \times N_B \times 16\text{ B}$ (5 Davidson buffers, gated at `65%` of free VRAM) plus projector cache $N_G \times N_{\text{pro}} \times 16\text{ B}$ (observed on `si64`: `232 MB` procache; `si128`: `927 MB` procache):
  - **Single GPU (`DGX Spark GB10` / 1× 80 GB A100/H100):**
    - **Memory limit (Davidson 5-buffer + projector cache):** up to **~400–600 light/main-group atoms** (~800–1,200 bands, subject to `NB x NGL` VRAM fit within `pro_budget` + `65%` free VRAM; for `d`-electron / transition-metal oxides with ~10–14 valence electrons/atom and higher cutoffs, roughly **150–250 atoms**).
    - **Practical SCF throughput limit (time-to-solution):** **~64–200 atoms** for routine MD/relaxation on GB10 (~460 GFLOP/s FP64), and **~200–400 atoms** comfortably on a single 80 GB **H100** (~34 TFLOP/s FP64 vector / ~67 TFLOP/s Tensor FP64) before $O(N_{\text{atoms}}^3)$ subspace/orthogonalization cost dominates.
  - **4× H100 (320 GB aggregate HBM):**
    - **Multi-k-point (`NKPT >= 4`):** **~200–400 atoms × 4× k-mesh throughput** (same per-GPU memory ceiling as 1 H100 since each k-group holds full `NB x NGL`, running 4 k-groups concurrently).
    - **Single-Gamma (`NKPT = 1`):** Currently capped at single-H100 GPU capacity (`NTASKS_K = 1`); would unlock **~500–800+ atoms** across 320 GB HBM once Roadmap Step 4.1 (CUDA-aware MPI/NCCL distributed Davidson & FFT) is implemented.

### 7.8 Full-Capacity Head-to-Head Benchmark: DGX Spark GB10 vs. 20-Core CPU (`si8` → `si216`, `2026-12-03`)

To find the exact CPU and GB10 limits at full hardware capacity (20 ARM cores, 119 GiB unified RAM), we first tuned CPU-only `si64` (`VESPAW_USE_GPU=0`, 5 steps):
- `OMP_NUM_THREADS=10, OPENBLAS_NUM_THREADS=10`: **`35.93 s`** (`7.19 s/step`) — **fastest CPU setting** (eliminates 20+20 OpenMP/OpenBLAS thread oversubscription)
- `OMP_NUM_THREADS=20, OPENBLAS_NUM_THREADS=20`: `42.19 s` (`8.44 s/step`)
- `mpirun -np 4, OMP=5, OPENBLAS=1`: `87.26 s` (`17.45 s/step`, single-thread BLAS bottleneck)
- `OMP_NUM_THREADS=20, OPENBLAS_NUM_THREADS=1`: `108.91 s` (`21.78 s/step`)

Head-to-head results on Si diamond $\Gamma$-point supercells (`EPWPSI=25 Ry`, `CDUAL=2.0`, `PBE`, `DAV+VARIATIONAL`, `OMP=10, OPENBLAS=10`):

| Supercell (`NB`) | Mode (`it`) | Total Wall Time | `TIMESTEP` (`DAV`) | Pre-SCF Setup | Peak RSS RAM | GPU SM (`avg / peak`) & Pwr | `procache` VRAM | Total Energy Diff vs CPU |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`si8`** (8 at, `NB=24`) | CPU Max (15 it) | `1.70 s` | — (`1.23 s`) | — | `339 MB` | `0%`, `4.0 W` | — | ref (`-857.70858803 eV`) |
| **`si8`** (8 at, `NB=24`) | GPU Auto (15 it) | **`1.07 s`** (**`1.59x`**) | — (`0.53 s`) | — | `1063 MB` | `6% / 21%`, `9.6 W` | `3.7 MB` | `0.00e+00 eV` (auto CPU `ZHEEVD`) |
| **`si8`** (8 at, `NB=24`) | GPU Forced (15 it) | `1.53 s` | — (`0.51 s`) | — | `1043 MB` | `9% / 21%`, `11.5 W` | `3.7 MB` | `0.00e+00 eV` |
| **`si64`** (64 at, `NB=144`) | CPU Max (19 it) | `142.74 s` | — (`123.33 s`) | — | `1153 MB` | `0.2%`, `5.0 W` | — | ref (`-6936.63019397 eV`) |
| **`si64`** (64 at, `NB=144`) | GPU Auto (19 it) | **`34.30 s`** (**`4.16x`**) | — (`27.21 s`) | — | `1128 MB` | `71.1% / 95%`, `21.3 W` | `232.0 MB` | `0.00e+00 eV` |
| **`si128`** (128 at, `NB=280`) | CPU Max (5 st) | `206.27 s` | — (`151.99 s`) | `~54 s` | `3159 MB` | `0.4%`, `5.4 W` | — | ref |
| **`si128`** (128 at, `NB=280`) | GPU Auto (5 st) | **`53.88 s`** (**`3.83x`**) | — (`37.46 s`) | `~16 s` | `1479 MB` | `80.9% / 96%`, `22.7 W` | `927.4 MB` | `1.7e-6 eV` (`6.3e-8 Ha`) |
| **`si216`** (216 at, `NB=472`) | CPU Max (3 st) | `420.14 s` | `276.14 s` (`257.94 s`) | `144.0 s` | `7946 MB` | `0.4%`, `5.6 W` | — | ref (`-21296.76614310 eV`) |
| **`si216`** (216 at, `NB=472`) | GPU Auto (3 st) | **`138.49 s`** (**`3.03x`**) | `85.99 s` (`78.80 s`) | `52.5 s` | `2393 MB` | **`86.5% / 96%`**, `23.2 W` | `2637.9 MB` | `0.00e+00 eV` |

**Where Each Hardware Architecture Hits Its Wall:**
1. **20-Core CPU (`OMP=10, OPENBLAS=10`):** Already impractical for SCF/MD by **128–216 atoms** (`41.3 s/step` on `si128`; `92.0 s/step` + `144 s` cold-start init on `si216`, i.e., **~30+ min** per 20-step SCF), bottlenecked by `PLANEWAVE__FFT` (`42.4%`), `WAVES_ADDPRO`/`PROJECTIONS` (`27.5%`), and `7.95 GB` host RSS even at `216` atoms.
2. **DGX Spark GB10 (`48` SMs, `pro_budget=4096 MB`):** Stays fast through **128–216 atoms** (`28.7 s/step` inside `TIMESTEP` on `si216`, `~3.0x–4.2x` over optimized CPU), then encounters **three GB10-specific bottlenecks past ~216–280 atoms**:
   - **FP64 Compute Saturation (~460 GFLOP/s):** At `86.5%` avg / `96%` peak GPU SM occupancy on `si216`, GB10's FP64 units are saturated; runtime grows rapidly as $O(N^3)$ (whereas an 80 GB H100 with ~34–67 TFLOP/s FP64 resolves this directly).
   - **Default `pro_budget=4096 MB` Ceiling:** `procache` scales $O(N^2)$ (`232 MB` -> `927 MB` -> `2638 MB` from 64 -> 128 -> 216 atoms) and crosses the `4096 MB` default cap around **~270–280 Si atoms** unless overridden via `VESPAW_GPU_PROCACHE_MB` (still well within 119 GiB unified memory).
   - **Pre-SCF Cold-Start Setup & Sub-`min_eig` CPU Eigensolve:** `si216` spends `52.5 s` in host initialization before step 1, and `NB=472 < min_eig=640` still leaves `DSYEVD` on CPU.

### 7.9 PR 10 (`pr10-opt-skip-redundant-hpsi-proj`) — Eliminate Redundant Post-Solver `HPSI`/`EXPECT` & Pre-Solver `PROJ` Upload

- **Changes:**
  - `src/vespaw_waves1.f90` (`WAVES$ETOT`): Skip redundant post-solver `WAVES$HPSI` + `NBH × WAVES_OVERLAP` (`W:EXPECT`) when `.NOT.THAMILTON` and `OPTIMIZERTYPE` is `'DAV'`/`'RMM'` with valid `THIS%EIGVAL`, reusing the exact Rayleigh–Ritz eigenvalues directly (cleaning up `THIS%HTBC_NEW` if associated). Also refresh `THIS%PROJ` on `TFIRST .OR. TATOMSMOVE .OR. TSTRESS` (fixing stale projectors after L-BFGS atom/cell moves in `si_relax`).
  - `src/vespaw_cg.f90` (`DAVIDSON$STATE_BY_BLOCK`, `RMM$STATE_BY_BLOCK`): Unpack `PROJU` directly from `THIS%PROJ` instead of re-uploading `PSIU` to GPU and re-running `CG_PROJECTIONS` right before `vespaw_gpu_dav_begin`.
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si64` (19 it):** Unprofiled GPU wall `34.30 s → 32.73 s` (`-4.6%`, 3-run avg); `nsys` wall `34.88 s → 33.55 s` (`-3.8%`); CPU-only `142.74 s → 133.26 s` (`-6.6%`); `H2D+D2H` **`6,114.0 MiB → 3,935.3 MiB` (`-35.6%`)**; `T_gpu_kern` `26.793 s → 25.776 s`; `T_host_gap` `8.087 s → 7.774 s` (`-3.9%`); kernel launches `6,307 → 6,099`; projected H100 wall `9.002 s → 8.615 s` (`-4.3%`).
  - **`si216` (3 st):** Wall `138.49 s → 135.23 s` (`-2.4%`); `TIMESTEP` `85.99 s → 83.43 s` (`-3.0%`); `W:EXPECT` (`5.9 s`), `WAVES_PROJECTIONS` (`2.63 s`), and `W:HPSI` (`1.91 s`) eliminated.
  - **Verification:** `20/20` default regression cases PASS (after `si_relax` projector-refresh fix), `5/5` forced GPU (`VESPAW_GPU_FORCE=1`) PASS, `3/3` 2-rank MPI parity PASS, `0.00e+00 eV` CPU/GPU/forced-GPU parity on `si64` and `si216`.

### 7.10 PR 11 (`pr11-opt-fft-grid2g-no-memset`) — Eliminate 3D FFT `cudaMemsetAsync` via Cached Inverse Grid Maps

- **Changes (`src/vespaw_gpu_backend.cu`):**
  - Extended `GsetCacheEntry` with `nrl`, host `h_idx3d`, and cached device inverse maps `d_grid2g` (standard/meta-GGA/Fock) and `d_grid2tsuper` (`TSUPER` half-sphere).
  - Replaced all 12 `cudaMemsetAsync(d_grid3d, 0)` + uncoalesced `kernel_scatter_*` pairs across `vespaw_gpu_fft_3d_mu`, `vespaw_gpu_vpsi_serial`, `vespaw_gpu_density_serial`, `vespaw_gpu_tau_serial`, `vespaw_gpu_dav_hpsi`, and `vespaw_gpu_fock_qbatch` with single-pass coalesced fill kernels (`kernel_fill_grid3d_from_psi`, `kernel_fill_grid3d_tsuper`, `kernel_fill_grad3_grid3d`), removing the 3 old scatter kernels and adding `nrl != ge->nrl` fallback guards.
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si64` (19 it):** `cudaMemsetAsync` **`43,876.44 MiB (1,460, 227.16 ms) → 16.63 MiB (1,268, 0.66 ms)`** (**`-99.96%` bytes**, **`-99.7%` memset time**); combined memset + fill/scatter **`309.69 ms → 267.70 ms` (`-13.6%`)**; `T_host_gap` **`7.774 s → 7.401 s` (`-4.8%`)**; `si.prot` wall `32.90 s → 32.86 s` (3-run avg; `nsys` `33.55 s → 33.38 s`); projected H100 wall **`8.615 s → 8.261 s` (`-4.1%`)**.
  - **`si216` (3 st):** Wall `135.23 s → 134.81 s` (`-0.3%`); `TIMESTEP` `83.43 s → 83.29 s`.
  - **Verification:** `compute-sanitizer --tool memcheck` **`0 errors`** across `si8_gamma`, `si_tscan` (`+FORCES/STRESS`), `si_hybrid`, and `si_soc`; `5/5` `VESPAW_GPU_FORCE=1` PASS; `21/21` non-ASE default GPU regression cases PASS; `3/3` 2-rank MPI parity PASS; `0.00e+00 eV` parity on `si64` and `si216`.

### 7.11 PR 12 (`pr12-opt-gpu-dav-proj-residency`) — GPU-Resident Davidson Projector Workspace & Zero-Sync Orthogonalization

- **Changes (`src/vespaw_gpu_backend.cu`, `src/vespaw_gpu.f90`, `src/vespaw_cg.f90`):**
  - Added persistent GPU-resident projector workspace (`d_prb`, `d_pd`, `d_pwork`, `d_hproj`, `d_oproj`, `d_dh_atom`, `d_do_atom`, `d_dnorm0`, atom metadata) in `(npro, nb)` column-major layout with automatic real-`double` fast path when `g_real_wf && trealsub && DH/PROJ real`.
  - Moved `HPROJ`, `OPROJ`, `dav_projections_gpu`, `DNORM0`, 2-pass Gram–Schmidt orthogonalization (`IPASS=1,2`), and `RNORMC` fully onto GPU with zero intermediate D2H/syncs; fused `SUBBLK2+SUBBLK3` D2H (`vespaw_gpu_dav_subh_blocks`, used by both `TDAV_GPU` paths) and combined final gather/transpose into single-sync `vespaw_gpu_dav_finish_proj`.
  - Safely falls back to the existing `TDAV_GPU` path for `NDIM=2` spinors, `THYBRID`, and `TFOCK` ACE.
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si64` (19 it):** Unprofiled wall **`32.86 s → 31.60 s` (`-3.8%`, `-7.9%` vs. `34.30 s` baseline)**; `DAV` `26.59 s → 25.55 s` (`-3.9%`); `nsys` wall `33.38 s → 32.05 s` (`-4.0%`); `T_host_gap` **`7.401 s → 5.905 s` (`-20.2%`)**; `H2D+D2H` **`3,935.7 → 3,277.8 MiB` (`-16.7%`, `-34.8%` calls)**; `TotalSync` **`2,314 → 606` (`-73.8%`; `EventSync -97.6%`)**; projected H100 wall **`8.261 s → 6.756 s` (`-18.2%`, `-24.9%` vs. `9.002 s` baseline)**.
  - **`si216` (3 st):** Wall **`134.81 s → 133.58 s` (`-0.9%`)**; `TIMESTEP` `83.29 s → 82.43 s`; `DAV` `76.99 s → 76.27 s`.
  - **Verification:** `compute-sanitizer --tool memcheck` **`0 errors`** across `si8_gamma`, `si_pbe`, `si_tscan`, and `si_soc`; `6/6` `VESPAW_GPU_FORCE=1` PASS; `21/21` non-ASE default GPU regression cases PASS; `3/3` 2-rank MPI parity PASS; `0.00e+00 eV` parity on `si64` and `si216`.

### 7.12 PR 13 (`pr13-opt-gpu-superpack-psi-residency`) — GPU Super-Wavefunction Pack/Unpack, Persistent PSI Cache & Full-Sphere `TINV` Symmetrization

- **Changes (`src/vespaw_gpu_backend.cu`, `src/vespaw_gpu.f90`, `src/vespaw_fft.f90`, `src/vespaw_cg.f90`, `src/vespaw_waves1.f90`, `src/vespaw_waves2.f90`):**
  - Added 4-slot LRU content-hashed GPU PSI cache (`g_psi_cache`, capped at `<= 512 MiB` and `<= g_vram_free_init/8`), GPU `kernel_dav_unpacksuper` / `kernel_dav_packsuper`, `vespaw_gpu_dav_begin_packed` / `vespaw_gpu_dav_finish_packed`, and explicit `VESPAW$GPU_PSI_INVALIDATE()` on all host `THIS%PSI0` writes.
  - Enforced exact `G/-G` Hermitian symmetry on full-sphere `TINV` k-points (`TINV=.TRUE., TSUPER=.FALSE.`) via fused `kernel_dav_precond_apply`, race-free `kernel_symmetrize_tinv_inplace`, and CPU fallback `CG_SYMMETRIZE_TINV` — keeping `g_real_wf=TREALSUB` (full 2× real `cublasDgemm` speed) while mathematically preventing anti-Hermitian PAW ghost states in cell relaxations (`si_relax`).
  - Hardened async H2D staging (`vespaw_gpu_dav_contract_ritz`, `vespaw_gpu_dav_hpsi`, `pot_cache_get` shadow buffer + eviction sync) and added leading-dimension guards in `vespaw_gpu_zgemm`.
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si64` (19 it):** Unprofiled wall `31.60 s → 31.24 s` pre-sym / **`31.48 s`** post-sym (3-run avg `31.37–31.60 s`; `-8.2%` to `-8.9%` vs. `34.30 s` baseline); `nsys` wall `32.05 s → 31.57 s` (`-1.5%`); **`H2D+D2H` `3,277.8 → 1,390.4 MiB` (`-57.6%`, `-77.3%` vs. `6,114.0 MiB` baseline)**; `T_host_gap` **`5.905 → 5.415 s` (`-8.3%`, `-33.0%` vs. baseline)**; projected H100 wall **`6.756 → 6.230 s` (`-7.8%`, `-30.8%` vs. baseline)**.
  - **`si216` (3 st):** Wall `133.58 s → 133.02 s` (`-0.4%`); `TIMESTEP` `82.43 s → 82.06 s`; `DAV` `76.27 s → 75.89 s`; **Peak RSS `2,432,280 → 2,005,780 KB` (`-17.1%`, `-416.5 MiB`)**.
  - **Verification:** `compute-sanitizer --tool memcheck` **`5/5 PASS (0 errors)`** (`si8_gamma`, `si_tscan`, `si_soc`, `si_stress19`, `si64`); **`7/7`** `VESPAW_GPU_FORCE=1` PASS (including `si_relax` 1/1 in `5m16s`); **`21/21`** non-ASE default GPU regression cases PASS; **`3/3`** 2-rank MPI parity PASS; `0.00e+00 eV` parity on `si64` and `si216`.

### 7.13 PR 14 (`pr14-opt-gpu-vofrho-hartree`) — GPU-Accelerated `POTENTIAL_HARTREE` & OpenMP `XC` / Core Loops

- **Changes (`src/vespaw_gpu_backend.h`, `src/vespaw_gpu_backend.cu`, `src/vespaw_gpu.f90`, `src/vespaw_potential.f90`):**
  - Offloaded `POTENTIAL_HARTREE` (when `.NOT.TDIPOLE.AND..NOT.TSTRESS`) to GPU via `HartreeWorkspace` and `vespaw_gpu_hartree`: swapped `IAT`/`LM` sums into real `cublasDgemm` calls plus 7 custom CUDA kernels, with exact `CFAC(LM)` real/imag decomposition, static density G-space caching (invalidated in `POTENTIAL_UPDATE`), and cached-`E` / tiled-`E` structure-factor modes (`VESPAW_GPU_HARTREE_E_MB`, default `256 MiB`, automatically tiling `si216` and 400–800+ atom cells).
  - Parallelized `POTENTIAL_XC` (`IR=1` serial for safe lazy `DFT` init), `POTENTIAL_ADDCORE`, and `POTENTIAL_FPSCORE` using lowercase `!$omp` guarded by work-size thresholds.
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si64` (19 it):** Unprofiled wall **`31.48 s → 30.84 s` (`-2.0%`, `-10.1%` vs. `34.30 s` baseline)**; `POTENTIAL` fell below the 2% `.prot` threshold (was `1.03 s`); `VOFRHO: HARTREE` CPU **`4.9 s → 0.6 s` (`-87.8%`; `6.55 ms` total GPU time)**; `>50ms` inter-step gaps **`3,247.5 → 2,604.5 ms` (`-19.8%`, `-643.0 ms`)**; `T_host_gap` **`5.415 → 4.976 s` (`-8.1%`, `-38.5%` vs. baseline)**; projected H100 wall **`6.230 → 5.816 s` (`-6.6%`, `-35.4%` vs. baseline)**.
  - **`si216` (3 st, tiled-`E`):** Wall `133.02 → 132.92 s`; `POTENTIAL` CPU **`2.0 → 0.4 s` (`-80%`)**; `VOFRHO: HARTREE` CPU **`1.6 → 0.0 s`**; Peak RSS **`2,005,780 → 1,975,380 KB` (`-1.5%`)**.
  - **Verification:** `compute-sanitizer --tool memcheck` **`6/6 PASS (0 errors)`** (`si64_cached`, `si64_tiled`, `si8_gamma`, `si_soc`, `si_stress19`, `si_tscan`); **`8/8`** `VESPAW_GPU_FORCE=1` PASS (incl. `si_relax`, `h2o_dipole`); **`4/4`** 2-rank MPI `FORCE=1` PASS (incl. `si_relax`); **`3/3`** bare-shell CPU PASS; **`21/21`** non-ASE default GPU regression cases PASS; `0.00e+00 H` parity on `si64` (cached & tiled) and `si216`.

### 7.14 PR 15 (`pr15-opt-gpu-dav-subspace-pipeline`) — Fused Davidson Subspace Pipeline, GPU `DSYEVD` & Compact-Pair `TINV` Symmetrization

- **Changes (`src/vespaw_gpu_backend.h`, `src/vespaw_gpu_backend.cu`, `src/vespaw_gpu.f90`, `src/vespaw_library.f90`, `src/vespaw_cg.f90`):**
  - Added fused `vespaw_gpu_dav_subspace_step` overlapping CPU `GMAT` canonical orthogonalization behind GPU `SUBBLK2+SUBBLK3` via `cudaEvent`, with Path A (100% GPU-resident `SUBH` + `cusolverDnDsyevd` + device-side Ritz contraction when `2*NACT >= g_min_eig_n` or `VESPAW_GPU_FORCE=1`) and Path B (overlapped direct real `dgemm_`/`dsyevd_` + pinned async `T1/T2` H2D).
  - Added real symmetric GPU eigensolver `vespaw_gpu_dsyevd` and wired it into `LIB_LAPACK_DSYEV` (`src/vespaw_library.f90`).
  - Cached compact `TINV` `(ig, -ig)` pair lists in `GsetCacheEntry` and fused pair symmetrization into `kernel_symmetrize_tinv_pair_inplace` (`627 → 323` launches on `si64`).
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si64` (19 it, Path B default):** Unprofiled wall **`30.84 → 29.92 s` (`-3.0%`, `-12.8%` vs. `34.30 s` baseline)**; `DAV` `25.41 → 24.80 s` (`-2.4%`); `T_host_gap` **`4.976 → 3.893 s` (`-21.8%`, `-51.9%` vs. baseline)**; `1–50 ms` gaps **`1,843.2 → 1,181.2 ms` (`-35.9%`)**; `cudaStreamSynchronize` **`623 → 320` (`-48.6%`)**; `H2D+D2H` **`1,412.7 → 1,341.4 MiB` (`-5.0%`)**; projected H100 wall **`5.816 → 4.732 s` (`-18.6%`, `-47.4%` vs. baseline)**.
  - **`si64` (19 it, Path A `VESPAW_GPU_MIN_EIG=256`, A100/H100 profile):** `T_host_gap` **`3.641 s` (`-26.8%`, `-55.0%` vs. baseline)**; `1–50 ms` gaps **`791.4 ms` (`-57.1%`)**; `H2D+D2H` **`1,271.0 MiB` (`-10.0%`)**; projected H100 wall **`4.594 s` (`-21.0%`, `-49.0%` vs. baseline)**.
  - **`si216` (3 st, Path A):** Wall `132.92 → 132.90 s`; Peak RSS **`1,975,380 → 1,960,392 KB` (`-0.8%`)**; `|dE| = 0.00e+00 H`.
  - **Verification:** `compute-sanitizer --tool memcheck` **`6/6 PASS (0 errors)`** (`si64_pathB`, `si64_pathA`, `si8_gamma`, `si_soc`, `si_stress19`, `si_tscan`); **`7/7`** `VESPAW_GPU_FORCE=1` PASS (incl. `si_relax`); **`1/1`** 2-rank MPI `FORCE=1` `si_relax` PASS; **`21/21`** non-ASE default GPU regression cases PASS; `0.00e+00 H` parity on `si64` (Path B & Path A vs. CPU) and `si216`.

### 7.15 PR 16 (`pr16-opt-gpu-psi-residency-and-ekin`) — Dirty Write-Back GPU `PSI0` Residency, Lazy `PSIM` Sync & GPU `WAVES_EKIN`

- **Changes (`src/vespaw_gpu_backend.h`, `src/vespaw_gpu_backend.cu`, `src/vespaw_gpu.f90`, `src/vespaw_fft.f90`, `src/vespaw_cg.f90`, `src/vespaw_waves1.f90`, `src/vespaw_waves2.f90`):**
  - Added dirty write-back tracking to `PsiCacheEntry` with `<= 32 MiB` chunked pinned staging flush on `vespaw_gpu_psi_sync_host()`, eviction, `vespaw_gpu_invalidate_gset()`, and shutdown (never on `vespaw_gpu_psi_cache_invalidate()`), allowing `vespaw_gpu_dav_finish_packed` to keep updated `PSI0` purely device-resident across SCF iterations.
  - Added `kernel_waves_ekin_reduce` / `vespaw_gpu_ekin_serial` (`VESPAW$GPU_EKIN_SERIAL`) so `WAVES_EKIN` consumes device-resident `PSI0` without triggering a host flush.
  - Deferred `WAVES$SWITCH()`'s `THIS%PSIM = THIS%PSI0` copy in `CG`/`DAV`/`RMM`/`EDFT` mode via `TPSIM_DEFERRED` + `WAVES_SYNC_PSIM()`, and completed a full `%PSI0`/`%PSIM` host-sync audit across `waves1`/`waves2`/`fft`/`cg` (incl. `WAVES_FOCKETOT`, `WAVES_SPINOROVERLAP` `NSPIN=2`, `WAVES$ETOT`, `WAVES_WRITEPSI`, `WAVES_READPSI_OLD`, `WAVES_COPYPSI`, `WAVES$TESTORTHO`, `WAVES$PROPAGATE`, and `WAVES_WAVEKINETIC`).
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si64` (19 it, Path B default):** Unprofiled wall **`29.92 → 29.887 s`** (`-12.9%` vs. `34.30 s` baseline); **`H2D+D2H` `1,341.4 → 842.09 MiB` (`-37.2%`, `-86.2%` vs. `6,114.0 MiB` baseline)**; **`D2H` `689.29 → 368.02 MiB` (`-46.6%`)**; `~20 MiB` D2H copies **`27x → 11x`** (all 16 intermediate SCF flushes eliminated); `T_host_gap` `3.893 → 3.870 s`; projected H100 wall **`4.732 → 4.699 s`** (`-47.8%` vs. baseline).
  - **`si64` (19 it, Path A `VESPAW_GPU_MIN_EIG=256`, A100/H100 profile):** **`H2D+D2H` `1,271.0 → 771.71 MiB` (`-39.3%`, `-87.4%` vs. baseline)**; `T_host_gap` **`3.641 → 3.584 s`** (`-55.7%` vs. baseline); projected H100 wall **`4.594 → 4.527 s`** (`-49.7%` vs. baseline).
  - **`si216` (3 st):** Wall `132.90 → 132.78 s`, `|dE| = 0.00e+00 H`, Peak RSS `1,981,208 KB`.
  - **Verification:** `compute-sanitizer --tool memcheck` **`6/6 PASS (0 errors, stop=0)`** (`si64_pathB`, `si64_pathA`, `si8_gamma`, `si_soc`, `si_stress19`, `si_tscan`); **`7/7`** `VESPAW_GPU_FORCE=1` PASS (incl. `si_relax`); **`4/4`** 2-rank MPI `FORCE=1` PASS (incl. `si_relax`); **`21/21`** non-ASE default GPU regression cases PASS; `si.rstrt` restart check PASS; `0.00e+00 H` parity on `si64` (Path B & Path A vs. CPU) and `si216`.

### 7.16 PR 17 (`pr17-opt-sphere-setup-cache`) — Lock-Free Per-Species `W:SPHERE` Cache, Pair-Contracted `RHO`/`EXPECT` & `AUGMENTATION_XC` Fast Path

- **Changes (`src/vespaw_radial.f90`, `src/vespaw_augmentation.f90`, `src/vespaw_waves1.f90`, `src/vespaw_softcore.f90`, `src/vespaw_efg.f90`, `src/vespaw_graphics.f90`):**
  - Added exact linear radial quadrature weights `RADIAL$WEIGHTS` (`LOGRADIAL$WEIGHTS` / `SHLOGRADIAL$WEIGHTS`).
  - Added per-species read-only `SPHERE_CACHE` (`AUGMENTATION$PREPARE_SPHERE_CACHE`, called once serially from `WAVES$SPHERE` before the atom loop) eliminating both `!$omp critical(vespaw_setup)` locks, per-atom setup allocations, repeated `AUGMENTATION_EXPANDDA` calls, and redundant frozen-core `COREEXC` evaluations.
  - Added pair-contracted `AUGMENTATION_RHO_FAST` and `AUGMENTATION_EXPECT_FAST` (replacing `91` separate `RADIAL$INTEGRAL` calls with `NPAIRS × LMRX` dot products), batched energy updates via single `AUGMENTATION_ADD_SPHERE`, guarded `vespaw_sphere_io` locks with active-flag queries (`CORE$ISACTIVE`, `HYPERFINE$ISACTIVE`, `GRAPHICS$IS1CPOTACTIVE`, `EXTERNAL1CPOT$ISACTIVE`), and specialized `AUGMENTATION_XC`/`AUGMENTATION_XC_PREV` for `NSPIN=1, TGRA`.
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si64` (19 it):** `W:SPHERE` wall **`0.93 → 0.58 s` (`-37.6%`)**, CPU **`10.2 → 7.2 s` (`-29.4%`)**; unprofiled wall **`29.887 → 29.503 s` (`-1.3%`, `-14.0%` vs. `34.30 s` baseline)**; `>50ms` gaps **`2,439.7 → 2,087.6 ms` (`-14.4%`)**; `T_host_gap` Path B **`3.870 → 3.528 s` (`-8.8%`)**, Path A **`3.584 → 3.198 s` (`-10.8%`, `-60.5%` vs. baseline)**; projected H100 wall Path B **`4.699 → 4.358 s` (`-7.3%`)**, Path A **`4.527 → 4.141 s` (`-8.5%`, `-54.0%` vs. baseline)**.
  - **`si216` (3 st):** Wall `132.78 → 132.62 s`, `W:SPHERE` CPU **`1.8 → 1.0 s` (`-44.4%`)**, `|dE| = 0.00e+00 H`, Peak RSS `1,986,552 KB`.
  - **Verification:** **`21/21`** non-ASE default GPU regression cases PASS; **`3/3`** bare-shell CPU check PASS (`si8_gamma`, `si_pbe`, `si_forces`); **`5/5`** `VESPAW_GPU_FORCE=1` PASS (`si8_gamma`, `si_forces`, `si_soc`, `si_tscan`, `si_hybrid`); **`2/2`** 2-rank MPI `FORCE=1` PASS (`si8_gamma`, `si_forces`); `0.00e+00 H` parity on `si64` and `si216`.




### 7.17 PR 18 (`pr18-opt-force-dedproj-and-cache`) — Diagonal-`RLAM0` `WAVES_DEDPROJ` Fast Path & Single-Upload Pipelined GPU Force

- **Changes (`src/vespaw_waves1.f90`, `src/vespaw_gpu_backend.cu`):**
  - Added an exact $O(NAT \cdot NB \cdot LMNX)$ diagonal-`EPS` fast path in `WAVES_DEDPROJ` (skipping `LAMBDA(NB,NB)` allocation and `WAVES_ADDOPROJ` whenever `THIS%RLAM0` is diagonal, which holds for `CG`/`DAV`/`RMM`/`EDFT`).
  - Replaced per-tile pinned staging + `cudaEventSynchronize(g_dav_h2d_ev)` stalls in `vespaw_gpu_force_nonlocal` with a single contiguous pinned H2D upload of `h_dedproj` before the tile loop so all `cublasDgemm`/`cublasZgemm` + `kernel_force_pro_reduce` tiles execute back-to-back with zero bubbles.
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si64` (19 it):** `W:FORCE` wall **`0.71 → 0.54 s` (`-23.9%`, CPU `0.1 → 0.0 s`)**; unprofiled wall **`29.503 → 29.320 s` (`-0.6%`, `-14.5%` vs. `34.30 s` baseline)**; `>50ms` gaps **`2,087.6 → 1,189.6 ms` (`-43.0%`)**; inter-tile GPU bubbles **`+0.92..1.26 ms → +0.00 ms`**; `T_host_gap` Path B **`3.528 → 3.327 s` (`-5.7%`)**, Path A **`3.198 → 3.060 s` (`-4.3%`, `-62.2%` vs. baseline)**; projected H100 wall Path B **`4.358 → 4.157 s` (`-4.6%`)**, Path A **`4.141 → 4.003 s` (`-3.3%`, `-55.5%` vs. baseline)**.
  - **`si216` (3 st):** `W:FORCE` wall **`2.27 → 1.77 s` (`-22.0%`, CPU `0.5 → 0.0 s`)**; total wall **`132.62 → 131.99 s` (`-0.63 s`)**; `|dE| = 0.00e+00 H`.
  - **Verification:** `compute-sanitizer --tool memcheck` **`6/6 PASS (0 errors, stop=0)`** (`si64_pathB`, `si64_pathA`, `si8_gamma`, `si_soc`, `si_stress19`, `si_tscan`); **`6/6`** `VESPAW_GPU_FORCE=1` PASS (incl. `si_soc`, `si_tscan`, `si_relax`); **`4/4`** 2-rank MPI `FORCE=1` PASS; **`21/21`** non-ASE default GPU regression cases PASS; `0.00e+00 H` parity on `si64` and `si216`.

### 7.18 PR 19 (`pr19-opt-denmat-and-moments`) — Parallel Diagonal-`RLAM0` `WAVES$DENMAT` & Cached `AUGMENTATION$MOMENTS`

- **Changes (`src/vespaw_waves1.f90`, `src/vespaw_augmentation.f90`):**
  - Precomputed `IPRO_OF(NAT)`, hoisted `TINV`/`TSUPER`/`NBH`/`NB` validation and exact `TDIAG`/`TDIAG_REAL` checks once per `(IKPT,ISPIN)`, removed per-atom `PROJ` allocation/copy, and parallelized the atom loop in `WAVES$DENMAT` with lowercase `!$omp parallel do ... if(NAT.GE.8)`.
  - Added thread-safe `WAVES_DENMAT_FAST` with an exact real outer-product fast path (`TDIAG .AND. TDIAG_REAL .AND. NDIM==1 .AND. TINV .AND. NBH/=NB`), fused single-`IB` unit-stride diagonal fast path skipping `OCC==0` bands, stride-1 inner loop order, and `ALLOCATABLE :: LAGR(:,:)` only in the non-diagonal fallback.
  - Updated `WAVES$MOMENTS` to prepare `SPHERE_CACHE` before the atom loop (skipping `DENMAT1` copy when `LMNX==LMNXX`) and `AUGMENTATION$MOMENTS` to reuse `SPHERE_CACHE(ISP)` + pair-contracted `AUGMENTATION_RHO_FAST` without `!$omp critical(vespaw_setup)` (full uncached fallback preserved).
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si64` (19 it):** `W:DENMAT` CPU **`1.1 → 0.0 s` (`-100%`)**; `W:MOMENTS` CPU **`0.8 → 0.4 s` (`-50.0%`)**; unprofiled avg wall **`29.320 → 29.187 s` (`-0.5%`, `-14.9%` vs. `34.30 s` baseline)**; `>50ms` gaps Path B **`1,453.4 → 1,358.6 ms`**, Path A **`1,503.6 → 1,256.5 ms` (`-16.4%`)**; `T_host_gap` Path B **`3.327 → 3.174 s` (`-4.6%`)**, Path A **`3.060 → 2.879 s` (`-5.9%`, `-64.4%` vs. baseline)**; projected H100 wall Path B **`4.157 → 4.004 s` (`-3.7%`)**, Path A **`4.005 → 3.825 s` (`-4.5%`, `-57.5%` vs. baseline)**.
  - **`si216` (3 st):** `W:DENMAT` CPU **`0.3 → 0.0 s` (`-100%`)**; total wall **`131.99 → 131.33 s` (`-0.66 s`)**, `TIMESTEP` **`81.24 → 80.84 s`**, peak RSS **`1,980,624 KB`**.
  - **Verification:** `21/21` non-ASE default GPU PASS; `3/3` bare-shell CPU PASS; `5/5` `VESPAW_GPU_FORCE=1` PASS (incl. `si_soc`, `si_tscan`); `3/3` 2-rank MPI `FORCE=1` PASS; **`0.00e+00 H`** CPU/Path B/Path A parity on `si64` and `si216`.

### 7.19 PR 20 (`pr20-opt-gpu-scalarproduct-minus`) — GPU `PLANEWAVE$SCALARPRODUCT('-', ...)` & Device-Resident `WAVES$EXPECT`

- **Changes (`src/vespaw_gpu_backend.h`, `src/vespaw_gpu_backend.cu`, `src/vespaw_gpu.f90`, `src/vespaw_fft.f90`, `src/vespaw_waves1.f90`):**
  - Added `kernel_gather_minusg_c8` and tiled (`<= 64 MiB` `SLOT_PRO_TMP1`) `vespaw_gpu_scalarproduct_minus` computing exact `gweight1 * F1^T * F2(minusg)` via `cublasZgemm(CUBLAS_OP_T, CUBLAS_OP_N)` directly from device-resident `psi_cache` buffers with pinned `h_minusg` upload.
  - Exported `VESPAW$GPU_SCALARPRODUCT_MINUS` and dispatched `ID='-'` in `PLANEWAVE$SCALARPRODUCT` when `THIS%TINV .AND. .NOT. THIS%TSUPER .AND. VESPAW$GPU_ENABLED() .AND. ASSOCIATED(THIS%MINUSG)` (`SIZE >= NGL`).
  - Moved `CALL VESPAW$GPU_PSI_SYNC_HOST()` in `WAVES$EXPECT` inside `IF(TSTRAIGHTEN)` so `THAMILTON` keeps `PSI0` resident on device when `TSTRAIGHTEN=.FALSE.`.
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si216` (3 st):** `W:EXPECT` CPU **`5.7 → 0.1 s` (`-98.2%`)**; `WAVES_OVERLAP` / `PLANEWAVE__SCALARPRODUCT` CPU **`5.6 → 0.0 s` (`-100%`)**; `kernel_gather_minusg_c8` **`7.26 ms` (16 tiles)**; total wall **`131.33 → 129.19 s` (`-2.14 s`, `-9.30 s` vs. `138.49 s` baseline)**, `TIMESTEP` **`80.84 → 80.24 s`**, peak RSS `1,987,908 KB`; `|dE| = 3.67e-10 H`.
  - **`si64` (19 it):** unprofiled avg wall **`29.187 → 29.113 s` (`-15.1%` vs. `34.30 s` baseline)**; `T_host_gap` Path B **`3.174 → 3.080 s` (`-3.0%`)**, Path A **`2.879 → 2.790 s` (`-3.1%`, `-65.5%` vs. baseline)**; `>50ms` gaps Path B **`1,358.6 → 1,183.0 ms` (`-12.9%`)**; projected H100 wall Path B **`4.004 → 3.912 s` (`-2.3%`)**, Path A **`3.825 → 3.735 s` (`-2.4%`, `-58.5%` vs. baseline)**.
  - **Verification:** `compute-sanitizer --tool memcheck` **`6/6 PASS (0 errors)`** genuine SCF; **`21/21`** non-ASE default GPU PASS; **`5/5`** `VESPAW_GPU_FORCE=1` PASS; **`3/3`** 2-rank MPI `FORCE=1` PASS; `0.00e+00 H` parity on `si64`.

### 7.20 PR 21 (`pr21-opt-gramschmidt-cholesky-and-gpu-tinv`) — Cholesky Gram-Schmidt & Single-Pass GPU `PLANEWAVE$ADDPRODUCT_TINV`

- **Changes (`src/vespaw_gpu_backend.h`, `src/vespaw_gpu_backend.cu`, `src/vespaw_gpu.f90`, `src/vespaw_fft.f90`, `src/vespaw_waves2.f90`):**
  - Added `kernel_gather_minusg_conj_c8` and tiled (`<= 64 MiB` `SLOT_PRO_TMP1`) `vespaw_gpu_addproduct_tinv` computing `PSI = PSI*(I+X1) + CONJG(PSI(-G))*X2` directly from `psi_cache` with a single packed pinned H2D upload for `X1+I`, `X2`, and `MINUSG`, refreshing `psi_cache` via stream-ordered D2D copy.
  - Exported `VESPAW$GPU_ADDPRODUCT_TINV` and added `PLANEWAVE$ADDPRODUCT_TINV` (with `ASSOCIATED`/`SIZE` guards on `THIS%MINUSG` and full CPU fallback).
  - Added non-aborting `WAVES_CHOLESKYORTHO_TRY` (falls back to `WAVES_ORTHO_Y_C` if not SPD) for `TINV.AND.NBH.NE.NB` and routed both branches of `WAVES_GRAMSCHMIDT` through `PLANEWAVE$ADDPRODUCT_TINV` (calling `VESPAW$GPU_PSI_INVALIDATE()` if `GSET%TSUPER` modifies `NGAMMA` on host).
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si216` (3 st):** `H2D+D2H` **`6,349.79 → 4,133.26 MiB` (`-34.9%`, H2D `-48.9%`)**; `T_host_gap` **`4.856 → 3.517 s` (`-27.6%`)**; `>50ms` gaps **`3,989.8 → 2,605.1 ms` (`-34.7%`)**; projected H100 wall **`8.091 → 6.709 s` (`-17.1%`)**; GB10 wall **`129.19 → 127.94 s` (`-1.25 s`, `-10.55 s` vs. `138.49 s` baseline)**; `|dE| = 7.35e-10 H`.
  - **`si64` (19 it):** `H2D+D2H` Path B **`842.69 → 642.03 MiB` (`-23.8%`, `-89.5%` vs. baseline)**, Path A **`772.30 → 571.65 MiB` (`-26.0%`, `-90.7%` vs. `6,114.0 MiB` baseline)**; avg wall **`29.113 → 29.090 s` (`-15.2%` vs. `34.30 s` baseline)**; `T_host_gap` Path B **`3.012 s`**, Path A **`2.718 s` (`-66.4%` vs. baseline)**; projected H100 wall Path B **`3.840 s`**, Path A **`3.660 s` (`-59.3%` vs. `9.002 s` baseline)**.
  - **Verification:** `compute-sanitizer --tool memcheck` **`6/6 PASS (0 errors)`** genuine SCF; **`21/21`** non-ASE default GPU PASS; **`5/5`** `VESPAW_GPU_FORCE=1` PASS; **`3/3`** 2-rank MPI `FORCE=1` PASS; `0.00e+00 H` parity on `si64`.

### 7.21 PR 22 (`pr22-opt-hpsi-cache-residency`) — `psi_cache` Residency Across `vpsi_kin`, `addpro`, and `addpro_pair`

- **Changes (`src/vespaw_gpu_backend.cu`):**
  - Updated `vespaw_gpu_vpsi_kin`, `vespaw_gpu_addpro`, and `vespaw_gpu_addpro_pair` to reuse `psi_cache_lookup`/`psi_cache_acquire` on input (replacing redundant H2D with D2D or zero-copy in-place updates) and keep `d_hpsi`/`d_opsi` cached (`dirty=0`, refreshed `hash`) after D2H sync rather than calling `psi_cache_invalidate_ptr`.
- **Verified GB10 & A100/H100 Proxy Deltas (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`):**
  - **`si216` (3 st):** `H2D` **`1,852.13 → 965.33 MiB` (`-886.80 MiB`, `-47.9%`!)**; `H2D+D2H` **`4,133.26 → 3,246.46 MiB` (`-21.5%`, `-48.9%` vs. PR 20)**; `T_host_gap` **`3.517 → 3.471 s`**, projected H100 wall **`6.709 → 6.647 s` (`-17.8%` vs. PR 20)**; GB10 wall **`127.94 → 127.86 s` (`-10.63 s` vs. `138.49 s` baseline)**.
  - **`si64` (19 it):** `H2D` Path B **`313.85 → 233.54 MiB` (`-25.6%`)**, Path A **`290.45 → 210.13 MiB` (`-27.7%`)**; `H2D+D2H` Path B **`642.03 → 561.71 MiB` (`-12.5%`, `-90.8%` vs. baseline)**, Path A **`571.65 → 491.33 MiB` (`-14.1%`, `-92.0%` vs. `6,114.0 MiB` baseline)**; `>50ms` gaps Path A **`1,484.8 → 1,229.1 ms` (`-17.2%`)**; avg wall **`29.080 s`**, projected H100 wall Path B **`3.813 s`**, Path A **`3.654 s` (`-59.4%` vs. `9.002 s` baseline)**.
  - **Verification:** `compute-sanitizer --tool memcheck` **`6/6 PASS (0 errors)`** genuine SCF; **`21/21`** non-ASE default GPU PASS; **`5/5`** `VESPAW_GPU_FORCE=1` PASS; **`3/3`** 2-rank MPI `FORCE=1` PASS; **`0.00e+00 H`** parity on both `si64` and `si216`.
