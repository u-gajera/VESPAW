# VESPAW Autonomous Optimization Log (A100 / H100-First, Developed on DGX Spark GB10)

Tracks every **KEPT** and **REVERTED** optimization iteration starting from `gpu-cuda-optimization` (`70a392d`, after Cycles 1–6, PRs #7–#9, and Physics Audit `P1–P20`).

Analytical **H100 projected wall time** formula:
`T_H100 = T_host_gap + (H2D + D2H MiB) / (50 * 1024) + (T_fft + T_custom) / 10 + T_gemm / 50`

---

## Baseline (`gpu-cuda-optimization` @ `70a392d`, `OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`)

- **`si64` (64 atoms, 19 SCF it, `nsys`):**
  - Wall: `34.88 s` (unprofiled `34.30 s`) | `TIMESTEP`: `31.59 s` | `DAV`: `27.31 s` | `POTENTIAL`: `1.06 s` | `W:SPHERE`: `0.88 s` | `W:FORCE`: `0.75 s` | `W:HPSI`: `0.66 s`
  - `T_gpu_kern`: `26.793 s` (`GEMM=23.550 s`, `FFT=2.356 s`, `Custom=0.887 s`), `6,307` kernel launches
  - `T_host_gap`: `8.087 s` (`7.580 s` inside GPU span; `89.8%` of projected H100 wall time)
  - Transfers: `H2D=3,925.3 MiB (1,505)`, `D2H=2,188.7 MiB (1,389)`, **`Total=6,114.0 MiB (2,894)`**, `D2D=218.1 MiB (7)`, `Memset=45,941.9 MiB (1,496)`
  - Syncs: `2,376` (`17.8 ms` API wait)
  - Projected H100 wall: **`9.002 s`**
  - CPU-only (`VESPAW_USE_GPU=0`): `142.74 s`
- **`si216` (216 atoms, 3 steps, GPU Auto):**
  - Wall: `138.49 s` | `TIMESTEP`: `85.99 s` | `DAV`: `78.80 s` | `WAVES_PROJECTIONS`: `2.63 s` | `W:FORCE`: `2.27 s` | `W:HPSI`: `1.91 s` | `W:EXPECT`: `5.9 s` CPU

---

## PR 10 — **KEPT** — `pr10-opt-skip-redundant-hpsi-proj`

- **Compare / Create PR URL:** https://github.com/u-gajera/VESPAW/compare/gpu-cuda-optimization...pr10-opt-skip-redundant-hpsi-proj?expand=1
- **Bottleneck & Hypothesis:**
  1. Immediately after `DAVIDSON$STATE_BY_BLOCK` / `RMM$STATE_BY_BLOCK` writes exact Rayleigh–Ritz eigenvalues into `THIS%EIGVAL` on the current `(RHO, DH, VTAU_W, NTBO, FOCK)`, `WAVES$ETOT` ran a full redundant `WAVES$HPSI` pass (`~1.5 GB` H2D/D2H on `si64`) followed by `NBH × WAVES_OVERLAP` (`W:EXPECT = 5.9 s` on `si216`) even though `THAMILTON=.FALSE.` and `WAVES$PROPAGATE` is a no-op for `DAV`/`RMM`/`CG`/`EDFT`.
  2. `DAVIDSON$STATE_BY_BLOCK` / `RMM$STATE_BY_BLOCK` recomputed `CG_PROJECTIONS(PSIU, PROJU)` (`40.16 MiB × 19 = 763 MiB` H2D on `si64`, `2.63 s` on `si216`) immediately after `WAVES$ETOT` had already computed `THIS%PROJ`. (Also fixed a latent stale-`THIS%PROJ` bug on moving-atom/moving-cell L-BFGS steps by gating `WAVES$PROJECTIONS('PSI0')` at `vespaw_waves1.f90:1866` on `TFIRST.OR.TATOMSMOVE.OR.TSTRESS`.)
  - **A100/H100 vs. GB10 impact:** Eliminates `2,178.7 MiB` (`-35.6%`) of PCIe H2D/D2H traffic, `208` kernel launches, and `0.313 s` of host gap on `si64` (plus `-2.56 s` inside `TIMESTEP` on `si216`), benefiting both discrete PCIe GPUs and CPU-only runs (`-6.6%` on `si64` CPU-only).
- **Files Changed:**
  - `src/vespaw_waves1.f90` (`TSKIPHPSI` in `WAVES$ETOT`, `HTBC_NEW` cleanup, `IF(TFIRST.OR.TATOMSMOVE.OR.TSTRESS)` guard on `WAVES$PROJECTIONS('PSI0')`)
  - `src/vespaw_cg.f90` (unpack `PROJU` directly from `THIS%PROJ` in `DAVIDSON$STATE_BY_BLOCK` & `RMM$STATE_BY_BLOCK`)
  - `doc/GPU_OPTIMIZATION.md`, `OPTIMIZATION_LOG.md`

### Before vs. After Table

| Metric | Baseline (`70a392d`) | PR 10 (`pr10-opt-skip-redundant-hpsi-proj`) | Delta |
|---|---:|---:|---:|
| **`si64` unprofiled wall (GPU Auto, 3-run avg)** | `34.30 s` | **`32.73 s`** (`32.65–32.80 s`) | **`-4.6%`** |
| **`si64` `nsys` wall (GPU Auto)** | `34.88 s` | **`33.55 s`** | **`-3.8%`** |
| **`si64` CPU-only wall (`VESPAW_USE_GPU=0`)** | `142.74 s` | **`133.26 s`** | **`-6.6%`** |
| **`si64` `T_gpu_kern` (GEMM / FFT / Custom)** | `26.793 s` (`23.550 / 2.356 / 0.887`) | **`25.776 s`** (`22.673 / 2.244 / 0.859`) | **`-3.8%`** |
| **`si64` `T_host_gap` (`Wall - T_gpu_kern`)** | `8.087 s` | **`7.774 s`** | **`-3.9%`** |
| **`si64` H2D + D2H bytes (calls)** | `6,114.0 MiB` (`2,894`) | **`3,935.3 MiB`** (`2,771`) | **`-35.6%` (`-2,178.7 MiB`)** |
| **`si64` H2D / D2H breakdown** | `3,925.3 / 2,188.7 MiB` | **`2,464.0 / 1,471.3 MiB`** | `-37.2% / -32.8%` |
| **`si64` Memset (calls)** | `45,941.9 MiB` (`1,496`) | **`43,876.4 MiB`** (`1,460`) | `-4.5%` |
| **`si64` Syncs / Kernel launches** | `2,376` / `6,307` | **`2,322` / `6,099`** | `-2.3%` / `-3.3%` |
| **`si64` Projected H100 wall** | `9.002 s` | **`8.615 s`** | **`-4.3%`** |
| **`si216` wall / `TIMESTEP` (3 steps, GPU Auto)** | `138.49 s` / `85.99 s` | **`135.23 s` / `83.43 s`** | **`-2.4%` / `-3.0%`** |
| **`si216` `W:EXPECT` / `WAVES_PROJECTIONS` / `W:HPSI`** | `5.9 s` / `2.63 s` / `1.91 s` | **Eliminated (`0 s`)** | **`-100%`** |

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new` (`exit 0`)
- [x] Full 20-case regression suite (default hybrid GPU): **`20/20 PASS`** (`19/20` first pass; `si_relax` fixed by refreshing `THIS%PROJ` on `TATOMSMOVE .OR. TSTRESS`, re-verified **`1/1 PASS`** with `ideal` vs `lbfgs_atoms` spread `0.0`)
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`5/5 PASS`** (`si8_gamma`, `si_soc`, `si_tscan`, `si_hybrid`, `si_forces`)
- [x] CPU vs. GPU Auto vs. `VESPAW_GPU_FORCE=1` parity on `si64`: **`0.00e+00 eV`** (`-6936.63019397 eV`), gap `0.690730 eV`, `Fmax = 0.00211350 eV/A`
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2`): **`3/3 PASS`** (`si8_gamma`, `si_hybrid`, `si_relax`)
- [x] `si216` parity: **`0.00e+00 eV`** (`-21296.76614310 eV`)

### Post-PR-10 Top Host-Gap Breakdown (`si64`, `7.774 s` total)
1. **`2,300.2 ms` (`19x`, avg `121.1 ms`):** `M2:0.84MB → M1:0.07MB` — `W:SPHERE` + `POTENTIAL` (`VOFRHO`) + `W:FORCE` between `WAVES_DENSITY` and `dav_begin` (**30% of host gap / ~27% of H100 wall!**)
2. **`952.8 ms` (`148x`, avg `6.4 ms`) + `570.0 ms` (`315x`, avg `1.8 ms`):** `M2:0.32MB → M1:0.32MB/0.16MB` — CPU `WAVES_HPROJ_ALL`/`WAVES_OPROJ_ALL` inside Davidson (`1.52 s` = **18% of H100 wall!**)
3. **`687.1 ms` (`9x`, avg `76.4 ms`):** `M1:20.08MB → K:Kernel2`
4. **`497.9 ms` (`296x`) + `477.5 ms` (`17x`):** host gaps before `cudaMemsetAsync` / `dav_finish`

---

## PR 11 — **KEPT** — `pr11-opt-fft-grid2g-no-memset`

- **Compare / Create PR URL:** https://github.com/u-gajera/VESPAW/compare/pr10-opt-skip-redundant-hpsi-proj...pr11-opt-fft-grid2g-no-memset?expand=1
- **Bottleneck & Hypothesis:**
  - Post-PR-10 `nsys` profiling of `si64` showed **`43,876.44 MiB` across `1,460` `cudaMemsetAsync` calls** (`227.16 ms`), nearly all zeroing 3D FFT scratch grids (`d_grid3d` / `d_rhor` / `d_r`) before uncoalesced scatter kernels (`kernel_scatter_idx3d`, `kernel_scatter_tsuper_mapped`, `kernel_scatter_grad3_idx3d`).
  - Cached inverse grid maps (`d_grid2g` and `d_grid2tsuper`, plus host `h_idx3d` for zero-D2H `tsuper` build) inside `GsetCacheEntry`, replacing all 12 `cudaMemsetAsync` + uncoalesced scatter pairs with single-pass coalesced fill kernels (`kernel_fill_grid3d_from_psi`, `kernel_fill_grid3d_tsuper`, `kernel_fill_grad3_grid3d`; 4-plane tiling on standard/`tsuper`, single `psi` load per 3 Cartesian directions for meta-GGA `grad3`).
  - **A100/H100 vs. GB10 impact:** Eliminates **99.96%** of `cudaMemsetAsync` volume (`-43.86 GiB` on `si64`), cuts `192` memset launches, reduces combined memset+fill GPU time by **`-13.6%` (`309.69 → 267.70 ms`)**, cuts `T_host_gap` by **`-4.8%` (`-373 ms`)**, and lowers projected H100 wall time by **`-4.1%`** while preserving bit-identical physics (`0.00e+00 eV`).
- **Files Changed:**
  - `src/vespaw_gpu_backend.cu` (`GsetCacheEntry`, `free_gset_entry`, `gset_cache_get`, `gset_ensure_tsuper`, 3 coalesced fill kernels replacing 3 scatter kernels, 12 call sites with `nrl == ge->nrl` fallback guards)
  - `doc/GPU_OPTIMIZATION.md`, `OPTIMIZATION_LOG.md`

### Before vs. After Table

| Metric | PR 10 (`04dbe9d`) | PR 11 (`pr11-opt-fft-grid2g-no-memset`) | Delta |
|---|---:|---:|---:|
| **`si64` unprofiled `si.prot` wall (GPU Auto)** | `32.90 s` (3-run pre-1866 `32.73 s`) | **`32.86 s`** (`32.77–32.92 s`; `FORCE=1`: `32.80 s`) | **`-0.1%`** |
| **`si64` `nsys` `si.prot` wall (GPU Auto)** | `33.55 s` | **`33.38 s`** | **`-0.5%`** |
| **`si64` `T_gpu_kern` (GEMM / FFT / Custom)** | `25.776 s` (`22.673 / 2.244 / 0.859`) | **`25.979 s`** (`22.689 / 2.244 / 1.046`) | `+0.8%` |
| **`si64` `cudaMemsetAsync` bytes (calls, time)** | `43,876.44 MiB` (`1,460`, `227.16 ms`) | **`16.63 MiB`** (`1,268`, `0.66 ms`) | **`-99.96%` bytes / `-99.7%` time** |
| **`si64` memset + scatter/fill GPU time** | `309.69 ms` (`227.16 + 82.53`) | **`267.70 ms`** (`0.66 + 267.04`) | **`-13.6%` (`-42.0 ms`)** |
| **`si64` `T_host_gap` (`Wall - T_gpu_kern`)** | `7.774 s` | **`7.401 s`** | **`-4.8%` (`-373 ms`)** |
| **`si64` GPU idle gap (`nsys` span)** | `7,319.6 ms` (`33.531 s`) | **`7,158.2 ms`** (`33.361 s`) | **`-2.2%` (`-161 ms`)** |
| **`si64` H2D + D2H bytes (calls)** | `3,935.3 MiB` (`2,771`) | `3,935.7 MiB` (`2,772`) | `+0.01%` (one-time `d_grid2g`) |
| **`si64` Syncs / Kernel launches** | `2,322` / `6,099` | `2,322` / `6,099` | `0%` |
| **`si64` Projected H100 wall** | `8.615 s` | **`8.261 s`** | **`-4.1%` (`-354 ms`)** |
| **`si216` wall / `TIMESTEP` (3 steps, GPU Auto)** | `135.23 s` / `83.43 s` | **`134.81 s`** / **`83.29 s`** | **`-0.3%` / `-0.2%`** |

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new` (`exit 0`, zero unused `kernel_scatter_*` remaining)
- [x] `compute-sanitizer --tool memcheck` (`VESPAW_GPU_FORCE=1`): **`0 errors`** on `si8_gamma` (`tsuper`), `si_tscan` (`grad3`/`vtau` + `FORCES=T STRESS=T`), `si_hybrid` (`fock`), and `si_soc` (`ndim=2`)
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`5/5 PASS`** (`si8_gamma`, `si_soc`, `si_tscan`, `si_hybrid`, `si_forces` energy diff `1.28e-11 Ha`, force diff `4.92e-11 Ha/bohr`)
- [x] Full non-ASE regression suite (default hybrid GPU): **`21/21 PASS`** (`21/23` total; `yaml_frontend`/`yaml_raw` require ASE)
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2`): **`3/3 PASS`** (`si8_gamma`, `si_hybrid`, `si_relax`)
- [x] CPU vs. GPU Auto vs. `VESPAW_GPU_FORCE=1` parity on `si64`: **`0.00e+00 eV`** (`-6936.63019397 eV`), gap `0.690730 eV`, `Fmax = 0.00211350 eV/A`; `si216`: **`0.00e+00 eV`** (`-21296.76614310 eV`)

---

## PR 12 — **KEPT** — `pr12-opt-gpu-dav-proj-residency`

- **Compare / Create PR URL:** https://github.com/u-gajera/VESPAW/compare/pr11-opt-fft-grid2g-no-memset...pr12-opt-gpu-dav-proj-residency?expand=1
- **Bottleneck & Hypothesis:**
  - Inside `TDAV_GPU` (`148` sweeps on `si64`), projector arrays (`PRB`, `PD`, `HPROJC`, `OPROJC`) bounced back to the CPU every sweep for `WAVES_HPROJ_ALL`, `WAVES_OPROJ_ALL`, `CG_PROJ_OVERLAP`, `CG_PROJ_CONTRACT`, and `DNORM0`, causing `~1.8 s` of host gap, `~900–1,000` extra `cudaStreamSynchronize`/`cudaEventSynchronize` stalls, and `~660 MiB` of per-sweep H2D+D2H transfers.
  - Added a persistent GPU-resident Davidson projector workspace (`d_prb`, `d_pd`, `d_pwork`, `d_hproj`, `d_oproj`, `d_dh_atom`, `d_do_atom`, `d_dnorm0`, plus atom metadata) in `(npro, nb)` column-major layout (real `double` when `g_real_wf && trealsub && DH/PROJ real`, else `cuDoubleComplex`), running `HPROJ`, `OPROJ`, `dav_projections_gpu`, `DNORM0`, full 2-pass Gram–Schmidt ortho (`IPASS=1,2`), and `RNORMC` asynchronously on GPU, plus fused `SUBBLK2+SUBBLK3` D2H (`vespaw_gpu_dav_subh_blocks`) and single-sync `vespaw_gpu_dav_finish_proj`.
  - **A100/H100 vs. GB10 impact:** Eliminates **`-1.496 s` (`-20.2%`)** of host gap, **`-1,708` (`-73.8%`)** total syncs (`EventSync` **`-97.6%`**), **`-657.9 MiB` (`-16.7%`, `-34.8%` calls)** H2D+D2H traffic, and **`-18.2%`** projected H100 wall time (`8.261 → 6.756 s`), while delivering **`-3.8%`** (`-1.26 s`) unprofiled wall speedup on GB10 `si64` and `-1.23 s` on `si216` (3 steps).
- **Files Changed:**
  - `src/vespaw_gpu_backend.cu` (persistent projector workspace in `DavWorkspace`, atom-op/dotdiag/gather kernels, `dav_vpsi_vtau_core` + `dav_pw_scalarproduct_dev` + `dav_add_proj_overlap_dev` + `dav_ortho_step_gpu` helpers, 8 new `vespaw_gpu_dav_*` entry points, updated `precond_compact` and `contract_ritz`)
  - `src/vespaw_gpu.f90` (`ISO_C_BINDING` interfaces, `PUBLIC` exports, and Fortran wrappers for the 8 new `VESPAW$GPU_DAV_*` routines)
  - `src/vespaw_cg.f90` (`TDAV_PROJ_GPU` fast path in `DAVIDSON_BLOCK_SWEEP` + `VESPAW$GPU_DAV_SUBH_BLOCKS` for both `TDAV_GPU` paths)
  - `doc/GPU_OPTIMIZATION.md`, `OPTIMIZATION_LOG.md`

### Before vs. After Table

| Metric | PR 11 (`26840f2`) | PR 12 (`pr12-opt-gpu-dav-proj-residency`) | Delta (vs. Baseline `70a392d`) |
|---|---:|---:|---:|
| **`si64` unprofiled `si.prot` wall (3-run avg)** | `32.86 s` | **`31.60 s`** (`31.53–31.69 s`; `FORCE=1`: `31.59 s`) | **`-3.8%`** (`-7.9%` vs. `34.30 s`) |
| **`si64` `DAV` (`.prot`)** | `26.59 s` | **`25.55 s`** | **`-3.9%`** |
| **`si64` `nsys` `si.prot` wall** | `33.38 s` | **`32.05 s`** | **`-4.0%`** (`-8.1%` vs. `34.88 s`) |
| **`si64` `T_gpu_kern` (GEMM / FFT / Custom)** | `25.979 s` (`22.689 / 2.244 / 1.046`) | `26.145 s` (`22.847 / 2.242 / 1.056`) | `+0.6%` |
| **`si64` `T_host_gap` (`Wall - T_gpu_kern`)** | `7.401 s` | **`5.905 s`** | **`-20.2%`** (`-27.0%` vs. `8.087 s`) |
| **`si64` GPU idle gap (`nsys` span)** | `7,158.2 ms` (`33.361 s`) | **`5,707.4 ms`** (`32.031 s`) | **`-20.3%`** (`-1,450.8 ms`) |
| **`si64` H2D + D2H bytes (calls)** | `3,935.7 MiB` (`2,772`) | **`3,277.8 MiB`** (`1,806`) | **`-16.7%` bytes / `-34.8%` calls** (`-46.4%` vs. `6,114.0 MiB`) |
| **`si64` H2D / D2H breakdown** | `2,464.4 / 1,471.3 MiB` | **`2,143.4 / 1,134.4 MiB`** | `-13.0% / -22.9%` |
| **`si64` `StreamSync` / `EventSync` / Total** | `1,352` / `962` / `2,314` | **`583`** / **`23`** / **`606`** | **`-56.9%` / `-97.6%` / `-73.8%`** |
| **`si64` `cudaMemsetAsync` bytes** | `16.63 MiB` | `17.73 MiB` | (99.96% eliminated in PR 11) |
| **`si64` Projected H100 wall** | `8.261 s` | **`6.756 s`** | **`-18.2%`** (`-24.9%` vs. `9.002 s`) |
| **`si216` wall / `TIMESTEP` / `DAV` (3 steps)** | `134.81 s` / `83.29 s` / `76.99 s` | **`133.58 s`** / **`82.43 s`** / **`76.27 s`** | **`-0.9%` / `-1.0%` / `-0.9%`** |

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new` (`exit 0`)
- [x] `compute-sanitizer --tool memcheck` (`VESPAW_GPU_FORCE=1`): **`0 errors`** on `si8_gamma` (`proj_is_real=1`, `tsuper=1`), `si_pbe` (`proj_is_real=0`), `si_tscan` (`proj_is_real=0`, `vtau`), and `si_soc` (`ndim=2` fallback)
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`6/6 PASS`** (`si8_gamma`, `si_pbe`, `si_forces` E diff `1.28e-11 Ha`, F diff `4.92e-11 Ha/bohr`, `si_tscan`, `si_soc`, `si_hybrid`)
- [x] Full non-ASE regression suite (default hybrid GPU): **`21/21 PASS`** (`21/23` total; `yaml_frontend`/`yaml_raw` require ASE)
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2`): **`3/3 PASS`** (`si8_gamma`, `si_hybrid`, `si_relax`)
- [x] CPU vs. GPU Auto vs. `VESPAW_GPU_FORCE=1` parity on `si64`: **`0.00e+00 eV`** (`-6936.63019397 eV`, gap `0.690730 eV`, `Fmax = 0.00211350 eV/A`); `si216`: **`0.00e+00 eV`** (`-21296.76614310 eV`)

### Post-PR-12 Top Host-Gap Breakdown (`si64`, `5.905 s` total)
1. **`2,231.2 ms` (`19x`, avg `117.43 ms`):** `M2:0.84MB → M1:0.07MB` — `W:SPHERE` + `POTENTIAL` (`VOFRHO`) + `W:FORCE` between `WAVES_DENSITY` and `dav_begin` (**33% of projected H100 wall!**)
2. **`678.6 ms` (`9x`, avg `75.40 ms`):** `M1:20.08MB → Kernel2`
3. **`653.7 ms` (`148x`, avg `4.42 ms`):** `M2:0.32MB → M1:0.32MB` — CPU `SUBH` `288×288` `CG_DIAGC8` + `3× CG_MATMUL_C8` (`min_eig=640` on GB10; A100/H100 already offloads `288×288` via `min_eig=192`)
4. **`363.7 ms` (`17x`, avg `21.39 ms`):** `dav_finish_proj` → `CG_PACKSUPER` (CPU) → `WAVES_DENSITY` (`40+20 MiB` round-trip)
5. **`268.7 ms` (`151x`) + `219.9 ms` (`480x`) + `153.8 ms` (`148x`):** `dav_residual_norm_proj`, `kernel_dav_apply_atom_op → Kernel2` launch gap, and `GMAT` `144×144` CPU `CG_DIAGC8`

---

## PR 13 — **KEPT** — `pr13-opt-gpu-superpack-psi-residency`

- **Compare / Create PR URL:** https://github.com/u-gajera/VESPAW/compare/pr12-opt-gpu-dav-proj-residency...pr13-opt-gpu-superpack-psi-residency?expand=1
- **Bottleneck & Hypothesis:**
  1. On time-reversal-invariant packed super-wavefunction k-points (`NB != NBH`, e.g., `si64`/`si128`/`si216` Gamma), Davidson unpacked `THIS%PSI0` on CPU (`CG_UNPACKSUPER`), uploaded the doubled array (`40.16 MiB` on `si64`), downloaded `40.16 MiB` after the sweep, repacked on CPU (`CG_PACKSUPER`), and re-uploaded `20.08 MiB` for `WAVES_DENSITY`/`WAVES_FORCE`.
  2. Added a 4-slot LRU content-hashed GPU PSI cache (`g_psi_cache`, capped at `<= 512 MiB` and `<= g_vram_free_init/8`), GPU `kernel_dav_unpacksuper` / `kernel_dav_packsuper`, `vespaw_gpu_dav_begin_packed` / `vespaw_gpu_dav_finish_packed`, and explicit `VESPAW$GPU_PSI_INVALIDATE()` on all host `THIS%PSI0` writes.
  3. **Correctness bug caught & fixed during verification:** `si_relax` (`lbfgs_cell` / `lbfgs_stress`) failed under `VESPAW_GPU_FORCE=1` on Geometry #2 because full-sphere `TINV` k-points (`TINV=.TRUE., TSUPER=.FALSE.`) can accumulate anti-Hermitian roundoff noise under `g_real_wf=1` (discarding `Im(<PB|O|D>)` and `Im(<P|D>)`), creating spurious PAW ghost states (`-22 eV`). Restored `g_real_wf=TREALSUB` (keeping full 2× real `cublasDgemm` speed on `si64`/`si128`/`si216`) and enforced exact `G/-G` Hermitian symmetry on full-sphere `TINV` k-points via `kernel_dav_precond_apply`, race-free `kernel_symmetrize_tinv_inplace` (`vespaw_gpu_dav_ortho_and_rnorm`, `vespaw_gpu_dav_subtract`, `vespaw_gpu_dav_contract_ritz`), and CPU fallback `CG_SYMMETRIZE_TINV`. Also fixed 4 async H2D staging / stride-safety defects in `src/vespaw_gpu_backend.cu` (`dav_contract_ritz`, `dav_hpsi`, `pot_cache_get` shadow buffer + eviction sync, `vespaw_gpu_zgemm` leading-dimension guard).
  - **A100/H100 vs. GB10 impact:** Eliminates **`-1,887.4 MiB` (`-57.6%`)** of PCIe H2D+D2H transfer volume (`-77.3%` vs. baseline!), cuts `T_host_gap` by **`-8.3%`** (`-33.0%` vs. baseline), reduces projected H100 wall by **`-7.8%`** (`-30.8%` vs. baseline), and cuts `si216` peak host RSS by **`-416.5 MiB` (`-17.1%`)**.
- **Files Changed:**
  - `src/vespaw_gpu_backend.cu` (`g_psi_cache`, `d_minusg`, `kernel_dav_unpacksuper`, `kernel_dav_packsuper`, `vespaw_gpu_dav_begin_packed`, `vespaw_gpu_dav_finish_packed`, `vespaw_gpu_psi_cache_invalidate`, `kernel_symmetrize_tinv_inplace`, fused `G/-G` symmetrization in `kernel_dav_precond_apply`, async H2D staging + `pot_cache_get` + `vespaw_gpu_zgemm` guards)
  - `src/vespaw_gpu.f90` (`VESPAW$GPU_PSI_INVALIDATE`, `VESPAW$GPU_DAV_BEGIN_PACKED`, `VESPAW$GPU_DAV_FINISH_PACKED`)
  - `src/vespaw_fft.f90` (`PLANEWAVE$GPU_DAV_BEGIN_PACKED_TRY`)
  - `src/vespaw_cg.f90` (`TPACKED_FAST` in `DAVIDSON$STATE_BY_BLOCK`, `NBH_IN` in `DAVIDSON_BLOCK_SWEEP`, `CG_SYMMETRIZE_TINV` on CPU/hybrid full-sphere `TINV` paths, `VESPAW$GPU_PSI_INVALIDATE()` on host writes)
  - `src/vespaw_waves1.f90`, `src/vespaw_waves2.f90` (`VESPAW$GPU_PSI_INVALIDATE()` on host `THIS%PSI0` writes)
  - `doc/GPU_OPTIMIZATION.md`, `OPTIMIZATION_LOG.md`

### Before vs. After Table

| Metric | PR 12 (`a059b9d`) | PR 13 (`pr13-opt-gpu-superpack-psi-residency`) | Delta (vs. Baseline `70a392d`) |
|---|---:|---:|---:|
| **`si64` unprofiled `si.prot` wall (3-run avg)** | `31.60 s` | **`31.24 s`** pre-sym / **`31.48 s`** post-sym (`31.37–31.60 s`) | **`-0.4%` to `-1.1%`** (`-8.2%` to `-8.9%` vs. `34.30 s`) |
| **`si64` `DAV` (`.prot`)** | `25.55 s` | **`25.22 s`** pre-sym / **`25.44 s`** post-sym | `-0.4%` to `-1.3%` |
| **`si64` `nsys` `si.prot` wall** | `32.05 s` | **`31.57 s`** | **`-1.5%`** (`-9.5%` vs. `34.88 s`) |
| **`si64` `T_gpu_kern` (GEMM / FFT / Custom)** | `26.145 s` (`22.847 / 2.242 / 1.056`) | `26.155 s` (`22.847 / 2.244 / 1.064`) | `+0.04%` |
| **`si64` `T_host_gap` (`Wall - T_gpu_kern`)** | `5.905 s` | **`5.415 s`** | **`-8.3%`** (`-33.0%` vs. `8.087 s`) |
| **`si64` H2D + D2H bytes (calls)** | `3,277.8 MiB` (`1,806`) | **`1,390.4 MiB`** (`1,751`) | **`-57.6%`** (`-77.3%` vs. `6,114.0 MiB`) |
| **`si64` H2D / D2H breakdown** | `2,143.4 / 1,134.4 MiB` | **`637.5 / 752.9 MiB`** | **`-70.3%` / `-33.6%`** |
| **`si64` `StreamSync` / `EventSync` / `DeviceSync`** | `583` / `23` / `—` | **`583` / `23` / `8`** | (unchanged from PR 12) |
| **`si64` `cudaMemsetAsync` bytes** | `17.73 MiB` | `17.73 MiB` | (99.96% eliminated in PR 11) |
| **`si64` Projected H100 wall** | `6.756 s` | **`6.230 s`** | **`-7.8%`** (`-30.8%` vs. `9.002 s`) |
| **`si216` wall / `TIMESTEP` / `DAV` (3 steps)** | `133.58 s` / `82.43 s` / `76.27 s` | **`133.02 s`** / **`82.06 s`** / **`75.89 s`** | **`-0.4%` / `-0.4%` / `-0.5%`** |
| **`si216` Peak RSS** | `2,432,280 KB` | **`2,005,780 KB`** | **`-17.1%` (`-416.5 MiB`)** |

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new` (`exit 0`)
- [x] `compute-sanitizer --tool memcheck` (`VESPAW_GPU_FORCE=1`): **`5/5 PASS (0 errors)`** on `si8_gamma`, `si_tscan`, `si_soc`, `si_stress19` (`E = -216.80120592 eV`), and `si64`
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`7/7 PASS`** (`si_relax` 1/1 in `5m16s`, `ideal 17 it`, `lbfgs_atoms 42 it`, `lbfgs_cell 72 it`, `lbfgs_stress 50 it`, spread `0`; `si8_gamma`, `si_pbe`, `si_forces` E diff `1.28e-11 Ha` / F diff `4.92e-11 Ha/bohr`, `si_tscan`, `si_soc`, `si_hybrid` spread `0`)
- [x] Full non-ASE regression suite (default hybrid GPU): **`21/21 PASS`** (`21/23` total; `yaml_frontend`/`yaml_raw` require ASE)
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2`): **`3/3 PASS`** (`si8_gamma`, `si_hybrid`, `si_relax`)
- [x] CPU vs. GPU Auto parity on `si64`: **`0.00e+00 eV`** (`-6936.63019397 eV`, gap `0.690730 eV`, `Fmax = 0.00211350 eV/A`); `si216`: **`0.00e+00 eV`** (`-21296.76614310 eV`)

### Post-PR-13 Top Remaining A100/H100 Bottlenecks (`si64`, `T_host_gap = 5.415 s`, `T_H100 = 6.230 s`)
1. **`2,153.0 ms` (`19x`, avg `113.3 ms`):** Inter-step CPU `POTENTIAL` (`VOFRHO: HARTREE`), `W:SPHERE`, `W:DENMAT`, `W:FORCE` (**~35% of projected H100 wall**)
2. **`690.8 ms` (`9x`):** First-step CUDA/cuBLAS JIT init + step-1 setup
3. **`641.7 ms` (`148x`):** CPU `SUBH` `288×288` `CG_DIAGC8` + `3× CG_MATMUL_C8` (`min_eig=640` on GB10; A100/H100 already offloads `288×288`)
4. **`D2H 20.080 MiB × 27 = 542.15 MiB (124.34 ms)` vs. `H2D 20.080 MiB × 24 = 481.91 MiB (8.65 ms)`:** Pageable host staging on remaining `20 MiB` D2H copies
5. **Hardcoded `TTEST=.TRUE.` / `LMTO_LOCNATORB()` in `src/vespaw_lmto.f90:4583`, GPU `RMM_DIIS_BLOCK_SWEEP`, and Step 4.1 multi-GPU single-Gamma CUDA-aware MPI (`MPE$TRANSPOSE_DEVC8`, `MPE$COMBINE_DEVC8`)**

---

## PR 14 — KEPT & PUSHED — `pr14-opt-gpu-vofrho-hartree`
- **Compare URL:** `https://github.com/u-gajera/VESPAW/compare/pr13-opt-gpu-superpack-psi-residency...pr14-opt-gpu-vofrho-hartree?expand=1`
- **Bottleneck & Hypothesis (A100/H100-first):**
  - Inside `POTENTIAL` (`1.03 s` wall / `7.8 s` CPU on `si64`; `2.0 s` CPU on 3-step `si216`), `VOFRHO: HARTREE` (`POTENTIAL_HARTREE`) scaled **$O(N^2)$** (`NAT * NGL * LMRX`), recomputing `PLANEWAVE_STRUCTUREFACTOR` twice per SCF step on CPU (`4.9 s` CPU on `si64`, `1.6 s` CPU on `si216`). `VOFRHO: XC-POTENTIAL`, `POTENTIAL_ADDCORE`, and `POTENTIAL_FPSCORE` also ran serially over `NNR`/`NAT`.
  - Swapping the `IAT`/`LM` sums in `POTENTIAL_HARTREE` reduces Loop 1 (`RHO2`, `POT`) and Loop 2 (`VQLM`, `FORCE`) to real-valued `cublasDgemm` calls plus fused GPU kernels with cached/tiled structure factors `E(ig, iat)` (bounded at `256 MiB` default, `VESPAW_GPU_HARTREE_E_MB` override; automatically tiles `si216` and 400–800+ atom cells). Parallelizing `POTENTIAL_XC` (`IR=1` serial for lazy `DFT` init), `POTENTIAL_ADDCORE`, and `POTENTIAL_FPSCORE` with lowercase `!$omp` further trims the host floor.
- **Files Changed:**
  - `src/vespaw_gpu_backend.h`, `src/vespaw_gpu_backend.cu` (`HartreeWorkspace`, `vespaw_gpu_hartree`, cached-`E` / tiled-`E` modes, 7 CUDA kernels, `clear_hartree_cache`, `free_hartree_workspace`, `dav_sync_pending_pinned()` before shared pinned staging)
  - `src/vespaw_gpu.f90` (`VESPAW$GPU_HARTREE` binding & wrapper)
  - `src/vespaw_potential.f90` (wire `VESPAW$GPU_HARTREE` when `.NOT.TDIPOLE.AND..NOT.TSTRESS`, invalidate GPU caches in `POTENTIAL_UPDATE`, lowercase `!$omp` in `POTENTIAL_XC`, `POTENTIAL_ADDCORE`, `POTENTIAL_FPSCORE`)
  - `doc/GPU_OPTIMIZATION.md`, `OPTIMIZATION_LOG.md`

### Before vs. After Table

| Metric | PR 13 (`8eb6d6e`) | PR 14 (`pr14-opt-gpu-vofrho-hartree`) | Delta (vs. Baseline `70a392d`) |
|---|---:|---:|---:|
| **`si64` unprofiled `si.prot` wall (3-run avg)** | `31.48 s` (`31.37–31.60`) | **`30.84 s`** (`30.64–30.98`) | **`-2.0%`** (**`-10.1%`** vs. `34.30 s`) |
| **`si64` `POTENTIAL` wall (`.prot`)** | `1.03 s` (`3.6%`) | **`< 0.56 s` (`< 2%`, hidden)** | **`> -45%`** |
| **`si64` `VOFRHO: HARTREE` CPU (`.log`)** | `4.9 s` | **`0.6 s`** (`6.55 ms` GPU total!) | **`-87.8%`** |
| **`si64` `>50ms` inter-step gaps (`nsys`)** | `3,247.5 ms` (`24x`) | **`2,604.5 ms`** (`24x`) | **`-19.8%`** (`-643.0 ms`) |
| **`si64` `nsys` `si.prot` wall / runtime span** | `31.57 s` / `32.900 s`* | **`31.42 s` / `32.752 s`** | `-0.5%` (`-9.9%` vs. `34.88 s`) |
| **`si64` `T_gpu_kern` (GEMM / FFT / Custom)** | `26.155 s`* (`22.848 / 2.244 / 1.063`) | `26.444 s` (`22.903 / 2.245 / 1.295`) | includes `+210 ms` `kernel_symmetrize_tinv_inplace`* |
| **`si64` `T_host_gap` (`Wall - T_gpu_kern`)** | `5.415 s`* | **`4.976 s`** | **`-8.1%`** (**`-38.5%`** vs. `8.087 s`) |
| **`si64` H2D + D2H bytes (calls)** | `1,390.4 MiB` (`1,751`) | `1,412.7 MiB` (`1,895`) | `+1.6%` (`-76.9%` vs. `6,114.0 MiB`) |
| **`si64` `StreamSync` / `EventSync` / `DeviceSync`** | `583` / `23` / `8` | `623` / `23` / `8` (`654` total) | `+40` (`~2/step` Hartree) |
| **`si64` `cudaMemsetAsync` bytes** | `17.73 MiB` | `25.47 MiB` | (`99.94%` eliminated vs. baseline) |
| **`si64` Projected H100 wall** | `6.230 s`* | **`5.816 s`** | **`-6.6%`** (**`-35.4%`** vs. `9.002 s`) |
| **`si216` wall / `TIMESTEP` (3 steps, tiled-`E`)** | `133.02 s` / `82.06 s` | **`132.92 s` / `81.98 s`** | `-0.1%` |
| **`si216` `POTENTIAL` / `VOFRHO: HARTREE` CPU** | `2.0 s` / `1.6 s` | **`0.4 s` / `0.0 s`** | **`-80.0%` / `-100%`** |
| **`si216` Peak RSS** | `2,005,780 KB` | **`1,975,380 KB`** | **`-1.5%`** (`-18.8%` vs. PR 12) |

*\*Note: `si64_pr13.sqlite` was captured before PR 13's `postfix2` (`kernel_symmetrize_tinv_inplace`, `627x / 210.0 ms` in `si64_pr14.sqlite`). The unprofiled `si64` 3-run avg (`31.48 s → 30.84 s`, `-2.0%`) is strictly post-sym vs. post-sym.*

### Dual Gate Evaluation
- **KEPT:** Passes **both** halves: `-2.0%` net GB10 wall speedup (`31.48 → 30.84 s`), `-19.8%` reduction in `>50ms` inter-step host gaps (`-643.0 ms`), `-87.8%` `VOFRHO: HARTREE` CPU (`6.55 ms` total GPU time across 19 SCF steps), and `-80%` `si216` `POTENTIAL` CPU in tiled-`E` mode.

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new` (`exit 0`)
- [x] `si64` parity (CPU vs. GPU cached-`E` vs. GPU tiled-`E` with `VESPAW_GPU_HARTREE_E_MB=16`): **`|dE| = 0.00e+00 H`, `|dgap| = 0.00e+00 eV`, `max|dF| = 0.00e+00 eV/A`**
- [x] `si216` parity (tiled-`E` vs. PR 13): **`|dE| = 0.00e+00 H`**
- [x] `compute-sanitizer --tool memcheck` (`VESPAW_GPU_FORCE=1`): **`6/6 PASS (0 errors)`** (`si64_cached`, `si64_tiled`, `si8_gamma`, `si_soc`, `si_stress19`, `si_tscan`)
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`8/8 PASS`** (`si8_gamma`, `si_pbe`, `si_forces` E diff `1.28e-11 Ha` / F diff `4.92e-11 Ha/bohr`, `si_tscan`, `si_soc`, `si_hybrid`, `h2o_dipole`, `si_relax`)
- [x] Bare-shell CPU (threads unset, `VESPAW_USE_GPU=0`): **`3/3 PASS`** (`si8_gamma`, `si_pbe`, `si_forces`)
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2 VESPAW_GPU_FORCE=1`): **`4/4 PASS`** (`si8_gamma`, `si_forces`, `si_hybrid`, `si_relax`)
- [x] Full default GPU regression suite (`VESPAW_USE_GPU=1`): **`21/21` non-ASE PASS** (`21/23` total; `yaml_frontend`/`yaml_raw` require ASE)

### Post-PR-14 Top Remaining A100/H100 Bottlenecks (`si64`, `T_host_gap = 4.976 s`, `T_H100 = 5.816 s`)
1. **`H2D+D2H` `51x 20.08 MiB` (`1,024 MiB`, `D2H 124.3 ms` pageable!)**: Keep `PSI0` GPU-resident across `DAV -> WAVES_DENSITY -> WAVES$FORCE` and stage remaining D2H copies through pinned host memory.
2. **Inter-step CPU remaining (`2,604.5 ms` `>50ms` gaps)**: `W:SPHERE` (`0.93 s` wall / `9.2 s` CPU), `W:FORCE` (`0.72 s` wall on `si64`, `2.30 s` on `si216`), `VOFRHO: PAIRP`, `VOFRHO: XC-POTENTIAL`, and `PLANEWAVE__SUPFFT` on the density grid.
3. **`kernel_symmetrize_tinv_inplace` (`627x / 210.0 ms` on `si64`)**: Fuse or elide redundant `G/-G` symmetrization passes where inputs are already Hermitian-symmetric.
4. **Hardcoded `TTEST=.TRUE.` / `LMTO_LOCNATORB()` in `src/vespaw_lmto.f90:4583`, GPU `RMM_DIIS_BLOCK_SWEEP`, and Step 4.1 multi-GPU single-Gamma CUDA-aware MPI (`MPE$TRANSPOSE_DEVC8`, `MPE$COMBINE_DEVC8`).**


---

## PR 15 — KEPT & PUSHED — `pr15-opt-gpu-dav-subspace-pipeline`
- **Compare URL:** `https://github.com/u-gajera/VESPAW/compare/pr14-opt-gpu-vofrho-hartree...pr15-opt-gpu-dav-subspace-pipeline?expand=1`
- **Bottleneck & Hypothesis (A100/H100-first):**
  - Intra-Davidson CPU stalls dominated `si64_pr14.sqlite` (`1,744.6 ms` across 152 sweeps, ~30% of projected H100 wall): every sweep performed 2 pageable complex D2H + sync stalls (`RNORMC/DNORM0`, `SUBBLK2/3`), `4x CG_MATMUL_C8` + `CG_DIAGC8` in Fortran with per-sweep `ALLOCATE`/`REAL`/`CMPLX` overhead, and `T1C/T2C` H2D.
  - `LIB_LAPACK_DSYEV` (`src/vespaw_library.f90:2275`) never offloaded real symmetric eigensolves to `cusolverDnDsyevd`, even on `si216` (`NTOT = 944 >= 640`) or 500-atom H100 cells (`NTOT = 4096`).
  - `kernel_symmetrize_tinv_inplace` (`627x / 210.0 ms` on `si64`) launched separately on buffer pairs with 50% divergent threads (`if (ig > mg) return;`).
  - **Fix:** Fused `vespaw_gpu_dav_subspace_step` overlaps CPU `GMAT` canonical orthogonalization behind GPU `SUBBLK2+SUBBLK3` via `cudaEvent`, using Path A (100% GPU-resident `SUBH` + `cusolverDnDsyevd` + device-side Ritz contraction when `2*NACT >= g_min_eig_n` or `VESPAW_GPU_FORCE=1`, active on `si64+` for A100/H100 and `si216+` for GB10) and Path B (overlapped direct real `dgemm_`/`dsyevd_` + pinned async `T1/T2` H2D), plus `vespaw_gpu_dsyevd` in `LIB_LAPACK_DSYEV` and compact `TINV` pair lists + fused `kernel_symmetrize_tinv_pair_inplace`.
- **Files Changed:**
  - `src/vespaw_gpu_backend.h`, `src/vespaw_gpu_backend.cu` (`vespaw_gpu_dsyevd`, `vespaw_gpu_dav_subspace_step`, `dav_contract_ritz_dev_r8`, compact `TINV` pair cache in `GsetCacheEntry`, `kernel_symmetrize_tinv_pair_inplace`, `kernel_dav_init_subh_diag`, `kernel_dav_symmetrize_subh_br`, persistent host scratch & events)
  - `src/vespaw_gpu.f90` (`VESPAW$GPU_DSYEVD`, `VESPAW$GPU_DAV_SUBSPACE_STEP`)
  - `src/vespaw_library.f90` (`LIB_LAPACK_DSYEV` GPU dispatch)
  - `src/vespaw_cg.f90` (wire `VESPAW$GPU_DAV_SUBSPACE_STEP` inside `IF(TDAV_PROJ_GPU)`)
  - `doc/GPU_OPTIMIZATION.md`, `OPTIMIZATION_LOG.md`

### Before vs. After Table

| Metric | PR 14 (`109046c`) | PR 15 Path B (default) | PR 15 Path A (`MIN_EIG=256`) | Delta vs. PR 14 (vs. Baseline `70a392d`) |
|---|---:|---:|---:|---:|
| **`si64` unprofiled `si.prot` wall (3-run avg)** | `30.84 s` | **`29.92 s`** (`29.90–29.95`) | `30.77 s` (`FORCE=1`) | **`-3.0%`** (**`-12.8%`** vs. `34.30 s`) |
| **`si64` `DAV` (`.prot`)** | `25.41 s` | **`24.80 s`** | `25.71 s` (`nsys`) | **`-2.4%`** |
| **`si64` `nsys` `si.prot` wall / span** | `31.42 s` / `32.752 s` | **`30.34 s` / `31.665 s`** | `31.37 s` / `32.696 s` | **`-3.4%`** (**`-13.0%`** vs. `34.88 s`) |
| **`si64` `T_host_gap` (`Wall - T_gpu_kern`)** | `4.976 s` | **`3.893 s`** | **`3.641 s`** | **`-21.8%` / `-26.8%`** (**`-51.9%` / `-55.0%`**) |
| **`si64` `1–50 ms` intra-Davidson gaps** | `1,843.2 ms` | **`1,181.2 ms`** | **`791.4 ms`** | **`-35.9%` / `-57.1%`** |
| **`si64` `<= 1 ms` launch/sync gaps** | `359.7 ms` | **`215.8 ms`** | `341.8 ms` | **`-40.0%`** |
| **`si64` `cudaStreamSynchronize` count** | `623` | **`320`** | `469` | **`-48.6%`** (`EventSync` `23 → 479`) |
| **`si64` H2D + D2H bytes** | `1,412.7 MiB` | **`1,341.4 MiB`** | **`1,271.0 MiB`** | **`-5.0%` / `-10.0%`** (**`-78.1%` / `-79.2%`**) |
| **`si64` GPU kernel launches** | `9,574` | **`8,814`** | `21,926` (`cusolver`) | **`-7.9%`** |
| **`si64` `TINV` sym launches / time** | `627x` / `210.0 ms` | **`323x`** / `227.0 ms` | **`323x`** / `227.7 ms` | **`-48.5%` launches** |
| **`si64` Projected H100 wall** | `5.816 s` | **`4.732 s`** | **`4.594 s`** | **`-18.6%` / `-21.0%`** (**`-47.4%` / `-49.0%`**) |
| **`si216` wall / Peak RSS (3 steps, Path A)** | `132.92 s` / `1,975,380 KB` | `—` | **`132.90 s` / `1,960,392 KB`** | **`-0.8%` RSS** (`|dE|=0.00e+00 H`) |

### Dual Gate Evaluation
- **KEPT:** Decisively passes **both** halves: **`-3.0%`** GB10 net wall speedup (`30.84 → 29.92 s`, breaking 30 s!), **`-21.8%` / `-26.8%`** `T_host_gap`, **`-48.6%`** `cudaStreamSynchronize`, **`-35.9%` / `-57.1%`** intra-Davidson gaps, and **`-18.6%` / `-21.0%`** projected H100 wall (`-49.0%` vs. baseline!).

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new` (`exit 0`)
- [x] `si64` parity (CPU vs. Path B vs. Path A `VESPAW_GPU_FORCE=1`): **`|dE| = 0.00e+00 H`, `|dgap| = 0.00e+00 eV`, `max|dF| = 0.00e+00 eV/A`**
- [x] `si216` parity (Path A vs. PR 14): **`|dE| = 0.00e+00 H`**
- [x] `compute-sanitizer --tool memcheck`: **`6/6 PASS (0 errors)`** (`si64_pathB`, `si64_pathA`, `si8_gamma`, `si_soc`, `si_stress19`, `si_tscan`)
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`7/7 PASS`** (`si8_gamma`, `si_pbe`, `si_forces`, `si_tscan`, `si_soc`, `si_hybrid`, `si_relax`)
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2 VESPAW_GPU_FORCE=1`): **`1/1 PASS`** (`si_relax`)
- [x] Full default GPU regression suite (`VESPAW_USE_GPU=1`): **`21/21` non-ASE PASS** (`21/23` total; `yaml_frontend`/`yaml_raw` require ASE)

### Post-PR-15 Top Remaining A100/H100 Bottlenecks (`si64`, `T_host_gap = 3.893 s` Path B / `3.641 s` Path A, `T_H100 = 4.732 s` / `4.594 s`)
1. **`2,449.4 ms` `>50ms` inter-step gaps (~53% of projected H100 wall!):** `W:SPHERE` (`0.91 s` wall / `9.2 s` CPU), `W:FORCE` (`0.71 s` wall on `si64`, `2.30 s` on `si216`), `VOFRHO: PAIRP`, `VOFRHO: XC-POTENTIAL`, and `PLANEWAVE__SUPFFT` on the density grid.
2. **`H2D+D2H` `51x 20.08 MiB` (`1,024 MiB`, `D2H 129.65 ms` pageable!)**: Keep `PSI0` GPU-resident across `DAV -> WAVES_DENSITY -> WAVES$FORCE` and stage remaining D2H copies through pinned host memory.
3. **`kernel_symmetrize_tinv_pair_inplace` (`323x / 227.0 ms` on `si64`):** Memory-bandwidth bound on GB10 due to indirect `ig1`/`ig2` gathers; check whether `G/-G` symmetrization can be fused into `cublas`/precond or skipped when `d_minusg` inputs are already symmetric.
4. **Hardcoded `TTEST=.TRUE.` / `LMTO_LOCNATORB()` in `src/vespaw_lmto.f90:4583`, GPU `RMM_DIIS_BLOCK_SWEEP`, and Step 4.1 multi-GPU single-Gamma CUDA-aware MPI (`MPE$TRANSPOSE_DEVC8`, `MPE$COMBINE_DEVC8`).**


---

## PR 16 — KEPT & PUSHED — `pr16-opt-gpu-psi-residency-and-ekin`
- **Compare URL:** `https://github.com/u-gajera/VESPAW/compare/pr15-opt-gpu-dav-subspace-pipeline...pr16-opt-gpu-psi-residency-and-ekin?expand=1`
- **Bottleneck & Hypothesis (A100/H100-first):**
  - After PR 15, `si64` still performed `51x 20.08 MiB` (`~1,024 MiB`) of pageable `PSI0` H2D/D2H transfers per run across `DAV -> WAVES_EKIN -> WAVES_DENSITY -> WAVES$FORCE -> WAVES$SWITCH -> next DAV`.
  - Two root causes drove those transfers: (1) `vespaw_gpu_dav_finish_packed` eagerly copied `PSI0` back to host on every SCF step, and `WAVES_EKIN` ran on CPU; (2) `WAVES$SWITCH()` unconditionally copied `THIS%PSIM = THIS%PSI0` on every SCF step in `CG`/`DAV`/`RMM`/`EDFT` mode even though `PSIM` is never read during the SCF loop.
  - **Fix:** Added dirty write-back tracking (`dirty` flag, `<= 32 MiB` chunked pinned staging flush on `vespaw_gpu_psi_sync_host()`, eviction, `vespaw_gpu_invalidate_gset()`, and shutdown; never on `vespaw_gpu_psi_cache_invalidate()`), GPU `kernel_waves_ekin_reduce` / `vespaw_gpu_ekin_serial`, lazy `PSIM` sync (`TPSIM_DEFERRED` + `WAVES_SYNC_PSIM()`), and exhaustive `%PSI0`/`%PSIM` host-sync guards (incl. `WAVES_FOCKETOT`, `WAVES_SPINOROVERLAP` `NSPIN=2`, `WAVES$ETOT`, `WAVES_WRITEPSI`, `WAVES_READPSI_OLD`, `WAVES_COPYPSI`, `WAVES$TESTORTHO`, and `WAVES$PROPAGATE`).
- **Files Changed:**
  - `src/vespaw_gpu_backend.h`, `src/vespaw_gpu_backend.cu` (dirty write-back `PsiCacheEntry`, `vespaw_gpu_psi_sync_host`, `vespaw_gpu_ekin_serial`, `kernel_waves_ekin_reduce`, `dav_finish_packed` zero-D2H fast path)
  - `src/vespaw_gpu.f90` (`VESPAW$GPU_PSI_SYNC_HOST`, `VESPAW$GPU_EKIN_SERIAL`)
  - `src/vespaw_fft.f90`, `src/vespaw_cg.f90` (CPU fallback sync guards)
  - `src/vespaw_waves1.f90`, `src/vespaw_waves2.f90` (`VESPAW$GPU_EKIN_SERIAL`, `TPSIM_DEFERRED`, `WAVES_SYNC_PSIM()`, audited `%PSI0`/`%PSIM` guards)
  - `doc/GPU_OPTIMIZATION.md`, `OPTIMIZATION_LOG.md`

### Before vs. After Table

| Metric | PR 15 Path B (`484c18b`) | PR 16 Path B (default) | PR 16 Path A (`MIN_EIG=256`) | Delta vs. PR 15 (vs. Baseline `70a392d`) |
|---|---:|---:|---:|---:|
| **`si64` unprofiled `si.prot` wall (3-run avg)** | `29.92 s` | **`29.887 s`** (`29.87–29.91`) | `—` | `-0.1%` (**`-12.9%`** vs. `34.30 s`) |
| **`si64` `nsys` `si.prot` wall** | `30.34 s` | **`30.32 s`** | **`31.32 s`** | `-0.1%` (`-13.1%` vs. `34.88 s`) |
| **`si64` `T_host_gap` (`Wall - T_gpu_kern`)** | `3.893 s` (A: `3.641 s`) | **`3.870 s`** | **`3.584 s`** | `-0.6%` / `-1.6%` (**`-52.1%` / `-55.7%`**) |
| **`si64` `H2D` bytes (calls)** | `652.12 MiB` | **`474.07 MiB`** (`1,111x`) | **`450.67 MiB`** (`1,111x`) | **`-27.3%`** |
| **`si64` `D2H` bytes (calls)** | `689.29 MiB` | **`368.02 MiB`** (`970x`) | **`321.04 MiB`** (`1,119x`) | **`-46.6%`** |
| **`si64` `H2D + D2H` bytes (total)** | `1,341.4 MiB` (A: `1,271.0`) | **`842.09 MiB`** | **`771.71 MiB`** | **`-37.2%` / `-39.3%`** (**`-86.2%` / `-87.4%`**) |
| **`si64` `~20 MiB` D2H copies** | `27x` | **`11x`** (only final step!) | **`11x`** | **`-59.3%` (`16` SCF flushes gone)** |
| **`si64` Projected H100 wall** | `4.732 s` (A: `4.594 s`) | **`4.699 s`** | **`4.527 s`** | `-0.7%` / `-1.5%` (**`-47.8%` / `-49.7%`**) |
| **`si64` `1–50 ms` / `>50 ms` gaps** | `1,181.2 / 2,449.4 ms` | `1,174.4 / 2,439.7 ms` | **`762.7`** / `2,449.4 ms` | `-0.6%` / `-3.6%` |
| **`si216` wall / `TIMESTEP` (3 steps)** | `132.90 s` / `—` | **`132.78 s` / `81.87 s`** | `—` | `-0.1%` (`|dE|=0.00e+00 H`) |
| **`si216` Peak RSS** | `1,960,392 KB` | `1,981,208 KB` | `—` | `+1.1%` (`-18.5%` vs. PR 12) |

### Dual Gate Evaluation
- **KEPT:** Decisively clears the A100/H100 PCIe proxy gate: **`-37.2%` (Path B) / `-39.3%` (Path A)** total `H2D+D2H` transfer volume (**`-86.2%` / `-87.4%`** vs. baseline `6,114.0 MiB`!), **`-46.6%`** `D2H` volume, **`16/17`** per-step `PSI0` flushes eliminated (`~20 MiB` D2H `27x → 11x`), and `-0.1%` GB10 wall time with zero regression.

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new` (`exit 0`)
- [x] `si64` parity (CPU vs. Path B vs. Path A `MIN_EIG=256`): **`|dE| = 0.00e+00 H`, `|dgap| = 0.00e+00 eV`, `max|dF| = 0.00e+00 eV/A`**
- [x] `si64` restart check (`si.rstrt` → `START=F`): **PASS** (`E = -6936.63019154 eV`, confirming `WAVES_SYNC_PSIM()` flushes `PSI0` & `PSIM`)
- [x] `si216` parity (3 st): **`|dE| = 0.00e+00 H`** (`E = -21296.76614310 eV`)
- [x] `compute-sanitizer --tool memcheck`: **`6/6 PASS (0 errors, stop=0)`** (`si64_pathB`, `si64_pathA`, `si8_gamma`, `si_soc`, `si_stress19`, `si_tscan`)
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`7/7 PASS`** (`si8_gamma`, `si_pbe`, `si_forces`, `si_tscan`, `si_soc`, `si_hybrid`, `si_relax`)
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2 VESPAW_GPU_FORCE=1`): **`4/4 PASS`** (`si8_gamma`, `si_forces`, `si_hybrid`, `si_relax`)
- [x] Full default GPU regression suite (`VESPAW_USE_GPU=1`): **`21/21` non-ASE PASS** (15/15 + 6/6)

### Post-PR-16 Top Remaining A100/H100 Bottlenecks (`si64`, `T_host_gap = 3.870 s` / `3.584 s`, `T_H100 = 4.699 s` / `4.527 s`)
1. **`W:SPHERE` (`0.93 s` wall / `10.2 s` CPU on `si64`, ~20% of projected H100 wall):** Two `!$omp critical(vespaw_setup)` locks + per-atom `SETUP$*` fetches/allocations inside `AUGMENTATION$SPHERE`, plus `AUGMENTATION_ADD` critical section and `AUGMENTATION_XC` inner loops.
2. **`W:FORCE` (`0.72 s` wall on `si64`, `2.30 s` wall on 3-step `si216`):** Inspect `WAVES_DEDPROJ`, `kernel_force_pro_reduce`, and projector/density transfers.
3. **`VOFRHO` CPU sub-timers on `si64` (`5.0 s` CPU total):** `PAIRP` (`0.8 s`), `XC-POTENTIAL` (`0.8 s`), `FORCE ON PS-CORE` (`0.5 s`), `GRAD-COR-POT` (`0.4 s`), `PLANEWAVE__SUPFFT` (`1.7 s`).
4. **Hardcoded `TTEST=.TRUE.` / `LMTO_LOCNATORB()` in `src/vespaw_lmto.f90:4583`, GPU `RMM_DIIS_BLOCK_SWEEP`, and Step 4.1 multi-GPU single-Gamma CUDA-aware MPI (`MPE$TRANSPOSE_DEVC8`, `MPE$COMBINE_DEVC8`).**

---

## PR 17 — KEPT & PUSHED — `pr17-opt-sphere-setup-cache`
- **Compare URL:** `https://github.com/u-gajera/VESPAW/compare/pr16-opt-gpu-psi-residency-and-ekin...pr17-opt-sphere-setup-cache?expand=1`
- **Bottleneck & Hypothesis (A100/H100-first):**
  - After PR 16, `W:SPHERE` was the single largest remaining host-gap contributor (`0.93 s` wall / `10.2 s` CPU on `si64`, ~20% of projected H100 wall; `1.8 s` CPU on 3-step `si216`).
  - Inside `!$omp parallel do` over atoms, every atom acquired `!$omp critical(vespaw_setup)` twice (`src/vespaw_augmentation.f90`), allocated 14 setup arrays, expanded `DO`/`DTKIN` twice, recomputed frozen `COREEXC`, ran dense `AUGMENTATION_RHO` (`2x`) and `91x` `RADIAL$INTEGRAL` inside `AUGMENTATION_EXPECT`, took `vespaw_aug_add` 8×/atom and `vespaw_sphere_io` 2×/atom even when inactive, and looped `I,J=1..3` in `AUGMENTATION_XC` for `NSPIN=1` despite `XVAL(:,2,:)==0`.
  - **Fix:** Added exact linear quadrature weights `RADIAL$WEIGHTS` (`LOGRADIAL`/`SHLOGRADIAL`), per-species read-only `SPHERE_CACHE` (`AUGMENTATION$PREPARE_SPHERE_CACHE`, keyed on `GID, NR, LNX, LMNX, NDIMD, TTSCANDELOC, TXCEXACT, THYBSR, TSCANL, SCALEXHYB`) caching `DO_EXP`, `DTKIN_EXP`, `AEPHI12`/`PSPHI12`, weighted pairs `AEPHI12_W`/`PSPHI12_W`, and `COREEXC`; pair-contracted `AUGMENTATION_RHO_FAST` and `AUGMENTATION_EXPECT_FAST`; `DOT_PRODUCT` for `POTB`; active-flag guards (`CORE$ISACTIVE`, `HYPERFINE$ISACTIVE`, `GRAPHICS$IS1CPOTACTIVE`, `EXTERNAL1CPOT$ISACTIVE`) skipping inactive `vespaw_sphere_io` locks; single batched `AUGMENTATION_ADD_SPHERE`; and `NSPIN=1, TGRA` specialization in `AUGMENTATION_XC`/`AUGMENTATION_XC_PREV`.
- **Files Changed:**
  - `src/vespaw_radial.f90` (`RADIAL$WEIGHTS`, `SHLOGRADIAL$WEIGHTS`, `LOGRADIAL$WEIGHTS`)
  - `src/vespaw_augmentation.f90` (`SPHERE_SP_TYPE`, `SPHERE_CACHE`, `AUGMENTATION$PREPARE_SPHERE_CACHE`, `AUGMENTATION_ADD_SPHERE`, `AUGMENTATION_RHO_FAST`, `AUGMENTATION_EXPECT_FAST`, `EXTERNAL1CPOT$ISACTIVE`, `AUGMENTATION_XC` `NSPIN=1` fast path)
  - `src/vespaw_waves1.f90` (call `AUGMENTATION$PREPARE_SPHERE_CACHE` before atom loop in `WAVES$SPHERE`)
  - `src/vespaw_softcore.f90`, `src/vespaw_efg.f90`, `src/vespaw_graphics.f90` (tiny active-flag query helpers)
  - `doc/GPU_OPTIMIZATION.md`, `OPTIMIZATION_LOG.md`

### Before vs. After Table

| Metric | PR 16 Path B (`a749c2e`) | PR 17 Path B (default) | PR 17 Path A (`MIN_EIG=256`) | Delta vs. PR 16 (vs. Baseline `70a392d`) |
|---|---:|---:|---:|---:|
| **`si64` `W:SPHERE` wall / CPU** | `0.93 s` / `10.2 s` | **`0.58 s` / `7.2 s`** | `—` | **`-37.6%` wall / `-29.4%` CPU** |
| **`si64` unprofiled `si.prot` wall (3-run avg)** | `29.887 s` | **`29.503 s`** (`29.48–29.52`) | `—` | **`-1.3%`** (**`-14.0%`** vs. `34.30 s`) |
| **`si64` `nsys` `si.prot` wall** | `30.32 s` (A: `31.32 s`) | **`29.98 s`** | **`30.93 s`** | `-1.1%` / `-1.2%` |
| **`si64` `>50ms` inter-step gaps** | `2,439.7 ms` (A: `2,449.4 ms`) | **`2,087.6 ms`** | **`2,069.1 ms`** | **`-14.4%` / `-15.5%`** (`~74 → ~56 ms/step`) |
| **`si64` `T_host_gap` (`Wall - T_gpu_kern`)** | `3.870 s` (A: `3.584 s`) | **`3.528 s`** | **`3.198 s`** | **`-8.8%` / `-10.8%`** (**`-56.4%` / `-60.5%`**) |
| **`si64` `H2D + D2H` bytes** | `842.09 MiB` (A: `771.71 MiB`) | `842.09 MiB` | `771.71 MiB` | `0.0%` (**`-86.2%` / `-87.4%`**) |
| **`si64` Projected H100 wall** | `4.699 s` (A: `4.527 s`) | **`4.358 s`** | **`4.141 s`** | **`-7.3%` / `-8.5%`** (**`-51.6%` / `-54.0%`**) |
| **`si216` wall / `W:SPHERE` CPU (3 steps)** | `132.78 s` / `1.8 s` | **`132.62 s` / `1.0 s`** | `—` | **`-44.4%` `W:SPHERE` CPU** (`|dE|=0.00e+00 H`) |
| **`si216` Peak RSS** | `1,981,208 KB` | `1,986,552 KB` | `—` | `+0.3%` (`-18.3%` vs. PR 12) |

### Dual Gate Evaluation
- **KEPT:** Clears the A100/H100 host-gap proxy gate decisively: **`-37.6%`** `W:SPHERE` wall (`-29.4%` CPU on `si64`, **`-44.4%`** on `si216`), **`-14.4%` / `-15.5%`** `>50ms` inter-step gaps, **`-10.8%`** `T_host_gap` (Path A, **`-60.5%`** vs. baseline!), **`-1.3%`** net GB10 wall (`29.887 → 29.503 s`), and **`-7.3%` / `-8.5%`** projected H100 wall (`-54.0%` vs. baseline!).

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new` (`exit 0`)
- [x] `si64` parity vs. PR 16 / CPU: **`|dE| = 0.00e+00 H`, `|dgap| = 0.00e+00 eV`, `max|dF| = 0.00e+00 eV/A`**
- [x] `si216` parity (3 st): **`|dE| = 0.00e+00 H`** (`E = -21296.76614310 eV`)
- [x] Full default GPU regression suite (`VESPAW_USE_GPU=1`): **`21/21` non-ASE PASS**
- [x] Bare-shell CPU check (threads unset, `VESPAW_USE_GPU=0`): **`3/3 PASS`** (`si8_gamma`, `si_pbe`, `si_forces`)
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`5/5 PASS`** (`si8_gamma`, `si_forces`, `si_soc`, `si_tscan`, `si_hybrid`)
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2 VESPAW_GPU_FORCE=1`): **`2/2 PASS`** (`si8_gamma`, `si_forces`)

### Post-PR-17 Top Remaining A100/H100 Bottlenecks (`si64`, `T_host_gap = 3.528 s` / `3.198 s`, `T_H100 = 4.358 s` / `4.141 s`)
1. **`W:FORCE` (`0.71 s` wall on `si64`, `2.27 s` wall on 3-step `si216`):** `WAVES_DEDPROJ` allocates `LAMBDA(NB,NB)` `NAT` times (`770 MB/step` on `si216`) and calls `WAVES_ADDOPROJ` ($O(NAT \cdot NB^2 \cdot LMNX)$) even when `THIS%RLAM0` is strictly diagonal (`DIAG(EIGVAL)`), and `vespaw_gpu_force_nonlocal` re-uploads `d_gvec`/`d_minusg`/`d_map` every step + stalls on `g_dav_h2d_ev` per tile.
2. **`W:SPHERE` remaining (`0.58 s` wall / `7.2 s` CPU on `si64`):** `AUGMENTATION_XC` (`DFT3`) and `AUGMENTATION_PSHARTREE`/`AEHARTREE` radial solves.
3. **`VOFRHO` CPU sub-timers on `si64` (`5.0 s` CPU total):** `PAIRP` (`0.9 s`), `XC-POTENTIAL` (`0.8 s`), `FORCE ON PS-CORE` (`0.5 s`), `GRAD-COR-POT` (`0.4 s`), `PLANEWAVE__SUPFFT` (`1.7 s`).
4. **Hardcoded `TTEST=.TRUE.` / `LMTO_LOCNATORB()` in `src/vespaw_lmto.f90:4583`, GPU `RMM_DIIS_BLOCK_SWEEP`, and Step 4.1 multi-GPU single-Gamma CUDA-aware MPI (`MPE$TRANSPOSE_DEVC8`, `MPE$COMBINE_DEVC8`).**


---

## PR 18 — KEPT & PUSHED — `pr18-opt-force-dedproj-and-cache`
- **Compare URL:** `https://github.com/u-gajera/VESPAW/compare/pr17-opt-sphere-setup-cache...pr18-opt-force-dedproj-and-cache?expand=1`
- **Bottleneck & Hypothesis (A100/H100-first):**
  - After PR 17, `W:FORCE` was the single largest non-Davidson `.prot` sub-timer on both `si64` (`0.71 s` wall) and 3-step `si216` (`2.27 s` wall, `0.5 s` CPU).
  - Two bottlenecks drove it: (1) `WAVES_DEDPROJ` (`src/vespaw_waves1.f90`) allocated `LAMBDA(NB,NB)` `NAT` times (`770 MB/step` on `si216`) and called `WAVES_ADDOPROJ` ($O(NAT \cdot NB^2 \cdot LMNX)$) even though `THIS%RLAM0` is strictly diagonal (`DIAG(EIGVAL)`) for `CG`/`DAV`/`RMM`/`EDFT`; (2) `vespaw_gpu_force_nonlocal` (`src/vespaw_gpu_backend.cu`) stalled on `g_dav_h2d_ev` and packed `h_dedproj` inside every tile loop, introducing `~1.0–1.2 ms × 4` pure GPU idle bubbles per SCF step on `si64`.
  - **Fix:** Added an exact $O(NAT \cdot NB \cdot LMNX)$ diagonal-`EPS` fast path in `WAVES_DEDPROJ` (skipping `LAMBDA(NB,NB)` allocation and `WAVES_ADDOPROJ`, with full fallback when off-diagonals are nonzero) and replaced per-tile pinned pack/sync inside `vespaw_gpu_force_nonlocal` with a single contiguous pinned H2D upload of `h_dedproj` before the tile loop.
- **Files Changed:**
  - `src/vespaw_waves1.f90` (`WAVES_DEDPROJ` diagonal-`EPS` fast path)
  - `src/vespaw_gpu_backend.cu` (`vespaw_gpu_force_nonlocal` single contiguous pinned upload, zero per-tile sync stalls)
  - `doc/GPU_OPTIMIZATION.md`, `OPTIMIZATION_LOG.md`

### Before vs. After Table

| Metric | PR 17 Path B (`d75f6e5`) | PR 18 Path B (default) | PR 18 Path A (`MIN_EIG=256`) | Delta vs. PR 17 (vs. Baseline `70a392d`) |
|---|---:|---:|---:|---:|
| **`si64` `W:FORCE` wall / CPU** | `0.71 s` / `0.1 s` | **`0.54 s` / `0.0 s`** | `—` | **`-23.9%` wall (`-100%` CPU)** |
| **`si216` `W:FORCE` wall / CPU (3 st)** | `2.27 s` / `0.5 s` | **`1.77 s` / `0.0 s`** | `—` | **`-22.0%` wall (`-100%` CPU)** |
| **`si216` total wall (3 st)** | `132.62 s` | **`131.99 s`** | `—` | **`-0.5%` (`-0.63 s`)** |
| **`si64` unprofiled `si.prot` wall (3-run avg)** | `29.503 s` | **`29.320 s`** (`29.31–29.34`) | `—` | **`-0.6%`** (**`-14.5%`** vs. `34.30 s`) |
| **`si64` `nsys` `si.prot` wall** | `29.98 s` (A: `30.93 s`) | **`29.78 s`** | **`30.80 s`** | `-0.7%` / `-0.4%` |
| **`si64` `>50ms` inter-step gaps** | `2,087.6 ms` (A: `2,069.1 ms`) | **`1,189.6 ms`** | **`1,335.3 ms`** | **`-43.0%` / `-35.5%`** |
| **`si64` `T_host_gap` (`Wall - T_gpu_kern`)** | `3.528 s` (A: `3.198 s`) | **`3.327 s`** | **`3.060 s`** | **`-5.7%` / `-4.3%`** (**`-58.9%` / `-62.2%`**) |
| **`si64` `W:FORCE` inter-tile GPU bubbles** | `+0.92..+1.26 ms` × 4 | **`+0.00 ms`** (back-to-back!) | **`+0.00 ms`** | **`-100%`** |
| **`si64` H2D call count** | `1,111x` | **`1,054x`** | **`1,054x`** | **`-5.1%` (`-57` calls)** |
| **`si64` Projected H100 wall** | `4.358 s` (A: `4.141 s`) | **`4.157 s`** | **`4.003 s`** | **`-4.6%` / `-3.3%`** (**`-53.8%` / `-55.5%`**) |

### Dual Gate Evaluation
- **KEPT:** Clears the A100/H100 proxy gate decisively: **`-23.9%` (`si64`) / `-22.0%` (`si216`) `W:FORCE` wall**, **`-100%` `W:FORCE` CPU**, **`-43.0%`** `>50ms` inter-step gaps, **`+0.00 ms`** inter-tile GPU bubbles, **`-0.63 s`** on 3-step `si216`, **`-0.6%`** net GB10 wall (`29.320 s`), and **`-4.6%` / `-3.3%`** projected H100 wall (`4.003 s` Path A, **`-55.5%`** vs. baseline!).

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new` (`exit 0`)
- [x] `si64` parity vs. PR 17 / CPU: **`|dE| = 0.00e+00 H`, `|dgap| = 0.00e+00 eV`, `max|dF| = 0.00e+00 eV/A`**
- [x] `si216` parity (3 st): **`|dE| = 0.00e+00 H`** (`E = -21296.76614310 eV`)
- [x] `compute-sanitizer --tool memcheck`: **`6/6 PASS (0 errors, stop=0)`** (`si64_pathB`, `si64_pathA`, `si8_gamma`, `si_soc`, `si_stress19`, `si_tscan`)
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`6/6 PASS`** (`si8_gamma`, `si_forces`, `si_hybrid`, `si_relax`, `si_soc`, `si_tscan`)
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2 VESPAW_GPU_FORCE=1`): **`4/4 PASS`** (`si8_gamma`, `si_forces`, `si_hybrid`, `si_relax`)
- [x] Full default GPU regression suite (`VESPAW_USE_GPU=1`): **`21/21` non-ASE PASS** (11/11 + 10/10)

### Post-PR-18 Top Remaining A100/H100 Bottlenecks (`si64`, `T_host_gap = 3.327 s` / `3.060 s`, `T_H100 = 4.157 s` / `4.003 s`)
1. **`W:DENMAT` (`1.2 s` CPU / `~152 ms` wall on `si64`) & `W:MOMENTS` (`0.8 s` CPU / `~136 ms` wall on `si64`):** `AUGMENTATION$MOMENTS` still holds `!$omp critical(vespaw_setup)` and calls uncontracted `AUGMENTATION_RHO`; `WAVES$DENMAT` loops serially over `NAT`.
2. **`VOFRHO` CPU sub-timers on `si64` (`5.0 s` CPU total):** `PAIRP` (`0.9 s`), `XC-POTENTIAL` (`0.8 s`), `FORCE ON PS-CORE` (`0.5 s`), `GRAD-COR-POT` (`0.4 s`), `PLANEWAVE__SUPFFT` (`1.7 s`).
3. **`W:SPHERE` remaining (`0.57 s` wall / `7.2 s` CPU on `si64`):** `AUGMENTATION_XC` (`DFT3`) and `AUGMENTATION_PSHARTREE`/`AEHARTREE`.
4. **Hardcoded `TTEST=.TRUE.` / `LMTO_LOCNATORB()` in `src/vespaw_lmto.f90:4583`, GPU `RMM_DIIS_BLOCK_SWEEP`, and Step 4.1 multi-GPU single-Gamma CUDA-aware MPI (`MPE$TRANSPOSE_DEVC8`, `MPE$COMBINE_DEVC8`).**

---

## PR 19 — `pr19-opt-denmat-and-moments` (KEPT)
- **Compare URL:** `https://github.com/u-gajera/VESPAW/compare/pr18-opt-force-dedproj-and-cache...pr19-opt-denmat-and-moments?expand=1`
- **Hypothesis (A100/H100 vs. GB10):** `WAVES$DENMAT` looped serially over `NAT`, allocating and copying `PROJ(NDIM,NBH,LMNX)` per atom, stack-allocating `LAGR(NB,NB)` (up to 16 MB/thread for large cells), and running an $O(NBH^2 \cdot NDIM \cdot LMNX)$ loop even when `THIS%RLAM0` is diagonal. Meanwhile `AUGMENTATION$MOMENTS` acquired `!$omp critical(vespaw_setup)` inside `WAVES$MOMENTS`'s parallel loop and called uncontracted `AUGMENTATION_RHO`. Eliminating both removes pure host-side Amdahl floor hidden beneath GB10's FP64 GEMM time and scales directly with `NAT * NBH` on A100/H100.
- **Files Changed:**
  - `src/vespaw_waves1.f90`: In `WAVES$DENMAT`, precomputed `IPRO_OF(NAT)`, hoisted `TINV`/`TSUPER`/`NBH`/`NB` validation and exact `TDIAG`/`TDIAG_REAL` detection once per `(IKPT,ISPIN)`, removed per-atom `PROJ` alloc/copy, and parallelized the atom loop with lowercase `!$omp parallel do ... if(NAT.GE.8)`. Added thread-safe `WAVES_DENMAT_FAST` with an exact real outer-product fast path for `TDIAG .AND. TDIAG_REAL .AND. NDIM==1 .AND. TINV .AND. NBH/=NB`, a fused single-`IB` unit-stride diagonal fast path skipping `OCC==0` bands, stride-1 inner loop ordering, and `ALLOCATABLE :: LAGR(:,:)` only in the non-diagonal fallback. In `WAVES$MOMENTS`, prepared `SPHERE_CACHE` before the atom loop and avoided `DENMAT1` copy when `LMNX==LMNXX`.
  - `src/vespaw_augmentation.f90`: In `AUGMENTATION$MOMENTS`, reused read-only `SPHERE_CACHE(ISP)` (matching `VALID` and `LMNX`) and called pair-contracted `AUGMENTATION_RHO_FAST` instead of holding `!$omp critical(vespaw_setup)` and calling uncontracted `AUGMENTATION_RHO` (full fallback preserved if uncached).

### Before vs. After (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`, DGX Spark GB10 → H100 Projection)
| Metric | PR 18 Path B (`a41d531`) | PR 19 Path B (default) | PR 19 Path A (`MIN_EIG=256`) | Delta vs. PR 18 (vs. Baseline `70a392d`) |
|---|---|---|---|---|
| `si64` avg wall (3 runs) | `29.320 s` | **`29.187 s`** (`[29.20, 29.16, 29.20]`) | `30.62 s` (`nsys`) | **`-0.133 s` (`-0.5%`, `-14.9%` vs. `34.30 s`)** |
| `si64` `nsys` `si.prot` wall | `29.78 s` / `30.80 s` | **`29.63 s`** | **`30.62 s`** | `-0.15 s` / `-0.18 s` |
| `si64` `T_host_gap` | `3.327 s` / `3.060 s` | **`3.174 s`** | **`2.879 s`** | **`-4.6%` / `-5.9%` (`-60.8%` / `-64.4%` vs. `8.087 s`)** |
| `si64` `>50 ms` gaps | `1,453.4 ms (12x)` / `1,503.6 ms (13x)` | **`1,358.6 ms (10x)`** | **`1,256.5 ms (8x)`** | **`-6.5%` / `-16.4%`** |
| `si64` `W:DENMAT` CPU | `1.1 s` | **`0.0 s`** | — | **`-100%`** |
| `si64` `W:MOMENTS` CPU | `0.8 s` | **`0.4 s`** | — | **`-50.0%`** |
| `si64` `H2D+D2H` | `842.09 MiB` / `771.71 MiB` | `842.09 MiB` (`1,054/970`) | `771.71 MiB` (`1,054/1,119`) | unchanged (`-86.2%` / `-87.4%` vs. `6,114.0 MiB`) |
| `si64` `StreamSync` / `nkern` | `343` / `8,833` | `343` / `8,833` | `492` / `21,945` | unchanged |
| `si64` Projected H100 wall | `4.157 s` / `4.005 s` | **`4.004 s`** | **`3.825 s`** | **`-3.7%` / `-4.5%` (`-55.5%` / `-57.5%` vs. `9.002 s`)** |
| `si216` wall / `TIMESTEP` (3 st) | `131.99 s` / `81.24 s` | **`131.33 s` / `80.84 s`** | — | **`-0.66 s` / `-0.40 s`** |
| `si216` `W:DENMAT` CPU | `0.3 s` | **`0.0 s`** | — | **`-100%`** |
| `si216` peak RSS | `1,986,552 KB` | **`1,980,624 KB`** | — | `-5.9 MB` |

### Decision
- **KEPT:** Decisively clears the A100/H100 host-gap proxy gate: **`-100%` `W:DENMAT` CPU** on both `si64` (`1.1 → 0.0 s`) and `si216` (`0.3 → 0.0 s`), **`-50.0%` `W:MOMENTS` CPU** on `si64` (`0.8 → 0.4 s`), **`-16.4%` `>50 ms` gaps** (Path A), **`-4.6%` / `-5.9%` `T_host_gap`**, **`-0.5%` GB10 wall (`si64` and `si216`)**, and **`-3.7%` / `-4.5%` projected H100 wall** (`3.825 s` Path A, **`-57.5%`** vs. baseline).

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new`: clean exit 0
- [x] `si64` CPU vs. GPU parity (`VESPAW_USE_GPU=0` `142.12 s` vs. Path B `29.20 s` vs. Path A `30.62 s`): **`|dE| = 0.00e+00 H`, `|dgap| = 0.00e+00 eV`, `max|dF| = 0.00e+00 eV/A`**
- [x] `si216` parity (vs. PR 18): **`|dE| = 0.00e+00 H`, `|dgap| = 0.00e+00 eV`, `max|dF| = 0.00e+00 eV/A`**
- [x] Full default GPU regression suite (`VESPAW_USE_GPU=1`): **`21/21` non-ASE PASS** (`yaml_frontend`/`yaml_raw` skipped due to missing optional `ase`)
- [x] Bare-shell CPU check (`VESPAW_USE_GPU=0`, threads unset): **`3/3 PASS`** (`si_pbe`, `si8_gamma`, `si_forces`)
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`5/5 PASS`** (`si8_gamma`, `si_forces`, `si_hybrid`, `si_tscan`, `si_soc`)
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2 VESPAW_GPU_FORCE=1`): **`3/3 PASS`** (`si8_gamma`, `si_forces`, `si_hybrid`)

### Post-PR-19 Top Remaining A100/H100 Bottlenecks (`si64`, `T_host_gap = 3.174 s` / `2.879 s`, `T_H100 = 4.004 s` / `3.825 s`)
1. **`si216` `W:EXPECT` / `WAVES_OVERLAP` / `PLANEWAVE$SCALARPRODUCT('-', ...)` (`5.6–5.7 s` CPU = 9% of SCF over 3 steps!):** `PLANEWAVE$SCALARPRODUCT` falls back to CPU on `ID='-'`, triggers `VESPAW$GPU_PSI_SYNC_HOST()`, and runs an $O(N_2 \cdot N_{GL} \cdot N_1)$ `INVERTG` loop on CPU.
2. **`VOFRHO` CPU sub-timers on `si64` (`5.0 s` CPU total):** `PLANEWAVE__SUPFFT` (`1.7 s`), `PAIRP` (`0.8 s`), `XC-POTENTIAL` (`0.8 s`), `FORCE ON PS-CORE` (`0.5 s`), `GRAD-COR-POT` (`0.4 s`).
3. **`W:SPHERE` remaining (`0.57 s` wall / `8.4 s` CPU on `si64`):** `AUGMENTATION_XC` (`DFT3`) and `AUGMENTATION_PSHARTREE`/`AEHARTREE`.
4. **Hardcoded `TTEST=.TRUE.` / `LMTO_LOCNATORB()` in `src/vespaw_lmto.f90:4583`, GPU `RMM_DIIS_BLOCK_SWEEP`, and Step 4.1 multi-GPU single-Gamma CUDA-aware MPI (`MPE$TRANSPOSE_DEVC8`, `MPE$COMBINE_DEVC8`).**

---

## PR 20 — `pr20-opt-gpu-scalarproduct-minus` (KEPT)
- **Compare URL:** `https://github.com/u-gajera/VESPAW/compare/pr19-opt-denmat-and-moments...pr20-opt-gpu-scalarproduct-minus?expand=1`
- **Hypothesis (A100/H100 vs. GB10):** On `TINV=T, TSUPER=F` runs (such as `si216` and `si8_gamma`), `WAVES_OVERLAP` calls `PLANEWAVE$SCALARPRODUCT('-', ...)`, which fell back to CPU `PLANEWAVE$INVERTG` (`5.6 s` CPU = **9% of SCF** over just 3 steps on `si216`!) and `WAVES$EXPECT` unconditionally called `VESPAW$GPU_PSI_SYNC_HOST()` even when `TSTRAIGHTEN=.FALSE.`. Implementing `ID='-'` directly on GPU via `kernel_gather_minusg_c8` + tiled `cublasZgemm(CUBLAS_OP_T, CUBLAS_OP_N)` on device-resident `psi_cache` entries eliminates both the CPU bottleneck and the forced `PSI0` host sync.
- **Files Changed:**
  - `src/vespaw_gpu_backend.h`, `src/vespaw_gpu_backend.cu`: Added `kernel_gather_minusg_c8` and VRAM-bounded (`<= 64 MiB` `SLOT_PRO_TMP1` tile) `vespaw_gpu_scalarproduct_minus` computing `gweight1 * F1^T * F2(minusg)` directly from `psi_cache` with pinned `h_minusg` upload.
  - `src/vespaw_gpu.f90`: Exported `PUBLIC :: VESPAW$GPU_SCALARPRODUCT_MINUS`, added `C_VESPAW_GPU_SCALARPRODUCT_MINUS` interface and Fortran wrapper.
  - `src/vespaw_fft.f90`: Dispatched `ID='-'` in `PLANEWAVE$SCALARPRODUCT` to `VESPAW$GPU_SCALARPRODUCT_MINUS` when `THIS%TINV .AND. .NOT. THIS%TSUPER .AND. VESPAW$GPU_ENABLED() .AND. ASSOCIATED(THIS%MINUSG)` and `SIZE(THIS%MINUSG).GE.NGL`.
  - `src/vespaw_waves1.f90`: Moved `CALL VESPAW$GPU_PSI_SYNC_HOST()` in `WAVES$EXPECT` inside `IF(TSTRAIGHTEN)` so `THAMILTON` keeps `PSI0` device-resident when `TSTRAIGHTEN=.FALSE.`.

### Before vs. After (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`, DGX Spark GB10 → H100 Projection)
| Metric | PR 19 Path B (`a590f8d`) | PR 20 Path B (default) | PR 20 Path A (`MIN_EIG=256`) | Delta vs. PR 19 (vs. Baseline `70a392d`) |
|---|---|---|---|---|
| **`si216` `W:EXPECT` CPU (3 st)** | `5.7 s` | **`0.1 s`** | — | **`-98.2%`** |
| **`si216` `WAVES_OVERLAP` / `SCALARPRODUCT` CPU** | `5.6 s` | **`0.0 s`** | — | **`-100%`** |
| **`si216` `kernel_gather_minusg_c8` GPU** | `—` | **`7.26 ms` (16 tiles)** | — | **`~771×` vs. `5.6 s` CPU** |
| **`si216` wall / `TIMESTEP` (3 st)** | `131.33 s` / `80.84 s` | **`129.19 s` / `80.24 s`** | — | **`-2.14 s` / `-0.60 s`** (`-9.30 s` vs. `138.49 s`) |
| `si216` peak RSS | `1,980,624 KB` | `1,987,908 KB` | — | `+7.3 MB` |
| `si216` `nsys` `H2D+D2H` / `T_host_gap` / `T_H100` | `—` | `6,349.8 MiB` / `4.856 s` / `8.091 s` | — | New `si216` baseline for PR 21 |
| `si64` avg wall (3 runs) | `29.187 s` | **`29.113 s`** (`[29.11, 29.08, 29.15]`) | `30.54 s` (`nsys`) | **`-0.074 s` (`-15.1%` vs. `34.30 s`)** |
| `si64` `nsys` `si.prot` wall | `29.63 s` / `30.62 s` | **`29.56 s`** | **`30.54 s`** | `-0.07 s` / `-0.08 s` |
| `si64` `T_host_gap` | `3.174 s` / `2.879 s` | **`3.080 s`** | **`2.790 s`** | **`-3.0%` / `-3.1%` (`-61.9%` / `-65.5%` vs. `8.087 s`)** |
| `si64` `>50 ms` gaps | `1,358.6 ms (10x)` | **`1,183.0 ms (7x)`** | `1,454.3 ms (12x)` | `-12.9%` (Path B) |
| `si64` `minusg` kernel | `0x` | `4x (0.55 ms)` | `4x (0.55 ms)` | New GPU path active |
| `si64` Projected H100 wall | `4.004 s` / `3.825 s` | **`3.912 s`** | **`3.735 s`** | **`-2.3%` / `-2.4%` (`-56.5%` / `-58.5%` vs. `9.002 s`)** |

### Decision
- **KEPT:** Massive A100/H100 and GB10 win on large `TINV=T, TSUPER=F` systems: **`-98.2%` `W:EXPECT` CPU**, **`-100%` `WAVES_OVERLAP`/`PLANEWAVE__SCALARPRODUCT` CPU** (`5.6 s → 7.26 ms` gather kernel on `si216`), **`-2.14 s` total wall** on 3-step `si216` (`-9.30 s` vs. baseline), **`-3.0%` / `-3.1%` `T_host_gap`**, and **`-2.3%` / `-2.4%` projected H100 wall** on `si64` (`3.735 s` Path A, **`-58.5%`** vs. baseline).

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new`: clean exit 0
- [x] `compute-sanitizer --tool memcheck --error-exitcode=42`: **`6/6 PASS (0 errors)`**, genuine SCF completed (`si64_pathB`, `si64_pathA`, `si8_gamma`, `si_soc`, `si_stress19`, `si_tscan`)
- [x] `si64` parity (Path B & Path A vs. PR 19): **`|dE| = 0.00e+00 H`, `|dgap| = 0.00e+00 eV`, `max|dF| = 0.00e+00 eV/A`**
- [x] `si216` parity (vs. PR 19): **`|dE| = 3.67e-10 H`**, `|dgap| = 0.00e+00 eV`, `max|dF| = 0.00e+00 eV/A`
- [x] Full default GPU regression suite (`VESPAW_USE_GPU=1`): **`21/21` non-ASE PASS** (`yaml_frontend`/`yaml_raw` skipped due to missing optional `ase`)
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`5/5 PASS`** (`si8_gamma`, `si_forces`, `si_hybrid`, `si_tscan`, `si_soc`)
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2 VESPAW_GPU_FORCE=1`): **`3/3 PASS`** (`si8_gamma`, `si_forces`, `si_hybrid`)

### Post-PR-20 Top Remaining A100/H100 Bottlenecks
1. **`si216` PCIe transfers (`6,349.8 MiB` over just 3 steps!):** `15 × 221.7 MiB` H2D (`3,325.5 MiB`), `8 × >=128 MiB` D2H (`1,773.6 MiB`, incl. `441.5 + 441.5 + 356.0 + 356.0 + 279.9 MiB` right before `kernel_symmetrize_tinv_pair_inplace`!), and `24 × 16–128 MiB` D2H (`725.77 MiB`). Eliminating these dominates A100/H100 PCIe scaling on 216–800+ atom supercells!
2. **`VOFRHO` CPU sub-timers on `si64` (`5.0 s` CPU total):** `PLANEWAVE__SUPFFT` (`1.7 s`), `PAIRP` (`0.8 s`), `XC-POTENTIAL` (`0.8 s`), `FORCE ON PS-CORE` (`0.5 s`), `GRAD-COR-POT` (`0.4 s`).
3. **`W:SPHERE` remaining (`0.57 s` wall / `8.4 s` CPU on `si64`):** `AUGMENTATION_XC` (`DFT3`) and `AUGMENTATION_PSHARTREE`/`AEHARTREE`.
4. **Hardcoded `TTEST=.TRUE.` / `LMTO_LOCNATORB()` in `src/vespaw_lmto.f90:4583`, GPU `RMM_DIIS_BLOCK_SWEEP`, and Step 4.1 multi-GPU single-Gamma CUDA-aware MPI (`MPE$TRANSPOSE_DEVC8`, `MPE$COMBINE_DEVC8`).**

---

## PR 21 — `pr21-opt-gramschmidt-cholesky-and-gpu-tinv` (KEPT)
- **Compare URL:** `https://github.com/u-gajera/VESPAW/compare/pr20-opt-gpu-scalarproduct-minus...pr21-opt-gramschmidt-cholesky-and-gpu-tinv?expand=1`
- **Hypothesis (A100/H100 vs. GB10):** In `WAVES_GRAMSCHMIDT` (`src/vespaw_waves2.f90`), `TINV.AND.NBH.NE.NB` called serial scalar $O(NB^3)$ `WAVES_ORTHO_Y_C` (`1,152.9 + 1,035.3 = 2,188.2 ms` on `si216`), followed by `PSIINV=PSI` + `PLANEWAVE$ADDPRODUCT(' ',...)` + `PLANEWAVE$ADDPRODUCT('-',...)`, allocating `443 MiB` of host temporaries, running CPU `INVERTG`, and bouncing **`12 × 221.7 MiB` (`2.66 GiB`)** across PCIe during startup. Switching to Cholesky Gram-Schmidt (`ZPOTRF` + `ZTRTRI`, with automatic `WAVES_ORTHO_Y_C` fallback if not SPD) and fusing the transform into a single device-resident GPU pass (`VESPAW$GPU_ADDPRODUCT_TINV`) slashes both startup host gaps and PCIe transfer volume — critical for A100/H100 large-supercell scaling.
- **Files Changed:**
  - `src/vespaw_gpu_backend.h`, `src/vespaw_gpu_backend.cu`: Added `kernel_gather_minusg_conj_c8` and VRAM-bounded (`<= 64 MiB` `SLOT_PRO_TMP1` tile) `vespaw_gpu_addproduct_tinv` computing `PSI = PSI*(I+X1) + CONJG(PSI(-G))*X2` directly from `psi_cache` with a single packed pinned buffer for `X1+I`, optional `X2`, and optional `MINUSG`. Refreshes `psi_cache` via stream-ordered D2D copy.
  - `src/vespaw_gpu.f90`: Exported `PUBLIC :: VESPAW$GPU_ADDPRODUCT_TINV`, added `C_VESPAW_GPU_ADDPRODUCT_TINV` interface and Fortran wrapper.
  - `src/vespaw_fft.f90`: Added `PLANEWAVE$ADDPRODUCT_TINV` with GPU dispatch (`ASSOCIATED(THIS%MINUSG)`, `SIZE>=NGL` guard when `THAS_X2`) and full CPU fallback.
  - `src/vespaw_waves2.f90`: Added non-aborting `WAVES_CHOLESKYORTHO_TRY` (falls back to `WAVES_ORTHO_Y_C` if not SPD) and routed both branches of `WAVES_GRAMSCHMIDT` through `PLANEWAVE$ADDPRODUCT_TINV` (plus `VESPAW$GPU_PSI_INVALIDATE()` if `GSET%TSUPER` modifies `NGAMMA` on host).

### Before vs. After (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`, DGX Spark GB10 → H100 Projection)
| Metric | PR 20 (`aa883f2`) | PR 21 Path B (default) | PR 21 Path A (`MIN_EIG=256`) | Delta vs. PR 20 (vs. Baseline `70a392d`) |
|---|---|---|---|---|
| **`si216` `H2D+D2H` (3 st)** | `6,349.79 MiB` (`3,625.26 / 2,724.54`) | **`4,133.26 MiB`** (`1,852.13 / 2,281.14`) | — | **`-2,216.53 MiB` (`-34.9%`, H2D `-48.9%`!)** |
| **`si216` `T_host_gap` (3 st)** | `4.856 s` | **`3.517 s`** | — | **`-1.339 s` (`-27.6%`)** |
| **`si216` `>50 ms` gaps** | `3,989.8 ms (13x)` | **`2,605.1 ms (11x)`** | — | **`-1,384.7 ms` (`-34.7%`)** |
| **`si216` Projected H100 wall** | `8.091 s` | **`6.709 s`** | — | **`-1.382 s` (`-17.1%`)** |
| **`si216` GB10 wall (3 st)** | `129.19 s` | **`127.94 s`** | — | **`-1.25 s` (`-10.55 s` vs. `138.49 s`)** |
| `si216` peak RSS | `1,987,908 KB` | `1,988,712 KB` | — | `+0.8 MB` |
| **`si64` `H2D+D2H`** | `842.69 / 772.30 MiB` | **`642.03 MiB`** (`1,050/972`) | **`571.65 MiB`** (`1,050/1,121`) | **`-23.8%` / `-26.0%` (`-89.5%` / `-90.7%` vs. `6,114.0 MiB`!)** |
| `si64` avg wall (3 runs) | `29.113 s` | **`29.090 s`** (`[29.08, 29.10, 29.09]`) | `30.48 s` (`nsys`) | **`-0.023 s` (`-15.2%` vs. `34.30 s`)** |
| `si64` `T_host_gap` | `3.080 / 2.790 s` | **`3.012 s`** | **`2.718 s`** | **`-2.2%` / `-2.6%` (`-62.8%` / `-66.4%` vs. `8.087 s`)** |
| `si64` Projected H100 wall | `3.912 / 3.735 s` | **`3.840 s`** | **`3.660 s`** | **`-1.8%` / `-2.0%` (`-57.3%` / `-59.3%` vs. `9.002 s`)** |

### Decision
- **KEPT:** Massive A100/H100 and GB10 win across both `si216` and `si64`: **`-34.9%` `si216` `H2D+D2H` (`-48.9%` H2D)**, **`-27.6%` `si216` `T_host_gap`**, **`-34.7%` `si216` `>50ms` gaps**, **`-17.1%` projected H100 wall on `si216`**, **`-1.25 s` GB10 wall on `si216` (`-10.55 s` vs. baseline)**, and **`-23.8%` / `-26.0%` `si64` `H2D+D2H`** (crossing **`-90.7%`** cumulative PCIe reduction vs. baseline!).

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new`: clean exit 0
- [x] `compute-sanitizer --tool memcheck --error-exitcode=42`: **`6/6 PASS (0 errors)`**, genuine SCF completed (`si64_pathB`, `si64_pathA`, `si8_gamma`, `si_soc`, `si_stress19`, `si_tscan`)
- [x] `si64` parity (Path B & Path A vs. PR 20): **`|dE| = 0.00e+00 H`, `|dgap| = 0.00e+00 eV`, `max|dF| = 0.00e+00 eV/A`**
- [x] `si216` parity (vs. PR 20): **`|dE| = 7.35e-10 H`**, `|dgap| = 0.00e+00 eV`, `max|dF| = 0.00e+00 eV/A`
- [x] Full default GPU regression suite (`VESPAW_USE_GPU=1`): **`21/21` non-ASE PASS** (`yaml_frontend`/`yaml_raw` skipped due to missing optional `ase`)
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`5/5 PASS`** (`si8_gamma`, `si_forces`, `si_hybrid`, `si_tscan`, `si_soc`)
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2 VESPAW_GPU_FORCE=1`): **`3/3 PASS`** (`si8_gamma`, `si_forces`, `si_hybrid`)

### Post-PR-21 Top Remaining A100/H100 Bottlenecks
1. **`si216` remaining `4,133.26 MiB` H2D+D2H (`t=45.79..46.72s`, `t=126.29..127.20s`):** `WAVES$HPSI` downloads `221.7 MiB` `HPSI`, then `WAVES_OVERLAP` uploads `HPSI` right back; `DAV` finish flushes `221.7 MiB` `PSI0` in `7×32 MiB` chunks right next to `221.7 MiB` D2H/H2D bounces!
2. **`si64` `kernel_hartree_accum_force -> z884gemm` gap (`946.6 ms` = `49.8 ms/step`):** `VOFRHO` CPU sub-timers (`PLANEWAVE__SUPFFT 1.7 s`, `PAIRP 0.8 s`, `XC-POTENTIAL 0.8 s`, `FORCE ON PS-CORE 0.5 s`, `GRAD-COR-POT 0.4 s`) + remaining `W:SPHERE` (`0.57 s` wall / `8.4 s` CPU).
3. **Hardcoded `TTEST=.TRUE.` / `LMTO_LOCNATORB()` in `src/vespaw_lmto.f90:4583`, GPU `RMM_DIIS_BLOCK_SWEEP`, and Step 4.1 multi-GPU single-Gamma CUDA-aware MPI (`MPE$TRANSPOSE_DEVC8`, `MPE$COMBINE_DEVC8`).**

---

## PR 22 — `pr22-opt-hpsi-cache-residency` (KEPT)
- **Compare URL:** `https://github.com/u-gajera/VESPAW/compare/pr21-opt-gramschmidt-cholesky-and-gpu-tinv...pr22-opt-hpsi-cache-residency?expand=1`
- **Hypothesis (A100/H100 vs. GB10):** On `si216` (`221.7 MiB` per wavefunction buffer), `vespaw_gpu_vpsi_kin` computed `HPSI` on GPU, copied it D2H, and called `psi_cache_invalidate_ptr(h_hpsi)`. Immediately afterward, `vespaw_gpu_addpro` uploaded `HPSI` right back H2D, modified it on GPU, copied it D2H, and invalidated it again — causing `WAVES$EXPECT` / `WAVES_OVERLAP` to upload `HPSI` a *second* time (`~886.8 MiB` wasted H2D over just 2 calls in 3-step `si216`, ~`8.9 GiB` on a 20-step SCF). Caching `d_hpsi`/`d_opsi` in `psi_cache` (`dirty=0` with host parity) across `vespaw_gpu_vpsi_kin`, `vespaw_gpu_addpro`, and `vespaw_gpu_addpro_pair` eliminates both redundant H2D uploads with zero stale-host risk.
- **Files Changed:**
  - `src/vespaw_gpu_backend.cu`: Updated `vespaw_gpu_vpsi_kin`, `vespaw_gpu_addpro`, and `vespaw_gpu_addpro_pair` to reuse `psi_cache_lookup`/`psi_cache_acquire` on input (replacing H2D with instant D2D or zero-copy in-place mutation) and keep `d_hpsi`/`d_opsi` cached (`dirty=0`, refreshed `hash`) after D2H sync instead of invalidating them.

### Before vs. After (`OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10`, DGX Spark GB10 → H100 Projection)
| Metric | PR 21 (`6873afb`) | PR 22 Path B (default) | PR 22 Path A (`MIN_EIG=256`) | Delta vs. PR 21 (vs. Baseline `70a392d`) |
|---|---|---|---|---|
| **`si216` `H2D` (3 st)** | `1,852.13 MiB` | **`965.33 MiB`** (`239x`) | — | **`-886.80 MiB` (`-47.9%`!, `-73.4%` vs. PR 20)** |
| **`si216` `H2D+D2H` (3 st)** | `4,133.26 MiB` | **`3,246.46 MiB`** (`239/277`) | — | **`-886.80 MiB` (`-21.5%`, `-48.9%` vs. PR 20)** |
| `si216` `T_host_gap` / `T_H100` | `3.517 s` / `6.709 s` | **`3.471 s` / `6.647 s`** | — | `-1.3%` / `-0.9%` (`-17.8%` vs. PR 20) |
| `si216` GB10 wall (3 st) | `127.94 s` | **`127.86 s`** | — | `-0.08 s` (`-10.63 s` vs. `138.49 s`) |
| `si216` peak RSS | `1,988,712 KB` | `1,988,304 KB` | — | `-0.4 MB` |
| **`si64` `H2D`** | `313.85 / 290.45 MiB` | **`233.54 MiB`** (`1,046x`) | **`210.13 MiB`** (`1,046x`) | **`-25.6%` / `-27.7%`** |
| **`si64` `H2D+D2H`** | `642.03 / 571.65 MiB` | **`561.71 MiB`** (`1,046/972`) | **`491.33 MiB`** (`1,046/1,121`) | **`-12.5%` / `-14.1%` (`-90.8%` / `-92.0%` vs. `6,114.0 MiB`!)** |
| `si64` `>50 ms` gaps | `1,235.4 / 1,484.8 ms` | **`1,173.2 ms (7x)`** | **`1,229.1 ms (8x)`** | `-5.0%` / **`-17.2%`** |
| `si64` avg wall (3 runs) | `29.090 s` | **`29.080 s`** (`[29.09, 29.05, 29.10]`) | `30.46 s` (`nsys`) | `-0.010 s` (`-15.2%` vs. `34.30 s`) |
| `si64` Projected H100 wall | `3.840 / 3.660 s` | **`3.813 s`** | **`3.654 s`** | `-0.7%` / `-0.2%` (**`-59.4%` vs. `9.002 s`**) |

### Decision
- **KEPT:** Decisively clears the A100/H100 PCIe transfer gate with exact `0.00e+00` parity: **`-47.9%` `si216` H2D**, **`-21.5%` `si216` H2D+D2H**, **`-25.6%` / `-27.7%` `si64` H2D**, and **`-12.5%` / `-14.1%` `si64` H2D+D2H** (crossing **`-92.0%`** cumulative PCIe reduction vs. baseline!).

### Verification Checklist
- [x] `make -j8 fast_new && make -j8 fast_parallel_new`: clean exit 0
- [x] `compute-sanitizer --tool memcheck --error-exitcode=42`: **`6/6 PASS (0 errors)`**, genuine SCF completed (`si64_pathB`, `si64_pathA`, `si8_gamma`, `si_soc`, `si_stress19`, `si_tscan`)
- [x] `si64` & `si216` parity (vs. PR 21): **`|dE| = 0.00e+00 H`, `|dgap| = 0.00e+00 eV`, `max|dF| = 0.00e+00 eV/A`**
- [x] Full default GPU regression suite (`VESPAW_USE_GPU=1`): **`21/21` non-ASE PASS** (`yaml_frontend`/`yaml_raw` skipped due to missing optional `ase`)
- [x] Forced GPU mode (`VESPAW_GPU_FORCE=1`): **`5/5 PASS`** (`si8_gamma`, `si_forces`, `si_hybrid`, `si_tscan`, `si_soc`)
- [x] 2-rank MPI parity (`VESPAW_REGRESSION_NP=2 VESPAW_GPU_FORCE=1`): **`3/3 PASS`** (`si8_gamma`, `si_forces`, `si_hybrid`)

### Post-PR-22 Top Remaining A100/H100 Bottlenecks
1. **`WAVES$ETOT` `W:EXPECT` loop (`src/vespaw_waves1.f90:2494-2515`):** Whenever `.NOT. TSKIPHPSI`, calls `VESPAW$GPU_PSI_SYNC_HOST()` (flushing `221.7 MiB` `PSI0` D2H on `si216`!) and loops `IB=1..NBH` on CPU doing `WAVES_OVERLAP(1,2)` + `NBH` MPI Allreduces.
2. **`si64` `VOFRHO` CPU sub-timers (`5.0 s` CPU total):** `PLANEWAVE__SUPFFT` (`1.7 s`), `PAIRP` (`0.8 s`), `XC-POTENTIAL` (`0.8 s`), `FORCE ON PS-CORE` (`0.5 s`), `GRAD-COR-POT` (`0.4 s`) + `W:SPHERE` (`0.57 s` wall / `8.4 s` CPU).
3. **Hardcoded `TTEST=.TRUE.` / `LMTO_LOCNATORB()` in `src/vespaw_lmto.f90:4583`, GPU `RMM_DIIS_BLOCK_SWEEP`, and Step 4.1 multi-GPU single-Gamma CUDA-aware MPI (`MPE$TRANSPOSE_DEVC8`, `MPE$COMBINE_DEVC8`).**
