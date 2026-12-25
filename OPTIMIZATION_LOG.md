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
