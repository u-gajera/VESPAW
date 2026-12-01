# VESPAW Physics & Mathematical Bug Audit

**Branch:** `gpu-cuda-optimization`  
**Audit Date:** 2026-11-30  
**Scope:** Static source-level physics, variational consistency, and mathematical audit across VESPAW's Fortran physics modules (`src/vespaw_*.f90`, ~212,000 lines) and CUDA backend ([`src/vespaw_gpu_backend.cu`](../src/vespaw_gpu_backend.cu)), covering electrostatics, pair potentials, PAW augmentation, forces & stress, spin-orbit coupling, DFT & meta-GGA functionals, DFT+U, finite-temperature occupations & smearing, space-group symmetry & Brillouin-zone integration, local hybrids (`PBE0r` / `PBESL0r` / `SCAN0r`), DFT-D3 dispersion, and COSMO solvation.  
**Exclusions:** Items already documented in [`doc/KNOWN_ISSUES.md`](./KNOWN_ISSUES.md) (such as dipole stress omission, vacuum GGA residual floor, and high-level `GAMMASUPER=T` status) are omitted as standalone new findings except where a deeper root cause was uncovered.

---

## Executive Summary

VESPAW's core standard PAW formulation — plane-wave Hartree and $\mathbf{G}=0$ Ewald cancellation (including charged-cell background cancellation), standard LDA/PBE/GGA enhancement factors and spin scaling, collinear PAW forces and stress, active Dudarev DFT+U + spin-orbit Hamiltonian/Pulay operators, and the core SCAN / r2SCAN / SCAN-L enhancement-factor algebra — is **mathematically sound and variationally consistent**.

The confirmed physics bugs and unphysical approximations cluster around specific features:
1. **Pair-potential multipoles (`PAIRP_PAIRP`)** (`L1 + L2 >= 2` energy/potential corruption via preserved `FOFR`/`PC_FIRST` bug).
2. **SOC + Anderson/Pulay density mixing** (wipes `AIMAG(DENMAT)` to zero, forcing `EONSSO = 0.0` identically).
3. **Meta-GGA (`TSCANDELOC`) and `SCAN-L`** (unsymmetrized `TAU_V`, missing interstitial XC + orbital-$\tau$ stress tensor, cached angular-quadrature truncation, missing gradient terms for `LMRX=1`, unscaled FD steps, unprotected $1/R(1)^2$ origin blowup).
4. **Space-group symmetry & Brillouin-zone mesh** (`NOP > 48` stack overflow for conventional/supercells, broken anisotropic k-mesh reduction, `{-1,0,1}` non-group mismatch, transposed `GBAS` in tetrahedra).
5. **`GAMMASUPER=T` root causes** (missing `REAL(...)` in `PLANEWAVE$SCALARPRODUCT`, half-sized nonlocal PAW forces, 2x out-of-bounds `OCC` indexing).
6. **Occupations & MD energy conservation** (inverted entropy force sign in `DYNOCC$PROPAGATE`, double-counted `-TS` in `ECONS`, inverted `TFIXSPIN` branch in `DYNOCC_EPOT`, broken `DYNOCC_INIOCCBYENERGY` modes).
7. **DFT-D3 (`vespaw_vdw.f90`)** (skipped `(NAT,NAT)` self-images, 4x CN / 2x energy self-image overcounting, flipped CN-force signs, wrong cutoff-shift derivative).
8. **DFT functional edge cases (`vespaw_dft.f90`)** (PW91 `D2EXC` doubling, `TXALPHA` OOB loop index, missing `RETURN` in `EXCHANGE_X2/X3`, `EPSC_N` jump, sticky globals).
9. **Feature-specific & structural limitations** (incomplete forces/stress for local hybrids, noncollinear one-center XC breaking collinear equivalence, charged-cell one-center `V_back` mismatch, `POTENTIAL_CONFINE` force sign + MPI reduction, `COSMO` `GAMMA` energy addition).

---

## Quick-Reference Triage Table

| ID | Subsystem | Severity | Primary Location | Short Summary | Status |
|---|---|---|---|---|---|
| `P1` | Pair potential | **Critical** | [`vespaw_pairpotential.f90:666-677`](../src/vespaw_pairpotential.f90#L666-L677) | `PC_FIRST` / `FOFR` clobber corrupts `EPAIR`, `VQLM` ($L_1+L_2\ge 2$); `FORCE` uses uncorrupted gradient | **Fixed** |
| `P2` | SOC + Mixing | **Critical** | [`vespaw_waves1.f90:1981-1992`](../src/vespaw_waves1.f90#L1981-L1992) | Anderson/Pulay casts `DENMAT` to real, wiping `EONSSO` to `0.0` (also fixed Pulay `DENMAT` extrapolation) | **Fixed** |
| `P3` | Meta-GGA (`TSCANDELOC`) | **Critical** | [`vespaw_waves1.f90:2959-2978`](../src/vespaw_waves1.f90#L2959-L2978) | `TAU_V` is never symmetrized with `SYMMETRY$RHO` when `SYMMETRY=T` | **Fixed** |
| `P4` | Meta-GGA / SCAN-L Stress | **Critical** | [`vespaw_potential.f90:919-951`](../src/vespaw_potential.f90#L919-L951) | Entire interstitial XC + orbital-$\tau$ stress tensor omitted (`PSTAUCORE` only) | **Fixed** |
| `P5` | Meta-GGA Quadrature | **Critical** | [`vespaw_scannsph.f90:169-170`](../src/vespaw_scannsph.f90#L169-L170) | Cached angular grid loops `NTH*NPH` instead of `NTHSAVE*NPHSAVE`, truncating sphere integral | **Fixed** |
| `P6` | Meta-GGA (`LMRX=1`) | **High** | [`vespaw_scantau.f90:529-564`](../src/vespaw_scantau.f90#L529-L564) | `AUGMENTATION_SCAN_POINTWISE` drops $-\nabla\cdot(\partial e_{xc}/\partial\nabla n)$ | **Fixed** |
| `P7` | Meta-GGA FD Steps & Spin | **High** | [`vespaw_potential.f90:2148-2222`](../src/vespaw_potential.f90#L2148-L2222) | Unscaled `1.D-10` FD floor (`D`, `DTAU`); minority spin floored up to `1.D-8` | **Fixed** |
| `P8` | Meta-GGA Origin & Race | **High** | [`vespaw_scannsph.f90:349`](../src/vespaw_scannsph.f90#L349) | Unprotected `1/R(1)**2 = 1e16` division; strict `< 1e-8`; OpenMP race in `NSPH_SCAN_BUILDGRID` | **Fixed** |
| `P9` | Symmetry (`NOP > 48`) | **Critical** | [`vespaw_kpoints.f90:442-451`](../src/vespaw_kpoints.f90#L442-L451) | `SYMMETRY$MAKEKGRID` overflows `BRILLOUIN$MSHSYM` stack `OP(3,3,48)` on supercells | **Fixed** |
| `P10` | BZ Integration | **High** | [`vespaw_brillouin.f90:1158-1180`](../src/vespaw_brillouin.f90#L1158-L1180) | `BRILLOUIN_REDUZ` omits $N_\alpha/N_\beta$ ratio on anisotropic k-meshes; transposed `GBAS` | **Fixed** |
| `P11` | `GAMMASUPER=T` | **Critical** | [`vespaw_fft.f90:2888-2901`](../src/vespaw_fft.f90#L2888-L2901) | Missing `REAL(...)` doubles imag part; `1/2` nonlocal force; 2x OOB `OCC` indexing | **Fixed** |
| `P12` | Dynamic Occupations | **Critical** | [`vespaw_occupations.f90:2015-2017`](../src/vespaw_occupations.f90#L2015-L2017) | Wrong `-TEMP*DSVAR` sign minimizes $E+TS$ (`-T`) instead of $E-TS$ (also fixed Newton `Q1`/potentials) | **Fixed** |
| `P13` | MD Energy `ECONS` | **Critical** | [`vespaw_driver.f90:1398-1411`](../src/vespaw_driver.f90#L1398-L1411) | `-TS` added into `TOTAL ENERGY` and again via `HEAT`, tracking $E-2TS$ | **Fixed** |
| `P14` | Spin Occupations | **High** | [`vespaw_occupations.f90:1701-1705`](../src/vespaw_occupations.f90#L1701-L1705) | Inverted `IF(.NOT.TFIXSPIN)` in `DYNOCC_EPOT`; 4 bugs in `DYNOCC_INIOCCBYENERGY`; `MERMIN` OOB; `SOFX`/`XOFF`/`TETRA`/`MODOCC` | **Fixed** |
| `P15` | DFT-D3 Dispersion | **Critical** | [`vespaw_vdw.f90:443-665`](../src/vespaw_vdw.f90#L443-L665) | Skips `(NAT,NAT)` (`NAT=1` gives 0); 4x CN / 2x E self-images; flipped CN forces; wrong `GRAD` | **Fixed** |
| `P16` | Core DFT (`PW91`/`Xalpha`) | **Critical** | [`vespaw_dft.f90:1044,1212`](../src/vespaw_dft.f90#L1044) | PW91 `D2EXC` doubled (`+D2EXC`); `TXALPHA` OOB index `I=NSPIN+1`; missing `RETURN` in `X2/X3`; `PW91G` jump; init/globals | **Fixed** |
| `P17` | Charged Cells (`RHOB/=0`) | **High** | [`vespaw_augmentation.f90:2281-2450`](../src/vespaw_augmentation.f90#L2281-L2450) | `PSHARTREE` includes `QLM(1)*int g_0 V_back`, `ADJUSTVQLM` omits it from `DATH` | **Fixed** |
| `P18` | Local Hybrids (`SCAN0r`/SOC) | **High** | [`vespaw_lmto.f90:5326-5419`](../src/vespaw_lmto.f90#L5326-L5419) | `TSCANCORR=T` double-counts correlation; `LHFWEIGHT`/`HAMIL_ONSITE`; `ROBERT_MAP`/`RADXC` fixed (`DENMAT_NEW%MAT` real-only deferred) | **Partial/Fixed** |
| `P19` | Confinement / Hartree / COSMO | **High** | [`vespaw_potential.f90:2430-2433`](../src/vespaw_potential.f90#L2430-L2433) | `POTENTIAL_CONFINE` sign + `MPE$COMBINE`; `HARTREE` symmetric `TRANSPOSE(CC)` stress; `RESET`/`REPORT`; `COSMO` `+GAMMA` & `NITER` | **Fixed** |
| `P20` | Memory / OOB Bugs | **High** | [`vespaw_waves2.f90:5109-5261`](../src/vespaw_waves2.f90#L5109-L5261) | `FIXRHO` `LMRXX` vs `LMNXX`; `TOTALSPIN` OOB `OCC` + combine; `SPINS` `4*NAT`; `AUGMENTATION_INI/XC`, `EXTERNAL1CPOT` | **Fixed** |

---

## Part 1: Confirmed Physics & Mathematical Bugs

### 1. Pair Potential Multipole Corruption (`PAIRP_PAIRP`)
- **Location:** [`src/vespaw_pairpotential.f90:666-677`](../src/vespaw_pairpotential.f90#L666-L677) (`PAIRP_PAIRP`)
- **Code:**
  ```fortran
  IF(PC_FIRST(IT)) THEN
    SVAR=W12*HY(LM3,N3)
  ELSE
    SVAR=W12*HDIFF(PC_L3(IT)-1,N3+1)*Q12*YLM(LM3)
  END IF
  EPAIR=EPAIR+SVAR*Q12
  VQLM1(LM1)=VQLM1(LM1)+SVAR*Q2
  VQLM2(LM2)=VQLM2(LM2)+SVAR*Q1
  W12=W12*Q12
  FORCE(1)=FORCE(1)-W12*FY(1,LM3,N3)
  ```
- **Mathematical Proof & Physical Impact:**
  The `PAIRP_CACHE_MODULE` refactor intentionally preserved a legacy `FOFR` variable-overwrite bug via `PC_FIRST(IT)` so regression outputs would stay unchanged. Before refactoring, `FOFR` (representing the radial prefactor $W_{12} H_{l_3,n_3}(R) Y_{LM_3}(\hat{\mathbf{R}})$) was overwritten inside the inner force loop over `L4` by `FAC*(HS(L4,N4)-HB(L4,N4))*QLMT1*QLMT2`.
  Consequently, on every 2nd+ non-zero $M_3$ for any $(L_1,M_1,L_2,M_2,L_3)$ with $L_1 + L_2 \ge 2$:
  1. `EPAIR` accumulates a spurious **quartic** $Q_1^2 Q_2^2$ term using the wrong radial derivative `HDIFF(L3-1, N3+1)` instead of `HDIFF(L3, N3)` (and using the unnormalized `YLM(LM3)` factor from the wrong shell).
  2. `VQLM1`/`VQLM2` are **not** the derivatives $\partial E_{\text{pair}}/\partial Q$ of even the corrupted energy (missing a factor of 2 on the quartic $Q_1^2 Q_2^2$ term).
  3. `FORCE` uses the **uncorrupted** `FY(:,LM3,N3)` gradient, so $\mathbf{F} \neq -\partial E_{\text{pair}}/\partial \mathbf{R}$ and $V_{LM} \neq \partial E_{\text{pair}}/\partial Q_{LM}$.
  (For silicon test cells with cubic site symmetry where $Q_{LM>1}$ is small/non-zero, this creates $\sim 10^{-6}\text{ Ha}$ shifts; for distorted, polar, or $d$/$f$-electron systems with large $L \ge 1$ multipoles, it corrupts multipole electrostatics and forces directly.)
- **Fix & Verification (2026-11-30):**
  Removed `PC_L3`, `PC_FIRST`, and the buggy `ELSE` branch in `PAIRP_PAIRP` so every triplet uses `SVAR = W12 * HY(LM3, N3)`.
  - Standalone central finite-difference test (`LRXX=4`, $L=0..4$, 25 multipole channels): `max|VQLM1 - dE/dQ1| = 1.01e-11`, `max|VQLM2 - dE/dQ2| = 7.93e-12`, `max|FORCE - (-dE/dR)| = 2.67e-11`.
  - Regression testsuite: `si_pbe`, `si8_gamma`, `h2o_dipole`, and `nio_afm` pass; in `si_forces`, `fd: force:SI2:x` passes (`-0.013834638` vs central FD `-0.013833516`, diff `1.12e-6 < tol 5e-6`), while the tightly pinned `dav_var` references shift as expected by `+2.44e-7 Ha` (`energy`) and `-7.73e-7 Ha/bohr` (`force:SI2:x`), and `si_relax` (`lbfgs_atoms`) shifts as expected by `+1.98e-7 Ha` (re-referenced 2026-12-01; `ideal` vs `lbfgs_atoms` spread `0.0`). On the full suite (`testsuite/run.py`), `20/20` non-ASE cases pass (`yaml_frontend`/`yaml_raw` require external `ase`).

---

### 2. Spin-Orbit Coupling Energy Wiped to Zero by Anderson/Pulay Mixing
- **Locations:** [`src/vespaw_waves1.f90:1981-1992`](../src/vespaw_waves1.f90#L1981-L1992) (`WAVES_MIXRHO`), vs [`src/vespaw_onsite.f90:155-159, 280-308, 389`](../src/vespaw_onsite.f90#L280-L308) (`ONSITE$ETOT`)
- **Code:**
  ```fortran
  ALLOCATE(DENMATR(DENDIM))
  DENMATR=RESHAPE(REAL(DENMAT,KIND=8),(/DENDIM/))
  IF(MIXERTYPE.EQ.'ANDERSON') THEN
    CALL WAVES_MIXRHO_ANDERSON(...,DENMATR,...)
  ELSE
    CALL WAVES_MIXRHO_PUL(...,DENMATR,...)
  END IF
  ...
  DENMAT=RESHAPE(CMPLX(DENMATR,0.D0,KIND=8),SHAPE(DENMAT))
  ```
- **Mathematical Proof & Physical Impact:**
  Under `ANDERSON` or `PULAY` density mixing, `DENMAT` is unconditionally cast to `REAL(DENMAT)` and written back as `CMPLX(DENMATR, 0.D0, KIND=8)` right before `ONSITE$ETOT` evaluates DFT+U and spin-orbit coupling.
  In VESPAW's real spherical harmonics basis, matrix elements $\langle Y_j | \mathbf{L} | Y_i \rangle$ are **purely imaginary** and antisymmetric. Because `DH_SO` is proportional to $K_{ji} \langle j | \mathbf{L} | i \rangle \cdot \boldsymbol{\sigma}$, the SOC energy `EONSSO` depends **exclusively** on `AIMAG(DENMAT(:,:,2:4,:))`. Zeroing the imaginary part forces **`EONSSO = 0.0` identically** while `DH` (added to the Hamiltonian) still includes the full SOC interaction — breaking energy vs eigenvalue/force consistency and dropping imaginary parts of noncollinear DFT+U. (`MD` and `VARIATIONAL` mixers bypass this real-only truncation.)

---

### 3. Meta-GGA (`TSCANDELOC`, SCAN / r2SCAN) & `SCAN-L` Bugs

#### 3.1 `TAU_V` Is Never Symmetrized When `SYMMETRY=T`
- **Location:** [`src/vespaw_waves1.f90:2959-2978`](../src/vespaw_waves1.f90#L2959-L2978) (`WAVES_VOFRHO`)
- **What's wrong:** When IBZ k-point reduction (`NOP > 1`) is active, `WAVES$TAU` ([`src/vespaw_waves1.f90:4379-4391`](../src/vespaw_waves1.f90#L4379-L4391)) accumulates $\tau(\mathbf{r}) = \frac{1}{2}\sum f_{n\mathbf{k}} |\nabla\tilde{\psi}_{n\mathbf{k}}|^2$ only over irreducible k-points. `WAVES_VOFRHO` calls `SYMMETRY$RHO` on `RHO_V` (summing over space-group operations to restore full BZ symmetry), but passes `TAU_V` directly into `POTENTIAL$SETTAU` **without calling `SYMMETRY$RHO`**.
- **Impact:** Breaks crystal symmetry in meta-GGA, creates spurious mismatch between unsymmetrized `TAU_V` and symmetrized `RHO_V` / $\tau_W = |\nabla \tilde{n}|^2/(8\tilde{n})$ (triggering artificial $\tau < \tau_W$ clamping), breaks PAW cancellation against one-center `PSTAU` (constructed from symmetrized `DENMAT`), and applies an unsymmetrized $v_\tau$ to IBZ wavefunctions.

#### 3.2 Missing Interstitial XC + Orbital-$\tau$ Stress Tensor in `TSCANDELOC` and `TSCANL`
- **Location:** [`src/vespaw_potential.f90:919-951, 1005-1008`](../src/vespaw_potential.f90#L919-L951) (`POTENTIAL_VOFRHO`), [`src/vespaw_waves1.f90:3346-3605, 4335-4409`](../src/vespaw_waves1.f90#L3346-L3605)
- **What's wrong:** Neither `POTENTIAL_XC_TSCAN` nor `POTENTIAL_XC_SCANL` accepts `TSTRESS` or computes any interstitial XC stress (volume $\delta_{ij} \varepsilon_{\text{xc}}$, density derivative, gradient $\nabla n$ stress, Laplacian stress, or kinetic orbital stress $-\sum_n f_n \int v_\tau \mathrm{Re}[(\partial_\alpha \tilde{\psi}_n)^*(\partial_\beta \tilde{\psi}_n)]\,d^3r$), yet `POTENTIAL_VOFRHO` adds only the partial `PSTAUCORE` (line 942) and `PSCORE` (line 1008) stress into `STRESST`. Any stress or cell optimization with `TSCANDELOC=T` or `TSCANL=T` (`DFT TYPE=20`) silently omits the entire plane-wave XC stress.
- **Fix & Verification (2026-12-01):** Implemented interstitial XC stress in `POTENTIAL_XC_TSCAN`, orbital-$\tau$ kinetic stress in `WAVES_TAUSTRESS_KPT`/`WAVES$TAUSTRESS` (`vespaw_scankinden.f90`, `vespaw_waves1.f90`), and an explicit `ERROR$STOP` if `TSTRESS` is requested with deorbitalized `TSCANL` (`DFT TYPE=20`). Verified against central FD on `NSPIN=1` sheared Si2 (shear `diff = 4.98e-4 eV`, trace within `0.19%`) and `NSPIN=2` H3 at `h=2e-5` (shear `2*S01 = -1.470743` vs FD `-1.470750 eV`, `diff = +7.0e-6 eV`; trace `-3.967022` vs FD `-3.967000 eV`, `diff = -2.2e-5 eV`; tensor asymmetry `|S01-S10| = 0.00e+00 eV`).

#### 3.3 Quadrature Grid Cache Mismatch Truncates Angular Integration
- **Locations:** [`src/vespaw_scannsph.f90:66`](../src/vespaw_scannsph.f90#L66) (`NSPH_SCAN_BUILDGRID`), [`L169-L170`](../src/vespaw_scannsph.f90#L169-L170) (`AUGMENTATION_SCAN_NSPH`), [`L430-L431`](../src/vespaw_scannsph.f90#L430-L431) (`AUGMENTATION_SCANC_NSPH`)
- **What's wrong:** `NSPH_SCAN_BUILDGRID` reuses a previously allocated finer angular grid when `NTH <= NTHSAVE .AND. NPH <= NPHSAVE`. Its quadrature weights `QUADW(1:NTHSAVE*NPHSAVE)` sum to $4\pi$ over the full cached grid. However, `AUGMENTATION_SCAN_NSPH` and `AUGMENTATION_SCANC_NSPH` compute `NQUAD = NTH*NPH` instead of `NTHSAVE*NPHSAVE` (unlike `AUGMENTATION_XC_NSPH` line 615), integrating over only a fraction of the sphere whenever a smaller-`LX` atom runs after a larger-`LX` atom.

#### 3.4 Missing Gradient Term in `AUGMENTATION_SCAN_POINTWISE` (`LMRX=1` Atoms or `LNSPH=F`)
- **Location:** [`src/vespaw_scantau.f90:529-564`](../src/vespaw_scantau.f90#L529-L564), called from [`src/vespaw_augmentation.f90:4614-4626`](../src/vespaw_augmentation.f90#L4614-L4626) and [`src/vespaw_lmto.f90:6842-6853`](../src/vespaw_lmto.f90#L6842-L6853)
- **What's wrong:** `AUGMENTATION_SCAN_POINTWISE` computes only the local derivative `VXCLOC = d(EXCDENS)/d(RHOT)` at fixed $\nabla\rho$ and $\tau$, completely omitting $-\nabla\cdot(\partial e_{xc}/\partial \nabla n)$. Any `LMRX=1` atom ($s$-only setups such as H, He) under `TSCANDELOC=T` (or spherical `LMTO_RADXCTAU_WITHCUT`) gets a non-variational exchange potential that fails to cancel the plane-wave PS potential inside the sphere (and when `TCORR=.TRUE.`, correlation includes the gradient term via `SCANC_ONECENTER` while exchange drops it).

#### 3.5 Unscaled Finite-Difference Steps & Minority-Spin Floor in `POTENTIAL_XC_TSCAN`
- **Locations:** [`src/vespaw_potential.f90:2148-2149, 2178-2222`](../src/vespaw_potential.f90#L2148-L2222), [`src/vespaw_scannsph.f90:281, 483`](../src/vespaw_scannsph.f90#L281), [`src/vespaw_scantau.f90:576`](../src/vespaw_scantau.f90#L576)
- **What's wrong:**
  1. `POTENTIAL_XC_TSCAN` uses `D = MAX(1.D-6*G2, 1.D-10)` without scaling the `1.D-10` floor by $n^{8/3}$ (unlike one-center SCAN at `vespaw_scannsph.f90:311, 487`). At $n = 10^{-5}$, reduced gradient $s=1$ has $|\nabla n|^2 \approx 1.8\times 10^{-12}$, so `D = 1e-10` jumps $s$ from $1$ to $\sim 7.5$ in one step. The same unscaled `1.D-10` floor affects `DTAU = MAX(1.D-6*ABS(TAU), 1.D-10)` across all SCAN $\tau$-derivative routines (at $n=10^{-7}$, $\tau_{\text{unif}} \approx 6\times 10^{-12}$, jumping $\alpha$ by $\Delta\alpha \approx 17$ in vacuum/low-density tails).
  2. `POTENTIAL_XC_TSCAN` (and `POTENTIAL_XC_SCANL` at lines `1915-1916, 1975-2004`) floors minority spin density **up** to `RHOMIN = 1.D-8` (`RHOUP=MAX(...,RHOMIN)`, `RHODN=MAX(...,RHOMIN)`). In fully spin-polarized regions ($n_\downarrow \approx 0$), this injects artificial spin-down density above `SCAN_XSIG_TAU`'s `1.D-10` cutoff and yields large spurious derivatives (`VXDN` $\sim -4\times 10^{-3}\text{ Ha}$, `VTXDN`, `GVDN2`), disagreeing with one-center SCAN (which zeroes $2n_\sigma < 10^{-8}$).

#### 3.6 Unprotected $1/R(1)^2 = 10^{16}$ Origin Blowup, Off-by-One Threshold, and OpenMP Race
- **Locations:** [`src/vespaw_radial.f90:1470, 1560`](../src/vespaw_radial.f90#L1470) (`R(1) = 1.D-8`); [`src/vespaw_scannsph.f90:349, 516, 618, 648, 696`](../src/vespaw_scannsph.f90#L349); [`src/vespaw_augmentation.f90:925-933, 4447-4451, 4752-4757`](../src/vespaw_augmentation.f90#L4447-L4451); [`src/vespaw_waves1.f90:4801-4802`](../src/vespaw_waves1.f90#L4801-L4802)
- **What's wrong:**
  1. `AUGMENTATION_SCAN_NSPH`, `AUGMENTATION_SCANC_NSPH`, `AUGMENTATION_SCANL_SPIN`, `AUGMENTATION_SCANL_POINTWISE`, and `AUGMENTATION_LAPRHO` (for $L=0$, `LM=1`, gated out by `IF(L.GT.0)`) divide finite-difference radial derivatives by `R(:)**2` or `2/R(:)` at `IR=1` without origin guards, amplifying `IR=1` discretization errors by $1/R(1)^2 = 10^{16}$.
  2. `AUGMENTATION_XC_NSPH` uses strict inequalities (`R .GT. 1.D-8` / `R .LT. 1.D-8`) when `SHLOG` sets `R(1) = 1.D-8` exactly, so `VXC(1,:,:)` is never copied from `VXC(2,:,:)` while its gradient divergence term is zeroed.
  3. Under `ANGULARXC=T` (`TXCEXACT=.TRUE.`) with `TTSCANDELOC=.FALSE.`, `WAVES$SPHERE` parallelizes atoms with `!$omp parallel do`; if atom 1 has smaller `LMRX` than a later atom (e.g. O before Ni/Fe), worker threads concurrently deallocate/reallocate shared module arrays in `NSPH_SCAN_BUILDGRID` (data race / double-free).

---

### 4. Space-Group Symmetry & Brillouin-Zone Integration Bugs

#### 4.1 Stack Buffer Overflow for Any Cell with `NOP > 48` When `SYMMETRY=T`
- **Locations:** [`src/vespaw_kpoints.f90:355, 442-451`](../src/vespaw_kpoints.f90#L442-L451) (`SYMMETRY$MAKEKGRID`), [`src/vespaw_brillouin.f90:707-709, 733-734, 3238`](../src/vespaw_brillouin.f90#L707-L734) (`BRILLOUIN$MSHSYM`, `BRILLOUIN_COMPLETE`)
- **What's wrong:** `SYMMETRY$MAKEKGRID` passes all `NOP` space-group operations (up to `NOPX=1536`, including pure translations and non-primitive copies) into `BRILLOUIN$MSHSYM` **without deduplicating the $3\times 3$ point-group rotation matrices**. `BRILLOUIN$MSHSYM` copies all `NSYM = NOP` operations into stack-allocated `OP(3,3,48)` (and `GENERATOR(3,3,48)` in `BRILLOUIN_COMPLETE`). Any conventional cell or supercell with `SYMMETRY=T` (e.g. 2-atom BCC `NOP=96`, 4-atom FCC `NOP=192`, 8-atom Si `NOP=192`) writes past `OP(3,3,48)`, causing stack corruption or `SIGSEGV`.

#### 4.2 Broken k-Point Reduction for Anisotropic k-Meshes
- **Location:** [`src/vespaw_brillouin.f90:1158-1180`](../src/vespaw_brillouin.f90#L1158-L1180) (`BRILLOUIN_REDUZ`)
- **Code:**
  ```fortran
  I1=2*I1+ISHIFT(1)
  I2=2*I2+ISHIFT(2)
  I3=2*I3+ISHIFT(3)
  J1=IO(1,1,I)*I1+IO(1,2,I)*I2+IO(1,3,I)*I3
  ```
- **Mathematical Proof:** Since $k_\alpha = (2I_\alpha + s_\alpha)/(2N_\alpha)$, applying point-group matrix $O$ gives rotated integer index $J_\alpha = \sum_\beta O_{\alpha\beta} \frac{N_\alpha}{N_\beta} (2I_\beta + s_\beta)$. `BRILLOUIN_REDUZ` omits the $N_\alpha / N_\beta$ ratio and never checks whether $O$ actually leaves the anisotropic mesh invariant (`MOD(O(a,b)*N(a), N(b)) == 0`), merging inequivalent k-points with corrupt weights whenever $O$ mixes axes with $N_\alpha \neq N_\beta$ (e.g., $4\times 4\times 2$ on a cubic lattice).

#### 4.3 `{-1,0,1}` Search Limit in `SYMMETRY$FIND` Creates a Non-Group Mismatch
- **Locations:** [`src/vespaw_kpoints.f90:370-377`](../src/vespaw_kpoints.f90#L370-L377), [`src/vespaw_brillouin.f90:758`](../src/vespaw_brillouin.f90#L758)
- **What's wrong:** `SYMMETRY$FIND` restricts fractional space-group matrix entries to `{-1, 0, 1}`. For skewed / non-Niggli cells where valid lattice operations contain $\pm 2$, two matrices in `{-1,0,1}` can multiply to produce $\pm 2$. `BRILLOUIN$MSHSYM` calls `BRILLOUIN_COMPLETE` (which closes the group and *adds* the $\pm 2$ operations for k-point weights), while `SYMMETRY$RHO`, `SYMMETRY$DENMAT`, `SYMMETRY$FORCE`, and `SYMMETRY$STRESS` average over the incomplete non-group.

#### 4.4 Hardcoded `LMX=16` in `SYMMETRY$DENMAT` & Transposed `GBAS` in Tetrahedra
- **Locations:** [`src/vespaw_kpoints.f90:267-270, 448-451, 713, 748-751`](../src/vespaw_kpoints.f90#L713-L751), [`src/vespaw_brillouin.f90:1037, 1428-1430`](../src/vespaw_brillouin.f90#L1428-L1430)
- **What's wrong:**
  1. `SYMMETRY$DENMAT` hardcodes `LMX=16` ($l \le 3$) with no bounds check, indexing `YLMROT(17:25, 17:25)` out of bounds for any setup containing $g$-projectors ($l=4$).
  2. `GBASS` stores reciprocal lattice vectors in **columns** (`kpoints.f90:187`, `occupations.f90:2664`), yet `BRILLOUIN_BASDIV:1037` and `BRILLOUIN_TETDIV:1428-1430` index **rows** `GBAS(I, 1:3)` — and callers pass `DUMMYRBAS = I` instead of `RBAS`, defeating shortest-diagonal selection in Blöchl tetrahedra for non-cubic cells.
  3. **Minor leak / missing guard:** `STRCIN_KPOINT` + `STRCIN_SYMMETRY` reallocate `BRILLOUIN` pointer arrays (`XK`, `IRRKP`, `IKP`, `MULT`) without deallocating the first set; `SYMMETRY_RHOFULL` ([`kpoints.f90:595, 623-653`](../src/vespaw_kpoints.f90#L595)) lacks an explicit `NDIMD=4` guard (currently blocked higher up at `waves1.f90:1889`).

---

### 5. Root Cause of Broken `GAMMASUPER=T` (`TSUPER=.TRUE.`)
[`doc/KNOWN_ISSUES.md`](./KNOWN_ISSUES.md) marks `LGAMMASUPER` broken. Source inspection identified three specific mathematical/indexing root causes (plus unzeroed `NGAMMA` imaginary parts):
1. **Complex inner products double spurious imaginary parts instead of cancelling them:** [`src/vespaw_fft.f90:2888-2901`](../src/vespaw_fft.f90#L2888-L2901) (`PLANEWAVE$SCALARPRODUCT`) and [`src/vespaw_gpu_backend.cu:1471-1481`](../src/vespaw_gpu_backend.cu#L1471-L1481) (`kernel_adjust_tsuper_gweight`). For real $\Gamma$-point functions on the half-sphere, $F_1^*(G)F_2(G) + F_1^*(-G)F_2(-G) = 2\,\mathrm{Re}[F_1^*(G)F_2(G)]$. Multiplying the complex matrix by `2.D0` *without* taking `REAL(...)` instead produces $+2i\,\mathrm{Im}\sum_{G\neq 0} F_1^*(G)F_2(G)$, leaking imaginary parts into `PROJ`, `OVERLAP`, and biasing `DENMAT` positively via $\mathrm{Re}^2 + \mathrm{Im}^2$ ([`vespaw_waves1.f90:4108-4119`](../src/vespaw_waves1.f90#L4108-L4119)).
2. **Nonlocal PAW forces & off-diagonal stress are missing a factor of 2:** [`src/vespaw_waves1.f90:7058-7074`](../src/vespaw_waves1.f90#L7058-L7074) (`WAVES_PROFORCE`) and [`src/vespaw_gpu_backend.cu:3768`](../src/vespaw_gpu_backend.cu#L3768) (`vespaw_gpu_force_nonlocal`) use `scale = 2.0 * GWEIGHT` regardless of `TSUPER` (whereas `TSUPER` needs another factor of 2 from the missing half-sphere conjugate pairs, plus subtracting `NGAMMA` for `SDIAG`), making nonlocal forces **half** the true value.
3. **Out-of-bounds `OCC` indexing (2x past end of `OCC`):** `WAVES_FORCE_ADDHTBC` ([`src/vespaw_waves1.f90:5206-5218`](../src/vespaw_waves1.f90#L5206-L5218)) and `LMTO_NTBODENMAT_NEW` ([`src/vespaw_lmto.f90:3441-3453`](../src/vespaw_lmto.f90#L3441-L3453)) check `IF(TINV)` instead of `IF(TINV .AND. NBH.NE.NB)` (unlike `WAVES_DENMAT:4087`), indexing `OCC(1:2*NB)` out of bounds of `OCC(NB)` under `TSUPER` (and reading `OCC(NB+1)` out of bounds for any odd `NB` even with `TSUPER=.FALSE.`).
4. **Unzeroed `AIMAG(PSI(NGAMMA))`:** `WAVES_HPSI_OPSI` ([`vespaw_waves1.f90:5761-5769`](../src/vespaw_waves1.f90#L5761-L5769)), `WAVES_INITIALIZERANDOM`, and `WAVES_GRAMSCHMIDT` do not enforce zero imaginary part at the $\mathbf{G}=0$ index `NGAMMA`.
- **Fix & Verification (2026-12-01):** Fixed `PLANEWAVE$SCALARPRODUCT` and GPU `kernel_adjust_tsuper_gweight` to take the real part (`2*Re(...) - Re(NGAMMA)`), updated `WAVES_PROFORCE` (`GW=2` for `IG/=NGAMMA`, `GW=1` at `NGAMMA`) and GPU `vespaw_gpu_force_nonlocal` (`scale = (tsuper ? 4.0 : 2.0) * gweight`), guarded `WAVES_FORCE_ADDHTBC`/`LMTO_NTBODENMAT_NEW` with `TINV.AND.NBH.NE.NB` and odd-`NB` bounds, zeroed `AIMAG(NGAMMA)` in `WAVES_HPSI_OPSI`/`WAVES_GRAMSCHMIDT`, and set `TREALSUB=(NB.NE.NBH).OR.GSET%TSUPER` with real eigensolvers (`CG_DIAGC8`/`CG_GENDIAGC8` calling `LIB$DIAGR8`/`LIB$GENERALEIGENVALUER8`) in `vespaw_cg.f90`. Verified on displaced 8-atom Si (`GAMMASUPER=T` CPU & GPU vs `GAMMASUPER=F`: `|dE| = 0.00e+00 Ha`, `max|dF| = 8.42e-8 Ha/Bohr`, `max|dS| = 7.45e-6 eV`) and `testsuite/run.py si8_gamma` (`1/1 PASS`).

---

### 6. Finite-Temperature Occupations, Smearing & MD Energy Conservation Bugs

*(Note: VESPAW implements Fermi-Dirac Mermin smearing `SAMP` and $T=0$ improved tetrahedra `TETRA+`; Methfessel-Paxton, cold smearing, and Gaussian smearing are not implemented.)*

#### 6.1 Wrong Entropy-Force Sign in `DYNOCC$PROPAGATE` (Minimizes $E + TS$ at $-T$!)
- **Location:** [`src/vespaw_occupations.f90:236-238, 2009-2018`](../src/vespaw_occupations.f90#L2009-L2018)
- **Code:**
  ```fortran
  237: S=-(F*LOG(F)+(1.D0-F)*LOG(1.D0-F))
  238: DS=-(LOG(F)-LOG(1.D0-F))*DF
  ...
  2016: EPOT=EPOT-FMAX*WKPT(IKPT)*TEMP*SVAR
  2017: FORCE=FORCE-TEMP*DSVAR
  ```
- **Mathematical Proof:** `S >= 0` increases from $0$ at $x=0$ to $\ln 2$ at $x=0.5$, so $dS/dx > 0$ near $x=0^+$. For the Mermin free energy $\Omega = E - TS - \mu N$, the generalized force is $F_x = -\partial\Omega/\partial x = -\epsilon\,\frac{df}{dx} \mathbf{+} T\,\frac{dS}{dx} + \mu\,\frac{df}{dx}$. Line 2017 subtracts **`-TEMP*DSVAR`** instead of adding **`+TEMP*DSVAR`**. Setting $F_x = 0$ solves $f = [1 + \exp(-(\epsilon-\mu)/T)]^{-1}$ (effectively **negative temperature $-T$**): dynamical occupations push *away* from $0.5$ toward $0$ and $1$, violating energy conservation against `EPOT = -TS`.

#### 6.2 Double Counting of `-TS` in Conserved MD Energy `ECONS`
- **Location:** [`src/vespaw_driver.f90:407-409, 1394-1411`](../src/vespaw_driver.f90#L1394-L1411)
- **Code:** Line 408 adds `EPOT` (`-TS`) into `'TOTAL ENERGY'`, and then lines 1398 and 1411 compute:
  ```fortran
  ECONS=ECONS+EKINC-EFFEKIN+EKINP+ETOT
  ...
  CALL ENERGYLIST$RETURN('OCCUPATIONAL ENTROPY TERM (-TS)',HEAT)
  ECONS=ECONS+HEAT+OCCKIN
  ```
  `ECONS` counts `-TS` twice, tracking $E_{\text{kin}} + E - 2TS$ instead of $E_{\text{kin}} + E - TS$.

#### 6.3 Inverted `IF(.NOT.TFIXSPIN)` in `DYNOCC_EPOT`
- **Location:** [`src/vespaw_occupations.f90:1701-1705`](../src/vespaw_occupations.f90#L1701-L1705)
- **What's wrong:** The `IF(.NOT.TFIXSPIN)` / `ELSE` branches are swapped relative to `TFIXTOT` (lines 1696-1700):
  - Under fixed spin (`TFIXSPIN=.TRUE.`, zero magnetic field), it hits `ELSE` and adds a spurious **`-SPINPOT*S0`** into `EPOT`, `TOTAL ENERGY`, and `OCCUPATIONAL ENTROPY TERM (-TS)` (corrupting both `Energy without entropy` and `Extrapolated E(T->0)` in [`vespaw_protreport.f90:708-712`](../src/vespaw_protreport.f90#L708-L712)).
  - Under fixed external magnetic field (`TFIXSPIN=.FALSE.`), `SPINCHA` is reset to `S0` at line 2114, making `S0 - SPINCHA = 0` and silently dropping the Zeeman energy `-SPINPOT*S0`.

#### 6.4 Four Severe Bugs in `DYNOCC_INIOCCBYENERGY` (`TADIABATIC=T` / `'E'` Restart)
- **Location:** [`src/vespaw_occupations.f90:2387-2427`](../src/vespaw_occupations.f90#L2387-L2427)
  1. `NSPIN=2, TFIXTOT=T, TFIXSPIN=F` (lines 2395-2403): Calls `DYNOCC_MERMIN` independently per spin with fixed `0.5*(TOTCHA+SIGMA*SPINCHA)` instead of solving a common $\mu$, so **spin can never relax** in adiabatic occupation mode (and shifting `WORK` by `+SPINPOT*SIGMA` has zero effect and wrong sign).
  2. `NSPIN=2, TFIXTOT=T, TFIXSPIN=T` (lines 2388-2394): Overwrites `TOTPOT` with $\mu_\downarrow$ instead of $\frac{1}{2}(\mu_\uparrow+\mu_\downarrow)$ and never sets `SPINPOT`.
  3. `TFIXTOT=F, TFIXSPIN=F` (lines 2418, 2423): Line 2418 has inverted sign `0.5*(1 + DSIGN(1,SVAR))` (putting $f=0$ on deep occupied states and $f=1$ on high empty states!); line 2423 multiplies by `2/NSPIN` instead of `FMAX` (`F > 1 -> ACOS(-3) = NaN` in `DYNOCC_XOFF` for noncollinear spin).
  4. `TFIXTOT=F, TFIXSPIN=T` (lines 2424-2427): Ignores both flags and fixes `TOTCHA` with unconstrained spin.

#### 6.5 Additional Occupation Bugs
- **Newton update (`DYNOCC$PROPAGATE`):** [`src/vespaw_occupations.f90:2093-2098`](../src/vespaw_occupations.f90#L2093-L2098) resets `SPINPOT=0` (`TFIXTOT=T, TFIXSPIN=F`), resets `TOTPOT=0` (`TFIXTOT=F, TFIXSPIN=T`), and divides `(SPINCHA-S0)` by `S1` ($\partial S/\partial\mu$, zero when $\uparrow/\downarrow$ DOS match) instead of `Q1` ($\partial S/\partial B$).
- **`DYNOCC_MERMIN` (`EDFT$OCCUPATIONS`):** [`src/vespaw_occupations.f90:2497-2501`](../src/vespaw_occupations.f90#L2497-L2501) checks `INT(TOTCHA/FMAX) >= NBANDS` without dividing by `NSPIN`, falsely aborting spin-polarized `EDFT` runs unless `NB > TOTCHA` (>2x occupied bands per spin). Also lacks a `TEMP <= 0` guard before line 2527.
- **`DYNOCC_SOFX` / `DYNOCC_XOFF`:** [`src/vespaw_occupations.f90:219-221, 167-170`](../src/vespaw_occupations.f90#L219-L221) has inverted folding sign `+2*NINT(...)` for negative `X1` (`-1 -> -1 -> LOG(0) = NaN`), and `DX = 1/SIN(PI*X)` divides by zero at `F=0,1`.
- **`DYNOCC_TETRAINTERFACE` & `DYNOCC$MODOCC`:** [`src/vespaw_occupations.f90:2197-2203, 2274-2277`](../src/vespaw_occupations.f90#L2197-L2203) has wrong sign and factor-of-2 on `SPINPOT`, and `MODOCC` omits `WKPT(IKPT)` when `NKPT > 1`.
- **Fix & Verification (2026-12-01):** Fixed `DYNOCC$PROPAGATE` (`+TEMP*DSVAR` entropy force + Newton `Q1`/chemical-potential updates), removed duplicate `HEAT` from `ECONS` in `vespaw_driver.f90`, swapped `IF(.NOT.TFIXSPIN)` in `DYNOCC_EPOT`, fixed all 4 modes in `DYNOCC_INIOCCBYENERGY`, fixed `DYNOCC_MERMIN` `NSPIN` check + `TEMP <= 0` guard, and corrected `DYNOCC_SOFX`/`XOFF`/`TETRAINTERFACE`/`MODOCC`. Verified in `test_batch2.f90` (`DYNOCC_SOFX` folding err `2.22e-16`, `DYNOCC_MERMIN` `NSPIN=2` charge err `0.0`, `DYNOCC_EPOT` `TFIXSPIN` invariance `0.0`) plus `al_hot` / `nio_afm` / `si_pbe` regression passes.

---

### 7. DFT-D3 Dispersion Bugs (`vespaw_vdw.f90`)
- **Location:** [`src/vespaw_vdw.f90:124-125, 182-187, 434-665`](../src/vespaw_vdw.f90#L443-L665)
  1. **Last atom's self-images skipped (`NAT=1` returns `E=0, F=0`):** Lines `443-445` loop `DO IAT=1,NAT-1; DO JAT=IAT,NAT`, never executing `(NAT,NAT)`. Atom `NAT` omits all periodic self-image contributions to `CN(NAT)` and `E`. Any 1-atom primitive cell gives identically zero dispersion energy and forces.
  2. **Self-images (`IAT == JAT`) overcounted (4x in `CN`, 2x in `E`):** For `IAT == JAT` (atoms `1..NAT-1`), lines `462-463` add `DAMP` to both `CN(IAT)` and `CN(JAT)` over the full `[-IMAG,IMAG]^3` cube (counting each $\pm\mathbf{T}$ pair **4x** instead of **2x**), and lines `493-502` sum `E = E + E1` over both $+\mathbf{T}$ and $-\mathbf{T}$ without a `0.5` factor (**2x** energy).
  3. **Flipped sign on CN-chain-rule forces:** `DRIJ(LIN(a,b),:)` stores `R(:,min(a,b)) - R(:,max(a,b))` (lines `448-453`), yet lines `511-529` (`FIK`, `FJK`) and 3-body `TE63` (`590-618`: `FIL`, `FJL`, `FKL`) treat `DRIJ(IK,:)` as `R(:,IAT) - R(:,KAT)`, **flipping the force sign** whenever `KAT < IAT` or `KAT < JAT`.
  4. **Wrong derivative of cutoff-shifted pair potential in `DFTD3_PAIR`:** Lines `657-665` subtract constant cutoff shifts from `E6` and `E8`, then multiply those shifted `E6, E8` by `(6 + ...)/D` in `GRAD`, giving `GRAD != dE/dD`.
  5. **3-body `TE63` & plumbing bugs:** Lines `559-581` use stale `R0` left over from the last 2-body pair and ignore periodic shifts `IT1..IT6` in `DRIJ` force vectors; `IMAG == 0` leaves `RBAS` uninitialized inside `MATMUL(RBAS,0)`; `VDW$REPORT` declares `INTEGER(8) :: NFIL` (callers pass `INTEGER(4)`); `VDW$SETL4` cannot re-enable `IMAG=1` once cleared.
- **Fix & Verification (2026-12-01):** Updated `vespaw_vdw.f90` to loop `DO IAT=1,NAT`, skip `D < 1e-6` on `IAT==JAT` with single `CN` accumulation and `WPAIR=0.5`, store exact signed `DCNV(NPAIR,3)` + unified $O(N^2)$ `DE_DCN` CN-force pass across all periodic images, compute `DFTD3_PAIR` gradients from unshifted `E6_RAW`/`E8_RAW`, fix `DFTD3_E63` (`D3DE`, closed triangle `DR3=DR2-DR1`, per-pair `R0`, multiplicity `WTRIP`), and fix `VDW$SETL4`/`VDW$REPORT`/`RBAS=0`. Verified via `test_dftd3_fd.f90`: `NAT=1` PBC `max|F| = 2.58e-21`; `NAT=4` mixed species (C, Si, O, H) `max|F-FD| <= 1.08e-11` across all 4 `(IMAG x TE63)` combinations with `|sum F| <= 1.48e-18`.

---

### 8. Core DFT Functional & Derivative Bugs (`vespaw_dft.f90`)
1. **PW91 correlation 2nd derivative doubled instead of added (`DFT2` & `DFT3`):** [`src/vespaw_dft.f90:1044`](../src/vespaw_dft.f90#L1044) and [`L1212`](../src/vespaw_dft.f90#L1212) read `D2EXC(1:3,1:3) = D2EXC(1:3,1:3) + D2EXC(1:3,1:3)` — doubling exchange `D2EXC` and discarding PW91 correlation `D2EXC1` (and `DFT3` leaves `D3EXC` with zero correlation). Corrupts one-center non-spherical PW91 (`IT = 12, -12, 10006`).
2. **X-Alpha (`TXALPHA`, Type 4) OOB write & unscaled exchange:** In `EXCHANGE$EVAL1/2/3` ([`L1710-L1721`](../src/vespaw_dft.f90#L1710-L1721), [`L1787-L1802`](../src/vespaw_dft.f90#L1787-L1802), [`L1899-L1918`](../src/vespaw_dft.f90#L1899-L1918)), `IF(TXALPHA) EX(I) = ...` sits **outside** `DO I=1,NSPIN`, writing out of bounds at `I = NSPIN + 1` and leaving `EX(1:NSPIN)` unscaled.
3. **Missing `RETURN` in small-density guard (`EXCHANGE_X2`, `EXCHANGE_X3`):** [`L2181-L2188`](../src/vespaw_dft.f90#L2181-L2188), [`L2306-L2317`](../src/vespaw_dft.f90#L2306-L2317) zero outputs for `RHO < 1e-10` and fall straight through into division by `RHO**(2/3)` / `RHO**(8/3)`.
4. **Discontinuous PW91 correlation $\partial e_c/\partial |\nabla\rho|^2$ jump:** [`L5545-L5551`](../src/vespaw_dft.f90#L5545-L5551) and [`L5687-L5700`](../src/vespaw_dft.f90#L5687-L5700) hard-zero `EPSC_N` for $t^2 < 10^{-8}$, even though $\lim_{t^2\to 0}\partial e_c/\partial |\nabla\rho|^2$ is finite and non-zero.
5. **Regularization & spin-clamping derivative mismatch:** In `DFT`/`DFT2`/`DFT3` ([`L827-L911, L976-L1078, L1140-L1256`](../src/vespaw_dft.f90#L827-L911)), `DFT` clamps $\rho_t \le 0$ to `RHOTMIN` and scales `EXC` linearly with $\rho_t$ (producing positive energy for $\rho_t < 0$ and non-zero `VXCT`, whereas `DFT2/3` return `0`). Moreover, wherever $0 < \rho_t < 10^{-6}$ (`VAL(2)` clamped to 0) or $|\rho_s| \ge \rho_t - 10^{-6}$ (`VAL(2)` clamped to $\pm(\rho_t-\rho_{\min})$), the returned `DEXC(2)` / `D2EXC(2,2)` / `DEXC(1)` are not derivatives of the clamped energy.
6. **Sticky globals & initialization bugs:** Switching away from `IT=5002` leaves `SCALEX=0.75` forever ([`L98-L111, L405`](../src/vespaw_dft.f90#L98-L111)); `IT=-10` leaves `BUGFIX1=.FALSE.` ([`L575-L578`](../src/vespaw_dft.f90#L575-L578)); `PBE$SETL4` doesn't clear `TINI` ([`L5879-L5880`](../src/vespaw_dft.f90#L5879-L5880)); `PERDEWZUNGER_INITIALIZE` never sets `TINI=.TRUE.` ([`L2777-L2791`](../src/vespaw_dft.f90#L2777-L2791)); `BARTHHEDIN$INITIALIZE` leaves `RSFAC=0` (div-by-zero, [`L3391-L3421`](../src/vespaw_dft.f90#L3391-L3421)); `PERDEW$EVAL1` uses `RHOMIN=1e-6` while `EVAL2/3` use `1e-5` ([`L3991`](../src/vespaw_dft.f90#L3991) vs [`L4085`](../src/vespaw_dft.f90#L4085)); `DFT2`/`DFT3` lack the `TSCAN.OR.TSCANL` guard.
- **Fix & Verification (2026-12-01):** Fixed PW91 `DFT2`/`DFT3` `D2EXC1` + `D3EXC`, moved `TXALPHA` scaling inside `DO I=1,NSPIN`, added `RETURN` in `EXCHANGE_X2/X3`, removed discontinuous `EPSC_N` cutoff in `PERDEWWANG91G`, and fixed initialization/sticky-global resets (`BARTHHEDIN`, `PERDEWZUNGER`, `PBE`, `DFT_INITIALIZE`). Verified in `test_batch2.f90` (`PW91` `DFT2`/`DFT3` `D2EXC` vs FD `err = 8.09e-11`, `TXALPHA` ratio `1.05` `err = 2.22e-16`, `PERDEWWANG91G$EVAL` small-`T` smoothness `1.04e-13`).

---

### 9. High & Medium Feature-Specific, Electrostatics & Memory Bugs

#### 9.1 Charged Cells (`RHOB /= 0`): One-Center Hartree Variational Mismatch
- **Location:** [`src/vespaw_augmentation.f90:2281-2285`](../src/vespaw_augmentation.f90#L2281-L2285) vs [`L2438-L2450`](../src/vespaw_augmentation.f90#L2438-L2450)
- **What's wrong:** `AUGMENTATION_PSHARTREE` includes `QLM(1) * int g_0(r) V_back(r)` in `PSEH`, while `AUGMENTATION_ADJUSTVQLM` omits `V_back` when updating `DATH`, missing $+\pi \rho_b r_{c,\text{sm}}^2 \Delta O_{ij}$ (causing species-dependent Hamiltonian inconsistency when $r_{c,\text{sm},A} \neq r_{c,\text{sm},B}$).

#### 9.2 Local Hybrids (`vespaw_lmto.f90`: `PBE0r` / `PBESL0r` / `SCAN0r`)
1. **`SCAN0r` with `TSCANCORR=T` double-counts correlation:** [`L5326, L5338-L5419`](../src/vespaw_lmto.f90#L5326-L5419) and [`L7292-L7331`](../src/vespaw_lmto.f90#L7292-L7331). `XCONLY=.TRUE.` swaps out PBE exchange only while `LMTO_SIMPLEDC_NEW_NEW`'s `TSCAN` branch uses `LTSCANCORR`, giving $E_C^{\text{onsite}} = E_C^{\text{PBE}} + (1-w)E_C^{\text{SCAN}}$.
2. **Real-only `DENMAT_NEW%MAT` breaks noncollinear/SOC local hybrids:** [`L3476-L3485`](../src/vespaw_lmto.f90#L3476-L3485) drops $\mathrm{Im}(D_{ij})$ (carrying orbital angular momentum exchange $-\frac{1}{4}\sum U_{ijkl}(\mathrm{Im}\,D_a(k,j))(\mathrm{Im}\,D_a(l,i))$ and the orbital-polarization potential).
3. **Per-species `LHFWEIGHT > 0` with global `HFWEIGHT = 0`:** [`L5155-L5158, L5265-L5270, L5496-L5500`](../src/vespaw_lmto.f90#L5155-L5158) divides by zero when `TCV=.TRUE.` and zeroes `EXTOT`/`HAMIL`.
4. **Typos & copy-paste:** `WORK(1)=WORK(2)` instead of `WORK1(1)=WORK1(2)` in `LMTO_RADXC_WITHCUT` ([`L6742-L6745`](../src/vespaw_lmto.f90#L6742-L6745)) and `LMTO_RADXC` ([`L8622-L8625`](../src/vespaw_lmto.f90#L8622-L8625)); `LMTO_ROBERT_MAP` ([`L4395-L4396`](../src/vespaw_lmto.f90#L4395-L4396)) overwrites `I1UP:F1UP` twice instead of populating `I1DN:F1DN`.

#### 9.3 Confinement Potential (`POTENTIAL_CONFINE`)
- **Location:** [`src/vespaw_potential.f90:2430-2433`](../src/vespaw_potential.f90#L2430-L2433), [`L515-L525, L594-L601`](../src/vespaw_potential.f90#L519-L597)
- **What's wrong:** `FORCE(:,IAT)` has the wrong sign (`-SVAR*VEC(:)` instead of `+SVAR*VEC(:)` for $\mathbf{F}_a = -\partial E/\partial\mathbf{R}_a$), and `POTENTIAL$VOFRHO` calls `MPE$COMBINE('MONOMER','+',EEXT)` but forgets `MPE$COMBINE` on `FORCEEXT`, yielding rank-dependent MPI forces.

#### 9.4 `POTENTIAL_HARTREE` Unsymmetrized Transposed Stress Printed as Asymmetric
- **Locations:** [`src/vespaw_spherical.f90:1208-1219`](../src/vespaw_spherical.f90#L1208-L1219), [`src/vespaw_potential.f90:1543-1554, 1582-1595`](../src/vespaw_potential.f90#L1543-L1595), [`src/vespaw_driver.f90:1734-1737`](../src/vespaw_driver.f90#L1734-L1737)
- **What's wrong:** `SPHERICAL$CCMAT0`/`CCMATM` evaluates the transpose $G_j\partial/\partial G_i$, and `POTENTIAL_HARTREE` does not symmetrize `PT(I,J)` (unlike `WAVES_STRAINYLM`). Its antisymmetric multipole torque *adds* to `POTENTIAL_PAIRP`'s torque instead of cancelling. `CELL$PROPAGATE` symmetrizes the stress tensor for cell dynamics, but `FORCESTRESS$WRITE` prints the raw asymmetric `STRESS`. (Separately, as related to the known dipole stress omission, adding dipole terms to `VG` and `EHARTREE` before the Hartree stress loops at `1488-1503, 1586` injects spurious partial dipole terms into Hartree stress.)

#### 9.5 COSMO Implicit Solvation (`vespaw_cosmo.f90`)
- **Locations:** [`src/vespaw_cosmo.f90:1445-1488`](../src/vespaw_cosmo.f90#L1445-L1488), [`L914-L919`](../src/vespaw_cosmo.f90#L914-L919), [`L1764-L1821`](../src/vespaw_cosmo.f90#L1764-L1821), [`L1186-L1206`](../src/vespaw_cosmo.f90#L1186-L1206)
- **What's wrong:** `COSMO_SELFENERGY` adds `GAMMA` (surface tension, energy/area) directly to `ENONPOLAR` (energy); `COSMO_PAULI` is discontinuous and turns negative at `X=0.75`; `NITER` is uninitialized and `FORCE=0` if neither `TADIABATIC` nor `TMULTIPLE` is active; dead `COSMO_MADELUNG` uses `DOT_PRODUCT(GBAS,GBAS)*RMAX` and misses $1/(2\pi)$.

#### 9.6 Additional Memory / OOB / Logic Bugs (`waves` & `augmentation`)
- [`src/vespaw_waves2.f90:5109-5144`](../src/vespaw_waves2.f90#L5109-L5144): `WAVES_FIXRHOGET`/`SET` declares `DENMAT_(LMRXX,LMRXX,...)` instead of `LMNXX` (memory corruption with `FIXRHO=T` / `WRITERHO=T`).
- [`src/vespaw_waves2.f90:5202-5261`](../src/vespaw_waves2.f90#L5202-L5261): `WAVES_TOTALSPIN` passes global `NKPT` into local `OCC(:,NKPTL,:)` (OOB under k-MPI) and omits MPI reduction across k-groups.
- [`src/vespaw_waves1.f90:4513, 4590`](../src/vespaw_waves1.f90#L4513): `WAVES$SPINS` passes `4*NAT` on `CM(NDIMD,NAT)` (OOB for `NDIMD=1,2`).
- [`src/vespaw_waves1.f90:4152-4170`](../src/vespaw_waves1.f90#L4152-L4170): `WAVES_DENMAT` leaves `FUNC` unzeroed in the general-k/`TSUPER` branch for `EDENMAT` (currently masked because `AUGMENTATION_NEWSOFTCORE` is commented out).
- [`src/vespaw_augmentation.f90:103-105`](../src/vespaw_augmentation.f90#L103-L105): `AUGMENTATION_INI` sets `VAL(NE)=0.D0` instead of `VAL(I)=0.D0`.
- [`src/vespaw_augmentation.f90:1287`](../src/vespaw_augmentation.f90#L1287): `AUGMENTATION_XC` assigns `WORK(1)=WORK(2)` instead of `WORK1(1)=WORK1(2)`; `R(:)**2` division at lines `1181, 1247-1249` is unguarded if `R(1)==0`.
- [`src/vespaw_augmentation.f90:2485-2494`](../src/vespaw_augmentation.f90#L2485-L2494): `AUGMENTATION_FEEDHYPERFINE` computes noncollinear spin density as $\sqrt{m_{x,LM}^2 + m_{y,LM}^2 + m_{z,LM}^2}$ directly on $Y_{LM}$ coefficients (invalid for $L>0$, discards sign).
- [`src/vespaw_augmentation.f90:2879-2883, 2965`](../src/vespaw_augmentation.f90#L2879-L2883): `EXTERNAL1CPOT$APPLY` checks `SPECIES` before reading it from `SETUP$GETCH('ID',SPECIES)`.
- [`src/vespaw_potential.f90:335-340, 259-266`](../src/vespaw_potential.f90#L335-L340): `POTENTIAL_RESET`/`CLEAR` omit deallocating `DPSCOREG`, `DVBARG`, `DG0`, `DV0` (and `PSTAUCOREG`, `DPSTAUCOREG`); `POTENTIAL$REPORT` divides `MEMORY` by `MBYTE` twice.
- **Fix & Verification (2026-12-01, `P17`–`P20`):** Added missing `V_back` contribution in `AUGMENTATION_ADJUSTVQLM` (`P17`: `-dPSEH/dQLM(1)` vs `VQLM(1)` at `RHOB=0.05` agrees to `err = 2.33e-9`); fixed `LMTO` `TSCANCORR`, `LHFWEIGHT`, `LMTO_ROBERT_MAP`, and `WORK1` in `LMTO_RADXC*` (`P18`: partial — complex `DENMAT_NEW%MAT` deferred); fixed `POTENTIAL_CONFINE` force sign + `MPE$COMBINE('MONOMER','+',FORCEEXT)` (`FD err = 9.41e-11`), `POTENTIAL_HARTREE` symmetric `TRANSPOSE(CC)` stress, `POTENTIAL_RESET`/`REPORT`, and `COSMO` `GAMMA` + `NITER` (`P19`); and fixed `WAVES_FIXRHOGET/SET` (`LMNXX`), `WAVES_TOTALSPIN` (`NKPTL` + MPI reduce), `WAVES$SPINS` (`NDIMD`), `WAVES_DENMAT` `FUNC` zeroing, `AUGMENTATION_INI/XC`, and `EXTERNAL1CPOT$APPLY` (`P20`). All Batch 2 unit checks (`test_batch2.f90`) and `20/20` non-ASE regression cases in `testsuite/run.py` pass (`yaml_frontend`/`yaml_raw` blocked only on missing `ase`).

#### 9.7 Legacy Uncalled Liechtenstein DFT+U (`vespaw_ldaplusu.f90`)
Currently unused in production (`STRCIN_SPECIES` marks `!STRUCTURE!SPECIES:LDAPLUSU` obsolete, replaced by `vespaw_onsite.f90`), but contains severe bugs if ever reactivated:
- [`L1809-L1825`](../src/vespaw_ldaplusu.f90#L1809-L1825) & [`L1479-L1542`](../src/vespaw_ldaplusu.f90#L1479-L1542): Loop uses `L = LOX(LNX)` instead of `LOX(LN)`, misses `ERROR$STOP`, uses `.GT.4`/`.GT.6` instead of `.GE.`, and divides by `2*L*(2*L+1) = 0` for $l=0$.
- [`L1832-L1844`](../src/vespaw_ldaplusu.f90#L1832-L1844): Noncollinear FLL/AMF double counting uses diagonal $N_\uparrow, N_\downarrow$ along $\hat{z}$, breaking $SU(2)$ rotational invariance.
- [`L602, L712, L881, L887-L891, L1882-L1895`](../src/vespaw_ldaplusu.f90#L887-L891): Missing transpose in $H = \partial E/\partial D^T$, OOB `LMNXX` passed to `NPHI`-sized `DATH`, `REAL(DATH)` truncation, and un-updated `THIS%SP%TINI` at line `648`.

---

## Part 2: Physical Approximations & Questionable Terms

1. **Local Hybrids (`PBE0r` / `PBESL0r` / `SCAN0r`) Lack NTBO-Basis & Offsite Pulay Forces/Stress**
   - [`src/vespaw_lmto.f90:8922-9020`](../src/vespaw_lmto.f90#L8922-L9020), [`src/vespaw_waves1.f90:5081-5144`](../src/vespaw_waves1.f90#L5081-L5144)
   - Forces include only `WAVES_FORCE_ADDHTBC` ($\partial E_{\text{hyb}}/\partial\langle\tilde{p}|\tilde{\psi}\rangle \cdot \partial\langle\tilde{p}|\tilde{\psi}\rangle/\partial\mathbf{R}$) at fixed `SBAR`, `CHT`, `OPCHI`, `PCHI`, and `CTE`. All geometry/strain derivatives of the localized basis (`DU22`, `DU3A1B`, `DBONDU` are computed and discarded unused) are missing, so forces and stress are **not** exact derivatives of total energy.

2. **Noncollinear One-Center XC Breaks Collinear Equivalence**
   - [`src/vespaw_augmentation.f90:1102, 2050-2169`](../src/vespaw_augmentation.f90#L2050-L2169) (`AUGMENTATION_NCOLLTRANS_OTHER3`)
   - For `NDIMD=4`, VESPAW silently skips exact angular XC (`ANGULARXC=T`) and projects all $LM$ magnetization channels onto one effective $L=0$ spin density $m_1^{\text{coll}}(r) = \sqrt{\sum_{LM} |\mathbf{m}_{LM}(r)|^2} \ge 0$ regularized by `SMALL=1e-6`. Any collinear spin state with $L>0$ magnetization (e.g. $p$/$d$/$f$ atoms) changes one-center XC energy merely by switching `NDIMD=2 -> 4`, and enforcing $m_1 \ge 0$ creates radial cusps across core-polarization nodes.

3. **Default One-Center XC (`ANGULARXC=F`) Uses Truncated 2nd-Order Angular Taylor Expansion**
   - [`src/vespaw_augmentation.f90:1114-1290`](../src/vespaw_augmentation.f90#L1114-L1290)
   - Drops $\nabla\delta\rho_1 \cdot \nabla\delta\rho_2$ cross terms for $L > 0$, permits local negative $\rho$ or $|\rho_s| > \rho_t$ at specific angles, and copies `V(1,:,:) = V(2,:,:)` at $r \to 0$ (violating $V_{LM}(r) \sim r^L \to 0$ for $L > 0$).

4. **Catastrophic Cancellation & Hard Cutoff Step in `PAIRP_GETH` for High $L$**
   - [`src/vespaw_pairpotential.f90:541-559`](../src/vespaw_pairpotential.f90#L541-L559), [`L184, L210, L300`](../src/vespaw_pairpotential.f90#L184)
   - Evaluating $Q_L(x) = O(x^{2L+1})$ via upward subtraction from $\operatorname{erf}(x)$ loses precision at short bonds with default `RCBG=2.142` Bohr (`LRXX=6` has $1.8\times 10^{-5}$ error at $R=2.8$ Bohr and full digit loss for $R \lesssim 2.0$ Bohr). Furthermore, the hard cutoff `RMAX = 6*RCBG` leaves polynomial tails of $2.9\times 10^{-5}$ ($L=4$) and $1.6\times 10^{-3}$ ($L=6$) in `HB(L,0)` at $R = R_{\max}$, producing step discontinuities as atoms cross `RMAX`.

5. **Plane-Wave `SCAN-L` (`DFT TYPE=20`) Drops $\nabla$ and $\nabla^2$ Potentials, Breaking PAW Cancellation**
   - [`src/vespaw_potential.f90:957-968, 1958-2010`](../src/vespaw_potential.f90#L957-L968) vs [`src/vespaw_augmentation.f90:4354-4452`](../src/vespaw_augmentation.f90#L4354-L4452)
   - One-center `SCAN-L` evaluates only `LM=1` (dropping all $L>0$ multipoles) using the full Euler-Lagrange derivative ($v_\rho - \nabla\cdot v_{\nabla\rho} + \nabla^2 v_{\nabla^2\rho}$), whereas plane-wave `POTENTIAL_XC_SCANL` computes only $\partial e/\partial n_\sigma$ at fixed gradients/Laplacian — intentionally breaking PAW sphere cancellation and variationality.

6. **Meta-GGA (`TSCANDELOC`) Mixes `RHO` Without Mixing `TAU` Under Anderson/Pulay**
   - [`src/vespaw_waves1.f90:1939-2011`](../src/vespaw_waves1.f90#L1939-L2011)
   - Mixing `RHO`/`DENMAT` without mixing `TAU` transiently violates $\tau \ge \tau_W[\rho_{\text{mixed}}]$ during SCF, pushing grid points into the $\alpha = \max(\dots, 0)$ clamp kink (`R2SCAN_FALPHA`'s `A < 0` branch at [`vespaw_augmentation.f90:3706-3707`](../src/vespaw_augmentation.f90#L3706-L3707) is also dead code due to clamping).

7. **SOC Radial Integral Uses Frozen Neutral-Atom Potential & Shares Hard Cutoff with DFT+U**
   - [`src/vespaw_onsite.f90:31, 334-356`](../src/vespaw_onsite.f90#L334-L356)
   - Uses frozen isolated-atom `AEPOT` rather than self-consistent AE potential, caps at $l \le 3$, and shares `SP(ISP)%RCUT` with DFT+U using a hard step cutoff (`WHERE(R.GT.RCUT) WORK=0`).

8. **Charged-Slab Dipole Correction Omits $\partial s_0/\partial \mathbf{R}_a$ Force**
   - [`src/vespaw_potential.f90:2826-2844`](../src/vespaw_potential.f90#L2826-L2844)
   - For a charged slab (`RHOB /= 0`), uniform background density is non-zero at the sawtooth jump $s_0$, so shifting the gap-bounding atoms moves $s_0$ and yields an uncomputed force term.

9. **`SYMMETRY=T` Silently Destroys AFM Order Unless `!ORBPOT` Is Set**
   - [`src/vespaw_ioroutines.f90:8038-8088`](../src/vespaw_ioroutines.f90#L8038-L8088)
   - Same-species opposite-spin sublattices are treated as symmetry-equivalent unless explicitly broken by `!ORBPOT` / `!ORBPOT_OFF`, averaging AFM spin density to zero. Also `SYMMETRY$DENMAT` ([`vespaw_kpoints.f90:761`](../src/vespaw_kpoints.f90#L761)) unconditionally zeroes `AIMAG(DENMAT)` even when `TINV=.FALSE.`.

10. **Other Notable Approximations & Overheads**
    - **Diagonal-only `RLAM0` in `WAVES$FORCE`** ([`vespaw_waves1.f90:2251-2265`](../src/vespaw_waves1.f90#L2251-L2265)): Uses previous-step diagonal `RLAM0`, omitting off-diagonal Pulay overlap terms if `HAUX` isn't tightly converged in `EDFT`.
    - **`DYNOCC` stale `X0` & `dS/dx` kink** ([`vespaw_occupations.f90:205-239, 1583-1620, 1672-1676`](../src/vespaw_occupations.f90#L205-L239)): In `TADIABATIC=T`, `WGHT` updates `XBAR` while `EPOT` evaluates `-TS` from stale `X0`; `DYNOCC_SOFX` small-$x$ quadratic fit causes a ~5.1% kink in `DS` at `XMIN`.
    - **`LMTO_HYBRID` debug overhead** ([`src/vespaw_lmto.f90:4526, 4543-4548`](../src/vespaw_lmto.f90#L4526)): Hardcodes `TTEST=.TRUE.`, calling `LMTO_LOCNATORB()` on every SCF step.
    - **DFT-D3 short cutoff & missing stress** ([`src/vespaw_vdw.f90:66`](../src/vespaw_vdw.f90#L66)): `RMAX = 3.D0 * R0` (~8.7 Å for C–C) vs standard 95 Bohr, and no dispersion stress tensor.

---

## Part 3: Core Physics Verified Mathematically Exact

To guide future fixes safely, the following core equations and sign conventions were explicitly derived and confirmed **exact**:
- **Plane-wave Hartree, $\mathbf{G}=0$ Ewald cancellation & `FPSCORE`** ([`vespaw_potential.f90:1092-1170, 1420-1579`](../src/vespaw_potential.f90#L1420-L1579), [`vespaw_pairpotential.f90:270-500`](../src/vespaw_pairpotential.f90#L270-L500)): `PAIRP_GETA`, `PAIRP_ESELF`, pair-loop geometry, $\mathbf{G}=0$ cancellation between `EPAIR` and `POTENTIAL_HARTREE` (including `RHOB /= 0`), `POTENTIAL_FPSCORE` volume vs $\mathbf{G}$-derivative stress split, and neutral-slab `POTENTIAL_DIPOLE` energy/potential/forces.
- **Plane-wave GGA potential & stress** ([`vespaw_potential.f90:1173-1231, 1623-1826`](../src/vespaw_potential.f90#L1623-L1826)): Integration-by-parts (`-iG`) and spin-polarized $\nabla\rho_s\cdot\nabla\rho_t$ stress cross terms.
- **Standard DFT & SCAN/r2SCAN/SCAN-L enhancement-factor algebra** ([`vespaw_dft.f90`](../src/vespaw_dft.f90), [`vespaw_augmentation.f90:3565-4237`](../src/vespaw_augmentation.f90#L3565-L4237), [`vespaw_scankinden.f90`](../src/vespaw_scankinden.f90), [`vespaw_fft.f90:1475-1508`](../src/vespaw_fft.f90#L1475-L1508)): PBE/RPBE/revPBE/PBEsol/B88/PZ81/PW92/LYP88, SCAN (Sun et al. 2015), r2SCAN (Furness et al. 2020 + Erratum), SCAN-L PC07opt constants, and plane-wave $\tau$ / $H_\tau|\psi\rangle$ (`+1/2` / `-1/2` with $\mathbf{k}+\mathbf{G}$).
- **Noncollinear Pauli conventions, general-k PAW forces, active Dudarev DFT+U & SOC** ([`vespaw_onsite.f90:164-308`](../src/vespaw_onsite.f90#L164-L308), [`vespaw_waves1.f90:7028-7046`](../src/vespaw_waves1.f90#L7028-L7046)): `WAVES_PROFORCE` `CONJG(DEDPRO)`, Pauli matrix conventions across density/potential/projector paths, Dudarev $E_U$ and transpose $V_{AB}$, and SOC $\frac{1}{2}K_{ji}\mathbf{L}\cdot\boldsymbol{\sigma}$.
- **Collinear symmetry transforms (`NDIMD=1,2`, `NOP <= 48`, isotropic k-mesh)** ([`vespaw_kpoints.f90:595-761`](../src/vespaw_kpoints.f90#L595-L761)) and **local-hybrid spin scaling, cutoff chain rule, & offsite combinatorics** ([`vespaw_lmto.f90:4654-4747, 5238-5544, 7218-7351, 8920-9021`](../src/vespaw_lmto.f90#L5238-L5544)).

---

## Part 4: Recommended Fix Roadmap

### Tier 1 — High-Confidence Surgical Bugfixes (Drop-In Corrections)
1. **Fix `PAIRP_PAIRP` `PC_FIRST` / `FOFR` clobber** (`vespaw_pairpotential.f90:666-673`) and update affected `L >= 1` multipole reference expectations if needed.
2. **Preserve complex `DENMAT` in Anderson/Pulay mixing** (`vespaw_waves1.f90:1981-1992`) when `NDIMD == 4` or `TIMAG`/`!TINV` is active so `EONSSO` is non-zero and consistent with `DH`.
3. **Symmetrize `TAU_V`** via `SYMMETRY$RHO` in `WAVES_VOFRHO` (`vespaw_waves1.f90:2975`) and fix `NQUAD = NTHSAVE*NPHSAVE` in `AUGMENTATION_SCAN_NSPH` / `SCANC_NSPH` (`vespaw_scannsph.f90:170, 431`).
4. **Deduplicate point-group matrices** in `SYMMETRY$MAKEKGRID` before `BRILLOUIN$MSHSYM` (`vespaw_kpoints.f90:442-451`) to eliminate the `NOP > 48` stack overflow, and add axis-ratio $N_\alpha/N_\beta$ compatibility checks in `BRILLOUIN_REDUZ`.
5. **Fix `vespaw_dft.f90` typos:** `D2EXC1` in PW91 `DFT2/DFT3` (`L1044, L1212`), move `TXALPHA` scaling inside `DO I=1,NSPIN` (`L1717, L1794, L1906`), add `RETURN` in `EXCHANGE_X2/X3`, reset sticky `SCALEX`/`BUGFIX1` in `DFT_INITIALIZE`.
6. **Fix `vespaw_occupations.f90` / `driver.f90`:** Flip `-TEMP*DSVAR` to `+TEMP*DSVAR` (`L2017`), remove double-counted `HEAT` from `ECONS` (`driver.f90:1411`), swap `IF(.NOT.TFIXSPIN)` (`L1701-L1705`), fix `DYNOCC_MERMIN` `NSPIN` division (`L2497`), and fix `DYNOCC_SOFX` folding sign (`L220`).
7. **Fix `POTENTIAL_CONFINE`** sign + `MPE$COMBINE('MONOMER','+',FORCEEXT)` and **`WAVES_FIXRHOGET/SET`** `LMNXX` dimensions + `WAVES_TOTALSPIN` MPI reduction.

### Tier 2 — Deeper Physics Implementations (Require New Terms & Validation Suites)
1. **Implement full meta-GGA (`TSCANDELOC`) & `SCAN-L` stress tensor** (density, $\nabla\rho$, and $-\sum f_n \int v_\tau \mathrm{Re}[(\partial_\alpha\tilde\psi)^*(\partial_\beta\tilde\psi)]$) + consistent scaled FD steps & spin-polarization handling.
2. **Repair `GAMMASUPER=T`** across CPU & GPU (`REAL(...)` on half-sphere scalar products, factor-of-2 nonlocal forces/stress, `TINV .AND. NBH.NE.NB` `OCC` guards, `AIMAG(NGAMMA)=0`).
3. **Overhaul `vespaw_vdw.f90` (DFT-D3):** Include `(NAT,NAT)`, fix 4x/2x self-image factors, store signed `DRIJ` orientation for CN chain-rule forces, fix `DFTD3_PAIR` gradient, and add dispersion stress.
4. **Add full Pulay basis/offsite derivatives for local hybrids** (`vespaw_lmto.f90`) and fix `TSCANCORR=T` + complex `DENMAT_NEW`.
5. **Stabilize `PAIRP_GETH` with downward recurrence / series** for small $x$ and high $L$, and fix `POTENTIAL_HARTREE` stress symmetrization (`CCMAT0`/`CCMATM`).
