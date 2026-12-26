#include "vespaw_gpu_backend.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cctype>
#include <cstdint>
#include <chrono>
#include <sys/stat.h>

#include <cuda_runtime.h>
#include <cufft.h>
#include <cublas_v2.h>
#include <cusolverDn.h>
#include <cuComplex.h>

extern "C" {
void dgemm_(const char *transa, const char *transb, const int *m, const int *n,
            const int *k, const double *alpha, const double *a, const int *lda,
            const double *b, const int *ldb, const double *beta, double *c,
            const int *ldc);
void dsyevd_(const char *jobz, const char *uplo, const int *n, double *a,
             const int *lda, double *w, double *work, const int *lwork,
             int *iwork, const int *liwork, int *info);
void zgemm_(const char *transa, const char *transb, const int *m, const int *n,
            const int *k, const void *alpha, const void *a, const int *lda,
            const void *b, const int *ldb, const void *beta, void *c,
            const int *ldc);
}

/* ========================================================================= */
/* Error-handling helpers                                                    */
/* ========================================================================= */

#define VESPAW_CUDA_CHECK(call) do {                                           \
  cudaError_t err__ = (call);                                                  \
  if (err__ != cudaSuccess) {                                                  \
    fprintf(stderr, "VESPAW CUDA error (%s:%d): %s (%d)\n",                    \
            __FILE__, __LINE__, cudaGetErrorString(err__), (int)err__);        \
    fflush(stderr);                                                            \
    exit(1);                                                                   \
  }                                                                            \
} while (0)

#define VESPAW_CUFFT_CHECK(call) do {                                          \
  cufftResult err__ = (call);                                                  \
  if (err__ != CUFFT_SUCCESS) {                                                \
    fprintf(stderr, "VESPAW cuFFT error (%s:%d): code %d\n",                   \
            __FILE__, __LINE__, (int)err__);                                   \
    fflush(stderr);                                                            \
    exit(1);                                                                   \
  }                                                                            \
} while (0)

#define VESPAW_CUBLAS_CHECK(call) do {                                         \
  cublasStatus_t err__ = (call);                                               \
  if (err__ != CUBLAS_STATUS_SUCCESS) {                                        \
    fprintf(stderr, "VESPAW cuBLAS error (%s:%d): code %d\n",                  \
            __FILE__, __LINE__, (int)err__);                                   \
    fflush(stderr);                                                            \
    exit(1);                                                                   \
  }                                                                            \
} while (0)

#define VESPAW_CUSOLVER_CHECK(call) do {                                       \
  cusolverStatus_t err__ = (call);                                             \
  if (err__ != CUSOLVER_STATUS_SUCCESS) {                                      \
    fprintf(stderr, "VESPAW cuSOLVER error (%s:%d): code %d\n",                \
            __FILE__, __LINE__, (int)err__);                                   \
    fflush(stderr);                                                            \
    exit(1);                                                                   \
  }                                                                            \
} while (0)

/* ========================================================================= */
/* Global persistent runtime state, arena, and LRU cuFFT plan cache          */
/* ========================================================================= */

namespace {

enum ArenaSlot {
  SLOT_X = 0,
  SLOT_Y,
  SLOT_Z,
  SLOT_WORK,
  SLOT_G2,
  SLOT_BUCKET,
  SLOT_POT,
  SLOT_IGTOSTRIPE,
  SLOT_ISTRIPETOYZ,
  SLOT_MINUSG,
  SLOT_OCC,
  SLOT_EI2KR,
  SLOT_GVEC,
  SLOT_VTAU,
  SLOT_RHO,
  SLOT_EIG_A,
  SLOT_EIG_B,
  SLOT_EIG_W,
  SLOT_EIG_WORK,
  SLOT_EIG_INFO,
  SLOT_PRO_TMP1,
  SLOT_PRO_TMP2,
  SLOT_INDEX_MISC,
  SLOT_CUFFT_WORK,
  ARENA_SLOT_COUNT
};

struct FftPlanEntry {
  int valid;
  int rank;
  int n0;
  int n1;
  int n2;
  int istride;
  int idist;
  int batch;
  size_t work_size;
  cufftHandle plan;
  void *bound_work;
  unsigned long long last_used;
};

static const int FFT_PLAN_CACHE_SIZE = 256;
static const int PRO_CACHE_MAX_SLOTS = 256;
static const int GSET_CACHE_MAX_SLOTS = 256;

struct ProCacheEntry {
  int valid;
  char gset_id[32];
  int nat;
  int ngl;
  int npro;
  uint64_t r_hash;
  double *h_r_copy;
  size_t r_cap;
  void *d_pro;
  size_t cap;
  size_t bytes;
  unsigned long long last_used;
};

struct GsetCacheEntry {
  int valid;
  const int *h_ig2s_ptr;
  const int *h_is2yz_ptr;
  int ngl_full;
  int nr1, nr2, nr3;
  int nstripelx;
  int nrl;
  int fp0, fp1, fp2, fp3;
  int *h_idx3d;
  int *d_idx3d;
  int *d_grid2g;
  int has_g2;
  int g2_len;
  double *d_g2;
  int has_bucket;
  int bucket_len;
  double *d_bucket;
  int has_gvec_soa;
  int gvec_len;
  double *d_gvec_soa;
  int has_tsuper;
  int nhalf;
  int *d_ig1;
  int *d_ig2;
  int *d_grid2tsuper;
  int has_minusg;
  int *d_minusg;
  int tinv_npairs;
  int *d_tinv_ig1;
  int *d_tinv_ig2;
  unsigned long long last_used;
};

struct PotCacheEntry {
  int valid;
  size_t bytes;
  size_t cap;
  double s0, s1, s2;
  double *h_shadow;
  void *d_buf;
  unsigned long long last_used;
};

static int              g_initialized = 0;
static int              g_gpu_enabled = 0;
static int              g_dev_id = -1;
static int              g_mpirank = 0;
static int              g_is_integrated = 0;
static int              g_sm_count = 48;
static int              g_max_threads_per_sm = 1536;
static int              g_fp32_fp64_ratio = 2;
static const char      *g_device_class = "integrated";
static const char      *g_autotune_source = "profile";
static int              g_gpu_force = 0;
static int              g_gpu_stats = 0;
static size_t           g_vram_free_init = 0;
static size_t           g_fft_work_budget_bytes = (256ULL << 20);
static size_t           g_procache_budget_bytes = (512ULL << 20);
static size_t           g_min_fft_elems = 524288ULL;
static size_t           g_min_vpsi_elems = 400000ULL;
static size_t           g_min_gemm_ops = 1048576ULL;
static size_t           g_min_vec_elems = 262144ULL;
static size_t           g_min_procache_elems = 65536ULL;
static int              g_min_eig_n = 384;
static cudaStream_t     g_stream = nullptr;
static cublasHandle_t   g_cublas = nullptr;
static cusolverDnHandle_t g_cusolver = nullptr;

static void  *g_arena_ptr[ARENA_SLOT_COUNT] = {nullptr};
static size_t g_arena_cap[ARENA_SLOT_COUNT] = {0};

static FftPlanEntry       g_plan_cache[FFT_PLAN_CACHE_SIZE];
static unsigned long long g_plan_clock = 0;
static unsigned long long g_plan_hits = 0;
static unsigned long long g_plan_misses = 0;
static unsigned long long g_plan_evictions = 0;

/* Multi-k-point LRU GPU projector cache (PROCACHEPRO) */
static ProCacheEntry      g_procache_lru[PRO_CACHE_MAX_SLOTS];
static size_t             g_procache_used_bytes = 0;
static unsigned long long g_procache_clock = 0;
static int                g_procache_active_slot = -1;
static unsigned long long g_procache_hits = 0;
static unsigned long long g_procache_misses = 0;
static unsigned long long g_procache_evictions = 0;

/* Per-GSET static device map cache */
static GsetCacheEntry     g_gset_cache[GSET_CACHE_MAX_SLOTS];
static unsigned long long g_gset_clock = 0;
static unsigned long long g_gset_hits = 0;
static unsigned long long g_gset_misses = 0;

/* 2-slot shadow-verified device potential caches */
static PotCacheEntry      g_pot_cache[2];
static PotCacheEntry      g_vtau_cache[2];
static unsigned long long g_pot_clock = 0;
static unsigned long long g_pot_hits = 0;
static unsigned long long g_pot_misses = 0;

/* Cycle 2 state: real wavefunction symmetry flag, pinned staging, & counters */
static int                g_real_wf = 0;
static void              *g_pinned_host = nullptr;
static size_t             g_pinned_cap = 0;
static unsigned long long g_real_gemm_calls = 0;
static unsigned long long g_real_eig_calls = 0;
static unsigned long long g_addpro_pair_calls = 0;
static unsigned long long g_dav_sweeps = 0;

/* Phase 4: 5-buffer device-resident Davidson workspace (PB, HB, D, HD, W) */
struct DavWorkspace {
  int active;
  int ngl;
  int ngl_full;
  int ndim;
  int nb;
  int ng;
  int npro;
  int nrl;
  int nr1, nr2, nr3;
  int nstripelx;
  int tsuper;
  int tbucket;
  int ngamma;
  double gweight1;
  GsetCacheEntry *ge;
  const int *d_idx3d;
  const int *d_minusg;
  int tinv_npairs;
  const int *d_tinv_ig1;
  const int *d_tinv_ig2;
  const double *d_g2;
  const double *d_bkt;
  const double *d_pot;
  int has_vtau;
  const double *d_vtau;
  const double *d_gvec_soa;
  int has_ace;
  int n_ace;
  void *d_ace_xig;
  size_t ace_cap;
  int has_proj_gpu;
  int proj_is_real;
  int nat;
  int lmnxx;
  int *d_pro2atom;
  int *d_atom_ip0;
  int *d_atom_lmnx;
  size_t meta_cap_npro;
  size_t meta_cap_nat;
  void *d_dh_atom;
  size_t dh_cap;
  double *d_do_atom;
  size_t do_cap;
  void *d_prb;
  void *d_pd;
  void *d_pwork;
  void *d_hproj;
  void *d_oproj;
  size_t proj_mat_cap;
  double *d_dnorm0;
  size_t dnorm0_cap;
  void *buf[5]; /* 0=PB, 1=HB, 2=D, 3=HD, 4=W */
  size_t buf_cap;
  /* Persistent host scratch for fused Davidson subspace step */
  double *h_sub_gmat;    size_t h_sub_gmat_cap;
  double *h_sub_geig;    size_t h_sub_geig_cap;
  double *h_sub_cmat;    size_t h_sub_cmat_cap;
  double *h_sub_h;       size_t h_sub_h_cap;
  double *h_sub_eps;     size_t h_sub_eps_cap;
  double *h_sub_tmp;     size_t h_sub_tmp_cap;
  double *h_sub_work;    size_t h_sub_work_cap;
  int    *h_sub_iwork;   size_t h_sub_iwork_cap;
  int    *h_sub_goodidx; size_t h_sub_goodidx_cap;
  double *h_sub_dscale;  size_t h_sub_dscale_cap;
};
static DavWorkspace       g_dav = {};
static void              *g_fock_psir = nullptr;
static size_t             g_fock_psir_cap = 0;
static void              *g_fock_acc = nullptr;
static size_t             g_fock_acc_cap = 0;
static int                g_fock_nrl = 0;
static int                g_fock_ndim = 0;
static int                g_fock_nb1 = 0;

struct HartreeWorkspace {
  /* Static G-space cache (density G-set) */
  int g_valid;
  int ngl;
  int nsp;
  int lmrxx;
  int lrxx;
  double gbas_sf[9];
  double kvec_sf[3];
  int *h_lmrx;
  size_t h_lmrx_cap;
  double s_g2_0, s_g2_mid, s_g2_end;
  double s_g0_0, s_v0_0, s_vbarg_0, s_ylm_0;
  int s_ig0[3], s_ig_end[3];

  int *d_igvec;        size_t d_igvec_cap;
  double *d_g2;        size_t d_g2_cap;
  double *d_gvec;      size_t d_gvec_cap;
  double *d_ylmofg;    size_t d_ylmofg_cap;
  double *d_g0;        size_t d_g0_cap;
  double *d_v0;        size_t d_v0_cap;
  double *d_vbarg;     size_t d_vbarg_cap;
  double *d_cval;      size_t d_cval_cap;
  int *d_is_imag;      size_t d_is_imag_cap;

  /* Structure-factor cache / tile buffer */
  int e_valid;
  int e_cached_mode;
  int e_nat;
  int e_ngl;
  int e_nsp;
  double *h_tau0;      size_t h_tau0_cap;
  int *h_ispecies;     size_t h_ispecies_cap;
  int *h_atom_order;   size_t h_atom_order_cap;
  int *h_sp_offset;    size_t h_sp_offset_cap;
  int *h_sp_count;     size_t h_sp_count_cap;
  size_t *h_qaug_off;  size_t h_qaug_off_cap;

  cuDoubleComplex *d_E; size_t d_E_cap;
  double *d_sf_params;  size_t d_sf_params_cap;
  int *d_atom_order;    size_t d_atom_order_cap;

  /* Per-call work buffers */
  cuDoubleComplex *d_rho;  size_t d_rho_cap;
  cuDoubleComplex *d_rho2; size_t d_rho2_cap;
  cuDoubleComplex *d_pot;  size_t d_pot_cap;
  cuDoubleComplex *d_vg;   size_t d_vg_cap;
  double *d_q_aug;         size_t d_q_aug_cap;
  double *d_qlm_raw;       size_t d_qlm_raw_cap;
  double *d_S;             size_t d_S_cap;
  double *d_R_tmp;         size_t d_R_tmp_cap;
  double *d_vqlm;          size_t d_vqlm_cap;
  double *d_force;         size_t d_force_cap;
  double *d_scalars;       size_t d_scalars_cap;
};
static HartreeWorkspace   g_hartree = {};

static cudaEvent_t        g_dav_h2d_ev = nullptr;
static cudaEvent_t        g_dav_rnorm_ev = nullptr;
static cudaEvent_t        g_dav_subh_ev = nullptr;
static int                g_dav_h2d_pending = 0;

static void dav_sync_pending_pinned(void) {
  if (g_dav_h2d_pending && g_dav_h2d_ev) {
    VESPAW_CUDA_CHECK(cudaEventSynchronize(g_dav_h2d_ev));
    g_dav_h2d_pending = 0;
  }
}

struct PsiCacheEntry {
  int valid;
  int dirty;
  const void *h_ptr;
  size_t bytes;
  size_t cap;
  unsigned long long hash;
  void *d_buf;
  unsigned long long last_used;
};
static const int PSI_CACHE_MAX_SLOTS = 4;
static PsiCacheEntry g_psi_cache[PSI_CACHE_MAX_SLOTS];
static unsigned long long g_psi_cache_clock = 0;
static unsigned long long g_psi_cache_hits = 0;
static unsigned long long g_psi_cache_misses = 0;

static unsigned long long psi_sample_hash(const void *h_ptr, size_t bytes) {
  if (!h_ptr || bytes < 8) return 0ULL;
  const unsigned long long *w = (const unsigned long long *)h_ptr;
  size_t n = bytes / 8;
  unsigned long long h = 14695981039346656037ULL ^ (unsigned long long)bytes;
  h ^= w[0];
  h *= 1099511628211ULL;
  h ^= w[n - 1];
  h *= 1099511628211ULL;
  const size_t nsamples = 128;
  size_t step = (n > nsamples) ? (n / nsamples) : 1;
  for (size_t i = 0; i < n; i += step) {
    unsigned long long z = w[i] + 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z = z ^ (z >> 31);
    h ^= z;
    h *= 1099511628211ULL;
  }
  return h;
}

static void *pinned_get(size_t bytes);

static void invalidate_psi_cache(void) {
  for (int i = 0; i < PSI_CACHE_MAX_SLOTS; ++i) {
    g_psi_cache[i].valid = 0;
    g_psi_cache[i].dirty = 0;
  }
}

static void psi_cache_invalidate_ptr(const void *h_ptr) {
  if (!h_ptr) return;
  for (int i = 0; i < PSI_CACHE_MAX_SLOTS; ++i) {
    PsiCacheEntry &e = g_psi_cache[i];
    if (e.h_ptr == h_ptr) {
      e.valid = 0;
      e.dirty = 0;
    }
  }
}

static void psi_cache_flush_entry(PsiCacheEntry &e) {
  if (!e.valid || !e.dirty || !e.d_buf || !e.h_ptr || e.bytes == 0) {
    e.dirty = 0;
    return;
  }
  const size_t max_chunk = (32ULL << 20);
  size_t chunk = (e.bytes < max_chunk) ? e.bytes : max_chunk;
  dav_sync_pending_pinned();
  uint8_t *pin = (uint8_t *)pinned_get(chunk);
  uint8_t *h_dst = (uint8_t *)const_cast<void *>(e.h_ptr);
  const uint8_t *d_src = (const uint8_t *)e.d_buf;
  for (size_t off = 0; off < e.bytes; off += chunk) {
    size_t len = e.bytes - off;
    if (len > chunk) len = chunk;
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin, d_src + off, len,
                                      cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    memcpy(h_dst + off, pin, len);
  }
  e.hash = psi_sample_hash(e.h_ptr, e.bytes);
  e.dirty = 0;
}

static void psi_cache_sync_all_dirty(void) {
  for (int i = 0; i < PSI_CACHE_MAX_SLOTS; ++i) {
    if (g_psi_cache[i].valid && g_psi_cache[i].dirty) {
      psi_cache_flush_entry(g_psi_cache[i]);
    }
  }
}

static void free_psi_cache(void) {
  for (int i = 0; i < PSI_CACHE_MAX_SLOTS; ++i) {
    if (g_psi_cache[i].d_buf) {
      VESPAW_CUDA_CHECK(cudaFree(g_psi_cache[i].d_buf));
      g_psi_cache[i].d_buf = nullptr;
    }
    g_psi_cache[i].cap = 0;
    g_psi_cache[i].bytes = 0;
    g_psi_cache[i].valid = 0;
    g_psi_cache[i].dirty = 0;
    g_psi_cache[i].h_ptr = nullptr;
    g_psi_cache[i].hash = 0;
  }
}

static const void *psi_cache_lookup(const void *h_ptr, size_t bytes) {
  if (!h_ptr || bytes == 0) return nullptr;
  for (int i = 0; i < PSI_CACHE_MAX_SLOTS; ++i) {
    PsiCacheEntry &e = g_psi_cache[i];
    if (e.valid && e.dirty && e.d_buf && e.h_ptr == h_ptr && e.bytes == bytes) {
      e.last_used = ++g_psi_cache_clock;
      ++g_psi_cache_hits;
      return e.d_buf;
    }
  }
  unsigned long long hv = psi_sample_hash(h_ptr, bytes);
  for (int i = 0; i < PSI_CACHE_MAX_SLOTS; ++i) {
    PsiCacheEntry &e = g_psi_cache[i];
    if (e.valid && !e.dirty && e.d_buf && e.h_ptr == h_ptr &&
        e.bytes == bytes && e.hash == hv) {
      e.last_used = ++g_psi_cache_clock;
      ++g_psi_cache_hits;
      return e.d_buf;
    }
  }
  return nullptr;
}

static PsiCacheEntry *psi_cache_acquire(const void *h_ptr, size_t bytes) {
  if (!h_ptr || bytes == 0 || bytes > (512ULL << 20)) return nullptr;
  if (g_vram_free_init > 0 && bytes > g_vram_free_init / 8) return nullptr;
  int match_idx = -1, free_idx = -1, lru_idx = 0;
  unsigned long long min_used = ~0ULL;
  for (int i = 0; i < PSI_CACHE_MAX_SLOTS; ++i) {
    PsiCacheEntry &e = g_psi_cache[i];
    if (e.h_ptr == h_ptr && e.d_buf) { match_idx = i; break; }
    if (!e.valid && free_idx < 0) free_idx = i;
    if (e.last_used < min_used) { min_used = e.last_used; lru_idx = i; }
  }
  int slot = (match_idx >= 0) ? match_idx : ((free_idx >= 0) ? free_idx : lru_idx);
  PsiCacheEntry &e = g_psi_cache[slot];
  if (e.valid && e.dirty && e.h_ptr != h_ptr) {
    psi_cache_flush_entry(e);
  }
  e.valid = 0;
  e.dirty = 0;
  if (bytes > e.cap) {
    if (e.d_buf) {
      VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
      VESPAW_CUDA_CHECK(cudaFree(e.d_buf));
      e.d_buf = nullptr;
      e.cap = 0;
    }
    VESPAW_CUDA_CHECK(cudaMalloc(&e.d_buf, bytes));
    e.cap = bytes;
  }
  e.h_ptr = h_ptr;
  e.bytes = bytes;
  e.last_used = ++g_psi_cache_clock;
  return &e;
}

static const void *psi_cache_put_host(const void *h_ptr, size_t bytes) {
  const void *hit = psi_cache_lookup(h_ptr, bytes);
  if (hit) return hit;
  ++g_psi_cache_misses;
  PsiCacheEntry *e = psi_cache_acquire(h_ptr, bytes);
  if (!e) return nullptr;
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(e->d_buf, h_ptr, bytes,
                                    cudaMemcpyHostToDevice, g_stream));
  e->hash = psi_sample_hash(h_ptr, bytes);
  e->dirty = 0;
  e->valid = 1;
  return e->d_buf;
}

static void free_fock_workspace(void) {
  if (g_fock_psir) {
    VESPAW_CUDA_CHECK(cudaFree(g_fock_psir));
    g_fock_psir = nullptr;
  }
  g_fock_psir_cap = 0;
  if (g_fock_acc) {
    VESPAW_CUDA_CHECK(cudaFree(g_fock_acc));
    g_fock_acc = nullptr;
  }
  g_fock_acc_cap = 0;
  g_fock_nrl = 0;
  g_fock_ndim = 0;
  g_fock_nb1 = 0;
}

static void hartree_ensure_dev(void **ptr, size_t *cap, size_t need_bytes) {
  if (need_bytes <= *cap) return;
  if (*ptr) {
    VESPAW_CUDA_CHECK(cudaFree(*ptr));
    *ptr = nullptr;
    *cap = 0;
  }
  VESPAW_CUDA_CHECK(cudaMalloc(ptr, need_bytes));
  *cap = need_bytes;
}

static void hartree_ensure_host(void **ptr, size_t *cap, size_t need_bytes) {
  if (need_bytes <= *cap) return;
  void *np = realloc(*ptr, need_bytes);
  if (!np) {
    fprintf(stderr, "VESPAW host realloc failed (%zu bytes)\n", need_bytes);
    fflush(stderr);
    exit(1);
  }
  *ptr = np;
  *cap = need_bytes;
}

static void clear_hartree_cache(void) {
  g_hartree.g_valid = 0;
  g_hartree.e_valid = 0;
}

static void free_hartree_workspace(void) {
  auto dfree = [](auto **p, size_t *c) {
    if (*p) {
      VESPAW_CUDA_CHECK(cudaFree(*p));
      *p = nullptr;
    }
    *c = 0;
  };
  auto hfree = [](auto **p, size_t *c) {
    if (*p) {
      free(*p);
      *p = nullptr;
    }
    *c = 0;
  };
  dfree(&g_hartree.d_igvec, &g_hartree.d_igvec_cap);
  dfree(&g_hartree.d_g2, &g_hartree.d_g2_cap);
  dfree(&g_hartree.d_gvec, &g_hartree.d_gvec_cap);
  dfree(&g_hartree.d_ylmofg, &g_hartree.d_ylmofg_cap);
  dfree(&g_hartree.d_g0, &g_hartree.d_g0_cap);
  dfree(&g_hartree.d_v0, &g_hartree.d_v0_cap);
  dfree(&g_hartree.d_vbarg, &g_hartree.d_vbarg_cap);
  dfree(&g_hartree.d_cval, &g_hartree.d_cval_cap);
  dfree(&g_hartree.d_is_imag, &g_hartree.d_is_imag_cap);
  dfree(&g_hartree.d_E, &g_hartree.d_E_cap);
  dfree(&g_hartree.d_sf_params, &g_hartree.d_sf_params_cap);
  dfree(&g_hartree.d_atom_order, &g_hartree.d_atom_order_cap);
  dfree(&g_hartree.d_rho, &g_hartree.d_rho_cap);
  dfree(&g_hartree.d_rho2, &g_hartree.d_rho2_cap);
  dfree(&g_hartree.d_pot, &g_hartree.d_pot_cap);
  dfree(&g_hartree.d_vg, &g_hartree.d_vg_cap);
  dfree(&g_hartree.d_q_aug, &g_hartree.d_q_aug_cap);
  dfree(&g_hartree.d_qlm_raw, &g_hartree.d_qlm_raw_cap);
  dfree(&g_hartree.d_S, &g_hartree.d_S_cap);
  dfree(&g_hartree.d_R_tmp, &g_hartree.d_R_tmp_cap);
  dfree(&g_hartree.d_vqlm, &g_hartree.d_vqlm_cap);
  dfree(&g_hartree.d_force, &g_hartree.d_force_cap);
  dfree(&g_hartree.d_scalars, &g_hartree.d_scalars_cap);

  hfree(&g_hartree.h_lmrx, &g_hartree.h_lmrx_cap);
  hfree(&g_hartree.h_tau0, &g_hartree.h_tau0_cap);
  hfree(&g_hartree.h_ispecies, &g_hartree.h_ispecies_cap);
  hfree(&g_hartree.h_atom_order, &g_hartree.h_atom_order_cap);
  hfree(&g_hartree.h_sp_offset, &g_hartree.h_sp_offset_cap);
  hfree(&g_hartree.h_sp_count, &g_hartree.h_sp_count_cap);
  hfree(&g_hartree.h_qaug_off, &g_hartree.h_qaug_off_cap);

  g_hartree = {};
}

static void free_dav_workspace(void) {
  for (int i = 0; i < 5; ++i) {
    if (g_dav.buf[i]) {
      VESPAW_CUDA_CHECK(cudaFree(g_dav.buf[i]));
      g_dav.buf[i] = nullptr;
    }
  }
  g_dav.buf_cap = 0;
  if (g_dav.d_ace_xig) {
    VESPAW_CUDA_CHECK(cudaFree(g_dav.d_ace_xig));
    g_dav.d_ace_xig = nullptr;
  }
  g_dav.ace_cap = 0;
  g_dav.has_ace = 0;
  g_dav.n_ace = 0;
  if (g_dav.d_pro2atom) { VESPAW_CUDA_CHECK(cudaFree(g_dav.d_pro2atom)); g_dav.d_pro2atom = nullptr; }
  if (g_dav.d_atom_ip0) { VESPAW_CUDA_CHECK(cudaFree(g_dav.d_atom_ip0)); g_dav.d_atom_ip0 = nullptr; }
  if (g_dav.d_atom_lmnx) { VESPAW_CUDA_CHECK(cudaFree(g_dav.d_atom_lmnx)); g_dav.d_atom_lmnx = nullptr; }
  g_dav.meta_cap_npro = 0;
  g_dav.meta_cap_nat = 0;
  if (g_dav.d_dh_atom) { VESPAW_CUDA_CHECK(cudaFree(g_dav.d_dh_atom)); g_dav.d_dh_atom = nullptr; }
  g_dav.dh_cap = 0;
  if (g_dav.d_do_atom) { VESPAW_CUDA_CHECK(cudaFree(g_dav.d_do_atom)); g_dav.d_do_atom = nullptr; }
  g_dav.do_cap = 0;
  if (g_dav.d_prb) { VESPAW_CUDA_CHECK(cudaFree(g_dav.d_prb)); g_dav.d_prb = nullptr; }
  if (g_dav.d_pd) { VESPAW_CUDA_CHECK(cudaFree(g_dav.d_pd)); g_dav.d_pd = nullptr; }
  if (g_dav.d_pwork) { VESPAW_CUDA_CHECK(cudaFree(g_dav.d_pwork)); g_dav.d_pwork = nullptr; }
  if (g_dav.d_hproj) { VESPAW_CUDA_CHECK(cudaFree(g_dav.d_hproj)); g_dav.d_hproj = nullptr; }
  if (g_dav.d_oproj) { VESPAW_CUDA_CHECK(cudaFree(g_dav.d_oproj)); g_dav.d_oproj = nullptr; }
  g_dav.proj_mat_cap = 0;
  if (g_dav.d_dnorm0) { VESPAW_CUDA_CHECK(cudaFree(g_dav.d_dnorm0)); g_dav.d_dnorm0 = nullptr; }
  g_dav.dnorm0_cap = 0;
  g_dav.has_proj_gpu = 0;
  g_dav.proj_is_real = 0;
  g_dav.d_minusg = nullptr;
  g_dav.tinv_npairs = 0;
  g_dav.d_tinv_ig1 = nullptr;
  g_dav.d_tinv_ig2 = nullptr;
  g_dav.nat = 0;
  g_dav.lmnxx = 0;
  g_dav.active = 0;
  auto hfree_dav = [](void **p, size_t *c) {
    if (*p) { free(*p); *p = nullptr; }
    *c = 0;
  };
  hfree_dav((void **)&g_dav.h_sub_gmat, &g_dav.h_sub_gmat_cap);
  hfree_dav((void **)&g_dav.h_sub_geig, &g_dav.h_sub_geig_cap);
  hfree_dav((void **)&g_dav.h_sub_cmat, &g_dav.h_sub_cmat_cap);
  hfree_dav((void **)&g_dav.h_sub_h, &g_dav.h_sub_h_cap);
  hfree_dav((void **)&g_dav.h_sub_eps, &g_dav.h_sub_eps_cap);
  hfree_dav((void **)&g_dav.h_sub_tmp, &g_dav.h_sub_tmp_cap);
  hfree_dav((void **)&g_dav.h_sub_work, &g_dav.h_sub_work_cap);
  hfree_dav((void **)&g_dav.h_sub_iwork, &g_dav.h_sub_iwork_cap);
  hfree_dav((void **)&g_dav.h_sub_goodidx, &g_dav.h_sub_goodidx_cap);
  hfree_dav((void **)&g_dav.h_sub_dscale, &g_dav.h_sub_dscale_cap);
}

static void *pinned_get(size_t bytes) {
  dav_sync_pending_pinned();
  if (bytes == 0) bytes = 64;
  if (bytes > g_pinned_cap) {
    if (g_pinned_host != nullptr) {
      VESPAW_CUDA_CHECK(cudaFreeHost(g_pinned_host));
      g_pinned_host = nullptr;
      g_pinned_cap = 0;
    }
    VESPAW_CUDA_CHECK(cudaHostAlloc(&g_pinned_host, bytes, cudaHostAllocDefault));
    g_pinned_cap = bytes;
  }
  return g_pinned_host;
}

static int is_matrix_real_c8(const cuDoubleComplex *p, size_t n) {
  double max_re = 0.0;
  double max_im = 0.0;
  for (size_t i = 0; i < n; ++i) {
    double ar = fabs(cuCreal(p[i]));
    double ai = fabs(cuCimag(p[i]));
    if (ar > max_re) max_re = ar;
    if (ai > max_im) max_im = ai;
  }
  double ref = (max_re > 1.0) ? max_re : 1.0;
  return (max_im <= 1e-13 * ref && max_im <= 1e-11) ? 1 : 0;
}

static void pack_real_c8_to_r8(const cuDoubleComplex *src, double *dst, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    dst[i] = cuCreal(src[i]);
  }
}

static void pack_real_pair_c8_to_r8(int nb_eff, int npro,
                                     const cuDoubleComplex *h1,
                                     const cuDoubleComplex *h2,
                                     double *dst) {
  int stride = 2 * nb_eff;
  for (int ip = 0; ip < npro; ++ip) {
    const cuDoubleComplex *c1 = h1 + (size_t)ip * (size_t)nb_eff;
    const cuDoubleComplex *c2 = h2 + (size_t)ip * (size_t)nb_eff;
    double *out = dst + (size_t)ip * (size_t)stride;
    for (int ib = 0; ib < nb_eff; ++ib) {
      out[ib] = cuCreal(c1[ib]);
      out[nb_eff + ib] = cuCreal(c2[ib]);
    }
  }
}

static void pack_complex_pair_c8(int nb_eff, int npro,
                                 const cuDoubleComplex *h1,
                                 const cuDoubleComplex *h2,
                                 cuDoubleComplex *dst) {
  int stride = 2 * nb_eff;
  for (int ip = 0; ip < npro; ++ip) {
    const cuDoubleComplex *c1 = h1 + (size_t)ip * (size_t)nb_eff;
    const cuDoubleComplex *c2 = h2 + (size_t)ip * (size_t)nb_eff;
    cuDoubleComplex *out = dst + (size_t)ip * (size_t)stride;
    memcpy(out, c1, (size_t)nb_eff * sizeof(cuDoubleComplex));
    memcpy(out + nb_eff, c2, (size_t)nb_eff * sizeof(cuDoubleComplex));
  }
}

static void *arena_get(int slot, size_t bytes) {
  if (bytes == 0) bytes = 16;
  if (bytes > g_arena_cap[slot]) {
    if (g_arena_ptr[slot] != nullptr) {
      VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
      VESPAW_CUDA_CHECK(cudaFree(g_arena_ptr[slot]));
      g_arena_ptr[slot] = nullptr;
      g_arena_cap[slot] = 0;
    }
    VESPAW_CUDA_CHECK(cudaMalloc(&g_arena_ptr[slot], bytes));
    g_arena_cap[slot] = bytes;
  }
  return g_arena_ptr[slot];
}

static int parse_env_disabled() {
  const char *val = getenv("VESPAW_USE_GPU");
  if (!val || !val[0]) return 0;
  if (strcmp(val, "0") == 0) return 1;
  char c0 = (char)tolower((unsigned char)val[0]);
  if (c0 == 'f' || c0 == 'n') return 1;
  if (strcmp(val, "off") == 0 || strcmp(val, "OFF") == 0) return 1;
  return 0;
}

static int parse_env_flag(const char *name) {
  const char *val = getenv(name);
  if (!val || !val[0]) return 0;
  if (strcmp(val, "1") == 0) return 1;
  char c0 = (char)tolower((unsigned char)val[0]);
  if (c0 == 't' || c0 == 'y') return 1;
  if (strcmp(val, "on") == 0 || strcmp(val, "ON") == 0) return 1;
  return 0;
}

static size_t parse_env_size(const char *name, size_t defval) {
  const char *val = getenv(name);
  if (!val || !val[0]) return defval;
  while (*val && isspace((unsigned char)*val)) ++val;
  if (!*val || *val == '-') return defval;
  char *end = nullptr;
  unsigned long long v = strtoull(val, &end, 10);
  if (end == val) return defval;
  while (*end && isspace((unsigned char)*end)) ++end;
  if (*end != '\0') return defval;
  return (size_t)v;
}

static uint64_t fnv1a_hash(const void *data, size_t nbytes) {
  const unsigned char *p = (const unsigned char *)data;
  uint64_t h = 14695981039346656037ULL;
  for (size_t i = 0; i < nbytes; ++i) {
    h ^= (uint64_t)p[i];
    h *= 1099511628211ULL;
  }
  return h;
}

static void normalize_gset_id(const char *gset_id, int id_len, char out[32]) {
  memset(out, 0, 32);
  if (gset_id && id_len > 0) {
    int cpy = (id_len < 31) ? id_len : 31;
    memcpy(out, gset_id, (size_t)cpy);
  }
}

static void free_procache_entry(ProCacheEntry &e, int count_evict) {
  if (e.d_pro) {
    VESPAW_CUDA_CHECK(cudaFree(e.d_pro));
    e.d_pro = nullptr;
  }
  if (e.cap > 0) {
    if (g_procache_used_bytes >= e.cap) g_procache_used_bytes -= e.cap;
    else g_procache_used_bytes = 0;
    if (count_evict) ++g_procache_evictions;
  }
  e.cap = 0;
  e.bytes = 0;
  free(e.h_r_copy);
  e.h_r_copy = nullptr;
  e.r_cap = 0;
  e.valid = 0;
  e.nat = 0;
  e.ngl = 0;
  e.npro = 0;
  e.r_hash = 0;
  memset(e.gset_id, 0, sizeof(e.gset_id));
}

static void clear_all_procache() {
  for (int i = 0; i < PRO_CACHE_MAX_SLOTS; ++i) {
    free_procache_entry(g_procache_lru[i], 0);
  }
  g_procache_used_bytes = 0;
  g_procache_active_slot = -1;
}

static int procache_find_exact(const char id_norm[32], int nat, int ngl, int npro,
                               const double *r, uint64_t r_hash) {
  size_t r_bytes = (size_t)nat * 3 * sizeof(double);
  for (int i = 0; i < PRO_CACHE_MAX_SLOTS; ++i) {
    ProCacheEntry &e = g_procache_lru[i];
    if (!e.valid) continue;
    if (e.ngl == ngl && e.npro == npro && e.nat == nat && e.r_hash == r_hash &&
        memcmp(e.gset_id, id_norm, 32) == 0 && e.h_r_copy != nullptr &&
        (r_bytes == 0 || memcmp(e.h_r_copy, r, r_bytes) == 0)) {
      e.last_used = ++g_procache_clock;
      return i;
    }
  }
  return -1;
}

static int procache_find_or_alloc(const char *gset_id, int id_len, int nat,
                                  int ngl, int npro, const double *r,
                                  int *found_exact_out) {
  char id_norm[32];
  normalize_gset_id(gset_id, id_len, id_norm);
  size_t r_bytes = (size_t)nat * 3 * sizeof(double);
  uint64_t r_hash = (r && r_bytes > 0) ? fnv1a_hash(r, r_bytes) : 0ULL;

  int hit = procache_find_exact(id_norm, nat, ngl, npro, r, r_hash);
  if (hit >= 0) {
    *found_exact_out = 1;
    return hit;
  }

  *found_exact_out = 0;
  size_t bytes = (size_t)ngl * (size_t)npro * sizeof(cuDoubleComplex);

  /* Reuse same-gset slot in-place when only atomic positions changed */
  for (int i = 0; i < PRO_CACHE_MAX_SLOTS; ++i) {
    ProCacheEntry &e = g_procache_lru[i];
    if (e.valid && e.ngl == ngl && e.npro == npro && e.d_pro != nullptr &&
        e.cap >= bytes && memcmp(e.gset_id, id_norm, 32) == 0) {
      if (r_bytes > e.r_cap) {
        free(e.h_r_copy);
        e.h_r_copy = (double *)malloc(r_bytes);
        e.r_cap = r_bytes;
      }
      if (r && r_bytes > 0) memcpy(e.h_r_copy, r, r_bytes);
      e.nat = nat;
      e.r_hash = r_hash;
      e.bytes = bytes;
      e.last_used = ++g_procache_clock;
      return i;
    }
  }

  int free_idx = -1;
  int lru_idx = 0;
  unsigned long long min_used = ~0ULL;
  for (int i = 0; i < PRO_CACHE_MAX_SLOTS; ++i) {
    if (!g_procache_lru[i].valid) {
      if (free_idx < 0) free_idx = i;
    } else if (g_procache_lru[i].last_used < min_used) {
      min_used = g_procache_lru[i].last_used;
      lru_idx = i;
    }
  }

  int synced = 0;
  int slot = (free_idx >= 0) ? free_idx : lru_idx;
  if (g_procache_lru[slot].valid) {
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    synced = 1;
    free_procache_entry(g_procache_lru[slot], 1);
  }

  /* Ensure VRAM budget is respected before cudaMalloc */
  while (g_procache_used_bytes + bytes > g_procache_budget_bytes) {
    int evict_idx = -1;
    unsigned long long evict_min = ~0ULL;
    for (int i = 0; i < PRO_CACHE_MAX_SLOTS; ++i) {
      if (i == slot) continue;
      if (g_procache_lru[i].valid && g_procache_lru[i].last_used < evict_min) {
        evict_min = g_procache_lru[i].last_used;
        evict_idx = i;
      }
    }
    if (evict_idx < 0) break;
    if (!synced) {
      VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
      synced = 1;
    }
    free_procache_entry(g_procache_lru[evict_idx], 1);
  }

  ProCacheEntry &ne = g_procache_lru[slot];
  if (bytes > ne.cap) {
    if (ne.d_pro) {
      if (!synced) {
        VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
        synced = 1;
      }
      VESPAW_CUDA_CHECK(cudaFree(ne.d_pro));
      g_procache_used_bytes = (g_procache_used_bytes >= ne.cap) ? (g_procache_used_bytes - ne.cap) : 0;
      ne.d_pro = nullptr;
      ne.cap = 0;
    }
    VESPAW_CUDA_CHECK(cudaMalloc(&ne.d_pro, bytes));
    ne.cap = bytes;
    g_procache_used_bytes += bytes;
  }
  if (r_bytes > ne.r_cap) {
    free(ne.h_r_copy);
    ne.h_r_copy = (double *)malloc(r_bytes);
    ne.r_cap = r_bytes;
  }
  if (r && r_bytes > 0) memcpy(ne.h_r_copy, r, r_bytes);
  memcpy(ne.gset_id, id_norm, 32);
  ne.nat = nat;
  ne.ngl = ngl;
  ne.npro = npro;
  ne.r_hash = r_hash;
  ne.bytes = bytes;
  ne.valid = 1;
  ne.last_used = ++g_procache_clock;
  return slot;
}

static void free_gset_entry(GsetCacheEntry &e) {
  free(e.h_idx3d);
  e.h_idx3d = nullptr;
  if (e.d_idx3d) { VESPAW_CUDA_CHECK(cudaFree(e.d_idx3d)); e.d_idx3d = nullptr; }
  if (e.d_grid2g) { VESPAW_CUDA_CHECK(cudaFree(e.d_grid2g)); e.d_grid2g = nullptr; }
  if (e.d_g2) { VESPAW_CUDA_CHECK(cudaFree(e.d_g2)); e.d_g2 = nullptr; }
  if (e.d_bucket) { VESPAW_CUDA_CHECK(cudaFree(e.d_bucket)); e.d_bucket = nullptr; }
  if (e.d_gvec_soa) { VESPAW_CUDA_CHECK(cudaFree(e.d_gvec_soa)); e.d_gvec_soa = nullptr; }
  if (e.d_ig1) { VESPAW_CUDA_CHECK(cudaFree(e.d_ig1)); e.d_ig1 = nullptr; }
  if (e.d_ig2) { VESPAW_CUDA_CHECK(cudaFree(e.d_ig2)); e.d_ig2 = nullptr; }
  if (e.d_grid2tsuper) { VESPAW_CUDA_CHECK(cudaFree(e.d_grid2tsuper)); e.d_grid2tsuper = nullptr; }
  if (e.d_minusg) { VESPAW_CUDA_CHECK(cudaFree(e.d_minusg)); e.d_minusg = nullptr; }
  if (e.d_tinv_ig1) { VESPAW_CUDA_CHECK(cudaFree(e.d_tinv_ig1)); e.d_tinv_ig1 = nullptr; }
  if (e.d_tinv_ig2) { VESPAW_CUDA_CHECK(cudaFree(e.d_tinv_ig2)); e.d_tinv_ig2 = nullptr; }
  e.tinv_npairs = 0;
  e.valid = 0;
  e.nrl = 0;
  e.has_g2 = 0;
  e.has_bucket = 0;
  e.has_gvec_soa = 0;
  e.has_tsuper = 0;
  e.has_minusg = 0;
  e.g2_len = 0;
  e.bucket_len = 0;
  e.gvec_len = 0;
  e.nhalf = 0;
}

static void clear_all_gset_cache() {
  for (int i = 0; i < GSET_CACHE_MAX_SLOTS; ++i) {
    if (g_gset_cache[i].valid || g_gset_cache[i].d_idx3d) {
      free_gset_entry(g_gset_cache[i]);
    }
  }
}

static GsetCacheEntry *gset_cache_get(int ngl_full, int nr1, int nr2, int nr3,
                                      int nstripelx, const int *igtostripe,
                                      const int *istripetoyz) {
  ++g_gset_clock;
  int fp0 = igtostripe[0];
  int fp1 = igtostripe[ngl_full / 2];
  int fp2 = igtostripe[ngl_full - 1];
  int fp3 = (nstripelx > 0) ? istripetoyz[nstripelx - 1] : 0;

  int free_idx = -1;
  int lru_idx = 0;
  unsigned long long min_used = ~0ULL;

  for (int i = 0; i < GSET_CACHE_MAX_SLOTS; ++i) {
    GsetCacheEntry &e = g_gset_cache[i];
    if (!e.valid) {
      if (free_idx < 0) free_idx = i;
      continue;
    }
    if (e.h_ig2s_ptr == igtostripe && e.h_is2yz_ptr == istripetoyz &&
        e.ngl_full == ngl_full && e.nr1 == nr1 && e.nr2 == nr2 && e.nr3 == nr3 &&
        e.nstripelx == nstripelx && e.fp0 == fp0 && e.fp1 == fp1 &&
        e.fp2 == fp2 && e.fp3 == fp3) {
      e.last_used = g_gset_clock;
      ++g_gset_hits;
      return &e;
    }
    if (e.last_used < min_used) {
      min_used = e.last_used;
      lru_idx = i;
    }
  }

  ++g_gset_misses;
  int slot = (free_idx >= 0) ? free_idx : lru_idx;
  GsetCacheEntry &ne = g_gset_cache[slot];
  if (ne.valid) {
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    free_gset_entry(ne);
  }

  int nrl = nr1 * nr2 * nr3;
  int *h_idx3d = (int *)malloc((size_t)ngl_full * sizeof(int));
  int *h_grid2g = (int *)malloc((size_t)nrl * sizeof(int));
  for (int ir = 0; ir < nrl; ++ir) h_grid2g[ir] = -1;
  for (int ig = 0; ig < ngl_full; ++ig) {
    int s = igtostripe[ig] - 1;
    int ir1 = s % nr1;
    int istripel = s / nr1;
    int i23 = istripetoyz[istripel] - 1;
    int idx = ir1 + nr1 * i23;
    h_idx3d[ig] = idx;
    if (idx >= 0 && idx < nrl) {
      h_grid2g[idx] = ig;
    }
  }

  VESPAW_CUDA_CHECK(cudaMalloc(&ne.d_idx3d, (size_t)ngl_full * sizeof(int)));
  VESPAW_CUDA_CHECK(cudaMalloc(&ne.d_grid2g, (size_t)nrl * sizeof(int)));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(ne.d_idx3d, h_idx3d, (size_t)ngl_full * sizeof(int),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(ne.d_grid2g, h_grid2g, (size_t)nrl * sizeof(int),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  free(h_grid2g);

  ne.valid = 1;
  ne.h_ig2s_ptr = igtostripe;
  ne.h_is2yz_ptr = istripetoyz;
  ne.ngl_full = ngl_full;
  ne.nr1 = nr1;
  ne.nr2 = nr2;
  ne.nr3 = nr3;
  ne.nstripelx = nstripelx;
  ne.nrl = nrl;
  ne.fp0 = fp0;
  ne.fp1 = fp1;
  ne.fp2 = fp2;
  ne.fp3 = fp3;
  ne.h_idx3d = h_idx3d;
  ne.has_g2 = 0;
  ne.has_bucket = 0;
  ne.has_gvec_soa = 0;
  ne.has_tsuper = 0;
  ne.d_grid2tsuper = nullptr;
  ne.has_minusg = 0;
  ne.d_minusg = nullptr;
  ne.tinv_npairs = 0;
  ne.d_tinv_ig1 = nullptr;
  ne.d_tinv_ig2 = nullptr;
  ne.last_used = g_gset_clock;
  return &ne;
}

static const double *gset_ensure_g2(GsetCacheEntry *e, int ngl, const double *h_g2) {
  if (!e->has_g2 || e->g2_len != ngl) {
    if (e->d_g2) {
      VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
      VESPAW_CUDA_CHECK(cudaFree(e->d_g2));
      e->d_g2 = nullptr;
    }
    VESPAW_CUDA_CHECK(cudaMalloc(&e->d_g2, (size_t)ngl * sizeof(double)));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(e->d_g2, h_g2, (size_t)ngl * sizeof(double),
                                      cudaMemcpyHostToDevice, g_stream));
    e->g2_len = ngl;
    e->has_g2 = 1;
  }
  return e->d_g2;
}

static const double *gset_ensure_bucket(GsetCacheEntry *e, int ngl, const double *h_bucket) {
  if (!e->has_bucket || e->bucket_len != ngl) {
    if (e->d_bucket) {
      VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
      VESPAW_CUDA_CHECK(cudaFree(e->d_bucket));
      e->d_bucket = nullptr;
    }
    VESPAW_CUDA_CHECK(cudaMalloc(&e->d_bucket, (size_t)ngl * sizeof(double)));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(e->d_bucket, h_bucket, (size_t)ngl * sizeof(double),
                                      cudaMemcpyHostToDevice, g_stream));
    e->bucket_len = ngl;
    e->has_bucket = 1;
  }
  return e->d_bucket;
}

static const double *gset_ensure_gvec_soa(GsetCacheEntry *e, int ngl, const double *h_gvec) {
  if (!e->has_gvec_soa || e->gvec_len != ngl) {
    if (e->d_gvec_soa) {
      VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
      VESPAW_CUDA_CHECK(cudaFree(e->d_gvec_soa));
      e->d_gvec_soa = nullptr;
    }
    size_t n_doubles = 3 * (size_t)ngl;
    double *h_soa = (double *)malloc(n_doubles * sizeof(double));
    for (int ig = 0; ig < ngl; ++ig) {
      h_soa[ig] = h_gvec[3 * (size_t)ig];
      h_soa[(size_t)ngl + (size_t)ig] = h_gvec[3 * (size_t)ig + 1];
      h_soa[2 * (size_t)ngl + (size_t)ig] = h_gvec[3 * (size_t)ig + 2];
    }
    VESPAW_CUDA_CHECK(cudaMalloc(&e->d_gvec_soa, n_doubles * sizeof(double)));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(e->d_gvec_soa, h_soa, n_doubles * sizeof(double),
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    free(h_soa);
    e->gvec_len = ngl;
    e->has_gvec_soa = 1;
  }
  return e->d_gvec_soa;
}

static void gset_ensure_tsuper(GsetCacheEntry *e, int ngl_full, const int *minusg) {
  if (e->has_tsuper) return;
  int nhalf = 0;
  for (int ig1 = 0; ig1 < ngl_full; ++ig1) {
    if (minusg[ig1] - 1 >= ig1) ++nhalf;
  }
  int *h_ig1 = (int *)malloc((size_t)nhalf * sizeof(int));
  int *h_ig2 = (int *)malloc((size_t)nhalf * sizeof(int));
  int igh = 0;
  for (int ig1 = 0; ig1 < ngl_full; ++ig1) {
    int ig2 = minusg[ig1] - 1;
    if (ig2 >= ig1) {
      h_ig1[igh] = ig1;
      h_ig2[igh] = ig2;
      ++igh;
    }
  }
  int *h_grid2tsuper = (int *)calloc((size_t)e->nrl, sizeof(int));
  for (int i = 0; i < nhalf; ++i) {
    int i1 = e->h_idx3d[h_ig1[i]];
    int i2 = e->h_idx3d[h_ig2[i]];
    if (i1 >= 0 && i1 < e->nrl) h_grid2tsuper[i1] = i + 1;
    if (i2 != i1 && i2 >= 0 && i2 < e->nrl) h_grid2tsuper[i2] = -(i + 1);
  }
  VESPAW_CUDA_CHECK(cudaMalloc(&e->d_ig1, (size_t)nhalf * sizeof(int)));
  VESPAW_CUDA_CHECK(cudaMalloc(&e->d_ig2, (size_t)nhalf * sizeof(int)));
  VESPAW_CUDA_CHECK(cudaMalloc(&e->d_grid2tsuper, (size_t)e->nrl * sizeof(int)));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(e->d_ig1, h_ig1, (size_t)nhalf * sizeof(int),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(e->d_ig2, h_ig2, (size_t)nhalf * sizeof(int),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(e->d_grid2tsuper, h_grid2tsuper, (size_t)e->nrl * sizeof(int),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  free(h_ig1);
  free(h_ig2);
  free(h_grid2tsuper);
  e->nhalf = nhalf;
  e->has_tsuper = 1;
}

static const int *gset_ensure_minusg(GsetCacheEntry *e, int ngl_full, const int *h_minusg) {
  if (!e->has_minusg || !e->d_minusg || !e->d_tinv_ig1 || !e->d_tinv_ig2) {
    if (e->d_minusg) {
      VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
      VESPAW_CUDA_CHECK(cudaFree(e->d_minusg));
      e->d_minusg = nullptr;
    }
    if (e->d_tinv_ig1) {
      VESPAW_CUDA_CHECK(cudaFree(e->d_tinv_ig1));
      e->d_tinv_ig1 = nullptr;
    }
    if (e->d_tinv_ig2) {
      VESPAW_CUDA_CHECK(cudaFree(e->d_tinv_ig2));
      e->d_tinv_ig2 = nullptr;
    }
    e->tinv_npairs = 0;
    VESPAW_CUDA_CHECK(cudaMalloc(&e->d_minusg, (size_t)ngl_full * sizeof(int)));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(e->d_minusg, h_minusg,
                                      (size_t)ngl_full * sizeof(int),
                                      cudaMemcpyHostToDevice, g_stream));
    int npairs = 0;
    for (int ig = 0; ig < ngl_full; ++ig) {
      int mg = h_minusg[ig] - 1;
      if (mg >= 0 && mg < ngl_full && ig <= mg) ++npairs;
    }
    if (npairs > 0) {
      int *h_ig1 = (int *)malloc((size_t)npairs * sizeof(int));
      int *h_ig2 = (int *)malloc((size_t)npairs * sizeof(int));
      if (h_ig1 && h_ig2) {
        int p = 0;
        for (int ig = 0; ig < ngl_full; ++ig) {
          int mg = h_minusg[ig] - 1;
          if (mg >= 0 && mg < ngl_full && ig <= mg) {
            h_ig1[p] = ig;
            h_ig2[p] = mg;
            ++p;
          }
        }
        VESPAW_CUDA_CHECK(cudaMalloc(&e->d_tinv_ig1, (size_t)npairs * sizeof(int)));
        VESPAW_CUDA_CHECK(cudaMalloc(&e->d_tinv_ig2, (size_t)npairs * sizeof(int)));
        VESPAW_CUDA_CHECK(cudaMemcpyAsync(e->d_tinv_ig1, h_ig1,
                                          (size_t)npairs * sizeof(int),
                                          cudaMemcpyHostToDevice, g_stream));
        VESPAW_CUDA_CHECK(cudaMemcpyAsync(e->d_tinv_ig2, h_ig2,
                                          (size_t)npairs * sizeof(int),
                                          cudaMemcpyHostToDevice, g_stream));
        VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
        e->tinv_npairs = npairs;
      }
      free(h_ig1);
      free(h_ig2);
    }
    e->has_minusg = 1;
  }
  return e->d_minusg;
}

static void clear_pot_cache(PotCacheEntry cache[2]) {
  for (int i = 0; i < 2; ++i) {
    if (cache[i].d_buf) {
      VESPAW_CUDA_CHECK(cudaFree(cache[i].d_buf));
      cache[i].d_buf = nullptr;
    }
    free(cache[i].h_shadow);
    cache[i].h_shadow = nullptr;
    cache[i].cap = 0;
    cache[i].bytes = 0;
    cache[i].valid = 0;
  }
}

static const double *pot_cache_get(PotCacheEntry cache[2], const double *h_src,
                                   size_t n_doubles) {
  if (!h_src || n_doubles == 0) return nullptr;
  ++g_pot_clock;
  size_t bytes = n_doubles * sizeof(double);
  double s0 = h_src[0];
  double s1 = h_src[n_doubles / 2];
  double s2 = h_src[n_doubles - 1];

  int free_idx = -1;
  int lru_idx = 0;
  unsigned long long min_used = ~0ULL;
  for (int i = 0; i < 2; ++i) {
    PotCacheEntry &e = cache[i];
    if (e.valid && e.bytes == bytes && e.s0 == s0 && e.s1 == s1 && e.s2 == s2 &&
        e.h_shadow != nullptr && memcmp(e.h_shadow, h_src, bytes) == 0) {
      e.last_used = g_pot_clock;
      ++g_pot_hits;
      return (const double *)e.d_buf;
    }
    if (!e.valid && free_idx < 0) free_idx = i;
    if (e.valid && e.last_used < min_used) {
      min_used = e.last_used;
      lru_idx = i;
    }
  }
  ++g_pot_misses;
  int slot = (free_idx >= 0) ? free_idx : lru_idx;
  PotCacheEntry &ne = cache[slot];
  if (ne.valid) {
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  }
  if (bytes > ne.cap) {
    if (ne.d_buf) {
      VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
      VESPAW_CUDA_CHECK(cudaFree(ne.d_buf));
      ne.d_buf = nullptr;
    }
    free(ne.h_shadow);
    ne.h_shadow = (double *)malloc(bytes);
    VESPAW_CUDA_CHECK(cudaMalloc(&ne.d_buf, bytes));
    ne.cap = bytes;
  }
  memcpy(ne.h_shadow, h_src, bytes);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(ne.d_buf, ne.h_shadow, bytes,
                                    cudaMemcpyHostToDevice, g_stream));
  ne.bytes = bytes;
  ne.s0 = s0;
  ne.s1 = s1;
  ne.s2 = s2;
  ne.last_used = g_pot_clock;
  ne.valid = 1;
  return (const double *)ne.d_buf;
}

static int compute_fft_batch_bands(int nrl, int ndim, int nbh) {
  if (nbh <= 1 || nrl <= 0 || ndim <= 0) return (nbh > 0) ? nbh : 1;
  size_t per_band = (size_t)nrl * (size_t)ndim * sizeof(cuDoubleComplex);
  size_t grid_budget = g_fft_work_budget_bytes / 2;
  size_t blk = (per_band > 0) ? (grid_budget / per_band) : (size_t)nbh;
  if (blk < 1) blk = 1;
  size_t max_blk = (size_t)((8 * g_sm_count > 256) ? (8 * g_sm_count) : 256);
  if (blk > max_blk) blk = max_blk;
  if (blk > (size_t)nbh) blk = (size_t)nbh;
  return (int)blk;
}

static int compute_reduce_chunks(size_t vec_len, int ncols) {
  if (vec_len == 0 || ncols <= 0) return 1;
  int target_blocks = 4 * g_sm_count;
  int chunks = (target_blocks + ncols - 1) / ncols;
  if (chunks < 1) chunks = 1;
  size_t max_useful = (vec_len + 1023ULL) / 1024ULL;
  if (max_useful < 1) max_useful = 1;
  if ((size_t)chunks > max_useful) chunks = (int)max_useful;
  if (chunks > 65535) chunks = 65535;
  return chunks;
}

static cufftHandle get_cached_cufft_plan(int rank, int n0, int n1, int n2,
                                         int istride, int idist, int batch) {
  ++g_plan_clock;
  int free_idx = -1;
  int lru_idx = 0;
  unsigned long long min_used = ~0ULL;

  for (int i = 0; i < FFT_PLAN_CACHE_SIZE; ++i) {
    FftPlanEntry &e = g_plan_cache[i];
    if (!e.valid) {
      if (free_idx < 0) free_idx = i;
      continue;
    }
    if (e.rank == rank && e.n0 == n0 && e.n1 == n1 && e.n2 == n2 &&
        e.istride == istride && e.idist == idist && e.batch == batch) {
      e.last_used = g_plan_clock;
      ++g_plan_hits;
      void *work_ptr = arena_get(SLOT_CUFFT_WORK, e.work_size);
      if (e.bound_work != work_ptr) {
        VESPAW_CUFFT_CHECK(cufftSetWorkArea(e.plan, work_ptr));
        e.bound_work = work_ptr;
      }
      return e.plan;
    }
    if (e.last_used < min_used) {
      min_used = e.last_used;
      lru_idx = i;
    }
  }

  ++g_plan_misses;
  int slot = (free_idx >= 0) ? free_idx : lru_idx;
  if (g_plan_cache[slot].valid) {
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    VESPAW_CUFFT_CHECK(cufftDestroy(g_plan_cache[slot].plan));
    g_plan_cache[slot].valid = 0;
    ++g_plan_evictions;
  }

  int dims[3] = {n0, n1, n2};
  cufftHandle plan;
  size_t work_size = 0;
  VESPAW_CUFFT_CHECK(cufftCreate(&plan));
  VESPAW_CUFFT_CHECK(cufftSetAutoAllocation(plan, 0));
  VESPAW_CUFFT_CHECK(cufftMakePlanMany(plan, rank, dims,
                                       nullptr, istride, idist,
                                       nullptr, istride, idist,
                                       CUFFT_Z2Z, batch, &work_size));
  VESPAW_CUFFT_CHECK(cufftSetStream(plan, g_stream));
  void *work_ptr = arena_get(SLOT_CUFFT_WORK, work_size);
  VESPAW_CUFFT_CHECK(cufftSetWorkArea(plan, work_ptr));

  FftPlanEntry &ne = g_plan_cache[slot];
  ne.valid = 1;
  ne.rank = rank;
  ne.n0 = n0;
  ne.n1 = n1;
  ne.n2 = n2;
  ne.istride = istride;
  ne.idist = idist;
  ne.batch = batch;
  ne.work_size = work_size;
  ne.plan = plan;
  ne.bound_work = work_ptr;
  ne.last_used = g_plan_clock;
  return plan;
}

static size_t block_grid_1d(size_t n, int threads) {
  return (n + (size_t)threads - 1) / (size_t)threads;
}

/* ========================================================================= */
/* CUDA Kernels                                                              */
/* ========================================================================= */

__device__ __forceinline__ double warp_reduce_sum_r8(double v) {
  for (int offset = 16; offset > 0; offset >>= 1) {
    v += __shfl_down_sync(0xffffffffu, v, offset);
  }
  return v;
}

__device__ __forceinline__ double block_reduce_sum_r8(double v) {
  __shared__ double s_warp[8]; /* blockDim.x <= 256 (<= 8 warps) */
  int tid = threadIdx.x;
  int lane = tid & 31;
  int wid = tid >> 5;
  v = warp_reduce_sum_r8(v);
  if (lane == 0) s_warp[wid] = v;
  __syncthreads();
  int nwarps = (blockDim.x + 31) >> 5;
  double out = (tid < nwarps) ? s_warp[tid] : 0.0;
  if (wid == 0) out = warp_reduce_sum_r8(out);
  __syncthreads();
  return out;
}

__global__ void kernel_scale_c8(cuDoubleComplex *data, size_t n, double scale) {
  size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (idx < n) {
    cuDoubleComplex v = data[idx];
    data[idx] = make_cuDoubleComplex(cuCreal(v) * scale, cuCimag(v) * scale);
  }
}

__global__ void kernel_slab_pack(int len, int nslab, int nr1l, int stride_r1,
                                 int nfft, int stride_fft,
                                 const cuDoubleComplex *src, cuDoubleComplex *dst) {
  size_t total = (size_t)len * (size_t)nslab * (size_t)nr1l * (size_t)nfft;
  size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= total) return;

  size_t slab_stride = (size_t)len;
  int k = (int)(idx % slab_stride);
  size_t t1 = idx / slab_stride;
  int islab = (int)(t1 % (size_t)nslab);
  size_t t2 = t1 / (size_t)nslab;
  int ir1l = (int)(t2 % (size_t)nr1l);
  int ifft = (int)(t2 / (size_t)nr1l);

  size_t sidx = (size_t)ifft * (size_t)stride_fft +
                (size_t)ir1l * (size_t)stride_r1 +
                (size_t)islab * (size_t)len + (size_t)k;
  dst[idx] = src[sidx];
}

__global__ void kernel_slab_unpack_scaled(int len, int nslab, int nr1l, int stride_r1,
                                          int nfft, int stride_fft, double scale,
                                          const cuDoubleComplex *src, cuDoubleComplex *dst) {
  size_t total = (size_t)len * (size_t)nslab * (size_t)nr1l * (size_t)nfft;
  size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= total) return;

  size_t slab_stride = (size_t)len;
  int k = (int)(idx % slab_stride);
  size_t t1 = idx / slab_stride;
  int islab = (int)(t1 % (size_t)nslab);
  size_t t2 = t1 / (size_t)nslab;
  int ir1l = (int)(t2 % (size_t)nr1l);
  int ifft = (int)(t2 / (size_t)nr1l);

  size_t sidx = (size_t)ifft * (size_t)stride_fft +
                (size_t)ir1l * (size_t)stride_r1 +
                (size_t)islab * (size_t)len + (size_t)k;
  cuDoubleComplex v = src[idx];
  dst[sidx] = make_cuDoubleComplex(cuCreal(v) * scale, cuCimag(v) * scale);
}

__global__ void kernel_fill_grid3d_from_psi(int ngl, int nrl, int nfft,
                                            const int * __restrict__ grid2g,
                                            const cuDoubleComplex * __restrict__ fofg,
                                            cuDoubleComplex * __restrict__ grid3d) {
  int ir = blockIdx.x * blockDim.x + threadIdx.x;
  if (ir >= nrl) return;

  int ig = grid2g[ir];
  int ifft0 = blockIdx.y * 4;
  int ifft1 = ifft0 + 4;
  if (ifft1 > nfft) ifft1 = nfft;

  if (ig < 0 || ig >= ngl) {
    cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);
    for (int ifft = ifft0; ifft < ifft1; ++ifft) {
      grid3d[(size_t)ir + (size_t)ifft * (size_t)nrl] = zero;
    }
  } else {
    for (int ifft = ifft0; ifft < ifft1; ++ifft) {
      grid3d[(size_t)ir + (size_t)ifft * (size_t)nrl] =
          fofg[(size_t)ig + (size_t)ifft * (size_t)ngl];
    }
  }
}

__global__ void kernel_gather_idx3d_scaled(int ngl, int nrl, int nfft,
                                           double scale,
                                           const int *idx3d_map,
                                           const cuDoubleComplex *grid3d,
                                           cuDoubleComplex *fofg) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  int ifft = blockIdx.y;
  if (ig >= ngl || ifft >= nfft) return;

  int idx3d = idx3d_map[ig];
  cuDoubleComplex v = grid3d[(size_t)idx3d + (size_t)ifft * (size_t)nrl];
  fofg[(size_t)ig + (size_t)ifft * (size_t)ngl] =
      make_cuDoubleComplex(cuCreal(v) * scale, cuCimag(v) * scale);
}

__global__ void kernel_vpsi_mul_ndim1(int nrl, int nblk, const double *v,
                                      cuDoubleComplex *psiofr) {
  int ir = blockIdx.x * blockDim.x + threadIdx.x;
  int ib = blockIdx.y;
  if (ir >= nrl || ib >= nblk) return;

  double pot = v[ir];
  size_t off = (size_t)ir + (size_t)ib * (size_t)nrl;
  cuDoubleComplex val = psiofr[off];
  psiofr[off] = make_cuDoubleComplex(pot * cuCreal(val), pot * cuCimag(val));
}

__global__ void kernel_vpsi_mul_ndim2(int nrl, int nblk, const double *v,
                                      cuDoubleComplex *psiofr) {
  int ir = blockIdx.x * blockDim.x + threadIdx.x;
  int ib = blockIdx.y;
  if (ir >= nrl || ib >= nblk) return;

  double v0 = v[ir];
  double v1 = v[ir + (size_t)nrl];
  double v2 = v[ir + 2 * (size_t)nrl];
  double v3 = v[ir + 3 * (size_t)nrl];
  double vupup = v0 + v3;
  double vdndn = v0 - v3;
  cuDoubleComplex vupdn = make_cuDoubleComplex(v1, -v2);

  size_t off_up = (size_t)ir + (size_t)(2 * ib) * (size_t)nrl;
  size_t off_dn = (size_t)ir + (size_t)(2 * ib + 1) * (size_t)nrl;
  cuDoubleComplex pup = psiofr[off_up];
  cuDoubleComplex pdn = psiofr[off_dn];

  psiofr[off_up] = cuCadd(make_cuDoubleComplex(vupup * cuCreal(pup), vupup * cuCimag(pup)),
                          cuCmul(vupdn, pdn));
  psiofr[off_dn] = cuCadd(make_cuDoubleComplex(vdndn * cuCreal(pdn), vdndn * cuCimag(pdn)),
                          cuCmul(cuConj(vupdn), pup));
}

__global__ void kernel_gather_idx3d_vpsi_kin(int ngl, int nrl, int nblk_fft,
                                             int tbucket, double scale,
                                             const int *idx3d_map,
                                             const double *g2,
                                             const double *bucket,
                                             const cuDoubleComplex *grid3d,
                                             const cuDoubleComplex *psi,
                                             cuDoubleComplex *hpsi) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  int ifft = blockIdx.y;
  if (ig >= ngl || ifft >= nblk_fft) return;

  int idx3d = idx3d_map[ig];
  cuDoubleComplex vpot = grid3d[(size_t)idx3d + (size_t)ifft * (size_t)nrl];
  cuDoubleComplex p = psi[(size_t)ig + (size_t)ifft * (size_t)ngl];
  double kin = 0.5 * g2[ig] + (tbucket ? bucket[ig] : 0.0);

  hpsi[(size_t)ig + (size_t)ifft * (size_t)ngl] =
      make_cuDoubleComplex(cuCreal(vpot) * scale + kin * cuCreal(p),
                           cuCimag(vpot) * scale + kin * cuCimag(p));
}

__global__ void kernel_fill_grid3d_tsuper(int nglh, int nrl, int npairs, int nb,
                                          const int * __restrict__ grid2tsuper,
                                          const cuDoubleComplex * __restrict__ psi,
                                          cuDoubleComplex * __restrict__ grid3d) {
  int ir = blockIdx.x * blockDim.x + threadIdx.x;
  if (ir >= nrl) return;

  int code = grid2tsuper[ir];
  int p0 = blockIdx.y * 4;
  int p1 = p0 + 4;
  if (p1 > npairs) p1 = npairs;

  if (code == 0) {
    cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);
    for (int ipair = p0; ipair < p1; ++ipair) {
      grid3d[(size_t)ir + (size_t)ipair * (size_t)nrl] = zero;
    }
    return;
  }

  int igh = (code > 0) ? (code - 1) : (-code - 1);
  if (igh >= nglh) {
    cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);
    for (int ipair = p0; ipair < p1; ++ipair) {
      grid3d[(size_t)ir + (size_t)ipair * (size_t)nrl] = zero;
    }
    return;
  }
  double sgn = (code > 0) ? 1.0 : -1.0;

  for (int ipair = p0; ipair < p1; ++ipair) {
    int ib1 = 2 * ipair;
    int ib2 = ib1 + 1;
    cuDoubleComplex a = psi[(size_t)igh + (size_t)ib1 * (size_t)nglh];
    cuDoubleComplex b = (ib2 < nb) ? psi[(size_t)igh + (size_t)ib2 * (size_t)nglh]
                                   : make_cuDoubleComplex(0.0, 0.0);
    grid3d[(size_t)ir + (size_t)ipair * (size_t)nrl] =
        make_cuDoubleComplex(cuCreal(a) - sgn * cuCimag(b),
                             sgn * cuCimag(a) + cuCreal(b));
  }
}

__global__ void kernel_accum_rho_tsuper(int nrl, int npairs, int nb,
                                        const double *occ,
                                        const cuDoubleComplex *psiofr,
                                        double *rho) {
  int ir = blockIdx.x * blockDim.x + threadIdx.x;
  if (ir >= nrl) return;
  double sum = rho[ir];
  for (int ipair = 0; ipair < npairs; ++ipair) {
    cuDoubleComplex z = psiofr[(size_t)ir + (size_t)ipair * (size_t)nrl];
    double re = cuCreal(z);
    double im = cuCimag(z);
    int ib1 = 2 * ipair;
    int ib2 = ib1 + 1;
    double f1 = occ[ib1];
    if (f1 != 0.0) sum += f1 * re * re;
    if (ib2 < nb) {
      double f2 = occ[ib2];
      if (f2 != 0.0) sum += f2 * im * im;
    }
  }
  rho[ir] = sum;
}

__global__ void kernel_accum_rho_tinv(int nrl, int nblk, int ib0, int nb,
                                      const double *occ,
                                      const cuDoubleComplex *ei2kr,
                                      const cuDoubleComplex *psiofr,
                                      double *rho) {
  int ir = blockIdx.x * blockDim.x + threadIdx.x;
  if (ir >= nrl) return;
  double sum = rho[ir];
  cuDoubleComplex phase2 = ei2kr[ir];
  for (int k = 0; k < nblk; ++k) {
    int ibh = ib0 + k;
    double f1 = occ[2 * ibh];
    double f2 = (2 * ibh + 1 < nb) ? occ[2 * ibh + 1] : 0.0;
    double s1 = 0.5 * (f1 + f2);
    double s2 = 0.5 * (f1 - f2);
    if (s1 == 0.0 && s2 == 0.0) continue;
    cuDoubleComplex p = psiofr[(size_t)ir + (size_t)k * (size_t)nrl];
    double mod2 = cuCreal(p) * cuCreal(p) + cuCimag(p) * cuCimag(p);
    double term = s1 * mod2;
    if (s2 != 0.0) {
      cuDoubleComplex p2 = cuCmul(p, p);
      cuDoubleComplex p2e = cuCmul(p2, phase2);
      term += s2 * cuCreal(p2e);
    }
    sum += term;
  }
  rho[ir] = sum;
}

__global__ void kernel_accum_rho_ndim1(int nrl, int nblk, int ib0,
                                       const double *occ,
                                       const cuDoubleComplex *psiofr,
                                       double *rho) {
  int ir = blockIdx.x * blockDim.x + threadIdx.x;
  if (ir >= nrl) return;
  double sum = rho[ir];
  for (int k = 0; k < nblk; ++k) {
    double f1 = occ[ib0 + k];
    if (f1 == 0.0) continue;
    cuDoubleComplex p = psiofr[(size_t)ir + (size_t)k * (size_t)nrl];
    sum += f1 * (cuCreal(p) * cuCreal(p) + cuCimag(p) * cuCimag(p));
  }
  rho[ir] = sum;
}

__global__ void kernel_accum_rho_ndim2(int nrl, int nblk, int ib0,
                                       const double *occ,
                                       const cuDoubleComplex *psiofr,
                                       double *rho) {
  int ir = blockIdx.x * blockDim.x + threadIdx.x;
  if (ir >= nrl) return;
  double r0 = rho[ir];
  double r1 = rho[ir + (size_t)nrl];
  double r2 = rho[ir + 2 * (size_t)nrl];
  double r3 = rho[ir + 3 * (size_t)nrl];
  for (int k = 0; k < nblk; ++k) {
    double f1 = occ[ib0 + k];
    if (f1 == 0.0) continue;
    cuDoubleComplex pu = psiofr[(size_t)ir + (size_t)(2 * k) * (size_t)nrl];
    cuDoubleComplex pd = psiofr[(size_t)ir + (size_t)(2 * k + 1) * (size_t)nrl];
    double up2 = cuCreal(pu) * cuCreal(pu) + cuCimag(pu) * cuCimag(pu);
    double dn2 = cuCreal(pd) * cuCreal(pd) + cuCimag(pd) * cuCimag(pd);
    cuDoubleComplex c = cuCmul(pu, cuConj(pd));
    r0 += f1 * (up2 + dn2);
    r1 += 2.0 * f1 * cuCreal(c);
    r2 -= 2.0 * f1 * cuCimag(c);
    r3 += f1 * (up2 - dn2);
  }
  rho[ir] = r0;
  rho[ir + (size_t)nrl] = r1;
  rho[ir + 2 * (size_t)nrl] = r2;
  rho[ir + 3 * (size_t)nrl] = r3;
}

__global__ void kernel_fill_grad3_grid3d(int ngl, int nrl, int nblk,
                                         const int * __restrict__ grid2g,
                                         const double * __restrict__ gvec_soa,
                                         const cuDoubleComplex * __restrict__ psi,
                                         cuDoubleComplex * __restrict__ grid3d) {
  int ir = blockIdx.x * blockDim.x + threadIdx.x;
  int k = blockIdx.y;
  if (ir >= nrl || k >= nblk) return;

  int ig = grid2g[ir];
  size_t base = (size_t)ir + (size_t)(3 * k) * (size_t)nrl;
  if (ig < 0 || ig >= ngl) {
    cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);
    grid3d[base] = zero;
    grid3d[base + (size_t)nrl] = zero;
    grid3d[base + 2 * (size_t)nrl] = zero;
    return;
  }

  cuDoubleComplex z = psi[(size_t)ig + (size_t)k * (size_t)ngl];
  double zr = cuCreal(z);
  double zi = cuCimag(z);
  double gx = gvec_soa[(size_t)ig];
  double gy = gvec_soa[(size_t)ngl + (size_t)ig];
  double gz = gvec_soa[2 * (size_t)ngl + (size_t)ig];
  /* i * gd * (re + i*im) = (-gd*im) + i*(gd*re) */
  grid3d[base] = make_cuDoubleComplex(-gx * zi, gx * zr);
  grid3d[base + (size_t)nrl] = make_cuDoubleComplex(-gy * zi, gy * zr);
  grid3d[base + 2 * (size_t)nrl] = make_cuDoubleComplex(-gz * zi, gz * zr);
}

__global__ void kernel_accum_tau3(int nrl, int nblk, int ib0,
                                  const double *occ,
                                  const cuDoubleComplex *grad3_r,
                                  double *tau) {
  int ir = blockIdx.x * blockDim.x + threadIdx.x;
  if (ir >= nrl) return;
  double sum = 0.0;
  for (int k = 0; k < nblk; ++k) {
    double f1 = occ[ib0 + k];
    if (f1 == 0.0) continue;
    cuDoubleComplex gx = grad3_r[(size_t)ir + (size_t)(3 * k + 0) * (size_t)nrl];
    cuDoubleComplex gy = grad3_r[(size_t)ir + (size_t)(3 * k + 1) * (size_t)nrl];
    cuDoubleComplex gz = grad3_r[(size_t)ir + (size_t)(3 * k + 2) * (size_t)nrl];
    double gx2 = cuCreal(gx) * cuCreal(gx) + cuCimag(gx) * cuCimag(gx);
    double gy2 = cuCreal(gy) * cuCreal(gy) + cuCimag(gy) * cuCimag(gy);
    double gz2 = cuCreal(gz) * cuCreal(gz) + cuCimag(gz) * cuCimag(gz);
    sum += f1 * (gx2 + gy2 + gz2);
  }
  tau[ir] += 0.5 * sum;
}

__global__ void kernel_gather_div3_htaupsi(int ngl, int nrl, int nblk,
                                           double neg_half_scale,
                                           const int *idx3d_map,
                                           const double *gvec_soa,
                                           const cuDoubleComplex *grid3d,
                                           cuDoubleComplex *htaupsi) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  int k = blockIdx.y;
  if (ig >= ngl || k >= nblk) return;
  int idx3d = idx3d_map[ig];
  double acc_re = 0.0;
  double acc_im = 0.0;
  for (int idir = 0; idir < 3; ++idir) {
    double gd = gvec_soa[(size_t)idir * (size_t)ngl + (size_t)ig];
    cuDoubleComplex z = grid3d[(size_t)idx3d + (size_t)(3 * k + idir) * (size_t)nrl];
    acc_re -= gd * cuCimag(z);
    acc_im += gd * cuCreal(z);
  }
  htaupsi[(size_t)ig + (size_t)k * (size_t)ngl] =
      make_cuDoubleComplex(neg_half_scale * acc_re, neg_half_scale * acc_im);
}

__global__ void kernel_gather_div3_htaupsi_add(int ngl, int nrl, int nblk,
                                               double neg_half_scale,
                                               const int *idx3d_map,
                                               const double *gvec_soa,
                                               const cuDoubleComplex *grid3d,
                                               cuDoubleComplex *hpsi) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  int k = blockIdx.y;
  if (ig >= ngl || k >= nblk) return;
  int idx3d = idx3d_map[ig];
  double acc_re = 0.0;
  double acc_im = 0.0;
  for (int idir = 0; idir < 3; ++idir) {
    double gd = gvec_soa[(size_t)idir * (size_t)ngl + (size_t)ig];
    cuDoubleComplex z = grid3d[(size_t)idx3d + (size_t)(3 * k + idir) * (size_t)nrl];
    acc_re -= gd * cuCimag(z);
    acc_im += gd * cuCreal(z);
  }
  size_t off = (size_t)ig + (size_t)k * (size_t)ngl;
  hpsi[off] = make_cuDoubleComplex(
      cuCreal(hpsi[off]) + neg_half_scale * acc_re,
      cuCimag(hpsi[off]) + neg_half_scale * acc_im);
}

__global__ void kernel_accum_taustress(int nrl, int nblk, int ib0,
                                       const double *occ,
                                       const double *vtau,
                                       const cuDoubleComplex *grad3_r,
                                       double *stress6) {
  double s11 = 0.0, s12 = 0.0, s13 = 0.0, s22 = 0.0, s23 = 0.0, s33 = 0.0;
  int start = blockIdx.x * blockDim.x + threadIdx.x;
  int stride = gridDim.x * blockDim.x;
  for (int ir = start; ir < nrl; ir += stride) {
    double vt = vtau[ir];
    if (vt == 0.0) continue;
    double b11 = 0.0, b12 = 0.0, b13 = 0.0, b22 = 0.0, b23 = 0.0, b33 = 0.0;
    for (int k = 0; k < nblk; ++k) {
      double f1 = occ[ib0 + k];
      if (f1 == 0.0) continue;
      cuDoubleComplex dx = grad3_r[(size_t)ir + (size_t)(3 * k + 0) * (size_t)nrl];
      cuDoubleComplex dy = grad3_r[(size_t)ir + (size_t)(3 * k + 1) * (size_t)nrl];
      cuDoubleComplex dz = grad3_r[(size_t)ir + (size_t)(3 * k + 2) * (size_t)nrl];
      double r1 = cuCreal(dx), i1 = cuCimag(dx);
      double r2 = cuCreal(dy), i2 = cuCimag(dy);
      double r3 = cuCreal(dz), i3 = cuCimag(dz);
      b11 += f1 * (r1 * r1 + i1 * i1);
      b12 += f1 * (r1 * r2 + i1 * i2);
      b13 += f1 * (r1 * r3 + i1 * i3);
      b22 += f1 * (r2 * r2 + i2 * i2);
      b23 += f1 * (r2 * r3 + i2 * i3);
      b33 += f1 * (r3 * r3 + i3 * i3);
    }
    s11 -= vt * b11;
    s12 -= vt * b12;
    s13 -= vt * b13;
    s22 -= vt * b22;
    s23 -= vt * b23;
    s33 -= vt * b33;
  }
  s11 = block_reduce_sum_r8(s11);
  s12 = block_reduce_sum_r8(s12);
  s13 = block_reduce_sum_r8(s13);
  s22 = block_reduce_sum_r8(s22);
  s23 = block_reduce_sum_r8(s23);
  s33 = block_reduce_sum_r8(s33);
  if (threadIdx.x == 0) {
    atomicAdd(&stress6[0], s11);
    atomicAdd(&stress6[1], s12);
    atomicAdd(&stress6[2], s13);
    atomicAdd(&stress6[3], s22);
    atomicAdd(&stress6[4], s23);
    atomicAdd(&stress6[5], s33);
  }
}

__global__ void kernel_transpose_c8(int rows, int cols,
                                    const cuDoubleComplex *in,
                                    cuDoubleComplex *out) {
  int r = blockIdx.x * blockDim.x + threadIdx.x;
  int c = blockIdx.y * blockDim.y + threadIdx.y;
  if (r < rows && c < cols) {
    out[(size_t)c + (size_t)r * (size_t)cols] =
        in[(size_t)r + (size_t)c * (size_t)rows];
  }
}

__global__ void kernel_mirror_upper_to_lower_c8(int n, cuDoubleComplex *mat) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;
  if (i < j && j < n) {
    mat[(size_t)j + (size_t)i * (size_t)n] =
        cuConj(mat[(size_t)i + (size_t)j * (size_t)n]);
  }
}

__global__ void kernel_r8_to_c8(size_t n, const double *src, cuDoubleComplex *dst) {
  size_t i = (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  if (i < n) {
    dst[i] = make_cuDoubleComplex(src[i], 0.0);
  }
}

__global__ void kernel_mirror_upper_r8(int n, double *mat) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;
  if (i < j && j < n) {
    mat[(size_t)j + (size_t)i * (size_t)n] =
        mat[(size_t)i + (size_t)j * (size_t)n];
  }
}

__global__ void kernel_mirror_upper_r8_to_c8(int n, const double *src,
                                             cuDoubleComplex *dst) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;
  if (i < n && j < n) {
    int r = (i <= j) ? i : j;
    int c = (i <= j) ? j : i;
    dst[(size_t)i + (size_t)j * (size_t)n] =
        make_cuDoubleComplex(src[(size_t)r + (size_t)c * (size_t)n], 0.0);
  }
}

__global__ void kernel_transpose_r8_to_c8(int rows, int cols,
                                          const double *in,
                                          cuDoubleComplex *out) {
  int r = blockIdx.x * blockDim.x + threadIdx.x;
  int c = blockIdx.y * blockDim.y + threadIdx.y;
  if (r < rows && c < cols) {
    out[(size_t)c + (size_t)r * (size_t)cols] =
        make_cuDoubleComplex(in[(size_t)r + (size_t)c * (size_t)rows], 0.0);
  }
}

__global__ void kernel_adjust_tsuper_r8(int n1, int n2, int ngl, int ndim,
                                        int ngamma, double gweight,
                                        const cuDoubleComplex *f1,
                                        const cuDoubleComplex *f2,
                                        double *mat) {
  int i1 = blockIdx.x * blockDim.x + threadIdx.x;
  int i2 = blockIdx.y * blockDim.y + threadIdx.y;
  if (i1 >= n1 || i2 >= n2) return;

  double m = 2.0 * mat[(size_t)i1 + (size_t)i2 * (size_t)n1];
  if (ngamma > 0) {
    int g0 = ngamma - 1;
    for (int idim = 0; idim < ndim; ++idim) {
      cuDoubleComplex a = f1[(size_t)g0 + (size_t)ngl * ((size_t)idim + (size_t)ndim * (size_t)i1)];
      cuDoubleComplex b = f2[(size_t)g0 + (size_t)ngl * ((size_t)idim + (size_t)ndim * (size_t)i2)];
      m -= (cuCreal(a) * cuCreal(b) + cuCimag(a) * cuCimag(b));
    }
  }
  mat[(size_t)i1 + (size_t)i2 * (size_t)n1] = m * gweight;
}

__global__ void kernel_gather_tsuper_vpsi_kin(int nhalf, int nrl,
                                              int npairs, int nb,
                                              int tbucket, double scale,
                                              const int *ig1_list,
                                              const int *ig2_list,
                                              const int *idx3d_map,
                                              const double *g2,
                                              const double *bucket,
                                              const cuDoubleComplex *grid3d,
                                              const cuDoubleComplex *psi,
                                              cuDoubleComplex *hpsi) {
  int igh = blockIdx.x * blockDim.x + threadIdx.x;
  int ipair = blockIdx.y;
  if (igh >= nhalf || ipair >= npairs) return;

  int i1 = idx3d_map[ig1_list[igh]];
  int i2 = idx3d_map[ig2_list[igh]];
  size_t base = (size_t)ipair * (size_t)nrl;
  cuDoubleComplex g1 = grid3d[base + (size_t)i1];
  cuDoubleComplex g2_val = grid3d[base + (size_t)i2];
  cuDoubleComplex f1 = make_cuDoubleComplex(cuCreal(g1) * scale, cuCimag(g1) * scale);
  cuDoubleComplex f2 = make_cuDoubleComplex(cuCreal(g2_val) * scale, -cuCimag(g2_val) * scale);

  double kin = 0.5 * g2[igh] + (tbucket ? bucket[igh] : 0.0);

  int ib1 = 2 * ipair;
  cuDoubleComplex p1 = psi[(size_t)igh + (size_t)ib1 * (size_t)nhalf];
  cuDoubleComplex vp1 = make_cuDoubleComplex(0.5 * (cuCreal(f1) + cuCreal(f2)),
                                             0.5 * (cuCimag(f1) + cuCimag(f2)));
  hpsi[(size_t)igh + (size_t)ib1 * (size_t)nhalf] =
      make_cuDoubleComplex(cuCreal(vp1) + kin * cuCreal(p1),
                           cuCimag(vp1) + kin * cuCimag(p1));

  int ib2 = ib1 + 1;
  if (ib2 < nb) {
    cuDoubleComplex p2 = psi[(size_t)igh + (size_t)ib2 * (size_t)nhalf];
    /* 0.5 * i * (f2 - f1) = (-0.5 * Im(f2 - f1), +0.5 * Re(f2 - f1)) */
    cuDoubleComplex vp2 = make_cuDoubleComplex(-0.5 * (cuCimag(f2) - cuCimag(f1)),
                                               0.5 * (cuCreal(f2) - cuCreal(f1)));
    hpsi[(size_t)igh + (size_t)ib2 * (size_t)nhalf] =
        make_cuDoubleComplex(cuCreal(vp2) + kin * cuCreal(p2),
                             cuCimag(vp2) + kin * cuCimag(p2));
  }
}

__global__ void kernel_dav_residual_axpy(int ng, int nact,
                                         const double *eps,
                                         const cuDoubleComplex *hb,
                                         const cuDoubleComplex *pb,
                                         cuDoubleComplex *w) {
  size_t i = (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  int k = blockIdx.y;
  if (i >= (size_t)ng || k >= nact) return;
  size_t idx = (size_t)k * (size_t)ng + i;
  double ek = eps[k];
  cuDoubleComplex h = hb[idx];
  cuDoubleComplex p = pb[idx];
  w[idx] = make_cuDoubleComplex(cuCreal(h) - ek * cuCreal(p),
                                cuCimag(h) - ek * cuCimag(p));
}

__global__ void kernel_force_pro_reduce(int ngl, int nblk, int ipro0,
                                        double scale,
                                        const int *pro_to_atom,
                                        const int *d_minusg,
                                        const double *gvec,
                                        const cuDoubleComplex *procache,
                                        const cuDoubleComplex *dedpro,
                                        double *force_out) {
  int j = blockIdx.y;
  if (j >= nblk) return;
  int tid = threadIdx.x;
  int ipro = ipro0 + j;
  const cuDoubleComplex *p_col = procache + (size_t)ipro * (size_t)ngl;
  const cuDoubleComplex *d_col = dedpro + (size_t)j * (size_t)ngl;

  double fx = 0.0, fy = 0.0, fz = 0.0;
  int start = blockIdx.x * blockDim.x + tid;
  int stride = gridDim.x * blockDim.x;
  for (int ig = start; ig < ngl; ig += stride) {
    cuDoubleComplex p = p_col[ig];
    cuDoubleComplex d = d_col[ig];
    if (d_minusg != nullptr) {
      int mg = d_minusg[ig] - 1;
      cuDoubleComplex dm = d_col[mg];
      d = make_cuDoubleComplex(0.5 * (cuCreal(d) + cuCreal(dm)),
                               0.5 * (cuCimag(d) - cuCimag(dm)));
    }
    double svar = cuCreal(p) * cuCimag(d) - cuCimag(p) * cuCreal(d);
    size_t gbase = 3 * (size_t)ig;
    fx += svar * gvec[gbase];
    fy += svar * gvec[gbase + 1];
    fz += svar * gvec[gbase + 2];
  }
  fx = block_reduce_sum_r8(fx);
  fy = block_reduce_sum_r8(fy);
  fz = block_reduce_sum_r8(fz);
  if (tid == 0) {
    int iat = pro_to_atom[ipro] - 1;
    atomicAdd(&force_out[3 * (size_t)iat], scale * fx);
    atomicAdd(&force_out[3 * (size_t)iat + 1], scale * fy);
    atomicAdd(&force_out[3 * (size_t)iat + 2], scale * fz);
  }
}

__global__ void kernel_dav_ekin_reduce(int ngl, int ndim, int nsurv,
                                       const int *surv_src,
                                       const double *g2,
                                       const cuDoubleComplex *pb,
                                       double *d_ekin) {
  int col = blockIdx.y;
  int ncols = nsurv * ndim;
  if (col >= ncols) return;
  int s = col / ndim;
  int idim = col - s * ndim;
  int src_k = surv_src[s];
  size_t ng = (size_t)ngl * (size_t)ndim;
  size_t src_off = (size_t)src_k * ng + (size_t)idim * (size_t)ngl;

  double ekin = 0.0;
  int start = blockIdx.x * blockDim.x + threadIdx.x;
  int stride = gridDim.x * blockDim.x;
  for (int ig = start; ig < ngl; ig += stride) {
    cuDoubleComplex c = pb[src_off + (size_t)ig];
    double mag2 = cuCreal(c) * cuCreal(c) + cuCimag(c) * cuCimag(c);
    ekin += 0.5 * g2[ig] * mag2;
  }
  double sum = block_reduce_sum_r8(ekin);
  if (threadIdx.x == 0 && sum != 0.0) {
    atomicAdd(&d_ekin[col], sum);
  }
}

__global__ void kernel_dav_precond_apply(int ngl, int ndim, int nsurv,
                                         const int *surv_src,
                                         const int * __restrict__ minusg,
                                         const double *g2,
                                         const double *d_ekin,
                                         const cuDoubleComplex *w,
                                         cuDoubleComplex *d) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  int col = blockIdx.y;
  int ncols = nsurv * ndim;
  if (ig >= ngl || col >= ncols) return;
  int s = col / ndim;
  int idim = col - s * ndim;
  int src_k = surv_src[s];
  size_t ng = (size_t)ngl * (size_t)ndim;
  size_t src_off = (size_t)src_k * ng + (size_t)idim * (size_t)ngl;
  size_t dst_off = (size_t)s * ng + (size_t)idim * (size_t)ngl;

  double g2_eff = g2[ig];
  cuDoubleComplex r = w[src_off + (size_t)ig];
  if (minusg != nullptr) {
    int mg = minusg[ig] - 1;
    if (mg >= 0 && mg < ngl) {
      g2_eff = 0.5 * (g2_eff + g2[mg]);
      cuDoubleComplex rm = w[src_off + (size_t)mg];
      r = make_cuDoubleComplex(0.5 * (cuCreal(r) + cuCreal(rm)),
                               0.5 * (cuCimag(r) - cuCimag(rm)));
    }
  }
  double ek = d_ekin[col];
  if (ek < 0.5) ek = 0.5;
  double fact = 0.5 / ek;
  double x = g2_eff * fact;
  double x2 = x * x;
  double x3 = x2 * x;
  double x4 = x2 * x2;
  double num = 27.0 + 18.0 * x + 12.0 * x2 + 8.0 * x3;
  double f = num / (num + 16.0 * x4);
  d[dst_off + (size_t)ig] = make_cuDoubleComplex(f * cuCreal(r), f * cuCimag(r));
}

__global__ void kernel_symmetrize_tinv_inplace(int ngl, int ncols,
                                               const int * __restrict__ minusg,
                                               cuDoubleComplex * __restrict__ buf) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  int col = blockIdx.y;
  if (ig >= ngl || col >= ncols) return;
  int mg = minusg[ig] - 1;
  if (mg < 0 || mg >= ngl || ig > mg) return;
  size_t off = (size_t)col * (size_t)ngl;
  cuDoubleComplex a = buf[off + (size_t)ig];
  if (ig == mg) {
    buf[off + (size_t)ig] = make_cuDoubleComplex(cuCreal(a), 0.0);
  } else {
    cuDoubleComplex b = buf[off + (size_t)mg];
    double re = 0.5 * (cuCreal(a) + cuCreal(b));
    double im = 0.5 * (cuCimag(a) - cuCimag(b));
    buf[off + (size_t)ig] = make_cuDoubleComplex(re, im);
    buf[off + (size_t)mg] = make_cuDoubleComplex(re, -im);
  }
}

__global__ void kernel_symmetrize_tinv_pair_inplace(
    int ngl, int npairs, int ncols,
    const int * __restrict__ ig1, const int * __restrict__ ig2,
    cuDoubleComplex * __restrict__ buf1,
    cuDoubleComplex * __restrict__ buf2) {
  int p = blockIdx.x * blockDim.x + threadIdx.x;
  int col = blockIdx.y;
  if (p >= npairs || col >= ncols) return;
  int i1 = ig1[p];
  int i2 = ig2[p];
  size_t off = (size_t)col * (size_t)ngl;
  if (i1 == i2) {
    cuDoubleComplex a1 = buf1[off + (size_t)i1];
    buf1[off + (size_t)i1] = make_cuDoubleComplex(cuCreal(a1), 0.0);
    if (buf2) {
      cuDoubleComplex a2 = buf2[off + (size_t)i1];
      buf2[off + (size_t)i1] = make_cuDoubleComplex(cuCreal(a2), 0.0);
    }
  } else {
    cuDoubleComplex a1 = buf1[off + (size_t)i1];
    cuDoubleComplex b1 = buf1[off + (size_t)i2];
    double re1 = 0.5 * (cuCreal(a1) + cuCreal(b1));
    double im1 = 0.5 * (cuCimag(a1) - cuCimag(b1));
    buf1[off + (size_t)i1] = make_cuDoubleComplex(re1, im1);
    buf1[off + (size_t)i2] = make_cuDoubleComplex(re1, -im1);
    if (buf2) {
      cuDoubleComplex a2 = buf2[off + (size_t)i1];
      cuDoubleComplex b2 = buf2[off + (size_t)i2];
      double re2 = 0.5 * (cuCreal(a2) + cuCreal(b2));
      double im2 = 0.5 * (cuCimag(a2) - cuCimag(b2));
      buf2[off + (size_t)i1] = make_cuDoubleComplex(re2, im2);
      buf2[off + (size_t)i2] = make_cuDoubleComplex(re2, -im2);
    }
  }
}

__global__ void kernel_dav_init_subh_diag(int nact, int ntot,
                                          const double * __restrict__ d_eps,
                                          double * __restrict__ d_subh) {
  int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= nact) return;
  d_subh[(size_t)k * (size_t)ntot + (size_t)k] = d_eps[k];
}

__global__ void kernel_dav_symmetrize_subh_br(int nact, int ngood, int ntot,
                                              double * __restrict__ d_subh) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y * blockDim.y + threadIdx.y;
  if (i >= ngood || j >= ngood || i >= j) return;
  size_t idx_ij = (size_t)(nact + j) * (size_t)ntot + (size_t)(nact + i);
  size_t idx_ji = (size_t)(nact + i) * (size_t)ntot + (size_t)(nact + j);
  double v = 0.5 * (d_subh[idx_ij] + d_subh[idx_ji]);
  d_subh[idx_ij] = v;
  d_subh[idx_ji] = v;
}

static inline void dav_symmetrize_tinv_pair(int ncols, void *buf1, void *buf2) {
  if (!g_dav.d_minusg || ncols <= 0 || !buf1) return;
  if (g_dav.tinv_npairs > 0 && g_dav.d_tinv_ig1 && g_dav.d_tinv_ig2) {
    dim3 grd((unsigned)block_grid_1d((size_t)g_dav.tinv_npairs, 256), (unsigned)ncols);
    kernel_symmetrize_tinv_pair_inplace<<<grd, 256, 0, g_stream>>>(
        g_dav.ngl, g_dav.tinv_npairs, ncols,
        g_dav.d_tinv_ig1, g_dav.d_tinv_ig2,
        (cuDoubleComplex *)buf1, (cuDoubleComplex *)buf2);
  } else {
    dim3 grd((unsigned)block_grid_1d((size_t)g_dav.ngl, 256), (unsigned)ncols);
    kernel_symmetrize_tinv_inplace<<<grd, 256, 0, g_stream>>>(
        g_dav.ngl, ncols, g_dav.d_minusg, (cuDoubleComplex *)buf1);
    if (buf2) {
      kernel_symmetrize_tinv_inplace<<<grd, 256, 0, g_stream>>>(
          g_dav.ngl, ncols, g_dav.d_minusg, (cuDoubleComplex *)buf2);
    }
  }
}

__global__ void kernel_dav_gather_cols(size_t ng, int ncols,
                                       const int *col_map,
                                       const cuDoubleComplex *src,
                                       cuDoubleComplex *dst) {
  size_t i = (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  int c = blockIdx.y;
  if (i >= ng || c >= ncols) return;
  int sc = col_map[c];
  if (sc >= 0) {
    dst[(size_t)c * ng + i] = src[(size_t)sc * ng + i];
  }
}

__global__ void kernel_dav_gather_cols_r8(size_t nrows, int ncols,
                                          const int * __restrict__ col_map,
                                          const double * __restrict__ src,
                                          double * __restrict__ dst) {
  size_t i = (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)threadIdx.x;
  int c = blockIdx.y;
  if (i >= nrows || c >= ncols) return;
  int sc = col_map[c];
  if (sc >= 0) {
    dst[(size_t)c * nrows + i] = src[(size_t)sc * nrows + i];
  }
}

__global__ void kernel_dav_unpacksuper(int ngl, int nb, int nbh,
                                       const int * __restrict__ minusg,
                                       const cuDoubleComplex * __restrict__ psi_packed,
                                       cuDoubleComplex * __restrict__ psiu) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y;
  if (ig >= ngl || j >= nbh) return;
  int mg = minusg[ig] - 1;
  cuDoubleComplex c1 = psi_packed[(size_t)ig + (size_t)j * (size_t)ngl];
  cuDoubleComplex c2 = cuConj(psi_packed[(size_t)mg + (size_t)j * (size_t)ngl]);
  psiu[(size_t)ig + (size_t)(2 * j) * (size_t)ngl] =
      make_cuDoubleComplex(0.5 * (cuCreal(c1) + cuCreal(c2)),
                           0.5 * (cuCimag(c1) + cuCimag(c2)));
  if (2 * j + 1 < nb) {
    psiu[(size_t)ig + (size_t)(2 * j + 1) * (size_t)ngl] =
        make_cuDoubleComplex(0.5 * (cuCimag(c1) - cuCimag(c2)),
                             -0.5 * (cuCreal(c1) - cuCreal(c2)));
  }
}

__global__ void kernel_dav_packsuper(int ngl, int nb, int nbh,
                                     const cuDoubleComplex * __restrict__ psiu,
                                     cuDoubleComplex * __restrict__ psi_packed) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  int j = blockIdx.y;
  if (ig >= ngl || j >= nbh) return;
  cuDoubleComplex a = psiu[(size_t)ig + (size_t)(2 * j) * (size_t)ngl];
  if (2 * j + 1 < nb) {
    cuDoubleComplex b = psiu[(size_t)ig + (size_t)(2 * j + 1) * (size_t)ngl];
    psi_packed[(size_t)ig + (size_t)j * (size_t)ngl] =
        make_cuDoubleComplex(cuCreal(a) - cuCimag(b),
                             cuCimag(a) + cuCreal(b));
  } else {
    psi_packed[(size_t)ig + (size_t)j * (size_t)ngl] = a;
  }
}

__global__ void kernel_dav_apply_atom_op_r8(int npro, int ncol, int lmnxx,
                                            const int * __restrict__ pro2atom,
                                            const int * __restrict__ atom_ip0,
                                            const int * __restrict__ atom_lmnx,
                                            const double * __restrict__ mat,
                                            const double * __restrict__ d_eps,
                                            const double * __restrict__ in_p,
                                            double * __restrict__ out_p) {
  int ipro = blockIdx.x * blockDim.x + threadIdx.x;
  int b = blockIdx.y;
  if (ipro >= npro || b >= ncol) return;
  int iat = pro2atom[ipro];
  if (iat < 0) {
    out_p[(size_t)ipro + (size_t)b * (size_t)npro] = 0.0;
    return;
  }
  int ip0 = atom_ip0[iat];
  int lmnx = atom_lmnx[iat];
  int l2 = ipro - ip0;
  const double *m_at = mat + (size_t)iat * (size_t)lmnxx * (size_t)lmnxx;
  const double *col = in_p + (size_t)b * (size_t)npro + (size_t)ip0;
  double sum = 0.0;
  for (int l1 = 0; l1 < lmnx; ++l1) {
    sum += m_at[l2 + l1 * lmnxx] * col[l1];
  }
  if (d_eps) sum *= -d_eps[b];
  out_p[(size_t)ipro + (size_t)b * (size_t)npro] = sum;
}

__global__ void kernel_dav_apply_atom_op_c8_dh(int npro, int ncol, int lmnxx,
                                               const int * __restrict__ pro2atom,
                                               const int * __restrict__ atom_ip0,
                                               const int * __restrict__ atom_lmnx,
                                               const cuDoubleComplex * __restrict__ mat,
                                               const cuDoubleComplex * __restrict__ in_p,
                                               cuDoubleComplex * __restrict__ out_p) {
  int ipro = blockIdx.x * blockDim.x + threadIdx.x;
  int b = blockIdx.y;
  if (ipro >= npro || b >= ncol) return;
  int iat = pro2atom[ipro];
  if (iat < 0) {
    out_p[(size_t)ipro + (size_t)b * (size_t)npro] = make_cuDoubleComplex(0.0, 0.0);
    return;
  }
  int ip0 = atom_ip0[iat];
  int lmnx = atom_lmnx[iat];
  int l2 = ipro - ip0;
  const cuDoubleComplex *m_at = mat + (size_t)iat * (size_t)lmnxx * (size_t)lmnxx;
  const cuDoubleComplex *col = in_p + (size_t)b * (size_t)npro + (size_t)ip0;
  double sr = 0.0, si = 0.0;
  for (int l1 = 0; l1 < lmnx; ++l1) {
    cuDoubleComplex mv = m_at[l2 + l1 * lmnxx];
    cuDoubleComplex pv = col[l1];
    sr += cuCreal(mv) * cuCreal(pv) - cuCimag(mv) * cuCimag(pv);
    si += cuCreal(mv) * cuCimag(pv) + cuCimag(mv) * cuCreal(pv);
  }
  out_p[(size_t)ipro + (size_t)b * (size_t)npro] = make_cuDoubleComplex(sr, si);
}

__global__ void kernel_dav_apply_atom_op_c8_do(int npro, int ncol, int lmnxx,
                                               const int * __restrict__ pro2atom,
                                               const int * __restrict__ atom_ip0,
                                               const int * __restrict__ atom_lmnx,
                                               const double * __restrict__ mat,
                                               const double * __restrict__ d_eps,
                                               const cuDoubleComplex * __restrict__ in_p,
                                               cuDoubleComplex * __restrict__ out_p) {
  int ipro = blockIdx.x * blockDim.x + threadIdx.x;
  int b = blockIdx.y;
  if (ipro >= npro || b >= ncol) return;
  int iat = pro2atom[ipro];
  if (iat < 0) {
    out_p[(size_t)ipro + (size_t)b * (size_t)npro] = make_cuDoubleComplex(0.0, 0.0);
    return;
  }
  int ip0 = atom_ip0[iat];
  int lmnx = atom_lmnx[iat];
  int l2 = ipro - ip0;
  const double *m_at = mat + (size_t)iat * (size_t)lmnxx * (size_t)lmnxx;
  const cuDoubleComplex *col = in_p + (size_t)b * (size_t)npro + (size_t)ip0;
  double sr = 0.0, si = 0.0;
  for (int l1 = 0; l1 < lmnx; ++l1) {
    double mv = m_at[l2 + l1 * lmnxx];
    cuDoubleComplex pv = col[l1];
    sr += mv * cuCreal(pv);
    si += mv * cuCimag(pv);
  }
  if (d_eps) {
    double sc = -d_eps[b];
    sr *= sc;
    si *= sc;
  }
  out_p[(size_t)ipro + (size_t)b * (size_t)npro] = make_cuDoubleComplex(sr, si);
}

__global__ void kernel_dav_proj_dotdiag_add_r8(int npro, int nact,
                                               const double * __restrict__ pd,
                                               const double * __restrict__ oproj,
                                               double * __restrict__ dnorm0) {
  __shared__ double smem[256];
  int b = blockIdx.x;
  if (b >= nact) return;
  int tid = threadIdx.x;
  size_t off = (size_t)b * (size_t)npro;
  double acc = 0.0;
  for (int i = tid; i < npro; i += blockDim.x) {
    acc += pd[off + (size_t)i] * oproj[off + (size_t)i];
  }
  smem[tid] = acc;
  __syncthreads();
  for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
    if (tid < s) smem[tid] += smem[tid + s];
    __syncthreads();
  }
  if (tid == 0) dnorm0[b] += smem[0];
}

__global__ void kernel_dav_proj_dotdiag_add_c8(int npro, int nact,
                                               const cuDoubleComplex * __restrict__ pd,
                                               const cuDoubleComplex * __restrict__ oproj,
                                               double * __restrict__ dnorm0) {
  __shared__ double smem[256];
  int b = blockIdx.x;
  if (b >= nact) return;
  int tid = threadIdx.x;
  size_t off = (size_t)b * (size_t)npro;
  double acc = 0.0;
  for (int i = tid; i < npro; i += blockDim.x) {
    cuDoubleComplex a = pd[off + (size_t)i];
    cuDoubleComplex c = oproj[off + (size_t)i];
    acc += cuCreal(a) * cuCreal(c) + cuCimag(a) * cuCimag(c);
  }
  smem[tid] = acc;
  __syncthreads();
  for (int s = blockDim.x >> 1; s > 0; s >>= 1) {
    if (tid < s) smem[tid] += smem[tid + s];
    __syncthreads();
  }
  if (tid == 0) dnorm0[b] += smem[0];
}

__global__ void kernel_zero_imag_at_ngamma(int ngl, int nact, int ngamma,
                                            cuDoubleComplex *hpsi) {
  int ib = blockIdx.x * blockDim.x + threadIdx.x;
  if (ib >= nact || ngamma <= 0) return;
  size_t idx = (size_t)(ngamma - 1) + (size_t)ib * (size_t)ngl;
  hpsi[idx] = make_cuDoubleComplex(cuCreal(hpsi[idx]), 0.0);
}

__global__ void kernel_adjust_tsuper_gweight(int n1, int n2, int ngl, int ndim,
                                             int tsuper, int ngamma, double gweight,
                                             const cuDoubleComplex *f1,
                                             const cuDoubleComplex *f2,
                                             cuDoubleComplex *mat) {
  int i1 = blockIdx.x * blockDim.x + threadIdx.x;
  int i2 = blockIdx.y * blockDim.y + threadIdx.y;
  if (i1 >= n1 || i2 >= n2) return;

  cuDoubleComplex m = mat[(size_t)i1 + (size_t)i2 * (size_t)n1];
  if (tsuper) {
    double re = 2.0 * cuCreal(m);
    if (ngamma > 0) {
      int g0 = ngamma - 1;
      for (int idim = 0; idim < ndim; ++idim) {
        cuDoubleComplex a = f1[(size_t)g0 + (size_t)ngl * ((size_t)idim + (size_t)ndim * (size_t)i1)];
        cuDoubleComplex b = f2[(size_t)g0 + (size_t)ngl * ((size_t)idim + (size_t)ndim * (size_t)i2)];
        re -= (cuCreal(a) * cuCreal(b) + cuCimag(a) * cuCimag(b));
      }
    }
    m = make_cuDoubleComplex(re, 0.0);
  }
  mat[(size_t)i1 + (size_t)i2 * (size_t)n1] =
      make_cuDoubleComplex(cuCreal(m) * gweight, cuCimag(m) * gweight);
}

__global__ void kernel_dotdiag_c8(int ngl, int ndim, int n, int tsuper,
                                  int ngamma, double gweight,
                                  const cuDoubleComplex *f1,
                                  const cuDoubleComplex *f2,
                                  double *diag) {
  int k = blockIdx.y;
  if (k >= n) return;
  int tid = threadIdx.x;
  size_t vec_len = (size_t)ngl * (size_t)ndim;
  size_t base = (size_t)k * vec_len;

  double sum = 0.0;
  size_t start = (size_t)blockIdx.x * (size_t)blockDim.x + (size_t)tid;
  size_t stride = (size_t)gridDim.x * (size_t)blockDim.x;
  for (size_t i = start; i < vec_len; i += stride) {
    cuDoubleComplex a = f1[base + i];
    cuDoubleComplex b = f2[base + i];
    sum += cuCreal(a) * cuCreal(b) + cuCimag(a) * cuCimag(b);
  }
  double s = block_reduce_sum_r8(sum);

  if (tid == 0) {
    double out = s * (tsuper ? 2.0 : 1.0) * gweight;
    if (blockIdx.x == 0 && tsuper && ngamma > 0) {
      int g0 = ngamma - 1;
      double g0_sum = 0.0;
      for (int idim = 0; idim < ndim; ++idim) {
        cuDoubleComplex a = f1[base + (size_t)g0 + (size_t)idim * (size_t)ngl];
        cuDoubleComplex b = f2[base + (size_t)g0 + (size_t)idim * (size_t)ngl];
        g0_sum += cuCreal(a) * cuCreal(b) + cuCimag(a) * cuCimag(b);
      }
      out -= g0_sum * gweight;
    }
    atomicAdd(&diag[k], out);
  }
}

__global__ void kernel_precondition_teter(int ngl, int ncols,
                                          const double *g2,
                                          const double *ekin,
                                          const cuDoubleComplex *r_in,
                                          cuDoubleComplex *d_out) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  int col = blockIdx.y;
  if (ig >= ngl || col >= ncols) return;

  double ek = ekin[col];
  if (ek < 0.5) ek = 0.5;
  double fact = 0.5 / ek;
  double x = g2[ig] * fact;
  double x2 = x * x;
  double x3 = x2 * x;
  double x4 = x2 * x2;
  double num = 27.0 + 18.0 * x + 12.0 * x2 + 8.0 * x3;
  double f = num / (num + 16.0 * x4);
  size_t off = (size_t)ig + (size_t)col * (size_t)ngl;
  cuDoubleComplex z = r_in[off];
  d_out[off] = make_cuDoubleComplex(f * cuCreal(z), f * cuCimag(z));
}

__global__ void kernel_expandpro_all(int ngl, int nat, int lnxx, int lmx,
                                     const int *isp_of_atom,
                                     const int *atom_ipro0,
                                     const int *sp_ibpro0,
                                     const int *lnx_of_sp,
                                     const int *lox_all,
                                     const double *r_atoms,
                                     const double *gvec,
                                     const double *barepro,
                                     const double *ylm,
                                     cuDoubleComplex *procache) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  int iat = blockIdx.y;
  if (ig >= ngl || iat >= nat) return;

  int isp = isp_of_atom[iat] - 1;
  int lnx = lnx_of_sp[isp];
  int ibpro0 = sp_ibpro0[isp];
  int ipro0 = atom_ipro0[iat];

  double rx = r_atoms[0 + 3 * iat];
  double ry = r_atoms[1 + 3 * iat];
  double rz = r_atoms[2 + 3 * iat];
  double gx = gvec[0 + 3 * ig];
  double gy = gvec[1 + 3 * ig];
  double gz = gvec[2 + 3 * ig];
  double phase = -(gx * rx + gy * ry + gz * rz);
  double cph = cos(phase);
  double sph = sin(phase);

  int lmn = 0;
  for (int ln = 0; ln < lnx; ++ln) {
    int l = lox_all[ln + isp * lnxx];
    int lm_base = l * l;
    double bp = barepro[(size_t)ig + (size_t)(ibpro0 + ln) * (size_t)ngl];

    /* (-i)^L */
    cuDoubleComplex cil;
    switch (l & 3) {
      case 0: cil = make_cuDoubleComplex( 1.0,  0.0); break;
      case 1: cil = make_cuDoubleComplex( 0.0, -1.0); break;
      case 2: cil = make_cuDoubleComplex(-1.0,  0.0); break;
      default: cil = make_cuDoubleComplex( 0.0,  1.0); break;
    }
    cuDoubleComplex ceigr = make_cuDoubleComplex(
        cph * cuCreal(cil) - sph * cuCimag(cil),
        cph * cuCimag(cil) + sph * cuCreal(cil));

    for (int m = 0; m < 2 * l + 1; ++m) {
      int lm = lm_base + m;
      double s = bp * ylm[(size_t)ig + (size_t)lm * (size_t)ngl];
      procache[(size_t)ig + (size_t)(ipro0 + lmn) * (size_t)ngl] =
          make_cuDoubleComplex(s * cuCreal(ceigr), s * cuCimag(ceigr));
      ++lmn;
    }
  }
}

/* Host helpers for device 3-D scatter + batched cuFFT + scale */
static void gpu_fft_3d_device_core(int dir_sign, int nr1, int nr2, int nr3,
                                   int nfft, void *d_grid) {
  cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nr1 * nr2 * nr3, nfft);
  int cufft_dir = (dir_sign < 0) ? CUFFT_FORWARD : CUFFT_INVERSE;
  VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan,
                                  (cufftDoubleComplex *)d_grid,
                                  (cufftDoubleComplex *)d_grid,
                                  cufft_dir));
  if (dir_sign < 0) {
    size_t ntot = (size_t)nr1 * (size_t)nr2 * (size_t)nr3 * (size_t)nfft;
    double inv_n = 1.0 / (double)((size_t)nr1 * (size_t)nr2 * (size_t)nr3);
    int threads = 256;
    kernel_scale_c8<<<(unsigned)block_grid_1d(ntot, threads), threads, 0, g_stream>>>(
        (cuDoubleComplex *)d_grid, ntot, inv_n);
  }
}

} /* namespace */

/* ========================================================================= */
/* Public C ABI Implementation                                               */
/* ========================================================================= */

extern "C" {

static void sanitize_key_token(const char *src, char *dst, size_t cap) {
  if (!dst || cap == 0) return;
  size_t j = 0;
  for (size_t i = 0; src && src[i] && j + 1 < cap; ++i) {
    unsigned char ch = (unsigned char)src[i];
    if (isalnum(ch) || ch == '-' || ch == '.' || ch == '_') {
      dst[j++] = (char)ch;
    } else if (j == 0 || dst[j - 1] != '_') {
      dst[j++] = '_';
    }
  }
  while (j > 0 && dst[j - 1] == '_') --j;
  dst[j] = '\0';
  if (j == 0) snprintf(dst, cap, "unknown");
}

static size_t clamp_size(size_t v, size_t lo, size_t hi) {
  if (v < lo) return lo;
  if (v > hi) return hi;
  return v;
}

static void vespaw_gpu_autotune_calibrate(const char *dev_name, size_t total_mem_bytes,
                                          int mode, int *min_eig_io,
                                          size_t *min_gemm_io) {
  const char *env_omp = getenv("OMP_NUM_THREADS");
  int omp_thr = (env_omp && env_omp[0]) ? atoi(env_omp) : 0;
  char clean_name[128];
  sanitize_key_token(dev_name, clean_name, sizeof(clean_name));
  unsigned long long mem_mb = (unsigned long long)(total_mem_bytes >> 20);
  char cache_key[256];
  snprintf(cache_key, sizeof(cache_key), "%s|sm=%d|mem=%llu|omp=%d",
           clean_name, g_sm_count, mem_mb, omp_thr);

  const char *home = getenv("HOME");
  char dir_path[512];
  char file_path[600];
  int have_home = (home && home[0]);
  if (have_home) {
    snprintf(dir_path, sizeof(dir_path), "%s/.vespaw", home);
    snprintf(file_path, sizeof(file_path), "%s/.vespaw/gpu_autotune_v1.cache", home);
  }

  /* 1. Try reading cached calibration unless forced recalibration (mode == 2) */
  if (mode == 1 && have_home) {
    FILE *fp = fopen(file_path, "r");
    if (fp) {
      char line[512];
      while (fgets(line, sizeof(line), fp)) {
        char kbuf[256];
        int teig = 0;
        unsigned long long tgemm = 0;
        if (sscanf(line, "%255s %d %llu", kbuf, &teig, &tgemm) == 3 &&
            strcmp(kbuf, cache_key) == 0 && teig >= 32 && tgemm >= 65536ULL) {
          *min_eig_io = teig;
          *min_gemm_io = (size_t)tgemm;
          g_autotune_source = "cache";
          fclose(fp);
          return;
        }
      }
      fclose(fp);
    }
  }

  /* 2. Live ~50 ms CPU-vs-GPU micro-benchmark for DSYEVD & ZGEMM crossovers */
  using clk = std::chrono::steady_clock;

  /* 2a. Symmetric eigensolver crossover */
  const int eig_sizes[4] = {128, 256, 384, 512};
  const int nmax = 512;
  size_t nn = (size_t)nmax * (size_t)nmax;
  double *h_a0 = (double *)malloc(nn * sizeof(double));
  double *h_a1 = (double *)malloc(nn * sizeof(double));
  double *h_w = (double *)malloc((size_t)nmax * sizeof(double));
  void *d_a = nullptr, *d_w = nullptr, *d_devwork = nullptr;
  int *d_info = nullptr;
  int picked_eig = 640;

  if (h_a0 && h_a1 && h_w &&
      cudaMalloc(&d_a, nn * sizeof(double)) == cudaSuccess &&
      cudaMalloc(&d_w, (size_t)nmax * sizeof(double)) == cudaSuccess &&
      cudaMalloc(&d_info, sizeof(int)) == cudaSuccess) {
    for (int j = 0; j < nmax; ++j) {
      for (int i = 0; i < nmax; ++i) {
        h_a0[(size_t)j * nmax + i] =
            (i == j) ? (10.0 + 0.01 * i) : (0.001 / (1 + abs(i - j)));
      }
    }
    int lwork_cpu = -1, liwork_cpu = -1, info_cpu = 0;
    double wq = 0.0;
    int iwq = 0;
    dsyevd_("V", "U", &nmax, h_a1, &nmax, h_w, &wq, &lwork_cpu, &iwq, &liwork_cpu, &info_cpu);
    lwork_cpu = (wq > 1.0) ? (int)wq : (1 + 6 * nmax + 2 * nmax * nmax);
    liwork_cpu = (iwq > 1) ? iwq : (3 + 5 * nmax);
    double *cpu_work = (double *)malloc((size_t)lwork_cpu * sizeof(double));
    int *cpu_iwork = (int *)malloc((size_t)liwork_cpu * sizeof(int));

    int lwork_gpu = 0;
    cusolverDnDsyevd_bufferSize(g_cusolver, CUSOLVER_EIG_MODE_VECTOR,
                                CUBLAS_FILL_MODE_UPPER, nmax,
                                (const double *)d_a, nmax, (const double *)d_w,
                                &lwork_gpu);
    if (lwork_gpu < 1) lwork_gpu = 1;
    if (cpu_work && cpu_iwork &&
        cudaMalloc(&d_devwork, (size_t)lwork_gpu * sizeof(double)) == cudaSuccess) {
      for (int idx = 0; idx < 4; ++idx) {
        int n = eig_sizes[idx];
        size_t mat_bytes = (size_t)n * (size_t)n * sizeof(double);
        size_t vec_bytes = (size_t)n * sizeof(double);
        double t_cpu = 0.0, t_gpu = 0.0;
        for (int rep = 0; rep < 3; ++rep) {
          for (int j = 0; j < n; ++j) {
            memcpy(h_a1 + (size_t)j * n, h_a0 + (size_t)j * nmax, vec_bytes);
          }
          auto c0 = clk::now();
          dsyevd_("V", "U", &n, h_a1, &n, h_w, cpu_work, &lwork_cpu, cpu_iwork,
                  &liwork_cpu, &info_cpu);
          auto c1 = clk::now();
          if (rep > 0) t_cpu += std::chrono::duration<double>(c1 - c0).count();

          cudaMemcpyAsync(d_a, h_a0, mat_bytes, cudaMemcpyHostToDevice, g_stream);
          cudaStreamSynchronize(g_stream);
          auto g0 = clk::now();
          cusolverDnDsyevd(g_cusolver, CUSOLVER_EIG_MODE_VECTOR,
                           CUBLAS_FILL_MODE_UPPER, n, (double *)d_a, n,
                           (double *)d_w, (double *)d_devwork, lwork_gpu, d_info);
          cudaMemcpyAsync(h_a1, d_a, mat_bytes, cudaMemcpyDeviceToHost, g_stream);
          cudaMemcpyAsync(h_w, d_w, vec_bytes, cudaMemcpyDeviceToHost, g_stream);
          cudaStreamSynchronize(g_stream);
          auto g1 = clk::now();
          if (rep > 0) t_gpu += std::chrono::duration<double>(g1 - g0).count();
        }
        if (t_gpu < 0.90 * t_cpu) {
          picked_eig = n;
          break;
        }
      }
    }
    free(cpu_work);
    free(cpu_iwork);
  }
  if (d_devwork) cudaFree(d_devwork);
  if (d_info) cudaFree(d_info);
  if (d_w) cudaFree(d_w);
  if (d_a) cudaFree(d_a);
  free(h_w);
  free(h_a1);
  free(h_a0);

  /* 2b. ZGEMM crossover (resident A(2048x128), H2D B(128xnb), D2H C(2048xnb)) */
  const int gm = 2048, gk = 128, nb_max = 64;
  const int nb_list[4] = {8, 16, 32, 64};
  size_t tuned_gemm = 4194304ULL;
  cuDoubleComplex *h_ga = (cuDoubleComplex *)malloc((size_t)gm * gk * sizeof(cuDoubleComplex));
  cuDoubleComplex *h_gb = (cuDoubleComplex *)malloc((size_t)gk * nb_max * sizeof(cuDoubleComplex));
  cuDoubleComplex *h_gc = (cuDoubleComplex *)malloc((size_t)gm * nb_max * sizeof(cuDoubleComplex));
  void *d_ga = nullptr, *d_gb = nullptr, *d_gc = nullptr;
  if (h_ga && h_gb && h_gc &&
      cudaMalloc(&d_ga, (size_t)gm * gk * sizeof(cuDoubleComplex)) == cudaSuccess &&
      cudaMalloc(&d_gb, (size_t)gk * nb_max * sizeof(cuDoubleComplex)) == cudaSuccess &&
      cudaMalloc(&d_gc, (size_t)gm * nb_max * sizeof(cuDoubleComplex)) == cudaSuccess) {
    for (int i = 0; i < gm * gk; ++i) h_ga[i] = make_cuDoubleComplex(0.01, -0.005);
    for (int i = 0; i < gk * nb_max; ++i) h_gb[i] = make_cuDoubleComplex(0.02, 0.01);
    cudaMemcpyAsync(d_ga, h_ga, (size_t)gm * gk * sizeof(cuDoubleComplex),
                    cudaMemcpyHostToDevice, g_stream);
    cudaStreamSynchronize(g_stream);
    cuDoubleComplex alpha = make_cuDoubleComplex(1.0, 0.0);
    cuDoubleComplex beta = make_cuDoubleComplex(0.0, 0.0);
    for (int idx = 0; idx < 4; ++idx) {
      int nb = nb_list[idx];
      size_t b_bytes = (size_t)gk * nb * sizeof(cuDoubleComplex);
      size_t c_bytes = (size_t)gm * nb * sizeof(cuDoubleComplex);
      double t_cpu = 0.0, t_gpu = 0.0;
      for (int rep = 0; rep < 3; ++rep) {
        auto c0 = clk::now();
        zgemm_("N", "N", &gm, &nb, &gk, &alpha, h_ga, &gm, h_gb, &gk, &beta, h_gc, &gm);
        auto c1 = clk::now();
        if (rep > 0) t_cpu += std::chrono::duration<double>(c1 - c0).count();

        auto g0 = clk::now();
        cudaMemcpyAsync(d_gb, h_gb, b_bytes, cudaMemcpyHostToDevice, g_stream);
        cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N, gm, nb, gk,
                    &alpha, (const cuDoubleComplex *)d_ga, gm,
                    (const cuDoubleComplex *)d_gb, gk,
                    &beta, (cuDoubleComplex *)d_gc, gm);
        cudaMemcpyAsync(h_gc, d_gc, c_bytes, cudaMemcpyDeviceToHost, g_stream);
        cudaStreamSynchronize(g_stream);
        auto g1 = clk::now();
        if (rep > 0) t_gpu += std::chrono::duration<double>(g1 - g0).count();
      }
      if (t_gpu < 0.95 * t_cpu) {
        tuned_gemm = clamp_size((size_t)gm * (size_t)gk * (size_t)nb, 262144ULL, 4194304ULL);
        break;
      }
    }
  }
  if (d_gc) cudaFree(d_gc);
  if (d_gb) cudaFree(d_gb);
  if (d_ga) cudaFree(d_ga);
  free(h_gc);
  free(h_gb);
  free(h_ga);

  *min_eig_io = picked_eig;
  *min_gemm_io = tuned_gemm;
  g_autotune_source = "calibrated";

  /* 3. Save calibration entry cleanly (rank 0 only, preserving other keys) */
  if (g_mpirank == 0 && have_home) {
    mkdir(dir_path, 0755);
    FILE *old_fp = fopen(file_path, "r");
    char kept[32][512];
    int nkept = 0;
    if (old_fp) {
      char line[512];
      while (nkept < 31 && fgets(line, sizeof(line), old_fp)) {
        char kbuf[256];
        if (sscanf(line, "%255s", kbuf) == 1 && strcmp(kbuf, cache_key) != 0) {
          snprintf(kept[nkept++], sizeof(kept[0]), "%s", line);
        }
      }
      fclose(old_fp);
    }
    FILE *out_fp = fopen(file_path, "w");
    if (out_fp) {
      for (int i = 0; i < nkept; ++i) fputs(kept[i], out_fp);
      fprintf(out_fp, "%s %d %llu\n", cache_key, picked_eig,
              (unsigned long long)tuned_gemm);
      fclose(out_fp);
    }
  }
}

void vespaw_gpu_init(int mpirank, int mpisize, int *enabled_out, int *dev_id_out) {
  (void)mpisize;
  if (g_initialized) {
    if (enabled_out) *enabled_out = g_gpu_enabled;
    if (dev_id_out) *dev_id_out = g_dev_id;
    return;
  }
  g_initialized = 1;
  g_mpirank = mpirank;
  memset(g_plan_cache, 0, sizeof(g_plan_cache));
  memset(g_procache_lru, 0, sizeof(g_procache_lru));
  memset(g_gset_cache, 0, sizeof(g_gset_cache));
  memset(g_pot_cache, 0, sizeof(g_pot_cache));
  memset(g_vtau_cache, 0, sizeof(g_vtau_cache));
  g_procache_used_bytes = 0;
  g_procache_active_slot = -1;

  if (parse_env_disabled()) {
    g_gpu_enabled = 0;
    g_dev_id = -1;
    if (enabled_out) *enabled_out = 0;
    if (dev_id_out) *dev_id_out = -1;
    return;
  }

  int ndev = 0;
  cudaError_t err = cudaGetDeviceCount(&ndev);
  if (err != cudaSuccess || ndev <= 0) {
    g_gpu_enabled = 0;
    g_dev_id = -1;
    if (enabled_out) *enabled_out = 0;
    if (dev_id_out) *dev_id_out = -1;
    return;
  }

  int local_rank = (mpirank >= 0) ? mpirank : 0;
  const char *lr_vars[4] = {
      "OMPI_COMM_WORLD_LOCAL_RANK",
      "SLURM_LOCALID",
      "PMI_LOCAL_RANK",
      "MV2_COMM_WORLD_LOCAL_RANK"};
  for (int i = 0; i < 4; ++i) {
    const char *v = getenv(lr_vars[i]);
    if (v && v[0]) {
      int parsed = atoi(v);
      if (parsed >= 0) {
        local_rank = parsed;
        break;
      }
    }
  }
  int dev = local_rank % ndev;
  const char *env_dev = getenv("VESPAW_GPU_ID");
  if (env_dev && env_dev[0] && mpisize <= 1) {
    int parsed = atoi(env_dev);
    if (parsed >= 0 && parsed < ndev) dev = parsed;
  }

  VESPAW_CUDA_CHECK(cudaSetDevice(dev));
  VESPAW_CUDA_CHECK(cudaStreamCreateWithFlags(&g_stream, cudaStreamNonBlocking));
  VESPAW_CUDA_CHECK(cudaEventCreateWithFlags(&g_dav_h2d_ev, cudaEventDisableTiming));
  VESPAW_CUBLAS_CHECK(cublasCreate(&g_cublas));
  VESPAW_CUBLAS_CHECK(cublasSetStream(g_cublas, g_stream));
  VESPAW_CUSOLVER_CHECK(cusolverDnCreate(&g_cusolver));
  VESPAW_CUSOLVER_CHECK(cusolverDnSetStream(g_cusolver, g_stream));

  int is_integ = 0;
  if (cudaDeviceGetAttribute(&is_integ, cudaDevAttrIntegrated, dev) == cudaSuccess) {
    g_is_integrated = (is_integ != 0) ? 1 : 0;
  } else {
    g_is_integrated = 0;
  }
  int sm_cnt = 0;
  if (cudaDeviceGetAttribute(&sm_cnt, cudaDevAttrMultiProcessorCount, dev) == cudaSuccess &&
      sm_cnt > 0) {
    g_sm_count = sm_cnt;
  } else {
    g_sm_count = 48;
  }
  int max_t_sm = 0;
  if (cudaDeviceGetAttribute(&max_t_sm, cudaDevAttrMaxThreadsPerMultiProcessor, dev) ==
          cudaSuccess &&
      max_t_sm > 0) {
    g_max_threads_per_sm = max_t_sm;
  } else {
    g_max_threads_per_sm = 1536;
  }
  int fp_ratio = 2;
  if (cudaDeviceGetAttribute(&fp_ratio, cudaDevAttrSingleToDoublePrecisionPerfRatio, dev) ==
          cudaSuccess &&
      fp_ratio > 0) {
    g_fp32_fp64_ratio = fp_ratio;
  } else {
    g_fp32_fp64_ratio = 2;
  }
  g_gpu_force = parse_env_flag("VESPAW_GPU_FORCE");
  g_gpu_stats = parse_env_flag("VESPAW_GPU_STATS");

  size_t free_mem = 0, total_mem = 0;
  if (cudaMemGetInfo(&free_mem, &total_mem) == cudaSuccess && free_mem > 0) {
    g_vram_free_init = free_mem;
  } else {
    g_vram_free_init = (4ULL << 30);
    total_mem = g_vram_free_init;
  }
  cudaDeviceProp init_prop;
  memset(&init_prop, 0, sizeof(init_prop));
  const char *dev_name_str = "unknown";
  if (cudaGetDeviceProperties(&init_prop, dev) == cudaSuccess) {
    dev_name_str = init_prop.name;
    if (total_mem < init_prop.totalGlobalMem) total_mem = init_prop.totalGlobalMem;
  }

  size_t def_fft_budget = 0, def_pro_budget = 0;
  size_t def_fft = 0, def_vpsi = 0, def_gemm = 0, def_vec = 0, def_pro = 0, def_eig = 0;
  if (g_is_integrated) {
    g_device_class = "integrated";
    def_fft_budget = clamp_size(g_vram_free_init / 8, 64ULL << 20, 2048ULL << 20);
    def_pro_budget = clamp_size(g_vram_free_init / 4, 64ULL << 20, 4096ULL << 20);
    def_fft = 262144ULL;
    def_vpsi = 200000ULL;
    def_gemm = 524288ULL;
    def_vec = 131072ULL;
    def_pro = 32768ULL;
    def_eig = 384ULL;
  } else if (g_fp32_fp64_ratio <= 4) {
    g_device_class = "datacenter_fp64";
    def_fft_budget = clamp_size(g_vram_free_init / 6, 128ULL << 20, 4096ULL << 20);
    def_pro_budget = clamp_size(g_vram_free_init / 3, 128ULL << 20, 16384ULL << 20);
    def_fft = 262144ULL;
    def_vpsi = 200000ULL;
    def_gemm = 524288ULL;
    def_vec = 131072ULL;
    def_pro = 32768ULL;
    def_eig = 192ULL;
  } else {
    g_device_class = "discrete_lowfp64";
    def_fft_budget = clamp_size(g_vram_free_init / 8, 64ULL << 20, 2048ULL << 20);
    def_pro_budget = clamp_size(g_vram_free_init / 4, 64ULL << 20, 4096ULL << 20);
    def_fft = 524288ULL;
    def_vpsi = 400000ULL;
    def_gemm = 1048576ULL;
    def_vec = 262144ULL;
    def_pro = 65536ULL;
    def_eig = 512ULL;
  }

  g_autotune_source = "profile";
  int autotune_mode = (int)parse_env_size("VESPAW_GPU_AUTOTUNE", 1ULL);
  if (!g_gpu_force && (autotune_mode == 1 || autotune_mode == 2)) {
    int tuned_eig = (int)def_eig;
    size_t tuned_gemm = def_gemm;
    vespaw_gpu_autotune_calibrate(dev_name_str, total_mem, autotune_mode,
                                  &tuned_eig, &tuned_gemm);
    def_eig = (size_t)tuned_eig;
    def_gemm = tuned_gemm;
  }
  if (g_gpu_force) {
    def_fft = 0ULL;
    def_vpsi = 0ULL;
    def_gemm = 0ULL;
    def_vec = 0ULL;
    def_pro = 0ULL;
    def_eig = 2ULL;
    g_autotune_source = "force";
  }

  size_t fft_mb = parse_env_size("VESPAW_GPU_FFT_MEM_MB", def_fft_budget >> 20);
  size_t pro_mb = parse_env_size("VESPAW_GPU_PROCACHE_MB", def_pro_budget >> 20);
  g_fft_work_budget_bytes = (fft_mb > 0) ? (fft_mb << 20) : (32ULL << 20);
  g_procache_budget_bytes = (pro_mb > 0) ? (pro_mb << 20) : (32ULL << 20);

  g_min_fft_elems = parse_env_size("VESPAW_GPU_MIN_FFT", def_fft);
  g_min_vpsi_elems = parse_env_size("VESPAW_GPU_MIN_VPSI", def_vpsi);
  g_min_gemm_ops = parse_env_size("VESPAW_GPU_MIN_GEMM", def_gemm);
  g_min_vec_elems = parse_env_size("VESPAW_GPU_MIN_VEC", def_vec);
  g_min_procache_elems = parse_env_size("VESPAW_GPU_MIN_PROCACHE", def_pro);
  g_min_eig_n = (int)parse_env_size("VESPAW_GPU_MIN_EIG", def_eig);

  if (autotune_mode == 2 && mpirank == 0) {
    fprintf(stderr,
            "VESPAW GPU autotune (%s): class=%s fp32_64=%d min_eig=%d min_gemm=%zu\n",
            g_autotune_source, g_device_class, g_fp32_fp64_ratio,
            g_min_eig_n, g_min_gemm_ops);
    fflush(stderr);
  }

  g_dev_id = dev;
  g_gpu_enabled = 1;
  if (enabled_out) *enabled_out = 1;
  if (dev_id_out) *dev_id_out = dev;
}

void vespaw_gpu_get_thresholds(int *min_eig_out, int *min_gemm_kops_out) {
  if (min_eig_out) *min_eig_out = g_min_eig_n;
  if (min_gemm_kops_out) *min_gemm_kops_out = (int)(g_min_gemm_ops / 1024ULL);
}

void vespaw_gpu_set_thresholds(int min_eig, int min_gemm_kops) {
  if (!g_gpu_enabled || g_gpu_force) return;
  if (min_eig > 0) g_min_eig_n = min_eig;
  if (min_gemm_kops >= 0) g_min_gemm_ops = (size_t)min_gemm_kops * 1024ULL;
}

void vespaw_gpu_shutdown(void) {
  if (!g_initialized) return;
  if (g_gpu_enabled) {
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    if (g_gpu_stats && g_mpirank == 0) {
      cudaDeviceProp prop;
      int max_fft_batch = (8 * g_sm_count > 256) ? (8 * g_sm_count) : 256;
      if (cudaGetDeviceProperties(&prop, g_dev_id) == cudaSuccess) {
        fprintf(stderr,
                "VESPAW GPU device: %s (class=%s SMs=%d max_threads_per_sm=%d "
                "integrated=%d fp32_64=%d autotune=%s min_eig=%d min_gemm=%zu "
                "max_fft_batch=%d fft_budget=%.0fMB pro_budget=%.0fMB)\n",
                prop.name, g_device_class, g_sm_count, g_max_threads_per_sm,
                g_is_integrated, g_fp32_fp64_ratio, g_autotune_source,
                g_min_eig_n, g_min_gemm_ops, max_fft_batch,
                (double)g_fft_work_budget_bytes / (1024.0 * 1024.0),
                (double)g_procache_budget_bytes / (1024.0 * 1024.0));
      }
      fprintf(stderr,
              "VESPAW GPU stats: plans(hit=%llu miss=%llu evict=%llu) "
              "procache(hit=%llu miss=%llu evict=%llu mem=%.1fMB) "
              "gset(hit=%llu miss=%llu) pot(hit=%llu miss=%llu) "
              "fast(real_gemm=%llu real_eig=%llu addpro_pair=%llu dav_sweeps=%llu)\n",
              g_plan_hits, g_plan_misses, g_plan_evictions,
              g_procache_hits, g_procache_misses, g_procache_evictions,
              (double)g_procache_used_bytes / (1024.0 * 1024.0),
              g_gset_hits, g_gset_misses,
              g_pot_hits, g_pot_misses,
              g_real_gemm_calls, g_real_eig_calls, g_addpro_pair_calls,
              g_dav_sweeps);
      fflush(stderr);
    }
    free_dav_workspace();
    free_fock_workspace();
    free_hartree_workspace();
    psi_cache_sync_all_dirty();
    free_psi_cache();
    if (g_dav_h2d_ev) {
      VESPAW_CUDA_CHECK(cudaEventDestroy(g_dav_h2d_ev));
      g_dav_h2d_ev = nullptr;
      g_dav_h2d_pending = 0;
    }
    if (g_dav_rnorm_ev) {
      VESPAW_CUDA_CHECK(cudaEventDestroy(g_dav_rnorm_ev));
      g_dav_rnorm_ev = nullptr;
    }
    if (g_dav_subh_ev) {
      VESPAW_CUDA_CHECK(cudaEventDestroy(g_dav_subh_ev));
      g_dav_subh_ev = nullptr;
    }
    if (g_pinned_host) {
      VESPAW_CUDA_CHECK(cudaFreeHost(g_pinned_host));
      g_pinned_host = nullptr;
      g_pinned_cap = 0;
    }
    for (int i = 0; i < FFT_PLAN_CACHE_SIZE; ++i) {
      if (g_plan_cache[i].valid) {
        VESPAW_CUFFT_CHECK(cufftDestroy(g_plan_cache[i].plan));
        g_plan_cache[i].valid = 0;
      }
    }
    clear_all_procache();
    clear_all_gset_cache();
    clear_pot_cache(g_pot_cache);
    clear_pot_cache(g_vtau_cache);
    for (int i = 0; i < ARENA_SLOT_COUNT; ++i) {
      if (g_arena_ptr[i]) {
        VESPAW_CUDA_CHECK(cudaFree(g_arena_ptr[i]));
        g_arena_ptr[i] = nullptr;
        g_arena_cap[i] = 0;
      }
    }
    if (g_cusolver) {
      VESPAW_CUSOLVER_CHECK(cusolverDnDestroy(g_cusolver));
      g_cusolver = nullptr;
    }
    if (g_cublas) {
      VESPAW_CUBLAS_CHECK(cublasDestroy(g_cublas));
      g_cublas = nullptr;
    }
    if (g_stream) {
      VESPAW_CUDA_CHECK(cudaStreamDestroy(g_stream));
      g_stream = nullptr;
    }
  }
  g_gpu_enabled = 0;
  g_dev_id = -1;
  g_initialized = 0;
}

int vespaw_gpu_is_enabled(void) {
  return g_gpu_enabled;
}

void vespaw_gpu_sync(void) {
  if (g_gpu_enabled && g_stream) {
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  }
}

void vespaw_gpu_fft_1d(int dir_sign, int len, int nfft, const void *h_in, void *h_out,
                       int *done_out) {
  if (!g_gpu_enabled || len <= 0 || nfft <= 0) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t ntot = (size_t)len * (size_t)nfft;
  if (ntot < g_min_fft_elems) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t bytes = ntot * sizeof(cuDoubleComplex);
  void *d_x = arena_get(SLOT_X, bytes);
  void *d_y = arena_get(SLOT_Y, bytes);

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_x, h_in, bytes, cudaMemcpyHostToDevice, g_stream));
  cufftHandle plan = get_cached_cufft_plan(1, len, 0, 0, 1, len, nfft);
  int cufft_dir = (dir_sign < 0) ? CUFFT_FORWARD : CUFFT_INVERSE;
  VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_x,
                                  (cufftDoubleComplex *)d_y, cufft_dir));
  if (dir_sign < 0) {
    int threads = 256;
    kernel_scale_c8<<<(unsigned)block_grid_1d(ntot, threads), threads, 0, g_stream>>>(
        (cuDoubleComplex *)d_y, ntot, 1.0 / (double)len);
  }
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_out, d_y, bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (done_out) *done_out = 1;
}

void vespaw_gpu_fft_slabs(int dir_sign, int len, int nslab, int nr1l, int stride_r1,
                          int nfft, int stride_fft, int ioff, void *h_inout,
                          int *done_out) {
  if (!g_gpu_enabled || len <= 0 || nslab <= 0 || nr1l <= 0 || nfft <= 0) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t pack_elems = (size_t)len * (size_t)nslab * (size_t)nr1l * (size_t)nfft;
  if (pack_elems < g_min_fft_elems) {
    if (done_out) *done_out = 0;
    return;
  }

  size_t span_elems = (size_t)(nfft - 1) * (size_t)stride_fft +
                      (size_t)(nr1l - 1) * (size_t)stride_r1 +
                      (size_t)nslab * (size_t)len;
  size_t span_bytes = span_elems * sizeof(cuDoubleComplex);
  size_t pack_bytes = pack_elems * sizeof(cuDoubleComplex);

  cuDoubleComplex *h_base = ((cuDoubleComplex *)h_inout) + ioff;
  void *d_span = arena_get(SLOT_X, span_bytes);
  void *d_pack = arena_get(SLOT_Y, pack_bytes);

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_span, h_base, span_bytes, cudaMemcpyHostToDevice, g_stream));

  int threads = 256;
  kernel_slab_pack<<<(unsigned)block_grid_1d(pack_elems, threads), threads, 0, g_stream>>>(
      len, nslab, nr1l, stride_r1, nfft, stride_fft,
      (const cuDoubleComplex *)d_span, (cuDoubleComplex *)d_pack);

  cufftHandle plan = get_cached_cufft_plan(1, len, 0, 0, 1, len, nslab * nr1l * nfft);
  int cufft_dir = (dir_sign < 0) ? CUFFT_FORWARD : CUFFT_INVERSE;
  VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_pack,
                                  (cufftDoubleComplex *)d_pack, cufft_dir));

  double scale = (dir_sign < 0) ? (1.0 / (double)len) : 1.0;
  kernel_slab_unpack_scaled<<<(unsigned)block_grid_1d(pack_elems, threads), threads, 0, g_stream>>>(
      len, nslab, nr1l, stride_r1, nfft, stride_fft, scale,
      (const cuDoubleComplex *)d_pack, (cuDoubleComplex *)d_span);

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_base, d_span, span_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (done_out) *done_out = 1;
}

void vespaw_gpu_fft_3d(int dir_sign, int n1, int n2, int n3, int nfft,
                       const void *h_in, void *h_out, int *done_out) {
  if (!g_gpu_enabled || n1 <= 0 || n2 <= 0 || n3 <= 0 || nfft <= 0) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t ntot = (size_t)n1 * (size_t)n2 * (size_t)n3 * (size_t)nfft;
  if (ntot < g_min_fft_elems) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t bytes = ntot * sizeof(cuDoubleComplex);
  void *d_grid = arena_get(SLOT_X, bytes);

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_grid, h_in, bytes, cudaMemcpyHostToDevice, g_stream));
  gpu_fft_3d_device_core(dir_sign, n1, n2, n3, nfft, d_grid);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_out, d_grid, bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (done_out) *done_out = 1;
}

void vespaw_gpu_fft_3d_mu(int dir_sign, int ngl, int nrl, int nr1, int nr2, int nr3,
                          int nfft, int nstripelx, const int *igtostripe,
                          const int *istripetoyz, void *h_fofg, void *h_fofr,
                          int *done_out) {
  if (!g_gpu_enabled || ngl <= 0 || nrl <= 0 || nfft <= 0) {
    if (done_out) *done_out = 0;
    return;
  }
  if ((size_t)nrl * (size_t)nfft < g_min_fft_elems) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t g_bytes = (size_t)ngl * (size_t)nfft * sizeof(cuDoubleComplex);
  size_t r_bytes = (size_t)nrl * (size_t)nfft * sizeof(cuDoubleComplex);
  void *d_g = arena_get(SLOT_X, g_bytes);
  void *d_r = arena_get(SLOT_Y, r_bytes);
  GsetCacheEntry *ge = gset_cache_get(ngl, nr1, nr2, nr3, nstripelx, igtostripe, istripetoyz);
  if (nrl != ge->nrl) {
    if (done_out) *done_out = 0;
    return;
  }
  const int *d_idx3d = ge->d_idx3d;
  const int *d_grid2g = ge->d_grid2g;

  int threads = 256;
  dim3 grid_g((unsigned)block_grid_1d((size_t)ngl, threads), (unsigned)nfft);
  dim3 grid_fill((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)((nfft + 3) / 4));

  if (dir_sign > 0) {
    /* GTOR */
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_g, h_fofg, g_bytes, cudaMemcpyHostToDevice, g_stream));
    kernel_fill_grid3d_from_psi<<<grid_fill, threads, 0, g_stream>>>(
        ngl, nrl, nfft, d_grid2g, (const cuDoubleComplex *)d_g, (cuDoubleComplex *)d_r);
    cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, nfft);
    VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_r,
                                    (cufftDoubleComplex *)d_r, CUFFT_INVERSE));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_fofr, d_r, r_bytes, cudaMemcpyDeviceToHost, g_stream));
  } else {
    /* RTOG */
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_r, h_fofr, r_bytes, cudaMemcpyHostToDevice, g_stream));
    cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, nfft);
    VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_r,
                                    (cufftDoubleComplex *)d_r, CUFFT_FORWARD));
    double scale = 1.0 / (double)nrl;
    kernel_gather_idx3d_scaled<<<grid_g, threads, 0, g_stream>>>(
        ngl, nrl, nfft, scale, d_idx3d, (const cuDoubleComplex *)d_r, (cuDoubleComplex *)d_g);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_fofg, d_g, g_bytes, cudaMemcpyDeviceToHost, g_stream));
  }
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (done_out) *done_out = 1;
}

void vespaw_gpu_vpsi_serial(int ngl, int ngl_full, int ndim, int nbh, int nrl,
                            int nr1, int nr2, int nr3, int nstripelx, int tsuper,
                            int tbucket, const int *igtostripe, const int *istripetoyz,
                            const int *minusg, const double *g2, const double *bucket,
                            const double *v, const void *h_psi, void *h_hpsi,
                            int *done_out) {
  if (!g_gpu_enabled || ngl <= 0 || ngl_full <= 0 || nbh <= 0 || nrl <= 0) {
    if (done_out) *done_out = 0;
    return;
  }
  if (tsuper && ndim != 1) {
    if (done_out) *done_out = 0;
    return;
  }
  if (!tsuper && ngl != ngl_full) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t eff_n = tsuper ? (size_t)((nbh + 1) / 2) : (size_t)ndim * (size_t)nbh;
  if ((size_t)nrl * eff_n < g_min_vpsi_elems) {
    if (done_out) *done_out = 0;
    return;
  }

  GsetCacheEntry *ge = gset_cache_get(ngl_full, nr1, nr2, nr3, nstripelx, igtostripe, istripetoyz);
  if (nrl != ge->nrl) {
    if (done_out) *done_out = 0;
    return;
  }
  const int *d_idx3d = ge->d_idx3d;
  const int *d_grid2g = ge->d_grid2g;
  if (tsuper) {
    gset_ensure_tsuper(ge, ngl_full, minusg);
    if (ge->nhalf != ngl) {
      if (done_out) *done_out = 0;
      return;
    }
  }
  const double *d_g2 = gset_ensure_g2(ge, ngl, g2);
  const double *d_bkt = tbucket ? gset_ensure_bucket(ge, ngl, bucket) : nullptr;
  const double *d_pot = pot_cache_get(g_pot_cache, v, (size_t)nrl * (size_t)(ndim * ndim));

  size_t psi_all_bytes = (size_t)ngl * (size_t)ndim * (size_t)nbh * sizeof(cuDoubleComplex);
  const void *d_psi_all = psi_cache_put_host(h_psi, psi_all_bytes);
  if (!d_psi_all) {
    void *d_tmp = arena_get(SLOT_X, psi_all_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_psi, psi_all_bytes, cudaMemcpyHostToDevice, g_stream));
    d_psi_all = d_tmp;
  }
  void *d_hpsi_all = arena_get(SLOT_Z, psi_all_bytes);

  double scale = 1.0 / (double)nrl;
  int threads = 256;

  if (tsuper) {
    int npairs = (nbh + 1) / 2;
    int pair_blk = compute_fft_batch_bands(nrl, 1, npairs);
    void *d_grid3d = arena_get(SLOT_Y, (size_t)nrl * (size_t)pair_blk * sizeof(cuDoubleComplex));
    const int *d_ig1 = ge->d_ig1;
    const int *d_ig2 = ge->d_ig2;

    for (int p0 = 0; p0 < npairs; p0 += pair_blk) {
      int np = npairs - p0;
      if (np > pair_blk) np = pair_blk;
      const cuDoubleComplex *d_psi_sub =
          ((const cuDoubleComplex *)d_psi_all) + (size_t)(2 * p0) * (size_t)ngl;
      cuDoubleComplex *d_hpsi_sub =
          ((cuDoubleComplex *)d_hpsi_all) + (size_t)(2 * p0) * (size_t)ngl;

      dim3 grid_half((unsigned)block_grid_1d((size_t)ngl, threads), (unsigned)np);
      dim3 grid_fill_t((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)((np + 3) / 4));
      kernel_fill_grid3d_tsuper<<<grid_fill_t, threads, 0, g_stream>>>(
          ngl, nrl, np, nbh - 2 * p0, ge->d_grid2tsuper, d_psi_sub, (cuDoubleComplex *)d_grid3d);

      cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, np);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_INVERSE));

      dim3 grid_r((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)np);
      kernel_vpsi_mul_ndim1<<<grid_r, threads, 0, g_stream>>>(
          nrl, np, d_pot, (cuDoubleComplex *)d_grid3d);

      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_FORWARD));

      kernel_gather_tsuper_vpsi_kin<<<grid_half, threads, 0, g_stream>>>(
          ngl, nrl, np, nbh - 2 * p0, tbucket, scale,
          d_ig1, d_ig2, d_idx3d, d_g2, d_bkt,
          (const cuDoubleComplex *)d_grid3d, d_psi_sub, d_hpsi_sub);
    }
  } else {
    int nfft_blk_bands = compute_fft_batch_bands(nrl, ndim, nbh);
    int max_fft = ndim * nfft_blk_bands;
    void *d_grid3d = arena_get(SLOT_Y, (size_t)nrl * (size_t)max_fft * sizeof(cuDoubleComplex));

    for (int ib0 = 0; ib0 < nbh; ib0 += nfft_blk_bands) {
      int nblk = nbh - ib0;
      if (nblk > nfft_blk_bands) nblk = nfft_blk_bands;
      int nblk_fft = ndim * nblk;

      const cuDoubleComplex *d_psi_blk =
          ((const cuDoubleComplex *)d_psi_all) + (size_t)ib0 * (size_t)ndim * (size_t)ngl;
      cuDoubleComplex *d_hpsi_blk =
          ((cuDoubleComplex *)d_hpsi_all) + (size_t)ib0 * (size_t)ndim * (size_t)ngl;

      dim3 grid_g((unsigned)block_grid_1d((size_t)ngl, threads), (unsigned)nblk_fft);
      dim3 grid_fill((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)((nblk_fft + 3) / 4));
      kernel_fill_grid3d_from_psi<<<grid_fill, threads, 0, g_stream>>>(
          ngl, nrl, nblk_fft, d_grid2g, d_psi_blk, (cuDoubleComplex *)d_grid3d);

      cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, nblk_fft);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_INVERSE));

      dim3 grid_r((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)nblk);
      if (ndim == 1) {
        kernel_vpsi_mul_ndim1<<<grid_r, threads, 0, g_stream>>>(
            nrl, nblk, d_pot, (cuDoubleComplex *)d_grid3d);
      } else {
        kernel_vpsi_mul_ndim2<<<grid_r, threads, 0, g_stream>>>(
            nrl, nblk, d_pot, (cuDoubleComplex *)d_grid3d);
      }

      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_FORWARD));

      kernel_gather_idx3d_vpsi_kin<<<grid_g, threads, 0, g_stream>>>(
          ngl, nrl, nblk_fft, tbucket, scale, d_idx3d, d_g2, d_bkt,
          (const cuDoubleComplex *)d_grid3d, d_psi_blk, d_hpsi_blk);
    }
  }

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_hpsi, d_hpsi_all, psi_all_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  PsiCacheEntry *ps_h = psi_cache_acquire(h_hpsi, psi_all_bytes);
  if (ps_h) {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(ps_h->d_buf, d_hpsi_all, psi_all_bytes,
                                      cudaMemcpyDeviceToDevice, g_stream));
  }
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (ps_h) {
    ps_h->h_ptr = h_hpsi;
    ps_h->bytes = psi_all_bytes;
    ps_h->hash = psi_sample_hash(h_hpsi, psi_all_bytes);
    ps_h->dirty = 0;
    ps_h->last_used = ++g_psi_cache_clock;
    ps_h->valid = 1;
  } else {
    psi_cache_invalidate_ptr(h_hpsi);
  }
  if (done_out) *done_out = 1;
}

void vespaw_gpu_density_serial(int ngl, int ngl_full, int ndim, int nbh, int nb, int nrl,
                               int nr1, int nr2, int nr3, int nstripelx,
                               int tsuper, int tinv, const double *occ,
                               const int *igtostripe, const int *istripetoyz,
                               const int *minusg, const void *h_ei2kr,
                               const void *h_psi, double *h_rho, int *done_out) {
  if (!g_gpu_enabled || ngl <= 0 || ngl_full <= 0 || nrl <= 0 || nbh <= 0) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t eff_n = tsuper ? (size_t)((nb + 1) / 2) : (size_t)ndim * (size_t)nbh;
  if ((size_t)nrl * eff_n < g_min_vpsi_elems) {
    if (done_out) *done_out = 0;
    return;
  }

  GsetCacheEntry *ge = gset_cache_get(ngl_full, nr1, nr2, nr3, nstripelx, igtostripe, istripetoyz);
  if (nrl != ge->nrl) {
    if (done_out) *done_out = 0;
    return;
  }
  const int *d_grid2g = ge->d_grid2g;

  size_t rho_bytes = (size_t)nrl * (size_t)(ndim * ndim) * sizeof(double);
  void *d_rho = arena_get(SLOT_RHO, rho_bytes);
  VESPAW_CUDA_CHECK(cudaMemsetAsync(d_rho, 0, rho_bytes, g_stream));

  void *d_occ = arena_get(SLOT_OCC, (size_t)nb * sizeof(double));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_occ, occ, (size_t)nb * sizeof(double),
                                    cudaMemcpyHostToDevice, g_stream));

  int threads = 256;
  int rho_threads = 128;
  dim3 grid_r((unsigned)block_grid_1d((size_t)nrl, rho_threads), 1);

  if (tsuper) {
    gset_ensure_tsuper(ge, ngl_full, minusg);
    int nhalf = ge->nhalf;

    size_t psi_bytes = (size_t)nhalf * (size_t)nb * sizeof(cuDoubleComplex);
    const void *d_psi = psi_cache_put_host(h_psi, psi_bytes);
    if (!d_psi) {
      void *d_tmp = arena_get(SLOT_X, psi_bytes);
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_psi, psi_bytes, cudaMemcpyHostToDevice, g_stream));
      d_psi = d_tmp;
    }

    int npairs = (nb + 1) / 2;
    int pair_blk = compute_fft_batch_bands(nrl, 1, npairs);
    void *d_grid3d = arena_get(SLOT_Y, (size_t)nrl * (size_t)pair_blk * sizeof(cuDoubleComplex));

    for (int p0 = 0; p0 < npairs; p0 += pair_blk) {
      int np = npairs - p0;
      if (np > pair_blk) np = pair_blk;
      dim3 grid_fill_t((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)((np + 3) / 4));
      const cuDoubleComplex *d_psi_sub =
          ((const cuDoubleComplex *)d_psi) + (size_t)(2 * p0) * (size_t)nhalf;
      kernel_fill_grid3d_tsuper<<<grid_fill_t, threads, 0, g_stream>>>(
          nhalf, nrl, np, nb - 2 * p0, ge->d_grid2tsuper, d_psi_sub, (cuDoubleComplex *)d_grid3d);

      cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, np);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_INVERSE));
      kernel_accum_rho_tsuper<<<grid_r, rho_threads, 0, g_stream>>>(
          nrl, np, nb - 2 * p0, ((const double *)d_occ) + 2 * p0,
          (const cuDoubleComplex *)d_grid3d, (double *)d_rho);
    }
  } else {
    size_t psi_bytes = (size_t)ngl * (size_t)ndim * (size_t)nbh * sizeof(cuDoubleComplex);
    const void *d_psi = psi_cache_put_host(h_psi, psi_bytes);
    if (!d_psi) {
      void *d_tmp = arena_get(SLOT_X, psi_bytes);
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_psi, psi_bytes, cudaMemcpyHostToDevice, g_stream));
      d_psi = d_tmp;
    }

    void *d_ei2kr = nullptr;
    if (tinv && h_ei2kr) {
      d_ei2kr = arena_get(SLOT_EI2KR, (size_t)nrl * sizeof(cuDoubleComplex));
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_ei2kr, h_ei2kr,
                                        (size_t)nrl * sizeof(cuDoubleComplex),
                                        cudaMemcpyHostToDevice, g_stream));
    }

    int nfft_blk_bands = compute_fft_batch_bands(nrl, ndim, nbh);
    int max_fft = ndim * nfft_blk_bands;
    void *d_grid3d = arena_get(SLOT_Y, (size_t)nrl * (size_t)max_fft * sizeof(cuDoubleComplex));

    for (int ib0 = 0; ib0 < nbh; ib0 += nfft_blk_bands) {
      int nblk = nbh - ib0;
      if (nblk > nfft_blk_bands) nblk = nfft_blk_bands;
      int nblk_fft = ndim * nblk;

      const cuDoubleComplex *d_psi_blk =
          ((const cuDoubleComplex *)d_psi) + (size_t)ib0 * (size_t)ndim * (size_t)ngl;

      dim3 grid_fill((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)((nblk_fft + 3) / 4));
      kernel_fill_grid3d_from_psi<<<grid_fill, threads, 0, g_stream>>>(
          ngl, nrl, nblk_fft, d_grid2g, d_psi_blk, (cuDoubleComplex *)d_grid3d);

      cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, nblk_fft);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_INVERSE));

      if (tinv) {
        kernel_accum_rho_tinv<<<grid_r, rho_threads, 0, g_stream>>>(
            nrl, nblk, ib0, nb, (const double *)d_occ,
            (const cuDoubleComplex *)d_ei2kr,
            (const cuDoubleComplex *)d_grid3d, (double *)d_rho);
      } else if (ndim == 1) {
        kernel_accum_rho_ndim1<<<grid_r, rho_threads, 0, g_stream>>>(
            nrl, nblk, ib0, (const double *)d_occ,
            (const cuDoubleComplex *)d_grid3d, (double *)d_rho);
      } else {
        kernel_accum_rho_ndim2<<<grid_r, rho_threads, 0, g_stream>>>(
            nrl, nblk, ib0, (const double *)d_occ,
            (const cuDoubleComplex *)d_grid3d, (double *)d_rho);
      }
    }
  }

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_rho, d_rho, rho_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (done_out) *done_out = 1;
}

void vespaw_gpu_tau_serial(int mode, int ngl, int ndim, int nbh, int nb, int nrl,
                           int nr1, int nr2, int nr3, int nstripelx,
                           int tsuper, int tinv, const double *occ,
                           const double *gvec, const double *kvec_cart,
                           const int *igtostripe, const int *istripetoyz,
                           const int *minusg, const double *vtau,
                           const void *h_psi, double *h_tau, void *h_htaupsi,
                           int *done_out) {
  (void)tsuper;
  (void)tinv;
  (void)kvec_cart;
  (void)minusg;
  if (!g_gpu_enabled || ndim != 1 || ngl <= 0 || nbh <= 0 || nrl <= 0 ||
      mode < 0 || mode > 2) {
    if (done_out) *done_out = 0;
    return;
  }
  if ((size_t)nrl * (size_t)nbh * 3ULL < g_min_vpsi_elems) {
    if (done_out) *done_out = 0;
    return;
  }

  int nfft_blk_bands = compute_fft_batch_bands(nrl, 3, nbh);
  size_t psi_bytes = (size_t)ngl * (size_t)nbh * sizeof(cuDoubleComplex);
  size_t blk_r_bytes = (size_t)nrl * (size_t)(3 * nfft_blk_bands) * sizeof(cuDoubleComplex);

  void *d_grid3d = arena_get(SLOT_Y, blk_r_bytes);

  GsetCacheEntry *ge = gset_cache_get(ngl, nr1, nr2, nr3, nstripelx, igtostripe, istripetoyz);
  if (nrl != ge->nrl) {
    if (done_out) *done_out = 0;
    return;
  }
  const int *d_idx3d = ge->d_idx3d;
  const int *d_grid2g = ge->d_grid2g;
  const double *d_gvec_soa = gset_ensure_gvec_soa(ge, ngl, gvec);

  const void *d_psi = psi_cache_put_host(h_psi, psi_bytes);
  if (!d_psi) {
    void *d_tmp = arena_get(SLOT_X, psi_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_psi, psi_bytes, cudaMemcpyHostToDevice, g_stream));
    d_psi = d_tmp;
  }

  int threads = 256;
  if (mode == 0) {
    /* WAVES_KINETICDENSITY: 3 Cartesian gradients batched into 1 inverse FFT per block */
    void *d_occ = arena_get(SLOT_OCC, (size_t)nb * sizeof(double));
    void *d_tau = arena_get(SLOT_RHO, (size_t)nrl * sizeof(double));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_occ, occ, (size_t)nb * sizeof(double),
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemsetAsync(d_tau, 0, (size_t)nrl * sizeof(double), g_stream));

    int tau_threads = 128;
    dim3 grid_r_tau((unsigned)block_grid_1d((size_t)nrl, tau_threads), 1);
    for (int ib0 = 0; ib0 < nbh; ib0 += nfft_blk_bands) {
      int nblk = nbh - ib0;
      if (nblk > nfft_blk_bands) nblk = nfft_blk_bands;
      int any_occ = 0;
      for (int k = 0; k < nblk; ++k) {
        if (ib0 + k < nb && occ[ib0 + k] != 0.0) { any_occ = 1; break; }
      }
      if (!any_occ) continue;

      const cuDoubleComplex *d_psi_blk = ((const cuDoubleComplex *)d_psi) + (size_t)ib0 * (size_t)ngl;
      int nblk_fft = 3 * nblk;
      dim3 grid_fill_g3((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)nblk);
      cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, nblk_fft);

      kernel_fill_grad3_grid3d<<<grid_fill_g3, threads, 0, g_stream>>>(
          ngl, nrl, nblk, d_grid2g, d_gvec_soa, d_psi_blk, (cuDoubleComplex *)d_grid3d);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_INVERSE));
      kernel_accum_tau3<<<grid_r_tau.x, tau_threads, 0, g_stream>>>(
          nrl, nblk, ib0, (const double *)d_occ,
          (const cuDoubleComplex *)d_grid3d, (double *)d_tau);
    }

    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_tau, d_tau, (size_t)nrl * sizeof(double),
                                      cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  } else if (mode == 1) {
    /* WAVES_TAUHPSI: fused 3-direction fill -> FFT -> Vtau -> FFT -> div gather */
    const double *d_vtau = pot_cache_get(g_vtau_cache, vtau, (size_t)nrl);
    void *d_htau = arena_get(SLOT_Z, psi_bytes);
    double neg_half_scale = -0.5 / (double)nrl;

    for (int ib0 = 0; ib0 < nbh; ib0 += nfft_blk_bands) {
      int nblk = nbh - ib0;
      if (nblk > nfft_blk_bands) nblk = nfft_blk_bands;
      const cuDoubleComplex *d_psi_blk = ((const cuDoubleComplex *)d_psi) + (size_t)ib0 * (size_t)ngl;
      cuDoubleComplex *d_htau_blk = ((cuDoubleComplex *)d_htau) + (size_t)ib0 * (size_t)ngl;
      int nblk_fft = 3 * nblk;
      dim3 grid_fill_g3((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)nblk);
      dim3 grid_g((unsigned)block_grid_1d((size_t)ngl, threads), (unsigned)nblk);
      dim3 grid_r3((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)nblk_fft);
      cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, nblk_fft);

      kernel_fill_grad3_grid3d<<<grid_fill_g3, threads, 0, g_stream>>>(
          ngl, nrl, nblk, d_grid2g, d_gvec_soa, d_psi_blk, (cuDoubleComplex *)d_grid3d);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_INVERSE));
      kernel_vpsi_mul_ndim1<<<grid_r3, threads, 0, g_stream>>>(
          nrl, nblk_fft, d_vtau, (cuDoubleComplex *)d_grid3d);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_FORWARD));
      kernel_gather_div3_htaupsi<<<grid_g, threads, 0, g_stream>>>(
          ngl, nrl, nblk, neg_half_scale, d_idx3d, d_gvec_soa,
          (const cuDoubleComplex *)d_grid3d, d_htau_blk);
    }
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_htaupsi, d_htau, psi_bytes,
                                      cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    psi_cache_invalidate_ptr(h_htaupsi);
  } else {
    /* WAVES_TAUSTRESS_KPT (mode == 2): returns raw unscaled S6(0..5) in h_tau[0..5] */
    const double *d_vtau = pot_cache_get(g_vtau_cache, vtau, (size_t)nrl);
    void *d_occ = arena_get(SLOT_OCC, (size_t)nb * sizeof(double));
    void *d_stress = arena_get(SLOT_RHO, 6 * sizeof(double));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_occ, occ, (size_t)nb * sizeof(double),
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemsetAsync(d_stress, 0, 6 * sizeof(double), g_stream));

    int sch = compute_reduce_chunks((size_t)nrl, 1);
    for (int ib0 = 0; ib0 < nbh; ib0 += nfft_blk_bands) {
      int nblk = nbh - ib0;
      if (nblk > nfft_blk_bands) nblk = nfft_blk_bands;
      int any_occ = 0;
      for (int k = 0; k < nblk; ++k) {
        if (ib0 + k < nb && occ[ib0 + k] != 0.0) { any_occ = 1; break; }
      }
      if (!any_occ) continue;

      const cuDoubleComplex *d_psi_blk = ((const cuDoubleComplex *)d_psi) + (size_t)ib0 * (size_t)ngl;
      int nblk_fft = 3 * nblk;
      dim3 grid_fill_g3((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)nblk);
      cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, nblk_fft);

      kernel_fill_grad3_grid3d<<<grid_fill_g3, threads, 0, g_stream>>>(
          ngl, nrl, nblk, d_grid2g, d_gvec_soa, d_psi_blk, (cuDoubleComplex *)d_grid3d);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_INVERSE));
      kernel_accum_taustress<<<(unsigned)sch, threads, 0, g_stream>>>(
          nrl, nblk, ib0, (const double *)d_occ, d_vtau,
          (const cuDoubleComplex *)d_grid3d, (double *)d_stress);
    }

    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_tau, d_stress, 6 * sizeof(double),
                                      cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  }
  if (done_out) *done_out = 1;
}

void vespaw_gpu_set_real_wf(int is_real) {
  g_real_wf = (is_real != 0) ? 1 : 0;
}

int vespaw_gpu_will_offload_proj(int ngl, int ndim, int nb, int npro) {
  if (!g_gpu_enabled || ngl <= 0 || ndim <= 0 || nb <= 0 || npro <= 0) return 0;
  if ((size_t)ngl * (size_t)npro < g_min_procache_elems) return 0;
  if ((size_t)ngl * (size_t)npro * (size_t)ndim * (size_t)nb < g_min_gemm_ops) return 0;
  return 1;
}

void vespaw_gpu_procache_select(const char *gset_id, int id_len, int nat,
                                int ngl, int npro, const double *r, int *hit_out) {
  if (!g_gpu_enabled || ngl <= 0 || npro <= 0 ||
      (size_t)ngl * (size_t)npro < g_min_procache_elems) {
    g_procache_active_slot = -1;
    if (hit_out) *hit_out = 0;
    return;
  }
  char id_norm[32];
  normalize_gset_id(gset_id, id_len, id_norm);
  size_t r_bytes = (size_t)nat * 3 * sizeof(double);
  uint64_t r_hash = (r && r_bytes > 0) ? fnv1a_hash(r, r_bytes) : 0ULL;
  int slot = procache_find_exact(id_norm, nat, ngl, npro, r, r_hash);
  if (slot >= 0) {
    ++g_procache_hits;
    g_procache_active_slot = slot;
    if (hit_out) *hit_out = 1;
  } else {
    g_procache_active_slot = -1;
    if (hit_out) *hit_out = 0;
  }
}

void vespaw_gpu_procache_upload(const char *gset_id, int id_len, int nat,
                                int ngl, int npro, const double *r,
                                const void *h_procache) {
  if (!g_gpu_enabled || ngl <= 0 || npro <= 0 ||
      (size_t)ngl * (size_t)npro < g_min_procache_elems) {
    g_procache_active_slot = -1;
    return;
  }
  int exact = 0;
  int slot = procache_find_or_alloc(gset_id, id_len, nat, ngl, npro, r, &exact);
  if (exact) {
    ++g_procache_hits;
    g_procache_active_slot = slot;
    return;
  }
  ++g_procache_misses;
  ProCacheEntry &e = g_procache_lru[slot];
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(e.d_pro, h_procache, e.bytes,
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  g_procache_active_slot = slot;
}

void vespaw_gpu_invalidate_gset(void) {
  if (!g_gpu_enabled) return;
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  clear_all_gset_cache();
  clear_all_procache();
  clear_pot_cache(g_pot_cache);
  clear_pot_cache(g_vtau_cache);
  clear_hartree_cache();
  psi_cache_sync_all_dirty();
  invalidate_psi_cache();
}

void vespaw_gpu_psi_cache_invalidate(void) {
  if (!g_gpu_enabled) return;
  invalidate_psi_cache();
}

void vespaw_gpu_psi_sync_host(void) {
  if (!g_gpu_enabled) return;
  psi_cache_sync_all_dirty();
}

void vespaw_gpu_projections(int ngl, int ndim, int nb, int npro,
                            int tsuper, int ngamma, double gweight1,
                            const void *h_psi, void *h_propsi, int *done_out) {
  if (!g_gpu_enabled || g_procache_active_slot < 0 ||
      g_procache_active_slot >= PRO_CACHE_MAX_SLOTS) {
    if (done_out) *done_out = 0;
    return;
  }
  ProCacheEntry &pe = g_procache_lru[g_procache_active_slot];
  if (!pe.valid || !pe.d_pro || pe.ngl != ngl || pe.npro != npro ||
      ngl <= 0 || nb <= 0 || npro <= 0 ||
      (size_t)ngl * (size_t)npro * (size_t)ndim * (size_t)nb < g_min_gemm_ops) {
    if (done_out) *done_out = 0;
    return;
  }
  pe.last_used = ++g_procache_clock;
  const cuDoubleComplex *d_pro = (const cuDoubleComplex *)pe.d_pro;

  int nb_eff = ndim * nb;
  size_t psi_bytes = (size_t)ngl * (size_t)nb_eff * sizeof(cuDoubleComplex);
  size_t out_bytes = (size_t)npro * (size_t)nb_eff * sizeof(cuDoubleComplex);
  const void *d_psi = psi_cache_put_host(h_psi, psi_bytes);
  if (!d_psi) {
    void *d_tmp = arena_get(SLOT_X, psi_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_psi, psi_bytes, cudaMemcpyHostToDevice, g_stream));
    d_psi = d_tmp;
  }
  void *d_tmp1 = arena_get(SLOT_PRO_TMP1, out_bytes);
  void *d_tmp2 = arena_get(SLOT_PRO_TMP2, out_bytes);

  dim3 blk(16, 16);
  dim3 grd1((unsigned)((npro + 15) / 16), (unsigned)((nb_eff + 15) / 16));
  if (g_real_wf && ndim == 1) {
    double alpha_r = tsuper ? 1.0 : gweight1;
    double zero_r = 0.0;
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
                                    npro, nb_eff, 2 * ngl,
                                    &alpha_r,
                                    (const double *)d_pro, 2 * ngl,
                                    (const double *)d_psi, 2 * ngl,
                                    &zero_r,
                                    (double *)d_tmp1, npro));
    if (tsuper) {
      kernel_adjust_tsuper_r8<<<grd1, blk, 0, g_stream>>>(
          npro, nb_eff, ngl, 1, ngamma, gweight1,
          d_pro, (const cuDoubleComplex *)d_psi, (double *)d_tmp1);
    }
    kernel_transpose_r8_to_c8<<<grd1, blk, 0, g_stream>>>(
        npro, nb_eff, (const double *)d_tmp1, (cuDoubleComplex *)d_tmp2);
    ++g_real_gemm_calls;
  } else {
    cuDoubleComplex alpha = make_cuDoubleComplex(tsuper ? 1.0 : gweight1, 0.0);
    cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_C, CUBLAS_OP_N,
                                    npro, nb_eff, ngl,
                                    &alpha,
                                    d_pro, ngl,
                                    (const cuDoubleComplex *)d_psi, ngl,
                                    &zero,
                                    (cuDoubleComplex *)d_tmp1, npro));

    if (tsuper) {
      kernel_adjust_tsuper_gweight<<<grd1, blk, 0, g_stream>>>(
          npro, nb_eff, ngl, 1, tsuper, ngamma, gweight1,
          d_pro,
          (const cuDoubleComplex *)d_psi,
          (cuDoubleComplex *)d_tmp1);
    }

    kernel_transpose_c8<<<grd1, blk, 0, g_stream>>>(
        npro, nb_eff, (const cuDoubleComplex *)d_tmp1, (cuDoubleComplex *)d_tmp2);
  }

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_propsi, d_tmp2, out_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (done_out) *done_out = 1;
}

void vespaw_gpu_addpro(int ngl, int ndim, int nb, int npro,
                       const void *h_propsi, void *h_psi, int *done_out) {
  if (!g_gpu_enabled || g_procache_active_slot < 0 ||
      g_procache_active_slot >= PRO_CACHE_MAX_SLOTS) {
    if (done_out) *done_out = 0;
    return;
  }
  ProCacheEntry &pe = g_procache_lru[g_procache_active_slot];
  if (!pe.valid || !pe.d_pro || pe.ngl != ngl || pe.npro != npro ||
      ngl <= 0 || nb <= 0 || npro <= 0 ||
      (size_t)ngl * (size_t)npro * (size_t)ndim * (size_t)nb < g_min_gemm_ops) {
    if (done_out) *done_out = 0;
    return;
  }
  pe.last_used = ++g_procache_clock;
  const cuDoubleComplex *d_pro = (const cuDoubleComplex *)pe.d_pro;

  int nb_eff = ndim * nb;
  size_t psi_bytes = (size_t)ngl * (size_t)nb_eff * sizeof(cuDoubleComplex);
  const void *d_psi_hit = psi_cache_lookup(h_psi, psi_bytes);
  PsiCacheEntry *ps = psi_cache_acquire(h_psi, psi_bytes);
  void *d_psi = nullptr;
  if (ps) {
    d_psi = ps->d_buf;
    if (!d_psi_hit) {
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_psi, h_psi, psi_bytes, cudaMemcpyHostToDevice, g_stream));
    }
  } else {
    d_psi = arena_get(SLOT_X, psi_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_psi, h_psi, psi_bytes, cudaMemcpyHostToDevice, g_stream));
  }

  if (is_matrix_real_c8((const cuDoubleComplex *)h_propsi, (size_t)nb_eff * (size_t)npro)) {
    size_t propsi_r_bytes = (size_t)nb_eff * (size_t)npro * sizeof(double);
    double *h_pin = (double *)pinned_get(propsi_r_bytes);
    pack_real_c8_to_r8((const cuDoubleComplex *)h_propsi, h_pin, (size_t)nb_eff * (size_t)npro);
    void *d_propsi_r = arena_get(SLOT_PRO_TMP1, propsi_r_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_propsi_r, h_pin, propsi_r_bytes, cudaMemcpyHostToDevice, g_stream));
    double one_r = 1.0;
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_T,
                                    2 * ngl, nb_eff, npro,
                                    &one_r,
                                    (const double *)d_pro, 2 * ngl,
                                    (const double *)d_propsi_r, nb_eff,
                                    &one_r,
                                    (double *)d_psi, 2 * ngl));
    ++g_real_gemm_calls;
  } else {
    size_t propsi_bytes = (size_t)nb_eff * (size_t)npro * sizeof(cuDoubleComplex);
    void *d_propsi = arena_get(SLOT_PRO_TMP1, propsi_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_propsi, h_propsi, propsi_bytes, cudaMemcpyHostToDevice, g_stream));

    cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_T,
                                    ngl, nb_eff, npro,
                                    &one,
                                    d_pro, ngl,
                                    (const cuDoubleComplex *)d_propsi, nb_eff,
                                    &one,
                                    (cuDoubleComplex *)d_psi, ngl));
  }

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_psi, d_psi, psi_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (ps) {
    ps->h_ptr = h_psi;
    ps->bytes = psi_bytes;
    ps->hash = psi_sample_hash(h_psi, psi_bytes);
    ps->dirty = 0;
    ps->last_used = ++g_psi_cache_clock;
    ps->valid = 1;
  } else {
    psi_cache_invalidate_ptr(h_psi);
  }
  if (done_out) *done_out = 1;
}

void vespaw_gpu_addpro_pair(int ngl, int ndim, int nb, int npro,
                            const void *h_hproj, const void *h_oproj,
                            void *h_hpsi, void *h_opsi, int *done_out) {
  if (!g_gpu_enabled || g_procache_active_slot < 0 ||
      g_procache_active_slot >= PRO_CACHE_MAX_SLOTS) {
    if (done_out) *done_out = 0;
    return;
  }
  ProCacheEntry &pe = g_procache_lru[g_procache_active_slot];
  if (!pe.valid || !pe.d_pro || pe.ngl != ngl || pe.npro != npro ||
      ngl <= 0 || nb <= 0 || npro <= 0 ||
      (size_t)ngl * (size_t)npro * (size_t)ndim * (size_t)(2 * nb) < g_min_gemm_ops) {
    if (done_out) *done_out = 0;
    return;
  }
  pe.last_used = ++g_procache_clock;
  const cuDoubleComplex *d_pro = (const cuDoubleComplex *)pe.d_pro;

  int nb_eff = ndim * nb;
  size_t psi_bytes = (size_t)ngl * (size_t)nb_eff * sizeof(cuDoubleComplex);
  const void *d_h_hit = psi_cache_lookup(h_hpsi, psi_bytes);
  const void *d_o_hit = psi_cache_lookup(h_opsi, psi_bytes);
  char *d_ho = (char *)arena_get(SLOT_X, 2 * psi_bytes);
  if (d_h_hit) {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_ho, d_h_hit, psi_bytes, cudaMemcpyDeviceToDevice, g_stream));
  } else {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_ho, h_hpsi, psi_bytes, cudaMemcpyHostToDevice, g_stream));
  }
  if (d_o_hit) {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_ho + psi_bytes, d_o_hit, psi_bytes, cudaMemcpyDeviceToDevice, g_stream));
  } else {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_ho + psi_bytes, h_opsi, psi_bytes, cudaMemcpyHostToDevice, g_stream));
  }

  size_t proj_elems = (size_t)nb_eff * (size_t)npro;
  int both_real = is_matrix_real_c8((const cuDoubleComplex *)h_hproj, proj_elems) &&
                  is_matrix_real_c8((const cuDoubleComplex *)h_oproj, proj_elems);

  if (both_real) {
    size_t pair_bytes = 2ULL * proj_elems * sizeof(double);
    double *h_pin = (double *)pinned_get(pair_bytes);
    pack_real_pair_c8_to_r8(nb_eff, npro,
                            (const cuDoubleComplex *)h_hproj,
                            (const cuDoubleComplex *)h_oproj, h_pin);
    void *d_pair = arena_get(SLOT_PRO_TMP1, pair_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_pair, h_pin, pair_bytes, cudaMemcpyHostToDevice, g_stream));
    double one_r = 1.0;
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_T,
                                    2 * ngl, 2 * nb_eff, npro,
                                    &one_r,
                                    (const double *)d_pro, 2 * ngl,
                                    (const double *)d_pair, 2 * nb_eff,
                                    &one_r,
                                    (double *)d_ho, 2 * ngl));
    ++g_real_gemm_calls;
  } else {
    size_t pair_bytes = 2ULL * proj_elems * sizeof(cuDoubleComplex);
    cuDoubleComplex *h_pin = (cuDoubleComplex *)pinned_get(pair_bytes);
    pack_complex_pair_c8(nb_eff, npro,
                         (const cuDoubleComplex *)h_hproj,
                         (const cuDoubleComplex *)h_oproj, h_pin);
    void *d_pair = arena_get(SLOT_PRO_TMP1, pair_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_pair, h_pin, pair_bytes, cudaMemcpyHostToDevice, g_stream));
    cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_T,
                                    ngl, 2 * nb_eff, npro,
                                    &one,
                                    d_pro, ngl,
                                    (const cuDoubleComplex *)d_pair, 2 * nb_eff,
                                    &one,
                                    (cuDoubleComplex *)d_ho, ngl));
  }

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_hpsi, d_ho, psi_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_opsi, d_ho + psi_bytes, psi_bytes, cudaMemcpyDeviceToHost, g_stream));
  PsiCacheEntry *ps_h = psi_cache_acquire(h_hpsi, psi_bytes);
  if (ps_h) {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(ps_h->d_buf, d_ho, psi_bytes, cudaMemcpyDeviceToDevice, g_stream));
  }
  PsiCacheEntry *ps_o = (h_opsi != h_hpsi) ? psi_cache_acquire(h_opsi, psi_bytes) : nullptr;
  if (ps_o) {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(ps_o->d_buf, d_ho + psi_bytes, psi_bytes, cudaMemcpyDeviceToDevice, g_stream));
  }
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (ps_h) {
    ps_h->h_ptr = h_hpsi;
    ps_h->bytes = psi_bytes;
    ps_h->hash = psi_sample_hash(h_hpsi, psi_bytes);
    ps_h->dirty = 0;
    ps_h->last_used = ++g_psi_cache_clock;
    ps_h->valid = 1;
  } else {
    psi_cache_invalidate_ptr(h_hpsi);
  }
  if (h_opsi != h_hpsi) {
    if (ps_o) {
      ps_o->h_ptr = h_opsi;
      ps_o->bytes = psi_bytes;
      ps_o->hash = psi_sample_hash(h_opsi, psi_bytes);
      ps_o->dirty = 0;
      ps_o->last_used = ++g_psi_cache_clock;
      ps_o->valid = 1;
    } else {
      psi_cache_invalidate_ptr(h_opsi);
    }
  }
  ++g_addpro_pair_calls;
  if (done_out) *done_out = 1;
}

void vespaw_gpu_scalarproduct(int is_hermitian, int ngl, int ndim,
                              int n1, const void *h_f1,
                              int n2, const void *h_f2,
                              int tsuper, int ngamma, double gweight1,
                              void *h_prod, int *done_out) {
  if (!g_gpu_enabled || ngl <= 0 || ndim <= 0 || n1 <= 0 || n2 <= 0) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t work_est = (size_t)ngl * (size_t)ndim * (size_t)n1 * (size_t)n2;
  if (work_est < g_min_gemm_ops) {
    if (done_out) *done_out = 0;
    return;
  }

  int ng = ngl * ndim;
  size_t f1_bytes = (size_t)ng * (size_t)n1 * sizeof(cuDoubleComplex);
  size_t f2_bytes = (size_t)ng * (size_t)n2 * sizeof(cuDoubleComplex);
  size_t prod_bytes = (size_t)n1 * (size_t)n2 * sizeof(cuDoubleComplex);

  const void *d_f1 = psi_cache_put_host(h_f1, f1_bytes);
  if (!d_f1) {
    void *d_tmp = arena_get(SLOT_X, f1_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_f1, f1_bytes, cudaMemcpyHostToDevice, g_stream));
    d_f1 = d_tmp;
  }
  const void *d_f2;
  if (is_hermitian || (h_f2 == h_f1 && f2_bytes == f1_bytes)) {
    d_f2 = d_f1;
  } else {
    d_f2 = psi_cache_put_host(h_f2, f2_bytes);
    if (!d_f2) {
      void *d_tmp = arena_get(SLOT_Y, f2_bytes);
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_f2, f2_bytes, cudaMemcpyHostToDevice, g_stream));
      d_f2 = d_tmp;
    }
  }
  void *d_prod = arena_get(SLOT_Z, prod_bytes);

  dim3 blk(16, 16);
  dim3 grd((unsigned)((n1 + 15) / 16), (unsigned)((n2 + 15) / 16));

  if (g_real_wf && ndim == 1) {
    void *d_prod_r = arena_get(SLOT_PRO_TMP1, (size_t)n1 * (size_t)n2 * sizeof(double));
    double alpha_r = tsuper ? 1.0 : gweight1;
    double zero_r = 0.0;
    if (is_hermitian && n1 == n2) {
      VESPAW_CUBLAS_CHECK(cublasDsyrk(g_cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T,
                                      n1, 2 * ng,
                                      &alpha_r,
                                      (const double *)d_f1, 2 * ng,
                                      &zero_r,
                                      (double *)d_prod_r, n1));
      if (tsuper) {
        if (n1 > 1) {
          kernel_mirror_upper_r8<<<grd, blk, 0, g_stream>>>(n1, (double *)d_prod_r);
        }
        kernel_adjust_tsuper_r8<<<grd, blk, 0, g_stream>>>(
            n1, n2, ngl, ndim, ngamma, gweight1,
            (const cuDoubleComplex *)d_f1,
            (const cuDoubleComplex *)d_f2,
            (double *)d_prod_r);
        size_t ntot_mat = (size_t)n1 * (size_t)n2;
        kernel_r8_to_c8<<<(unsigned)block_grid_1d(ntot_mat, 256), 256, 0, g_stream>>>(
            ntot_mat, (const double *)d_prod_r, (cuDoubleComplex *)d_prod);
      } else {
        kernel_mirror_upper_r8_to_c8<<<grd, blk, 0, g_stream>>>(
            n1, (const double *)d_prod_r, (cuDoubleComplex *)d_prod);
      }
    } else {
      VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
                                      n1, n2, 2 * ng,
                                      &alpha_r,
                                      (const double *)d_f1, 2 * ng,
                                      (const double *)d_f2, 2 * ng,
                                      &zero_r,
                                      (double *)d_prod_r, n1));
      if (tsuper) {
        kernel_adjust_tsuper_r8<<<grd, blk, 0, g_stream>>>(
            n1, n2, ngl, ndim, ngamma, gweight1,
            (const cuDoubleComplex *)d_f1,
            (const cuDoubleComplex *)d_f2,
            (double *)d_prod_r);
      }
      size_t ntot_mat = (size_t)n1 * (size_t)n2;
      kernel_r8_to_c8<<<(unsigned)block_grid_1d(ntot_mat, 256), 256, 0, g_stream>>>(
          ntot_mat, (const double *)d_prod_r, (cuDoubleComplex *)d_prod);
    }
    ++g_real_gemm_calls;
  } else {
    if (is_hermitian && n1 == n2) {
      double alpha_r = tsuper ? 1.0 : gweight1;
      double beta_r = 0.0;
      VESPAW_CUBLAS_CHECK(cublasZherk(g_cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_C,
                                      n1, ng,
                                      &alpha_r,
                                      (const cuDoubleComplex *)d_f1, ng,
                                      &beta_r,
                                      (cuDoubleComplex *)d_prod, n1));
      if (n1 > 1) {
        kernel_mirror_upper_to_lower_c8<<<grd, blk, 0, g_stream>>>(
            n1, (cuDoubleComplex *)d_prod);
      }
    } else {
      cuDoubleComplex alpha = make_cuDoubleComplex(tsuper ? 1.0 : gweight1, 0.0);
      cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);
      VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_C, CUBLAS_OP_N,
                                      n1, n2, ng,
                                      &alpha,
                                      (const cuDoubleComplex *)d_f1, ng,
                                      (const cuDoubleComplex *)d_f2, ng,
                                      &zero,
                                      (cuDoubleComplex *)d_prod, n1));
    }

    if (tsuper) {
      kernel_adjust_tsuper_gweight<<<grd, blk, 0, g_stream>>>(
          n1, n2, ngl, ndim, tsuper, ngamma, gweight1,
          (const cuDoubleComplex *)d_f1,
          (const cuDoubleComplex *)d_f2,
          (cuDoubleComplex *)d_prod);
    }
  }

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_prod, d_prod, prod_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (done_out) *done_out = 1;
}

__global__ void kernel_gather_minusg_c8(int ngl, int ndim, int n2_chunk,
                                        const int *__restrict__ minusg,
                                        const cuDoubleComplex *__restrict__ f2,
                                        cuDoubleComplex *__restrict__ f2m) {
  size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  size_t ng = (size_t)ngl * (size_t)ndim;
  size_t tot = ng * (size_t)n2_chunk;
  if (idx >= tot) return;
  size_t i2 = idx / ng;
  size_t rem = idx - i2 * ng;
  int idim = (int)(rem / (size_t)ngl);
  int ig = (int)(rem - (size_t)idim * (size_t)ngl);
  int src_ig = minusg[ig] - 1;
  if (src_ig < 0 || src_ig >= ngl) {
    f2m[idx] = make_cuDoubleComplex(0.0, 0.0);
    return;
  }
  size_t src = ((size_t)i2 * (size_t)ndim + (size_t)idim) * (size_t)ngl + (size_t)src_ig;
  f2m[idx] = f2[src];
}

void vespaw_gpu_scalarproduct_minus(int ngl, int ndim,
                                    int n1, const void *h_f1,
                                    int n2, const void *h_f2,
                                    const int *h_minusg, double gweight1,
                                    void *h_prod, int *done_out) {
  if (!g_gpu_enabled || ngl <= 0 || ndim <= 0 || n1 <= 0 || n2 <= 0 || !h_minusg) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t work_est = (size_t)ngl * (size_t)ndim * (size_t)n1 * (size_t)n2;
  if (work_est < g_min_gemm_ops) {
    if (done_out) *done_out = 0;
    return;
  }

  int ng = ngl * ndim;
  size_t col_bytes = (size_t)ng * sizeof(cuDoubleComplex);
  size_t f1_bytes = col_bytes * (size_t)n1;
  size_t f2_bytes = col_bytes * (size_t)n2;
  size_t prod_bytes = (size_t)n1 * (size_t)n2 * sizeof(cuDoubleComplex);
  size_t mg_bytes = (size_t)ngl * sizeof(int);

  const void *d_f1 = psi_cache_put_host(h_f1, f1_bytes);
  if (!d_f1) {
    void *d_tmp = arena_get(SLOT_X, f1_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_f1, f1_bytes, cudaMemcpyHostToDevice, g_stream));
    d_f1 = d_tmp;
  }
  const void *d_f2;
  if (h_f2 == h_f1 && f2_bytes == f1_bytes) {
    d_f2 = d_f1;
  } else {
    d_f2 = psi_cache_put_host(h_f2, f2_bytes);
    if (!d_f2) {
      void *d_tmp = arena_get(SLOT_Y, f2_bytes);
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_f2, f2_bytes, cudaMemcpyHostToDevice, g_stream));
      d_f2 = d_tmp;
    }
  }

  int *h_mg_pin = (int *)pinned_get(mg_bytes);
  memcpy(h_mg_pin, h_minusg, mg_bytes);
  int *d_minusg = (int *)arena_get(SLOT_PRO_TMP2, mg_bytes);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_minusg, h_mg_pin, mg_bytes, cudaMemcpyHostToDevice, g_stream));

  const size_t max_tile_bytes = (size_t)64 * 1024 * 1024;
  int tile_n2 = (int)(max_tile_bytes / col_bytes);
  if (tile_n2 < 1) tile_n2 = 1;
  if (tile_n2 > n2) tile_n2 = n2;
  cuDoubleComplex *d_f2m = (cuDoubleComplex *)arena_get(SLOT_PRO_TMP1, col_bytes * (size_t)tile_n2);
  cuDoubleComplex *d_prod = (cuDoubleComplex *)arena_get(SLOT_Z, prod_bytes);

  cuDoubleComplex alpha = make_cuDoubleComplex(gweight1, 0.0);
  cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);

  for (int i2_0 = 0; i2_0 < n2; i2_0 += tile_n2) {
    int cur = n2 - i2_0;
    if (cur > tile_n2) cur = tile_n2;
    size_t tot = (size_t)ng * (size_t)cur;
    const cuDoubleComplex *d_f2_src = (const cuDoubleComplex *)d_f2 + (size_t)i2_0 * (size_t)ng;
    kernel_gather_minusg_c8<<<(unsigned)block_grid_1d(tot, 256), 256, 0, g_stream>>>(
        ngl, ndim, cur, d_minusg, d_f2_src, d_f2m);
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
                                    n1, cur, ng,
                                    &alpha,
                                    (const cuDoubleComplex *)d_f1, ng,
                                    d_f2m, ng,
                                    &zero,
                                    d_prod + (size_t)i2_0 * (size_t)n1, n1));
  }

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_prod, d_prod, prod_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (done_out) *done_out = 1;
}

__global__ void kernel_gather_minusg_conj_c8(int ngl, int ndim, int n_chunk,
                                             const int *__restrict__ minusg,
                                             const cuDoubleComplex *__restrict__ f_in,
                                             cuDoubleComplex *__restrict__ f_out) {
  size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  size_t ng = (size_t)ngl * (size_t)ndim;
  size_t tot = ng * (size_t)n_chunk;
  if (idx >= tot) return;
  size_t ic = idx / ng;
  size_t rem = idx - ic * ng;
  int idim = (int)(rem / (size_t)ngl);
  int ig = (int)(rem - (size_t)idim * (size_t)ngl);
  int src_ig = minusg[ig] - 1;
  if (src_ig < 0 || src_ig >= ngl) {
    f_out[idx] = make_cuDoubleComplex(0.0, 0.0);
    return;
  }
  size_t src = ((size_t)ic * (size_t)ndim + (size_t)idim) * (size_t)ngl + (size_t)src_ig;
  f_out[idx] = cuConj(f_in[src]);
}

void vespaw_gpu_addproduct_tinv(int ngl, int ndim, int nbh,
                                void *h_psi, const void *h_x1,
                                const void *h_x2, const int *h_minusg,
                                int *done_out) {
  if (!g_gpu_enabled || ngl <= 0 || ndim <= 0 || nbh <= 0 || !h_psi || !h_x1) {
    if (done_out) *done_out = 0;
    return;
  }
  if (h_x2 && !h_minusg) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t work_est = (size_t)ngl * (size_t)ndim * (size_t)nbh * (size_t)nbh;
  if (work_est < g_min_gemm_ops) {
    if (done_out) *done_out = 0;
    return;
  }

  int ng = ngl * ndim;
  size_t col_bytes = (size_t)ng * sizeof(cuDoubleComplex);
  size_t psi_bytes = col_bytes * (size_t)nbh;
  size_t mat_bytes = (size_t)nbh * (size_t)nbh * sizeof(cuDoubleComplex);
  size_t mg_bytes = h_x2 ? ((size_t)ngl * sizeof(int)) : 0;

  const void *d_in = psi_cache_put_host(h_psi, psi_bytes);
  if (!d_in) {
    void *d_tmp = arena_get(SLOT_X, psi_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_psi, psi_bytes,
                                      cudaMemcpyHostToDevice, g_stream));
    d_in = d_tmp;
  }
  void *d_out = arena_get(SLOT_Y, psi_bytes);

  /* Pack x1+I, optional x2, and optional minusg into a single pinned buffer
     before issuing async H2D transfers to avoid any pinned-buffer overwrite. */
  size_t mats_bytes = h_x2 ? (2 * mat_bytes) : mat_bytes;
  size_t total_pin = mats_bytes + mg_bytes;
  uint8_t *pin = (uint8_t *)pinned_get(total_pin);
  cuDoubleComplex *h_x1p = (cuDoubleComplex *)pin;
  memcpy(h_x1p, h_x1, mat_bytes);
  for (int i = 0; i < nbh; ++i) {
    cuDoubleComplex &diag = h_x1p[(size_t)i * (size_t)nbh + (size_t)i];
    diag.x += 1.0;
  }
  if (h_x2) {
    memcpy(pin + mat_bytes, h_x2, mat_bytes);
    memcpy(pin + 2 * mat_bytes, h_minusg, mg_bytes);
  }

  uint8_t *d_mats = (uint8_t *)arena_get(SLOT_Z, mats_bytes);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_mats, pin, mats_bytes,
                                    cudaMemcpyHostToDevice, g_stream));
  int *d_minusg = nullptr;
  if (h_x2) {
    d_minusg = (int *)arena_get(SLOT_PRO_TMP2, mg_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_minusg, pin + 2 * mat_bytes, mg_bytes,
                                      cudaMemcpyHostToDevice, g_stream));
  }

  const cuDoubleComplex *d_x1 = (const cuDoubleComplex *)d_mats;
  cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
  cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);

  VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                  ng, nbh, nbh,
                                  &one,
                                  (const cuDoubleComplex *)d_in, ng,
                                  d_x1, nbh,
                                  &zero,
                                  (cuDoubleComplex *)d_out, ng));

  if (h_x2) {
    const cuDoubleComplex *d_x2 = (const cuDoubleComplex *)(d_mats + mat_bytes);
    const size_t max_tile_bytes = (size_t)64 * 1024 * 1024;
    int tile_k = (int)(max_tile_bytes / col_bytes);
    if (tile_k < 1) tile_k = 1;
    if (tile_k > nbh) tile_k = nbh;
    cuDoubleComplex *d_f2m = (cuDoubleComplex *)arena_get(SLOT_PRO_TMP1,
                                                          col_bytes * (size_t)tile_k);
    for (int k0 = 0; k0 < nbh; k0 += tile_k) {
      int cur_k = nbh - k0;
      if (cur_k > tile_k) cur_k = tile_k;
      size_t tot = (size_t)ng * (size_t)cur_k;
      const cuDoubleComplex *d_src = (const cuDoubleComplex *)d_in + (size_t)k0 * (size_t)ng;
      kernel_gather_minusg_conj_c8<<<(unsigned)block_grid_1d(tot, 256), 256, 0, g_stream>>>(
          ngl, ndim, cur_k, d_minusg, d_src, d_f2m);
      VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                      ng, nbh, cur_k,
                                      &one,
                                      d_f2m, ng,
                                      d_x2 + k0, nbh,
                                      &one,
                                      (cuDoubleComplex *)d_out, ng));
    }
  }

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_psi, d_out, psi_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  PsiCacheEntry *ps = psi_cache_acquire(h_psi, psi_bytes);
  if (ps) {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(ps->d_buf, d_out, psi_bytes,
                                      cudaMemcpyDeviceToDevice, g_stream));
  }
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (ps) {
    ps->h_ptr = h_psi;
    ps->bytes = psi_bytes;
    ps->hash = psi_sample_hash(h_psi, psi_bytes);
    ps->dirty = 0;
    ps->last_used = ++g_psi_cache_clock;
    ps->valid = 1;
  }
  if (done_out) *done_out = 1;
}

void vespaw_gpu_dotdiag(int ngl, int ndim, int n,
                        const void *h_f1, const void *h_f2,
                        int tsuper, int ngamma, double gweight1,
                        double *h_diag, int *done_out) {
  if (!g_gpu_enabled || ngl <= 0 || ndim <= 0 || n <= 0) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t vec_tot = (size_t)ngl * (size_t)ndim * (size_t)n;
  if (vec_tot < g_min_vec_elems) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t bytes = vec_tot * sizeof(cuDoubleComplex);
  const void *d_f1 = psi_cache_put_host(h_f1, bytes);
  if (!d_f1) {
    void *d_tmp = arena_get(SLOT_X, bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_f1, bytes, cudaMemcpyHostToDevice, g_stream));
    d_f1 = d_tmp;
  }
  const void *d_f2;
  if (h_f1 == h_f2) {
    d_f2 = d_f1;
  } else {
    d_f2 = psi_cache_put_host(h_f2, bytes);
    if (!d_f2) {
      void *d_tmp = arena_get(SLOT_Y, bytes);
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_f2, bytes, cudaMemcpyHostToDevice, g_stream));
      d_f2 = d_tmp;
    }
  }
  void *d_diag = arena_get(SLOT_RHO, (size_t)n * sizeof(double));

  VESPAW_CUDA_CHECK(cudaMemsetAsync(d_diag, 0, (size_t)n * sizeof(double), g_stream));
  int dch = compute_reduce_chunks((size_t)ngl * (size_t)ndim, n);
  kernel_dotdiag_c8<<<dim3((unsigned)dch, (unsigned)n), 256, 0, g_stream>>>(
      ngl, ndim, n, tsuper, ngamma, gweight1,
      (const cuDoubleComplex *)d_f1,
      (const cuDoubleComplex *)d_f2,
      (double *)d_diag);

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_diag, d_diag, (size_t)n * sizeof(double),
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (done_out) *done_out = 1;
}

void vespaw_gpu_zgemm(int transa, int transb, int m, int n, int k,
                      const void *alpha, const void *h_a, int lda,
                      const void *h_b, int ldb, const void *beta,
                      void *h_c, int ldc, int *done_out) {
  if (!g_gpu_enabled || m <= 0 || n <= 0 || k <= 0 ||
      (size_t)m * (size_t)n * (size_t)k < g_min_gemm_ops) {
    if (done_out) *done_out = 0;
    return;
  }

  auto map_op = [](int t) -> cublasOperation_t {
    if (t == 1) return CUBLAS_OP_T;
    if (t == 2) return CUBLAS_OP_C;
    return CUBLAS_OP_N;
  };
  int a_rows = (transa == 0) ? m : k;
  int a_cols = (transa == 0) ? k : m;
  int b_rows = (transb == 0) ? k : n;
  int b_cols = (transb == 0) ? n : k;
  if (lda != a_rows || ldb != b_rows || ldc != m) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t a_bytes = (size_t)lda * (size_t)a_cols * sizeof(cuDoubleComplex);
  size_t c_bytes = (size_t)ldc * (size_t)n * sizeof(cuDoubleComplex);

  const cuDoubleComplex *a_val = (const cuDoubleComplex *)alpha;
  const cuDoubleComplex *b_val = (const cuDoubleComplex *)beta;
  int use_real_b = (transa == 0 && ldb == b_rows &&
                    cuCimag(*a_val) == 0.0 && cuCimag(*b_val) == 0.0 &&
                    is_matrix_real_c8((const cuDoubleComplex *)h_b, (size_t)ldb * (size_t)b_cols));

  void *d_a = arena_get(SLOT_X, a_bytes);
  void *d_c = arena_get(SLOT_Z, c_bytes);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_a, h_a, a_bytes, cudaMemcpyHostToDevice, g_stream));
  if (cuCreal(*b_val) != 0.0 || cuCimag(*b_val) != 0.0) {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_c, h_c, c_bytes, cudaMemcpyHostToDevice, g_stream));
  }

  if (use_real_b) {
    size_t b_elems = (size_t)ldb * (size_t)b_cols;
    size_t b_r_bytes = b_elems * sizeof(double);
    double *h_br = (double *)pinned_get(b_r_bytes);
    pack_real_c8_to_r8((const cuDoubleComplex *)h_b, h_br, b_elems);
    void *d_b = arena_get(SLOT_Y, b_r_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_b, h_br, b_r_bytes, cudaMemcpyHostToDevice, g_stream));
    double alpha_r = cuCreal(*a_val);
    double beta_r = cuCreal(*b_val);
    cublasOperation_t opb = (transb == 0) ? CUBLAS_OP_N : CUBLAS_OP_T;
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, opb,
                                    2 * m, n, k,
                                    &alpha_r,
                                    (const double *)d_a, 2 * lda,
                                    (const double *)d_b, ldb,
                                    &beta_r,
                                    (double *)d_c, 2 * ldc));
    ++g_real_gemm_calls;
  } else {
    size_t b_bytes = (size_t)ldb * (size_t)b_cols * sizeof(cuDoubleComplex);
    void *d_b = arena_get(SLOT_Y, b_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_b, h_b, b_bytes, cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, map_op(transa), map_op(transb),
                                    m, n, k,
                                    a_val,
                                    (const cuDoubleComplex *)d_a, lda,
                                    (const cuDoubleComplex *)d_b, ldb,
                                    b_val,
                                    (cuDoubleComplex *)d_c, ldc));
  }

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_c, d_c, c_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (done_out) *done_out = 1;
}

void vespaw_gpu_zhegvd(int n, const void *h_h, const void *h_s,
                       double *h_e, void *h_vec, int *info_out) {
  if (!g_gpu_enabled || n < g_min_eig_n) {
    if (info_out) *info_out = -999;
    return;
  }
  size_t n2 = (size_t)n * (size_t)n;
  size_t mat_bytes = n2 * sizeof(cuDoubleComplex);
  size_t eig_bytes = (size_t)n * sizeof(double);

  void *d_a = arena_get(SLOT_EIG_A, mat_bytes);
  void *d_b = arena_get(SLOT_EIG_B, mat_bytes);
  void *d_w = arena_get(SLOT_EIG_W, eig_bytes);
  void *d_info = arena_get(SLOT_EIG_INFO, sizeof(int));

  int use_real = is_matrix_real_c8((const cuDoubleComplex *)h_h, n2) &&
                 is_matrix_real_c8((const cuDoubleComplex *)h_s, n2);

  if (use_real) {
    size_t r_bytes = n2 * sizeof(double);
    double *h_pin = (double *)pinned_get(2 * r_bytes);
    pack_real_c8_to_r8((const cuDoubleComplex *)h_h, h_pin, n2);
    pack_real_c8_to_r8((const cuDoubleComplex *)h_s, h_pin + n2, n2);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_a, h_pin, r_bytes, cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_b, h_pin + n2, r_bytes, cudaMemcpyHostToDevice, g_stream));

    int lwork = 0;
    VESPAW_CUSOLVER_CHECK(cusolverDnDsygvd_bufferSize(
        g_cusolver, CUSOLVER_EIG_TYPE_1, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER,
        n, (const double *)d_a, n, (const double *)d_b, n, (const double *)d_w, &lwork));
    void *d_work = arena_get(SLOT_EIG_WORK, (size_t)lwork * sizeof(double));
    VESPAW_CUSOLVER_CHECK(cusolverDnDsygvd(
        g_cusolver, CUSOLVER_EIG_TYPE_1, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER,
        n, (double *)d_a, n, (double *)d_b, n,
        (double *)d_w, (double *)d_work, lwork, (int *)d_info));

    void *d_vec_c8 = arena_get(SLOT_Z, mat_bytes);
    kernel_r8_to_c8<<<(unsigned)block_grid_1d(n2, 256), 256, 0, g_stream>>>(
        n2, (const double *)d_a, (cuDoubleComplex *)d_vec_c8);

    int info = 0;
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(&info, d_info, sizeof(int), cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_e, d_w, eig_bytes, cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_vec, d_vec_c8, mat_bytes, cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    ++g_real_eig_calls;
    if (info_out) *info_out = info;
    return;
  }

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_a, h_h, mat_bytes, cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_b, h_s, mat_bytes, cudaMemcpyHostToDevice, g_stream));

  int lwork = 0;
  VESPAW_CUSOLVER_CHECK(cusolverDnZhegvd_bufferSize(
      g_cusolver, CUSOLVER_EIG_TYPE_1, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER,
      n, (const cuDoubleComplex *)d_a, n, (const cuDoubleComplex *)d_b, n,
      (const double *)d_w, &lwork));

  void *d_work = arena_get(SLOT_EIG_WORK, (size_t)lwork * sizeof(cuDoubleComplex));
  VESPAW_CUSOLVER_CHECK(cusolverDnZhegvd(
      g_cusolver, CUSOLVER_EIG_TYPE_1, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER,
      n, (cuDoubleComplex *)d_a, n, (cuDoubleComplex *)d_b, n,
      (double *)d_w, (cuDoubleComplex *)d_work, lwork, (int *)d_info));

  int info = 0;
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(&info, d_info, sizeof(int), cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_e, d_w, eig_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_vec, d_a, mat_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));

  if (info_out) *info_out = info;
}

void vespaw_gpu_zheevd(int n, const void *h_h, double *h_e,
                       void *h_vec, int *info_out) {
  if (!g_gpu_enabled || n < g_min_eig_n) {
    if (info_out) *info_out = -999;
    return;
  }
  size_t n2 = (size_t)n * (size_t)n;
  size_t mat_bytes = n2 * sizeof(cuDoubleComplex);
  size_t eig_bytes = (size_t)n * sizeof(double);

  void *d_a = arena_get(SLOT_EIG_A, mat_bytes);
  void *d_w = arena_get(SLOT_EIG_W, eig_bytes);
  void *d_info = arena_get(SLOT_EIG_INFO, sizeof(int));

  if (is_matrix_real_c8((const cuDoubleComplex *)h_h, n2)) {
    size_t r_bytes = n2 * sizeof(double);
    double *h_pin = (double *)pinned_get(r_bytes);
    pack_real_c8_to_r8((const cuDoubleComplex *)h_h, h_pin, n2);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_a, h_pin, r_bytes, cudaMemcpyHostToDevice, g_stream));

    int lwork = 0;
    VESPAW_CUSOLVER_CHECK(cusolverDnDsyevd_bufferSize(
        g_cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER,
        n, (const double *)d_a, n, (const double *)d_w, &lwork));
    void *d_work = arena_get(SLOT_EIG_WORK, (size_t)lwork * sizeof(double));
    VESPAW_CUSOLVER_CHECK(cusolverDnDsyevd(
        g_cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER,
        n, (double *)d_a, n, (double *)d_w, (double *)d_work, lwork, (int *)d_info));

    void *d_vec_c8 = arena_get(SLOT_Z, mat_bytes);
    kernel_r8_to_c8<<<(unsigned)block_grid_1d(n2, 256), 256, 0, g_stream>>>(
        n2, (const double *)d_a, (cuDoubleComplex *)d_vec_c8);

    int info = 0;
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(&info, d_info, sizeof(int), cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_e, d_w, eig_bytes, cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_vec, d_vec_c8, mat_bytes, cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    ++g_real_eig_calls;
    if (info_out) *info_out = info;
    return;
  }

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_a, h_h, mat_bytes, cudaMemcpyHostToDevice, g_stream));

  int lwork = 0;
  VESPAW_CUSOLVER_CHECK(cusolverDnZheevd_bufferSize(
      g_cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER,
      n, (const cuDoubleComplex *)d_a, n, (const double *)d_w, &lwork));

  void *d_work = arena_get(SLOT_EIG_WORK, (size_t)lwork * sizeof(cuDoubleComplex));
  VESPAW_CUSOLVER_CHECK(cusolverDnZheevd(
      g_cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER,
      n, (cuDoubleComplex *)d_a, n, (double *)d_w,
      (cuDoubleComplex *)d_work, lwork, (int *)d_info));

  int info = 0;
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(&info, d_info, sizeof(int), cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_e, d_w, eig_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_vec, d_a, mat_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));

  if (info_out) *info_out = info;
}

void vespaw_gpu_dsyevd(int n, const double *h_h, double *h_e,
                       double *h_vec, int *info_out) {
  if (info_out) *info_out = -999;
  if (!g_gpu_enabled || n <= 0 || !h_h || !h_e || !h_vec) return;
  if ((!g_gpu_force && n < g_min_eig_n) || (g_gpu_force && n < 16)) return;

  size_t n2 = (size_t)n * (size_t)n;
  size_t r_bytes = n2 * sizeof(double);
  size_t eig_bytes = (size_t)n * sizeof(double);
  auto align16 = [](size_t x) { return (x + 15ULL) & ~15ULL; };
  size_t off_mat = 0;
  size_t off_eig = align16(off_mat + r_bytes);
  size_t off_inf = align16(off_eig + eig_bytes);
  size_t pin_bytes = align16(off_inf + sizeof(int));

  dav_sync_pending_pinned();
  uint8_t *pin = (uint8_t *)pinned_get(pin_bytes);
  double *h_pin_mat = (double *)(pin + off_mat);
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i <= j; ++i) {
      double v = 0.5 * (h_h[(size_t)j * (size_t)n + (size_t)i] +
                        h_h[(size_t)i * (size_t)n + (size_t)j]);
      h_pin_mat[(size_t)j * (size_t)n + (size_t)i] = v;
      h_pin_mat[(size_t)i * (size_t)n + (size_t)j] = v;
    }
  }

  void *d_a = arena_get(SLOT_EIG_A, r_bytes);
  void *d_w = arena_get(SLOT_EIG_W, eig_bytes);
  void *d_info = arena_get(SLOT_EIG_INFO, sizeof(int));

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_a, h_pin_mat, r_bytes,
                                    cudaMemcpyHostToDevice, g_stream));
  int lwork = 0;
  VESPAW_CUSOLVER_CHECK(cusolverDnDsyevd_bufferSize(
      g_cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER,
      n, (const double *)d_a, n, (const double *)d_w, &lwork));
  void *d_work = arena_get(SLOT_EIG_WORK, (size_t)lwork * sizeof(double));
  VESPAW_CUSOLVER_CHECK(cusolverDnDsyevd(
      g_cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER,
      n, (double *)d_a, n, (double *)d_w, (double *)d_work, lwork, (int *)d_info));

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_inf, d_info, sizeof(int),
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_eig, d_w, eig_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_mat, d_a, r_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));

  int info = *(const int *)(pin + off_inf);
  if (info == 0) {
    memcpy(h_e, pin + off_eig, eig_bytes);
    memcpy(h_vec, pin + off_mat, r_bytes);
  }
  ++g_real_eig_calls;
  if (info_out) *info_out = info;
}

void vespaw_gpu_precondition_teter(int ngl, int ndim, int nact,
                                   const double *h_g2, const double *h_ekin,
                                   const void *h_r, void *h_d, int *done_out) {
  int ncols = ndim * nact;
  if (!g_gpu_enabled || ngl <= 0 || ncols <= 0 || (size_t)ngl * (size_t)ncols < g_min_vec_elems) {
    if (done_out) *done_out = 0;
    return;
  }
  size_t vec_bytes = (size_t)ngl * (size_t)ncols * sizeof(cuDoubleComplex);
  void *d_g2 = arena_get(SLOT_G2, (size_t)ngl * sizeof(double));
  void *d_ek = arena_get(SLOT_OCC, (size_t)ncols * sizeof(double));
  void *d_r = arena_get(SLOT_X, vec_bytes);
  void *d_d = arena_get(SLOT_Y, vec_bytes);

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_g2, h_g2, (size_t)ngl * sizeof(double),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_ek, h_ekin, (size_t)ncols * sizeof(double),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_r, h_r, vec_bytes, cudaMemcpyHostToDevice, g_stream));

  int threads = 256;
  dim3 grd((unsigned)block_grid_1d((size_t)ngl, threads), (unsigned)ncols);
  kernel_precondition_teter<<<grd, threads, 0, g_stream>>>(
      ngl, ncols, (const double *)d_g2, (const double *)d_ek,
      (const cuDoubleComplex *)d_r, (cuDoubleComplex *)d_d);

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_d, d_d, vec_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  if (done_out) *done_out = 1;
}

void vespaw_gpu_expandpro_all(const char *gset_id, int id_len,
                              int ngl, int nat, int nsp, int lmnxx, int lnxx,
                              int lmx, int nbarepro, int npro,
                              const int *h_isp, const int *h_lnx,
                              const int *h_lmnx, const int *h_lox,
                              const double *h_r, const double *h_gvec,
                              const double *h_barepro, const double *h_ylm,
                              int copy_to_host, void *h_procache, int *done_out) {
  (void)lmnxx;
  if (!g_gpu_enabled || ngl <= 0 || nat <= 0 || npro <= 0 ||
      (size_t)ngl * (size_t)npro < g_min_procache_elems) {
    g_procache_active_slot = -1;
    if (done_out) *done_out = 0;
    return;
  }

  int exact = 0;
  int slot = procache_find_or_alloc(gset_id, id_len, nat, ngl, npro, h_r, &exact);
  ProCacheEntry &pe = g_procache_lru[slot];
  if (exact) {
    ++g_procache_hits;
    if (copy_to_host && h_procache) {
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_procache, pe.d_pro, pe.bytes,
                                        cudaMemcpyDeviceToHost, g_stream));
      VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    }
    g_procache_active_slot = slot;
    if (done_out) *done_out = 1;
    return;
  }
  ++g_procache_misses;

  /* Precompute 0-based atom_ipro0(nat) and species_ibpro0(nsp) cleanly */
  size_t int_count = (size_t)nat * 2 + (size_t)nsp * 2 + (size_t)lnxx * (size_t)nsp;
  int *h_ibuf = (int *)malloc(int_count * sizeof(int));
  int *h_atom_isp = h_ibuf;
  int *h_atom_ipro = h_atom_isp + nat;
  int *h_sp_ibpro = h_atom_ipro + nat;
  int *h_sp_lnx = h_sp_ibpro + nsp;
  int *h_sp_lox = h_sp_lnx + nsp;

  int acc = 0;
  for (int isp = 0; isp < nsp; ++isp) {
    h_sp_ibpro[isp] = acc;
    h_sp_lnx[isp] = h_lnx[isp];
    acc += h_lnx[isp];
  }
  acc = 0;
  for (int iat = 0; iat < nat; ++iat) {
    int isp1 = h_isp[iat];
    h_atom_isp[iat] = isp1;
    h_atom_ipro[iat] = acc;
    acc += h_lmnx[isp1 - 1];
  }
  memcpy(h_sp_lox, h_lox, (size_t)lnxx * (size_t)nsp * sizeof(int));

  void *d_ibuf = arena_get(SLOT_INDEX_MISC, int_count * sizeof(int));
  void *d_r = arena_get(SLOT_WORK, 3 * (size_t)nat * sizeof(double));
  void *d_gvec = arena_get(SLOT_GVEC, 3 * (size_t)ngl * sizeof(double));
  void *d_bpro = arena_get(SLOT_POT, (size_t)ngl * (size_t)nbarepro * sizeof(double));
  void *d_ylm = arena_get(SLOT_G2, (size_t)ngl * (size_t)lmx * sizeof(double));

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_ibuf, h_ibuf, int_count * sizeof(int),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_r, h_r, 3 * (size_t)nat * sizeof(double),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_gvec, h_gvec, 3 * (size_t)ngl * sizeof(double),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_bpro, h_barepro,
                                    (size_t)ngl * (size_t)nbarepro * sizeof(double),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_ylm, h_ylm, (size_t)ngl * (size_t)lmx * sizeof(double),
                                    cudaMemcpyHostToDevice, g_stream));

  const int *d_atom_isp = (const int *)d_ibuf;
  const int *d_atom_ipro = d_atom_isp + nat;
  const int *d_sp_ibpro = d_atom_ipro + nat;
  const int *d_sp_lnx = d_sp_ibpro + nsp;
  const int *d_sp_lox = d_sp_lnx + nsp;

  int threads = 256;
  dim3 grd((unsigned)block_grid_1d((size_t)ngl, threads), (unsigned)nat);
  kernel_expandpro_all<<<grd, threads, 0, g_stream>>>(
      ngl, nat, lnxx, lmx, d_atom_isp, d_atom_ipro, d_sp_ibpro, d_sp_lnx, d_sp_lox,
      (const double *)d_r, (const double *)d_gvec,
      (const double *)d_bpro, (const double *)d_ylm,
      (cuDoubleComplex *)pe.d_pro);

  if (copy_to_host && h_procache) {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_procache, pe.d_pro, pe.bytes,
                                      cudaMemcpyDeviceToHost, g_stream));
  }
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  g_procache_active_slot = slot;

  free(h_ibuf);
  if (done_out) *done_out = 1;
}

void *vespaw_gpu_dev_alloc(size_t bytes) {
  if (!g_gpu_enabled || bytes == 0) return nullptr;
  void *ptr = nullptr;
  VESPAW_CUDA_CHECK(cudaMalloc(&ptr, bytes));
  return ptr;
}

void vespaw_gpu_dev_free(void *ptr) {
  if (ptr) {
    VESPAW_CUDA_CHECK(cudaFree(ptr));
  }
}

void vespaw_gpu_h2d(void *d_dst, const void *h_src, size_t bytes) {
  if (!g_gpu_enabled || !d_dst || !h_src || bytes == 0) return;
  VESPAW_CUDA_CHECK(cudaMemcpy(d_dst, h_src, bytes, cudaMemcpyHostToDevice));
}

void vespaw_gpu_d2h(void *h_dst, const void *d_src, size_t bytes) {
  if (!g_gpu_enabled || !h_dst || !d_src || bytes == 0) return;
  VESPAW_CUDA_CHECK(cudaMemcpy(h_dst, d_src, bytes, cudaMemcpyDeviceToHost));
}

static int dav_begin_setup(int ngl, int ngl_full, int ndim, int nb, int npro,
                           int nrl, int nr1, int nr2, int nr3, int nstripelx,
                           int tsuper, int tbucket, int ngamma, double gweight1,
                           const int *igtostripe, const int *istripetoyz,
                           const int *minusg, const double *g2, const double *bucket,
                           const double *v) {
  g_dav.active = 0;
  if (!g_gpu_enabled || ngl <= 0 || ngl_full <= 0 || ndim <= 0 || nb <= 0 ||
      npro <= 0 || nrl <= 0 || g_procache_active_slot < 0 ||
      g_procache_active_slot >= PRO_CACHE_MAX_SLOTS) {
    return 0;
  }
  if (tsuper && ndim != 1) return 0;
  if (!tsuper && ngl != ngl_full) return 0;

  ProCacheEntry &pe = g_procache_lru[g_procache_active_slot];
  if (!pe.valid || !pe.d_pro || pe.ngl != ngl || pe.npro != npro) return 0;

  size_t ng = (size_t)ngl * (size_t)ndim;
  size_t colset_bytes = ng * (size_t)nb * sizeof(cuDoubleComplex);
  if (colset_bytes > g_dav.buf_cap) {
    free_dav_workspace();
    size_t free_mem = 0, total_mem = 0;
    if (cudaMemGetInfo(&free_mem, &total_mem) == cudaSuccess && free_mem > 0) {
      if (5ULL * colset_bytes > (free_mem * 65ULL) / 100ULL) {
        return 0;
      }
    }
    for (int i = 0; i < 5; ++i) {
      VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.buf[i], colset_bytes));
    }
    g_dav.buf_cap = colset_bytes;
  }

  GsetCacheEntry *ge = gset_cache_get(ngl_full, nr1, nr2, nr3, nstripelx, igtostripe, istripetoyz);
  if (nrl != ge->nrl) return 0;
  if (tsuper) {
    gset_ensure_tsuper(ge, ngl_full, minusg);
    if (ge->nhalf != ngl) return 0;
  }
  g_dav.ge = ge;
  g_dav.d_idx3d = ge->d_idx3d;
  g_dav.d_minusg = (!tsuper && g_real_wf && ndim == 1 && minusg &&
                    minusg[0] >= 1 && minusg[0] <= ngl_full)
                       ? gset_ensure_minusg(ge, ngl_full, minusg)
                       : nullptr;
  if (g_dav.d_minusg && ge->tinv_npairs > 0 && ge->d_tinv_ig1 && ge->d_tinv_ig2) {
    g_dav.tinv_npairs = ge->tinv_npairs;
    g_dav.d_tinv_ig1 = ge->d_tinv_ig1;
    g_dav.d_tinv_ig2 = ge->d_tinv_ig2;
  } else {
    g_dav.tinv_npairs = 0;
    g_dav.d_tinv_ig1 = nullptr;
    g_dav.d_tinv_ig2 = nullptr;
  }
  g_dav.d_g2 = gset_ensure_g2(ge, ngl, g2);
  g_dav.d_bkt = tbucket ? gset_ensure_bucket(ge, ngl, bucket) : nullptr;
  g_dav.d_pot = pot_cache_get(g_pot_cache, v, (size_t)nrl * (size_t)(ndim * ndim));

  g_dav.ngl = ngl;
  g_dav.ngl_full = ngl_full;
  g_dav.ndim = ndim;
  g_dav.nb = nb;
  g_dav.ng = (int)ng;
  g_dav.npro = npro;
  g_dav.nrl = nrl;
  g_dav.nr1 = nr1;
  g_dav.nr2 = nr2;
  g_dav.nr3 = nr3;
  g_dav.nstripelx = nstripelx;
  g_dav.tsuper = tsuper;
  g_dav.tbucket = tbucket;
  g_dav.ngamma = ngamma;
  g_dav.gweight1 = gweight1;
  g_dav.has_vtau = 0;
  g_dav.d_vtau = nullptr;
  g_dav.d_gvec_soa = nullptr;
  g_dav.has_ace = 0;
  g_dav.n_ace = 0;
  g_dav.has_proj_gpu = 0;
  g_dav.proj_is_real = 0;
  g_dav.active = 1;
  ++g_dav_sweeps;
  return 1;
}

void vespaw_gpu_dav_begin(int ngl, int ngl_full, int ndim, int nb, int npro,
                          int nrl, int nr1, int nr2, int nr3, int nstripelx,
                          int tsuper, int tbucket, int ngamma, double gweight1,
                          const int *igtostripe, const int *istripetoyz,
                          const int *minusg, const double *g2, const double *bucket,
                          const double *v, const void *h_psi, int *active_out) {
  if (active_out) *active_out = 0;
  if (!dav_begin_setup(ngl, ngl_full, ndim, nb, npro, nrl, nr1, nr2, nr3,
                       nstripelx, tsuper, tbucket, ngamma, gweight1,
                       igtostripe, istripetoyz, minusg, g2, bucket, v)) {
    return;
  }
  size_t colset_bytes = (size_t)g_dav.ng * (size_t)nb * sizeof(cuDoubleComplex);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.buf[0], h_psi, colset_bytes,
                                    cudaMemcpyHostToDevice, g_stream));
  if (active_out) *active_out = 1;
}

void vespaw_gpu_dav_begin_packed(int ngl, int ngl_full, int ndim, int nb, int nbh,
                                 int npro, int nrl, int nr1, int nr2, int nr3,
                                 int nstripelx, int tsuper, int tbucket,
                                 int ngamma, double gweight1,
                                 const int *igtostripe, const int *istripetoyz,
                                 const int *minusg, const double *g2,
                                 const double *bucket, const double *v,
                                 const void *h_psi_packed, int *active_out) {
  if (active_out) *active_out = 0;
  if (nbh != nb && (ndim != 1 || tsuper || !minusg || (nb + 1) / 2 != nbh)) {
    return;
  }
  if (!dav_begin_setup(ngl, ngl_full, ndim, nb, npro, nrl, nr1, nr2, nr3,
                       nstripelx, tsuper, tbucket, ngamma, gweight1,
                       igtostripe, istripetoyz, minusg, g2, bucket, v)) {
    return;
  }
  size_t packed_bytes = (size_t)g_dav.ng * (size_t)nbh * sizeof(cuDoubleComplex);
  const void *d_psi_packed = psi_cache_put_host(h_psi_packed, packed_bytes);
  if (!d_psi_packed) {
    if (nbh == nb) {
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.buf[0], h_psi_packed, packed_bytes,
                                        cudaMemcpyHostToDevice, g_stream));
      if (active_out) *active_out = 1;
      return;
    }
    void *d_tmp = arena_get(SLOT_X, packed_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_psi_packed, packed_bytes,
                                      cudaMemcpyHostToDevice, g_stream));
    d_psi_packed = d_tmp;
  }
  if (nbh == nb) {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.buf[0], d_psi_packed, packed_bytes,
                                      cudaMemcpyDeviceToDevice, g_stream));
  } else {
    const int *d_mg = gset_ensure_minusg(g_dav.ge, ngl_full, minusg);
    dim3 grd((unsigned)block_grid_1d((size_t)ngl, 256), (unsigned)nbh);
    kernel_dav_unpacksuper<<<grd, 256, 0, g_stream>>>(
        ngl, nb, nbh, d_mg,
        (const cuDoubleComplex *)d_psi_packed,
        (cuDoubleComplex *)g_dav.buf[0]);
  }
  if (active_out) *active_out = 1;
}

void vespaw_gpu_dav_set_tau(int ngl, int nrl, const double *h_gvec, const double *h_vtau) {
  if (!g_dav.active || ngl != g_dav.ngl || nrl != g_dav.nrl ||
      g_dav.ndim != 1 || g_dav.tsuper || !h_gvec || !h_vtau) {
    g_dav.has_vtau = 0;
    return;
  }
  g_dav.d_gvec_soa = gset_ensure_gvec_soa(g_dav.ge, ngl, h_gvec);
  g_dav.d_vtau = pot_cache_get(g_vtau_cache, h_vtau, (size_t)nrl);
  g_dav.has_vtau = 1;
}

void vespaw_gpu_dav_set_ace(int ngl, int ndim, int nace, const void *h_xig) {
  if (!g_dav.active || ngl != g_dav.ngl || ndim != g_dav.ndim ||
      g_dav.tsuper || nace <= 0 || !h_xig) {
    g_dav.has_ace = 0;
    g_dav.n_ace = 0;
    return;
  }
  size_t need = (size_t)g_dav.ng * (size_t)nace * sizeof(cuDoubleComplex);
  if (need > g_dav.ace_cap) {
    if (g_dav.d_ace_xig) {
      VESPAW_CUDA_CHECK(cudaFree(g_dav.d_ace_xig));
      g_dav.d_ace_xig = nullptr;
    }
    VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.d_ace_xig, need));
    g_dav.ace_cap = need;
  }
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.d_ace_xig, h_xig, need,
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  g_dav.n_ace = nace;
  g_dav.has_ace = 1;
}

void vespaw_gpu_dav_ace_project(int slot_in, int ncol, void *h_apw) {
  if (!g_dav.active || !g_dav.has_ace || slot_in < 0 || slot_in > 4 ||
      ncol <= 0 || g_dav.n_ace <= 0 || !h_apw) {
    return;
  }
  int ng = g_dav.ng;
  int nace = g_dav.n_ace;
  size_t ab = (size_t)nace * (size_t)ncol * sizeof(cuDoubleComplex);
  void *d_a = arena_get(SLOT_PRO_TMP1, ab);
  cuDoubleComplex alpha = make_cuDoubleComplex(g_dav.gweight1, 0.0);
  cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);
  VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_C, CUBLAS_OP_N,
                                  nace, ncol, ng,
                                  &alpha,
                                  (const cuDoubleComplex *)g_dav.d_ace_xig, ng,
                                  (const cuDoubleComplex *)g_dav.buf[slot_in], ng,
                                  &zero,
                                  (cuDoubleComplex *)d_a, nace));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_apw, d_a, ab, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
}

void vespaw_gpu_dav_ace_apply(int slot_out, int ncol, const void *h_a) {
  if (!g_dav.active || !g_dav.has_ace || slot_out < 0 || slot_out > 4 ||
      ncol <= 0 || g_dav.n_ace <= 0 || !h_a) {
    return;
  }
  int ng = g_dav.ng;
  int nace = g_dav.n_ace;
  size_t ab = (size_t)nace * (size_t)ncol * sizeof(cuDoubleComplex);
  void *d_a = arena_get(SLOT_PRO_TMP1, ab);
  void *h_pin = pinned_get(ab);
  memcpy(h_pin, h_a, ab);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_a, h_pin, ab, cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
  g_dav_h2d_pending = 1;
  cuDoubleComplex neg_one = make_cuDoubleComplex(-1.0, 0.0);
  cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
  VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                  ng, ncol, nace,
                                  &neg_one,
                                  (const cuDoubleComplex *)g_dav.d_ace_xig, ng,
                                  (const cuDoubleComplex *)d_a, nace,
                                  &one,
                                  (cuDoubleComplex *)g_dav.buf[slot_out], ng));
}

void vespaw_gpu_dav_residual_norm(int nact, int npro, const double *h_eps,
                                  const void *h_oproj_negeps, double *h_rnorm2) {
  if (!g_dav.active || nact <= 0 || nact > g_dav.nb || npro != g_dav.npro) return;
  size_t eb = (size_t)nact * sizeof(double);
  void *d_eps = arena_get(SLOT_OCC, eb);
  void *d_rn = arena_get(SLOT_RHO, eb);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_eps, h_eps, eb, cudaMemcpyHostToDevice, g_stream));

  int ng = g_dav.ng;
  int ngl = g_dav.ngl;
  int ndim = g_dav.ndim;
  dim3 grd_axpy((unsigned)block_grid_1d((size_t)ng, 256), (unsigned)nact);
  kernel_dav_residual_axpy<<<grd_axpy, 256, 0, g_stream>>>(
      ng, nact, (const double *)d_eps,
      (const cuDoubleComplex *)g_dav.buf[1],
      (const cuDoubleComplex *)g_dav.buf[0],
      (cuDoubleComplex *)g_dav.buf[4]);

  ProCacheEntry &pe = g_procache_lru[g_procache_active_slot];
  pe.last_used = ++g_procache_clock;
  const cuDoubleComplex *d_pro = (const cuDoubleComplex *)pe.d_pro;

  int nb_eff = ndim * nact;
  size_t proj_elems = (size_t)nb_eff * (size_t)npro;
  const cuDoubleComplex *ho = (const cuDoubleComplex *)h_oproj_negeps;
  if (is_matrix_real_c8(ho, proj_elems)) {
    size_t rb = proj_elems * sizeof(double);
    double *h_pin = (double *)pinned_get(rb);
    pack_real_c8_to_r8(ho, h_pin, proj_elems);
    void *d_op = arena_get(SLOT_PRO_TMP1, rb);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_op, h_pin, rb, cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
    double one_r = 1.0;
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_T,
                                    2 * ngl, nb_eff, npro,
                                    &one_r,
                                    (const double *)d_pro, 2 * ngl,
                                    (const double *)d_op, nb_eff,
                                    &one_r,
                                    (double *)g_dav.buf[4], 2 * ngl));
    ++g_real_gemm_calls;
  } else {
    size_t cb = proj_elems * sizeof(cuDoubleComplex);
    void *d_op = arena_get(SLOT_PRO_TMP1, cb);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_op, ho, cb, cudaMemcpyHostToDevice, g_stream));
    cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_T,
                                    ngl, nb_eff, npro,
                                    &one,
                                    d_pro, ngl,
                                    (const cuDoubleComplex *)d_op, nb_eff,
                                    &one,
                                    (cuDoubleComplex *)g_dav.buf[4], ngl));
  }

  VESPAW_CUDA_CHECK(cudaMemsetAsync(d_rn, 0, eb, g_stream));
  int dch = compute_reduce_chunks((size_t)ngl * (size_t)ndim, nact);
  kernel_dotdiag_c8<<<dim3((unsigned)dch, (unsigned)nact), 256, 0, g_stream>>>(
      ngl, ndim, nact, g_dav.tsuper, g_dav.ngamma, g_dav.gweight1,
      (const cuDoubleComplex *)g_dav.buf[4],
      (const cuDoubleComplex *)g_dav.buf[4],
      (double *)d_rn);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_rnorm2, d_rn, eb, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
}

void vespaw_gpu_dav_precond_compact(int nact_old, int nsurv, const int *h_surv_src,
                                    int nnew, const int *h_lock_src, int nlock_old) {
  (void)nact_old;
  if (!g_dav.active) return;
  int nb = g_dav.nb;
  if (nsurv > 0) {
    int ncols = nsurv * g_dav.ndim;
    size_t sb = (size_t)nsurv * sizeof(int);
    size_t ek_bytes = (size_t)ncols * sizeof(double);
    int *h_s0 = (int *)pinned_get(sb);
    for (int s = 0; s < nsurv; ++s) h_s0[s] = h_surv_src[s] - 1;
    void *d_s0 = arena_get(SLOT_INDEX_MISC, sb);
    void *d_ekin = arena_get(SLOT_OCC, ek_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_s0, h_s0, sb, cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
    VESPAW_CUDA_CHECK(cudaMemsetAsync(d_ekin, 0, ek_bytes, g_stream));
    int ech = compute_reduce_chunks((size_t)g_dav.ngl, ncols);
    kernel_dav_ekin_reduce<<<dim3((unsigned)ech, (unsigned)ncols), 256, 0, g_stream>>>(
        g_dav.ngl, g_dav.ndim, nsurv, (const int *)d_s0, g_dav.d_g2,
        (const cuDoubleComplex *)g_dav.buf[0], (double *)d_ekin);
    kernel_dav_precond_apply<<<dim3((unsigned)block_grid_1d((size_t)g_dav.ngl, 256), (unsigned)ncols), 256, 0, g_stream>>>(
        g_dav.ngl, g_dav.ndim, nsurv, (const int *)d_s0, g_dav.d_minusg, g_dav.d_g2,
        (const double *)d_ekin,
        (const cuDoubleComplex *)g_dav.buf[4],
        (cuDoubleComplex *)g_dav.buf[2]);
  }
  if (nnew > 0) {
    size_t mb = (size_t)nb * sizeof(int);
    int *h_map = (int *)pinned_get(mb);
    for (int c = 0; c < nb; ++c) h_map[c] = -1;
    for (int s = 0; s < nsurv; ++s) h_map[s] = h_surv_src[s] - 1;
    for (int j = 0; j < nnew; ++j) h_map[nb - nlock_old - j - 1] = h_lock_src[j] - 1;
    for (int c = nb - nlock_old; c < nb; ++c) h_map[c] = c;
    void *d_map = arena_get(SLOT_INDEX_MISC, mb);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_map, h_map, mb, cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
    dim3 grd((unsigned)block_grid_1d((size_t)g_dav.ng, 256), (unsigned)nb);
    for (int slot = 0; slot < 2; ++slot) {
      kernel_dav_gather_cols<<<grd, 256, 0, g_stream>>>(
          (size_t)g_dav.ng, nb, (const int *)d_map,
          (const cuDoubleComplex *)g_dav.buf[slot],
          (cuDoubleComplex *)g_dav.buf[4]);
      void *tmp = g_dav.buf[slot];
      g_dav.buf[slot] = g_dav.buf[4];
      g_dav.buf[4] = tmp;
    }
    if (g_dav.has_proj_gpu) {
      dim3 grd_p((unsigned)block_grid_1d((size_t)g_dav.npro, 256), (unsigned)nb);
      if (g_dav.proj_is_real) {
        kernel_dav_gather_cols_r8<<<grd_p, 256, 0, g_stream>>>(
            (size_t)g_dav.npro, nb, (const int *)d_map,
            (const double *)g_dav.d_prb, (double *)g_dav.d_pwork);
      } else {
        kernel_dav_gather_cols<<<grd_p, 256, 0, g_stream>>>(
            (size_t)g_dav.npro, nb, (const int *)d_map,
            (const cuDoubleComplex *)g_dav.d_prb,
            (cuDoubleComplex *)g_dav.d_pwork);
      }
      void *tmp_p = g_dav.d_prb;
      g_dav.d_prb = g_dav.d_pwork;
      g_dav.d_pwork = tmp_p;
    }
  }
}

void vespaw_gpu_dav_projections(int nact, int npro, void *h_pd) {
  if (!g_dav.active || nact <= 0 || npro != g_dav.npro) return;
  ProCacheEntry &pe = g_procache_lru[g_procache_active_slot];
  pe.last_used = ++g_procache_clock;
  const cuDoubleComplex *d_pro = (const cuDoubleComplex *)pe.d_pro;

  int ngl = g_dav.ngl;
  int ndim = g_dav.ndim;
  int nb_eff = ndim * nact;
  size_t out_bytes = (size_t)npro * (size_t)nb_eff * sizeof(cuDoubleComplex);
  void *d_tmp1 = arena_get(SLOT_PRO_TMP1, out_bytes);
  void *d_tmp2 = arena_get(SLOT_PRO_TMP2, out_bytes);
  const cuDoubleComplex *d_d = (const cuDoubleComplex *)g_dav.buf[2];

  dim3 blk(16, 16);
  dim3 grd1((unsigned)((npro + 15) / 16), (unsigned)((nb_eff + 15) / 16));
  if (g_real_wf && ndim == 1) {
    double alpha_r = g_dav.tsuper ? 1.0 : g_dav.gweight1;
    double zero_r = 0.0;
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
                                    npro, nb_eff, 2 * ngl,
                                    &alpha_r,
                                    (const double *)d_pro, 2 * ngl,
                                    (const double *)d_d, 2 * ngl,
                                    &zero_r,
                                    (double *)d_tmp1, npro));
    if (g_dav.tsuper) {
      kernel_adjust_tsuper_r8<<<grd1, blk, 0, g_stream>>>(
          npro, nb_eff, ngl, 1, g_dav.ngamma, g_dav.gweight1, d_pro, d_d, (double *)d_tmp1);
    }
    kernel_transpose_r8_to_c8<<<grd1, blk, 0, g_stream>>>(
        npro, nb_eff, (const double *)d_tmp1, (cuDoubleComplex *)d_tmp2);
    ++g_real_gemm_calls;
  } else {
    cuDoubleComplex alpha = make_cuDoubleComplex(g_dav.tsuper ? 1.0 : g_dav.gweight1, 0.0);
    cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_C, CUBLAS_OP_N,
                                    npro, nb_eff, ngl,
                                    &alpha, d_pro, ngl, d_d, ngl,
                                    &zero, (cuDoubleComplex *)d_tmp1, npro));
    if (g_dav.tsuper) {
      kernel_adjust_tsuper_gweight<<<grd1, blk, 0, g_stream>>>(
          npro, nb_eff, ngl, 1, g_dav.tsuper, g_dav.ngamma, g_dav.gweight1,
          d_pro, d_d, (cuDoubleComplex *)d_tmp1);
    }
    kernel_transpose_c8<<<grd1, blk, 0, g_stream>>>(
        npro, nb_eff, (const cuDoubleComplex *)d_tmp1, (cuDoubleComplex *)d_tmp2);
  }
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_pd, d_tmp2, out_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
}

static void dav_vpsi_vtau_core(int in_slot, int out_slot, int nact) {
  int ngl = g_dav.ngl;
  int ndim = g_dav.ndim;
  int nrl = g_dav.nrl;
  int nr1 = g_dav.nr1, nr2 = g_dav.nr2, nr3 = g_dav.nr3;
  int tsuper = g_dav.tsuper;
  int tbucket = g_dav.tbucket;
  const cuDoubleComplex *d_in_all = (const cuDoubleComplex *)g_dav.buf[in_slot];
  cuDoubleComplex *d_out_all = (cuDoubleComplex *)g_dav.buf[out_slot];
  double scale = 1.0 / (double)nrl;
  int threads = 256;

  /* 1. Fused GPU VPSI: d_in -> d_out */
  if (tsuper) {
    int npairs = (nact + 1) / 2;
    int pair_blk = compute_fft_batch_bands(nrl, 1, npairs);
    void *d_grid3d = arena_get(SLOT_Y, (size_t)nrl * (size_t)pair_blk * sizeof(cuDoubleComplex));
    const int *d_ig1 = g_dav.ge->d_ig1;
    const int *d_ig2 = g_dav.ge->d_ig2;
    for (int p0 = 0; p0 < npairs; p0 += pair_blk) {
      int np = npairs - p0;
      if (np > pair_blk) np = pair_blk;
      const cuDoubleComplex *d_psi_sub = d_in_all + (size_t)(2 * p0) * (size_t)ngl;
      cuDoubleComplex *d_hpsi_sub = d_out_all + (size_t)(2 * p0) * (size_t)ngl;
      dim3 grid_half((unsigned)block_grid_1d((size_t)ngl, threads), (unsigned)np);
      dim3 grid_fill_t((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)((np + 3) / 4));
      kernel_fill_grid3d_tsuper<<<grid_fill_t, threads, 0, g_stream>>>(
          ngl, nrl, np, nact - 2 * p0, g_dav.ge->d_grid2tsuper, d_psi_sub, (cuDoubleComplex *)d_grid3d);
      cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, np);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_INVERSE));
      dim3 grid_r((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)np);
      kernel_vpsi_mul_ndim1<<<grid_r, threads, 0, g_stream>>>(
          nrl, np, g_dav.d_pot, (cuDoubleComplex *)d_grid3d);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_FORWARD));
      kernel_gather_tsuper_vpsi_kin<<<grid_half, threads, 0, g_stream>>>(
          ngl, nrl, np, nact - 2 * p0, tbucket, scale,
          d_ig1, d_ig2, g_dav.d_idx3d, g_dav.d_g2, g_dav.d_bkt,
          (const cuDoubleComplex *)d_grid3d, d_psi_sub, d_hpsi_sub);
    }
  } else {
    int nfft_blk_bands = compute_fft_batch_bands(nrl, ndim, nact);
    int max_fft = ndim * nfft_blk_bands;
    void *d_grid3d = arena_get(SLOT_Y, (size_t)nrl * (size_t)max_fft * sizeof(cuDoubleComplex));
    for (int ib0 = 0; ib0 < nact; ib0 += nfft_blk_bands) {
      int nblk = nact - ib0;
      if (nblk > nfft_blk_bands) nblk = nfft_blk_bands;
      int nblk_fft = ndim * nblk;
      const cuDoubleComplex *d_psi_blk = d_in_all + (size_t)ib0 * (size_t)g_dav.ng;
      cuDoubleComplex *d_hpsi_blk = d_out_all + (size_t)ib0 * (size_t)g_dav.ng;
      dim3 grid_g((unsigned)block_grid_1d((size_t)ngl, threads), (unsigned)nblk_fft);
      dim3 grid_fill((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)((nblk_fft + 3) / 4));
      kernel_fill_grid3d_from_psi<<<grid_fill, threads, 0, g_stream>>>(
          ngl, nrl, nblk_fft, g_dav.ge->d_grid2g, d_psi_blk, (cuDoubleComplex *)d_grid3d);
      cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, nblk_fft);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_INVERSE));
      dim3 grid_r((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)nblk);
      if (ndim == 1) {
        kernel_vpsi_mul_ndim1<<<grid_r, threads, 0, g_stream>>>(
            nrl, nblk, g_dav.d_pot, (cuDoubleComplex *)d_grid3d);
      } else {
        kernel_vpsi_mul_ndim2<<<grid_r, threads, 0, g_stream>>>(
            nrl, nblk, g_dav.d_pot, (cuDoubleComplex *)d_grid3d);
      }
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_grid3d,
                                      (cufftDoubleComplex *)d_grid3d, CUFFT_FORWARD));
      kernel_gather_idx3d_vpsi_kin<<<grid_g, threads, 0, g_stream>>>(
          ngl, nrl, nblk_fft, tbucket, scale, g_dav.d_idx3d, g_dav.d_g2, g_dav.d_bkt,
          (const cuDoubleComplex *)d_grid3d, d_psi_blk, d_hpsi_blk);
    }
  }

  /* 1b. Optional orbital-tau meta-GGA contribution: -0.5 div(Vtau grad(psi)) */
  if (g_dav.has_vtau && !tsuper && ndim == 1 && g_dav.d_vtau && g_dav.d_gvec_soa) {
    int tau_blk = compute_fft_batch_bands(nrl, 3, nact);
    void *d_grid3d_tau = arena_get(
        SLOT_Y, (size_t)nrl * (size_t)(3 * tau_blk) * sizeof(cuDoubleComplex));
    double neg_half_scale = -0.5 / (double)nrl;
    for (int ib0 = 0; ib0 < nact; ib0 += tau_blk) {
      int nblk = nact - ib0;
      if (nblk > tau_blk) nblk = tau_blk;
      int nblk_fft = 3 * nblk;
      const cuDoubleComplex *d_psi_blk = d_in_all + (size_t)ib0 * (size_t)ngl;
      cuDoubleComplex *d_hpsi_blk = d_out_all + (size_t)ib0 * (size_t)ngl;
      dim3 grid_fill_g3((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)nblk);
      dim3 grid_g((unsigned)block_grid_1d((size_t)ngl, threads), (unsigned)nblk);
      dim3 grid_r3((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)nblk_fft);
      cufftHandle plan_tau = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, nblk_fft);

      kernel_fill_grad3_grid3d<<<grid_fill_g3, threads, 0, g_stream>>>(
          ngl, nrl, nblk, g_dav.ge->d_grid2g, g_dav.d_gvec_soa,
          d_psi_blk, (cuDoubleComplex *)d_grid3d_tau);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan_tau, (cufftDoubleComplex *)d_grid3d_tau,
                                      (cufftDoubleComplex *)d_grid3d_tau, CUFFT_INVERSE));
      kernel_vpsi_mul_ndim1<<<grid_r3, threads, 0, g_stream>>>(
          nrl, nblk_fft, g_dav.d_vtau, (cuDoubleComplex *)d_grid3d_tau);
      VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan_tau, (cufftDoubleComplex *)d_grid3d_tau,
                                      (cufftDoubleComplex *)d_grid3d_tau, CUFFT_FORWARD));
      kernel_gather_div3_htaupsi_add<<<grid_g, threads, 0, g_stream>>>(
          ngl, nrl, nblk, neg_half_scale, g_dav.d_idx3d, g_dav.d_gvec_soa,
          (const cuDoubleComplex *)d_grid3d_tau, d_hpsi_blk);
    }
  }
}

void vespaw_gpu_dav_hpsi(int in_slot, int out_slot, int nact, int npro,
                         const void *h_hproj, int compute_dnorm0,
                         double *h_dnorm0) {
  if (!g_dav.active || nact <= 0 || npro != g_dav.npro ||
      in_slot < 0 || in_slot > 4 || out_slot < 0 || out_slot > 4) {
    return;
  }
  int ngl = g_dav.ngl;
  int ndim = g_dav.ndim;
  int tsuper = g_dav.tsuper;
  const cuDoubleComplex *d_in_all = (const cuDoubleComplex *)g_dav.buf[in_slot];
  cuDoubleComplex *d_out_all = (cuDoubleComplex *)g_dav.buf[out_slot];

  dav_vpsi_vtau_core(in_slot, out_slot, nact);

  /* 2. Single in-place ADDPRO directly into d_out_all (zero D2D copies) */
  ProCacheEntry &pe = g_procache_lru[g_procache_active_slot];
  pe.last_used = ++g_procache_clock;
  const cuDoubleComplex *d_pro = (const cuDoubleComplex *)pe.d_pro;

  int nb_eff = ndim * nact;
  size_t proj_elems = (size_t)nb_eff * (size_t)npro;
  const cuDoubleComplex *hh = (const cuDoubleComplex *)h_hproj;
  if (is_matrix_real_c8(hh, proj_elems)) {
    size_t rb = proj_elems * sizeof(double);
    double *h_pin = (double *)pinned_get(rb);
    pack_real_c8_to_r8(hh, h_pin, proj_elems);
    void *d_hp = arena_get(SLOT_PRO_TMP1, rb);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_hp, h_pin, rb, cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
    double one_r = 1.0;
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_T,
                                    2 * ngl, nb_eff, npro,
                                    &one_r,
                                    (const double *)d_pro, 2 * ngl,
                                    (const double *)d_hp, nb_eff,
                                    &one_r,
                                    (double *)d_out_all, 2 * ngl));
    ++g_real_gemm_calls;
  } else {
    size_t cb = proj_elems * sizeof(cuDoubleComplex);
    void *h_pin = pinned_get(cb);
    memcpy(h_pin, hh, cb);
    void *d_hp = arena_get(SLOT_PRO_TMP1, cb);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_hp, h_pin, cb, cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
    cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_T,
                                    ngl, nb_eff, npro,
                                    &one, d_pro, ngl,
                                    (const cuDoubleComplex *)d_hp, nb_eff,
                                    &one, d_out_all, ngl));
  }

  if (tsuper && g_dav.ngamma > 0) {
    kernel_zero_imag_at_ngamma<<<(unsigned)block_grid_1d((size_t)nact, 256), 256, 0, g_stream>>>(
        ngl, nact, g_dav.ngamma, d_out_all);
  }

  /* 3. Optional plane-wave part of DNORM0 = <in|in>_PW */
  if (compute_dnorm0 && h_dnorm0) {
    void *d_dn = arena_get(SLOT_RHO, (size_t)nact * sizeof(double));
    VESPAW_CUDA_CHECK(cudaMemsetAsync(d_dn, 0, (size_t)nact * sizeof(double), g_stream));
    int dch = compute_reduce_chunks((size_t)ngl * (size_t)ndim, nact);
    kernel_dotdiag_c8<<<dim3((unsigned)dch, (unsigned)nact), 256, 0, g_stream>>>(
        ngl, ndim, nact, tsuper, g_dav.ngamma, g_dav.gweight1,
        d_in_all, d_in_all, (double *)d_dn);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_dnorm0, d_dn, (size_t)nact * sizeof(double),
                                      cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  }
}

void vespaw_gpu_dav_scalarproduct(int slot1, int col1, int n1,
                                  int slot2, int col2, int n2,
                                  int is_hermitian, void *h_prod) {
  if (!g_dav.active || n1 <= 0 || n2 <= 0) return;
  const cuDoubleComplex *d_f1 =
      ((const cuDoubleComplex *)g_dav.buf[slot1]) + (size_t)col1 * (size_t)g_dav.ng;
  const cuDoubleComplex *d_f2 =
      ((const cuDoubleComplex *)g_dav.buf[slot2]) + (size_t)col2 * (size_t)g_dav.ng;
  size_t prod_bytes = (size_t)n1 * (size_t)n2 * sizeof(cuDoubleComplex);
  void *d_prod = arena_get(SLOT_Z, prod_bytes);

  dim3 blk(16, 16);
  dim3 grd((unsigned)((n1 + 15) / 16), (unsigned)((n2 + 15) / 16));
  int ng = g_dav.ng, ngl = g_dav.ngl, ndim = g_dav.ndim;
  int tsuper = g_dav.tsuper, ngamma = g_dav.ngamma;
  double gweight1 = g_dav.gweight1;

  if (g_real_wf && ndim == 1) {
    void *d_prod_r = arena_get(SLOT_PRO_TMP1, (size_t)n1 * (size_t)n2 * sizeof(double));
    double alpha_r = tsuper ? 1.0 : gweight1;
    double zero_r = 0.0;
    if (is_hermitian && n1 == n2) {
      VESPAW_CUBLAS_CHECK(cublasDsyrk(g_cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T,
                                      n1, 2 * ng, &alpha_r,
                                      (const double *)d_f1, 2 * ng,
                                      &zero_r, (double *)d_prod_r, n1));
      if (tsuper) {
        if (n1 > 1) kernel_mirror_upper_r8<<<grd, blk, 0, g_stream>>>(n1, (double *)d_prod_r);
        kernel_adjust_tsuper_r8<<<grd, blk, 0, g_stream>>>(
            n1, n2, ngl, ndim, ngamma, gweight1, d_f1, d_f2, (double *)d_prod_r);
        size_t ntot = (size_t)n1 * (size_t)n2;
        kernel_r8_to_c8<<<(unsigned)block_grid_1d(ntot, 256), 256, 0, g_stream>>>(
            ntot, (const double *)d_prod_r, (cuDoubleComplex *)d_prod);
      } else {
        kernel_mirror_upper_r8_to_c8<<<grd, blk, 0, g_stream>>>(
            n1, (const double *)d_prod_r, (cuDoubleComplex *)d_prod);
      }
    } else {
      VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
                                      n1, n2, 2 * ng, &alpha_r,
                                      (const double *)d_f1, 2 * ng,
                                      (const double *)d_f2, 2 * ng,
                                      &zero_r, (double *)d_prod_r, n1));
      if (tsuper) {
        kernel_adjust_tsuper_r8<<<grd, blk, 0, g_stream>>>(
            n1, n2, ngl, ndim, ngamma, gweight1, d_f1, d_f2, (double *)d_prod_r);
      }
      size_t ntot = (size_t)n1 * (size_t)n2;
      kernel_r8_to_c8<<<(unsigned)block_grid_1d(ntot, 256), 256, 0, g_stream>>>(
          ntot, (const double *)d_prod_r, (cuDoubleComplex *)d_prod);
    }
    ++g_real_gemm_calls;
  } else {
    if (is_hermitian && n1 == n2) {
      double alpha_r = tsuper ? 1.0 : gweight1;
      double beta_r = 0.0;
      VESPAW_CUBLAS_CHECK(cublasZherk(g_cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_C,
                                      n1, ng, &alpha_r, d_f1, ng,
                                      &beta_r, (cuDoubleComplex *)d_prod, n1));
      if (n1 > 1) {
        kernel_mirror_upper_to_lower_c8<<<grd, blk, 0, g_stream>>>(
            n1, (cuDoubleComplex *)d_prod);
      }
    } else {
      cuDoubleComplex alpha = make_cuDoubleComplex(tsuper ? 1.0 : gweight1, 0.0);
      cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);
      VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_C, CUBLAS_OP_N,
                                      n1, n2, ng, &alpha, d_f1, ng, d_f2, ng,
                                      &zero, (cuDoubleComplex *)d_prod, n1));
    }
    if (tsuper) {
      kernel_adjust_tsuper_gweight<<<grd, blk, 0, g_stream>>>(
          n1, n2, ngl, ndim, tsuper, ngamma, gweight1, d_f1, d_f2,
          (cuDoubleComplex *)d_prod);
    }
  }
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_prod, d_prod, prod_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
}

void vespaw_gpu_dav_subtract(int col_p, int nb1, int nb2, const void *h_s) {
  if (!g_dav.active || nb1 <= 0 || nb2 <= 0) return;
  int m = g_dav.ng;
  size_t nele = (size_t)nb1 * (size_t)nb2;
  const cuDoubleComplex *hs = (const cuDoubleComplex *)h_s;
  int use_real = is_matrix_real_c8(hs, nele);
  if (use_real) {
    size_t rb = nele * sizeof(double);
    double *h_pin = (double *)pinned_get(rb);
    for (size_t i = 0; i < nele; ++i) h_pin[i] = -cuCreal(hs[i]);
    void *d_ms = arena_get(SLOT_Y, rb);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_ms, h_pin, rb, cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
    double one_r = 1.0;
    for (int s = 0; s < 2; ++s) {
      const double *d_p = (const double *)(((const cuDoubleComplex *)g_dav.buf[s]) + (size_t)col_p * (size_t)m);
      double *d_d = (double *)g_dav.buf[2 + s];
      VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                      2 * m, nb2, nb1, &one_r,
                                      d_p, 2 * m, (const double *)d_ms, nb1,
                                      &one_r, d_d, 2 * m));
    }
    ++g_real_gemm_calls;
  } else {
    size_t cb = nele * sizeof(cuDoubleComplex);
    cuDoubleComplex *h_pin = (cuDoubleComplex *)pinned_get(cb);
    for (size_t i = 0; i < nele; ++i) {
      h_pin[i] = make_cuDoubleComplex(-cuCreal(hs[i]), -cuCimag(hs[i]));
    }
    void *d_ms = arena_get(SLOT_Y, cb);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_ms, h_pin, cb, cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
    cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
    for (int s = 0; s < 2; ++s) {
      const cuDoubleComplex *d_p = ((const cuDoubleComplex *)g_dav.buf[s]) + (size_t)col_p * (size_t)m;
      cuDoubleComplex *d_d = (cuDoubleComplex *)g_dav.buf[2 + s];
      VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                      m, nb2, nb1, &one,
                                      d_p, m, (const cuDoubleComplex *)d_ms, nb1,
                                      &one, d_d, m));
    }
  }
  if (g_dav.d_minusg) {
    dav_symmetrize_tinv_pair(nb2, g_dav.buf[2], g_dav.buf[3]);
  }
}

static void dav_contract_ritz_dev_r8(int nact, int nd_cols,
                                     const double *d_t1, int ldt1,
                                     const double *d_t2, int ldt2,
                                     int update_h) {
  int m = g_dav.ng;
  int nslots = update_h ? 2 : 1;
  size_t act_bytes = (size_t)m * (size_t)nact * sizeof(cuDoubleComplex);
  double one_r = 1.0, zero_r = 0.0;
  for (int s = 0; s < nslots; ++s) {
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                    2 * m, nact, nact, &one_r,
                                    (const double *)g_dav.buf[s], 2 * m,
                                    d_t1, ldt1,
                                    &zero_r, (double *)g_dav.buf[4], 2 * m));
    if (nd_cols > 0 && d_t2 != nullptr) {
      VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                      2 * m, nact, nd_cols, &one_r,
                                      (const double *)g_dav.buf[2 + s], 2 * m,
                                      d_t2, ldt2,
                                      &one_r, (double *)g_dav.buf[4], 2 * m));
    }
    if (nact == g_dav.nb) {
      void *tmp = g_dav.buf[s];
      g_dav.buf[s] = g_dav.buf[4];
      g_dav.buf[4] = tmp;
    } else {
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.buf[s], g_dav.buf[4], act_bytes,
                                        cudaMemcpyDeviceToDevice, g_stream));
    }
  }
  if (g_dav.d_minusg) {
    dav_symmetrize_tinv_pair(nact, g_dav.buf[0], (nslots == 2) ? g_dav.buf[1] : nullptr);
  }
  if (g_dav.has_proj_gpu && g_dav.proj_is_real) {
    int npro = g_dav.npro;
    size_t p_act_bytes = (size_t)npro * (size_t)nact * sizeof(double);
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                    npro, nact, nact, &one_r,
                                    (const double *)g_dav.d_prb, npro,
                                    d_t1, ldt1,
                                    &zero_r, (double *)g_dav.d_pwork, npro));
    if (nd_cols > 0 && d_t2 != nullptr) {
      VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                      npro, nact, nd_cols, &one_r,
                                      (const double *)g_dav.d_pd, npro,
                                      d_t2, ldt2,
                                      &one_r, (double *)g_dav.d_pwork, npro));
    }
    if (nact == g_dav.nb) {
      void *tmp_p = g_dav.d_prb;
      g_dav.d_prb = g_dav.d_pwork;
      g_dav.d_pwork = tmp_p;
    } else {
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.d_prb, g_dav.d_pwork, p_act_bytes,
                                        cudaMemcpyDeviceToDevice, g_stream));
    }
  }
  ++g_real_gemm_calls;
}

void vespaw_gpu_dav_contract_ritz(int nact, int nd_cols, const void *h_t1,
                                  const void *h_t2, int update_h) {
  if (!g_dav.active || nact <= 0) return;
  int m = g_dav.ng;
  int nslots = update_h ? 2 : 1;
  size_t e1 = (size_t)nact * (size_t)nact;
  size_t e2 = (nd_cols > 0) ? (size_t)nd_cols * (size_t)nact : 0;
  const cuDoubleComplex *ht1 = (const cuDoubleComplex *)h_t1;
  const cuDoubleComplex *ht2 = (const cuDoubleComplex *)h_t2;
  int use_real = is_matrix_real_c8(ht1, e1) &&
                 (nd_cols <= 0 || is_matrix_real_c8(ht2, e2));

  size_t act_bytes = (size_t)m * (size_t)nact * sizeof(cuDoubleComplex);

  if (use_real) {
    size_t r1 = e1 * sizeof(double);
    size_t r2 = e2 * sizeof(double);
    double *h_pin = (double *)pinned_get(r1 + r2);
    pack_real_c8_to_r8(ht1, h_pin, e1);
    if (nd_cols > 0) pack_real_c8_to_r8(ht2, h_pin + e1, e2);
    void *d_t = arena_get(SLOT_Y, r1 + r2);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_t, h_pin, r1 + r2, cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
    const double *d_t1 = (const double *)d_t;
    const double *d_t2 = ((const double *)d_t) + e1;
    dav_contract_ritz_dev_r8(nact, nd_cols, d_t1, nact,
                             (nd_cols > 0) ? d_t2 : nullptr,
                             (nd_cols > 0) ? nd_cols : nact, update_h);
    if (g_dav.has_proj_gpu && !g_dav.proj_is_real) {
      int npro = g_dav.npro;
      size_t p_act_bytes = (size_t)npro * (size_t)nact * sizeof(cuDoubleComplex);
      size_t c1_p = e1 * sizeof(cuDoubleComplex);
      size_t c2_p = e2 * sizeof(cuDoubleComplex);
      void *d_tc = arena_get(SLOT_PRO_TMP1, c1_p + c2_p);
      cuDoubleComplex *d_t1c = (cuDoubleComplex *)d_tc;
      cuDoubleComplex *d_t2c = d_t1c + e1;
      kernel_r8_to_c8<<<(unsigned)block_grid_1d(e1, 256), 256, 0, g_stream>>>(e1, d_t1, d_t1c);
      if (nd_cols > 0) {
        kernel_r8_to_c8<<<(unsigned)block_grid_1d(e2, 256), 256, 0, g_stream>>>(e2, d_t2, d_t2c);
      }
      cuDoubleComplex one_c = make_cuDoubleComplex(1.0, 0.0), zero_c = make_cuDoubleComplex(0.0, 0.0);
      VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                      npro, nact, nact, &one_c,
                                      (const cuDoubleComplex *)g_dav.d_prb, npro,
                                      d_t1c, nact,
                                      &zero_c, (cuDoubleComplex *)g_dav.d_pwork, npro));
      if (nd_cols > 0) {
        VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                        npro, nact, nd_cols, &one_c,
                                        (const cuDoubleComplex *)g_dav.d_pd, npro,
                                        d_t2c, nd_cols,
                                        &one_c, (cuDoubleComplex *)g_dav.d_pwork, npro));
      }
      if (nact == g_dav.nb) {
        void *tmp_p = g_dav.d_prb;
        g_dav.d_prb = g_dav.d_pwork;
        g_dav.d_pwork = tmp_p;
      } else {
        VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.d_prb, g_dav.d_pwork, p_act_bytes,
                                          cudaMemcpyDeviceToDevice, g_stream));
      }
    }
  } else {
    size_t c1 = e1 * sizeof(cuDoubleComplex);
    size_t c2 = e2 * sizeof(cuDoubleComplex);
    cuDoubleComplex *h_pin = (cuDoubleComplex *)pinned_get(c1 + c2);
    memcpy(h_pin, ht1, c1);
    if (nd_cols > 0) memcpy(h_pin + e1, ht2, c2);
    void *d_t = arena_get(SLOT_Y, c1 + c2);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_t, h_pin, c1 + c2, cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
    const void *d_t1 = d_t;
    const void *d_t2 = (nd_cols > 0) ? (const void *)(((const cuDoubleComplex *)d_t) + e1) : nullptr;
    cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0), zero = make_cuDoubleComplex(0.0, 0.0);
    for (int s = 0; s < nslots; ++s) {
      VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                      m, nact, nact, &one,
                                      (const cuDoubleComplex *)g_dav.buf[s], m,
                                      (const cuDoubleComplex *)d_t1, nact,
                                      &zero, (cuDoubleComplex *)g_dav.buf[4], m));
      if (nd_cols > 0) {
        VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                        m, nact, nd_cols, &one,
                                        (const cuDoubleComplex *)g_dav.buf[2 + s], m,
                                        (const cuDoubleComplex *)d_t2, nd_cols,
                                        &one, (cuDoubleComplex *)g_dav.buf[4], m));
      }
      if (nact == g_dav.nb) {
        void *tmp = g_dav.buf[s];
        g_dav.buf[s] = g_dav.buf[4];
        g_dav.buf[4] = tmp;
      } else {
        VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.buf[s], g_dav.buf[4], act_bytes,
                                          cudaMemcpyDeviceToDevice, g_stream));
      }
    }
    if (g_dav.d_minusg) {
      dav_symmetrize_tinv_pair(nact, g_dav.buf[0], (nslots == 2) ? g_dav.buf[1] : nullptr);
    }
    if (g_dav.has_proj_gpu) {
      int npro = g_dav.npro;
      size_t p_act_bytes = (size_t)npro * (size_t)nact *
                           (g_dav.proj_is_real ? sizeof(double) : sizeof(cuDoubleComplex));
      if (!g_dav.proj_is_real) {
        VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                        npro, nact, nact, &one,
                                        (const cuDoubleComplex *)g_dav.d_prb, npro,
                                        (const cuDoubleComplex *)d_t1, nact,
                                        &zero, (cuDoubleComplex *)g_dav.d_pwork, npro));
        if (nd_cols > 0) {
          VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                          npro, nact, nd_cols, &one,
                                          (const cuDoubleComplex *)g_dav.d_pd, npro,
                                          (const cuDoubleComplex *)d_t2, nd_cols,
                                          &one, (cuDoubleComplex *)g_dav.d_pwork, npro));
        }
      } else {
        size_t r1_p = e1 * sizeof(double);
        size_t r2_p = e2 * sizeof(double);
        double *h_tr = (double *)pinned_get(r1_p + r2_p);
        pack_real_c8_to_r8(ht1, h_tr, e1);
        if (nd_cols > 0) pack_real_c8_to_r8(ht2, h_tr + e1, e2);
        void *d_tr = arena_get(SLOT_PRO_TMP1, r1_p + r2_p);
        VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tr, h_tr, r1_p + r2_p, cudaMemcpyHostToDevice, g_stream));
        VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
        g_dav_h2d_pending = 1;
        double one_r = 1.0, zero_r = 0.0;
        VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                        npro, nact, nact, &one_r,
                                        (const double *)g_dav.d_prb, npro,
                                        (const double *)d_tr, nact,
                                        &zero_r, (double *)g_dav.d_pwork, npro));
        if (nd_cols > 0) {
          VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                          npro, nact, nd_cols, &one_r,
                                          (const double *)g_dav.d_pd, npro,
                                          ((const double *)d_tr) + e1, nd_cols,
                                          &one_r, (double *)g_dav.d_pwork, npro));
        }
      }
      if (nact == g_dav.nb) {
        void *tmp_p = g_dav.d_prb;
        g_dav.d_prb = g_dav.d_pwork;
        g_dav.d_pwork = tmp_p;
      } else {
        VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.d_prb, g_dav.d_pwork, p_act_bytes,
                                          cudaMemcpyDeviceToDevice, g_stream));
      }
    }
  }
}

static void dav_apply_dh_gpu(int ncol, const void *d_in, void *d_out) {
  dim3 grd((unsigned)block_grid_1d((size_t)g_dav.npro, 256), (unsigned)ncol);
  if (g_dav.proj_is_real) {
    kernel_dav_apply_atom_op_r8<<<grd, 256, 0, g_stream>>>(
        g_dav.npro, ncol, g_dav.lmnxx,
        g_dav.d_pro2atom, g_dav.d_atom_ip0, g_dav.d_atom_lmnx,
        (const double *)g_dav.d_dh_atom, nullptr,
        (const double *)d_in, (double *)d_out);
  } else {
    kernel_dav_apply_atom_op_c8_dh<<<grd, 256, 0, g_stream>>>(
        g_dav.npro, ncol, g_dav.lmnxx,
        g_dav.d_pro2atom, g_dav.d_atom_ip0, g_dav.d_atom_lmnx,
        (const cuDoubleComplex *)g_dav.d_dh_atom,
        (const cuDoubleComplex *)d_in, (cuDoubleComplex *)d_out);
  }
}

static void dav_apply_do_gpu(int ncol, const void *d_in, void *d_out,
                             const double *d_eps) {
  dim3 grd((unsigned)block_grid_1d((size_t)g_dav.npro, 256), (unsigned)ncol);
  if (g_dav.proj_is_real) {
    kernel_dav_apply_atom_op_r8<<<grd, 256, 0, g_stream>>>(
        g_dav.npro, ncol, g_dav.lmnxx,
        g_dav.d_pro2atom, g_dav.d_atom_ip0, g_dav.d_atom_lmnx,
        g_dav.d_do_atom, d_eps,
        (const double *)d_in, (double *)d_out);
  } else {
    kernel_dav_apply_atom_op_c8_do<<<grd, 256, 0, g_stream>>>(
        g_dav.npro, ncol, g_dav.lmnxx,
        g_dav.d_pro2atom, g_dav.d_atom_ip0, g_dav.d_atom_lmnx,
        g_dav.d_do_atom, d_eps,
        (const cuDoubleComplex *)d_in, (cuDoubleComplex *)d_out);
  }
}

/* Computes <buf[slot1][:, col1..] | buf[slot2][:, col2..]>_PW into d_out.
 * When out_as_real == 0 and g_real_wf && ndim == 1, uses SLOT_PRO_TMP1 as scratch.
 * When out_as_real == 1, writes double directly into d_out without touching SLOT_PRO_TMP1. */
static void dav_pw_scalarproduct_dev(int slot1, int col1, int n1,
                                     int slot2, int col2, int n2,
                                     int is_hermitian, int out_as_real,
                                     void *d_out) {
  const cuDoubleComplex *d_f1 =
      ((const cuDoubleComplex *)g_dav.buf[slot1]) + (size_t)col1 * (size_t)g_dav.ng;
  const cuDoubleComplex *d_f2 =
      ((const cuDoubleComplex *)g_dav.buf[slot2]) + (size_t)col2 * (size_t)g_dav.ng;
  dim3 blk(16, 16);
  dim3 grd((unsigned)((n1 + 15) / 16), (unsigned)((n2 + 15) / 16));
  int ng = g_dav.ng, ngl = g_dav.ngl, ndim = g_dav.ndim;
  int tsuper = g_dav.tsuper, ngamma = g_dav.ngamma;
  double gweight1 = g_dav.gweight1;

  if (out_as_real) {
    double *d_prod_r = (double *)d_out;
    double alpha_r = tsuper ? 1.0 : gweight1;
    double zero_r = 0.0;
    if (is_hermitian && n1 == n2) {
      VESPAW_CUBLAS_CHECK(cublasDsyrk(g_cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T,
                                      n1, 2 * ng, &alpha_r,
                                      (const double *)d_f1, 2 * ng,
                                      &zero_r, d_prod_r, n1));
      if (n1 > 1) kernel_mirror_upper_r8<<<grd, blk, 0, g_stream>>>(n1, d_prod_r);
      if (tsuper) {
        kernel_adjust_tsuper_r8<<<grd, blk, 0, g_stream>>>(
            n1, n2, ngl, ndim, ngamma, gweight1, d_f1, d_f2, d_prod_r);
      }
    } else {
      VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
                                      n1, n2, 2 * ng, &alpha_r,
                                      (const double *)d_f1, 2 * ng,
                                      (const double *)d_f2, 2 * ng,
                                      &zero_r, d_prod_r, n1));
      if (tsuper) {
        kernel_adjust_tsuper_r8<<<grd, blk, 0, g_stream>>>(
            n1, n2, ngl, ndim, ngamma, gweight1, d_f1, d_f2, d_prod_r);
      }
    }
    ++g_real_gemm_calls;
  } else if (g_real_wf && ndim == 1) {
    void *d_prod_r = arena_get(SLOT_PRO_TMP1, (size_t)n1 * (size_t)n2 * sizeof(double));
    double alpha_r = tsuper ? 1.0 : gweight1;
    double zero_r = 0.0;
    if (is_hermitian && n1 == n2) {
      VESPAW_CUBLAS_CHECK(cublasDsyrk(g_cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_T,
                                      n1, 2 * ng, &alpha_r,
                                      (const double *)d_f1, 2 * ng,
                                      &zero_r, (double *)d_prod_r, n1));
      if (tsuper) {
        if (n1 > 1) kernel_mirror_upper_r8<<<grd, blk, 0, g_stream>>>(n1, (double *)d_prod_r);
        kernel_adjust_tsuper_r8<<<grd, blk, 0, g_stream>>>(
            n1, n2, ngl, ndim, ngamma, gweight1, d_f1, d_f2, (double *)d_prod_r);
        size_t ntot = (size_t)n1 * (size_t)n2;
        kernel_r8_to_c8<<<(unsigned)block_grid_1d(ntot, 256), 256, 0, g_stream>>>(
            ntot, (const double *)d_prod_r, (cuDoubleComplex *)d_out);
      } else {
        kernel_mirror_upper_r8_to_c8<<<grd, blk, 0, g_stream>>>(
            n1, (const double *)d_prod_r, (cuDoubleComplex *)d_out);
      }
    } else {
      VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
                                      n1, n2, 2 * ng, &alpha_r,
                                      (const double *)d_f1, 2 * ng,
                                      (const double *)d_f2, 2 * ng,
                                      &zero_r, (double *)d_prod_r, n1));
      if (tsuper) {
        kernel_adjust_tsuper_r8<<<grd, blk, 0, g_stream>>>(
            n1, n2, ngl, ndim, ngamma, gweight1, d_f1, d_f2, (double *)d_prod_r);
      }
      size_t ntot = (size_t)n1 * (size_t)n2;
      kernel_r8_to_c8<<<(unsigned)block_grid_1d(ntot, 256), 256, 0, g_stream>>>(
          ntot, (const double *)d_prod_r, (cuDoubleComplex *)d_out);
    }
    ++g_real_gemm_calls;
  } else {
    if (is_hermitian && n1 == n2) {
      double alpha_r = tsuper ? 1.0 : gweight1;
      double beta_r = 0.0;
      VESPAW_CUBLAS_CHECK(cublasZherk(g_cublas, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_C,
                                      n1, ng, &alpha_r, d_f1, ng,
                                      &beta_r, (cuDoubleComplex *)d_out, n1));
      if (n1 > 1) {
        kernel_mirror_upper_to_lower_c8<<<grd, blk, 0, g_stream>>>(
            n1, (cuDoubleComplex *)d_out);
      }
    } else {
      cuDoubleComplex alpha = make_cuDoubleComplex(tsuper ? 1.0 : gweight1, 0.0);
      cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);
      VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_C, CUBLAS_OP_N,
                                      n1, n2, ng, &alpha, d_f1, ng, d_f2, ng,
                                      &zero, (cuDoubleComplex *)d_out, n1));
    }
    if (tsuper) {
      kernel_adjust_tsuper_gweight<<<grd, blk, 0, g_stream>>>(
          n1, n2, ngl, ndim, tsuper, ngamma, gweight1, d_f1, d_f2,
          (cuDoubleComplex *)d_out);
    }
  }
}

static void dav_add_proj_overlap_dev(int n1, const void *d_p1,
                                     int n2, const void *d_op2,
                                     int out_as_real, void *d_out) {
  int npro = g_dav.npro;
  if (n1 <= 0 || n2 <= 0 || npro <= 0) return;
  if (out_as_real) {
    double one = 1.0;
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
                                    n1, n2, npro, &one,
                                    (const double *)d_p1, npro,
                                    (const double *)d_op2, npro,
                                    &one, (double *)d_out, n1));
  } else {
    cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_C, CUBLAS_OP_N,
                                    n1, n2, npro, &one,
                                    (const cuDoubleComplex *)d_p1, npro,
                                    (const cuDoubleComplex *)d_op2, npro,
                                    &one, (cuDoubleComplex *)d_out, n1));
  }
}

static void dav_ortho_step_gpu(int col_p, int n_p, int nact) {
  int npro = g_dav.npro;
  int m = g_dav.ng;
  int is_real = g_dav.proj_is_real;
  size_t s_elems = (size_t)n_p * (size_t)nact;
  size_t s_bytes = s_elems * (is_real ? sizeof(double) : sizeof(cuDoubleComplex));
  void *d_s = arena_get(SLOT_Z, s_bytes);
  dav_pw_scalarproduct_dev(0, col_p, n_p, 2, 0, nact, 0, is_real, d_s);
  if (is_real) {
    const double *d_prb_sub = ((const double *)g_dav.d_prb) + (size_t)col_p * (size_t)npro;
    dav_add_proj_overlap_dev(n_p, d_prb_sub, nact, g_dav.d_oproj, 1, d_s);
    double neg_one = -1.0, one = 1.0;
    for (int s = 0; s < 2; ++s) {
      const double *d_p =
          (const double *)(((const cuDoubleComplex *)g_dav.buf[s]) + (size_t)col_p * (size_t)m);
      double *d_d = (double *)g_dav.buf[2 + s];
      VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                      2 * m, nact, n_p, &neg_one,
                                      d_p, 2 * m, (const double *)d_s, n_p,
                                      &one, d_d, 2 * m));
    }
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                    npro, nact, n_p, &neg_one,
                                    d_prb_sub, npro, (const double *)d_s, n_p,
                                    &one, (double *)g_dav.d_pd, npro));
  } else {
    const cuDoubleComplex *d_prb_sub =
        ((const cuDoubleComplex *)g_dav.d_prb) + (size_t)col_p * (size_t)npro;
    dav_add_proj_overlap_dev(n_p, d_prb_sub, nact, g_dav.d_oproj, 0, d_s);
    cuDoubleComplex neg_one = make_cuDoubleComplex(-1.0, 0.0);
    cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
    for (int s = 0; s < 2; ++s) {
      const cuDoubleComplex *d_p =
          ((const cuDoubleComplex *)g_dav.buf[s]) + (size_t)col_p * (size_t)m;
      cuDoubleComplex *d_d = (cuDoubleComplex *)g_dav.buf[2 + s];
      VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                      m, nact, n_p, &neg_one,
                                      d_p, m, (const cuDoubleComplex *)d_s, n_p,
                                      &one, d_d, m));
    }
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                    npro, nact, n_p, &neg_one,
                                    d_prb_sub, npro, (const cuDoubleComplex *)d_s, n_p,
                                    &one, (cuDoubleComplex *)g_dav.d_pd, npro));
  }
  dav_apply_do_gpu(nact, g_dav.d_pd, g_dav.d_oproj, nullptr);
}

void vespaw_gpu_dav_proj_begin(int nat, int lmnxx, int npro, int nb, int trealsub,
                               const int *h_atom_ip0, const int *h_atom_lmnx,
                               const void *h_dh_ispin, const double *h_do_atom,
                               const void *h_proj, int *active_out) {
  if (active_out) *active_out = 0;
  g_dav.has_proj_gpu = 0;
  if (!g_dav.active || g_dav.ndim != 1 || npro != g_dav.npro || nb != g_dav.nb ||
      nat <= 0 || lmnxx <= 0 || npro <= 0 ||
      !h_atom_ip0 || !h_atom_lmnx || !h_dh_ispin || !h_do_atom || !h_proj) {
    return;
  }
  size_t mat_elems = (size_t)lmnxx * (size_t)lmnxx * (size_t)nat;
  size_t proj_elems = (size_t)npro * (size_t)nb;
  const cuDoubleComplex *hdh = (const cuDoubleComplex *)h_dh_ispin;
  const cuDoubleComplex *hp = (const cuDoubleComplex *)h_proj;
  int is_real = (g_real_wf && trealsub &&
                 is_matrix_real_c8(hdh, mat_elems) &&
                 is_matrix_real_c8(hp, proj_elems)) ? 1 : 0;

  if ((size_t)npro > g_dav.meta_cap_npro) {
    if (g_dav.d_pro2atom) VESPAW_CUDA_CHECK(cudaFree(g_dav.d_pro2atom));
    VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.d_pro2atom, (size_t)npro * sizeof(int)));
    g_dav.meta_cap_npro = (size_t)npro;
  }
  if ((size_t)nat > g_dav.meta_cap_nat) {
    if (g_dav.d_atom_ip0) VESPAW_CUDA_CHECK(cudaFree(g_dav.d_atom_ip0));
    if (g_dav.d_atom_lmnx) VESPAW_CUDA_CHECK(cudaFree(g_dav.d_atom_lmnx));
    VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.d_atom_ip0, (size_t)nat * sizeof(int)));
    VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.d_atom_lmnx, (size_t)nat * sizeof(int)));
    g_dav.meta_cap_nat = (size_t)nat;
  }
  size_t dh_bytes = mat_elems * (is_real ? sizeof(double) : sizeof(cuDoubleComplex));
  if (dh_bytes > g_dav.dh_cap) {
    if (g_dav.d_dh_atom) VESPAW_CUDA_CHECK(cudaFree(g_dav.d_dh_atom));
    VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.d_dh_atom, dh_bytes));
    g_dav.dh_cap = dh_bytes;
  }
  size_t do_bytes = mat_elems * sizeof(double);
  if (do_bytes > g_dav.do_cap) {
    if (g_dav.d_do_atom) VESPAW_CUDA_CHECK(cudaFree(g_dav.d_do_atom));
    VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.d_do_atom, do_bytes));
    g_dav.do_cap = do_bytes;
  }
  size_t pmat_bytes = proj_elems * (is_real ? sizeof(double) : sizeof(cuDoubleComplex));
  if (pmat_bytes > g_dav.proj_mat_cap) {
    if (g_dav.d_prb) VESPAW_CUDA_CHECK(cudaFree(g_dav.d_prb));
    if (g_dav.d_pd) VESPAW_CUDA_CHECK(cudaFree(g_dav.d_pd));
    if (g_dav.d_pwork) VESPAW_CUDA_CHECK(cudaFree(g_dav.d_pwork));
    if (g_dav.d_hproj) VESPAW_CUDA_CHECK(cudaFree(g_dav.d_hproj));
    if (g_dav.d_oproj) VESPAW_CUDA_CHECK(cudaFree(g_dav.d_oproj));
    VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.d_prb, pmat_bytes));
    VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.d_pd, pmat_bytes));
    VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.d_pwork, pmat_bytes));
    VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.d_hproj, pmat_bytes));
    VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.d_oproj, pmat_bytes));
    g_dav.proj_mat_cap = pmat_bytes;
  }
  if ((size_t)nb > g_dav.dnorm0_cap) {
    if (g_dav.d_dnorm0) VESPAW_CUDA_CHECK(cudaFree(g_dav.d_dnorm0));
    VESPAW_CUDA_CHECK(cudaMalloc(&g_dav.d_dnorm0, (size_t)nb * sizeof(double)));
    g_dav.dnorm0_cap = (size_t)nb;
  }

  int *h_pro2atom = (int *)malloc((size_t)npro * sizeof(int));
  int *h_ip0 = (int *)malloc((size_t)nat * sizeof(int));
  for (int i = 0; i < npro; ++i) h_pro2atom[i] = -1;
  for (int iat = 0; iat < nat; ++iat) {
    int ip0 = h_atom_ip0[iat] - 1;
    int lmnx = h_atom_lmnx[iat];
    h_ip0[iat] = ip0;
    for (int l = 0; l < lmnx; ++l) {
      if (ip0 + l >= 0 && ip0 + l < npro) h_pro2atom[ip0 + l] = iat;
    }
  }
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.d_pro2atom, h_pro2atom,
                                    (size_t)npro * sizeof(int),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.d_atom_ip0, h_ip0,
                                    (size_t)nat * sizeof(int),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.d_atom_lmnx, h_atom_lmnx,
                                    (size_t)nat * sizeof(int),
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.d_do_atom, h_do_atom, do_bytes,
                                    cudaMemcpyHostToDevice, g_stream));
  if (is_real) {
    double *h_dh_r = (double *)malloc(dh_bytes);
    pack_real_c8_to_r8(hdh, h_dh_r, mat_elems);
    double *h_prb_r = (double *)malloc(pmat_bytes);
    for (int ip = 0; ip < npro; ++ip) {
      for (int ib = 0; ib < nb; ++ib) {
        h_prb_r[(size_t)ip + (size_t)ib * (size_t)npro] =
            cuCreal(hp[(size_t)ib + (size_t)ip * (size_t)nb]);
      }
    }
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.d_dh_atom, h_dh_r, dh_bytes,
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.d_prb, h_prb_r, pmat_bytes,
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    free(h_dh_r);
    free(h_prb_r);
  } else {
    cuDoubleComplex *h_prb_c = (cuDoubleComplex *)malloc(pmat_bytes);
    for (int ip = 0; ip < npro; ++ip) {
      for (int ib = 0; ib < nb; ++ib) {
        h_prb_c[(size_t)ip + (size_t)ib * (size_t)npro] =
            hp[(size_t)ib + (size_t)ip * (size_t)nb];
      }
    }
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.d_dh_atom, hdh, dh_bytes,
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_dav.d_prb, h_prb_c, pmat_bytes,
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    free(h_prb_c);
  }
  free(h_pro2atom);
  free(h_ip0);

  g_dav.nat = nat;
  g_dav.lmnxx = lmnxx;
  g_dav.proj_is_real = is_real;
  g_dav.has_proj_gpu = 1;
  g_dav_h2d_pending = 0;
  if (active_out) *active_out = 1;
}

void vespaw_gpu_dav_hpsi_proj(int in_slot, int out_slot, int nact,
                              int use_pd, int compute_dnorm0) {
  if (!g_dav.active || !g_dav.has_proj_gpu || nact <= 0 ||
      in_slot < 0 || in_slot > 4 || out_slot < 0 || out_slot > 4) {
    return;
  }
  int ngl = g_dav.ngl;
  int npro = g_dav.npro;
  int tsuper = g_dav.tsuper;
  const void *d_p_src = use_pd ? g_dav.d_pd : g_dav.d_prb;
  const cuDoubleComplex *d_in_all = (const cuDoubleComplex *)g_dav.buf[in_slot];
  cuDoubleComplex *d_out_all = (cuDoubleComplex *)g_dav.buf[out_slot];

  dav_vpsi_vtau_core(in_slot, out_slot, nact);
  dav_apply_dh_gpu(nact, d_p_src, g_dav.d_hproj);

  ProCacheEntry &pe = g_procache_lru[g_procache_active_slot];
  pe.last_used = ++g_procache_clock;
  const cuDoubleComplex *d_pro = (const cuDoubleComplex *)pe.d_pro;
  if (g_dav.proj_is_real) {
    double one_r = 1.0;
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                    2 * ngl, nact, npro,
                                    &one_r,
                                    (const double *)d_pro, 2 * ngl,
                                    (const double *)g_dav.d_hproj, npro,
                                    &one_r,
                                    (double *)d_out_all, 2 * ngl));
    ++g_real_gemm_calls;
  } else {
    cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                    ngl, nact, npro,
                                    &one, d_pro, ngl,
                                    (const cuDoubleComplex *)g_dav.d_hproj, npro,
                                    &one, d_out_all, ngl));
  }
  if (tsuper && g_dav.ngamma > 0) {
    kernel_zero_imag_at_ngamma<<<(unsigned)block_grid_1d((size_t)nact, 256), 256, 0, g_stream>>>(
        ngl, nact, g_dav.ngamma, d_out_all);
  }
  if (compute_dnorm0) {
    dav_apply_do_gpu(nact, d_p_src, g_dav.d_oproj, nullptr);
    VESPAW_CUDA_CHECK(cudaMemsetAsync(g_dav.d_dnorm0, 0,
                                      (size_t)nact * sizeof(double), g_stream));
    int dch = compute_reduce_chunks((size_t)ngl, nact);
    kernel_dotdiag_c8<<<dim3((unsigned)dch, (unsigned)nact), 256, 0, g_stream>>>(
        ngl, 1, nact, tsuper, g_dav.ngamma, g_dav.gweight1,
        d_in_all, d_in_all, g_dav.d_dnorm0);
    if (g_dav.proj_is_real) {
      kernel_dav_proj_dotdiag_add_r8<<<(unsigned)nact, 256, 0, g_stream>>>(
          npro, nact, (const double *)d_p_src,
          (const double *)g_dav.d_oproj, g_dav.d_dnorm0);
    } else {
      kernel_dav_proj_dotdiag_add_c8<<<(unsigned)nact, 256, 0, g_stream>>>(
          npro, nact, (const cuDoubleComplex *)d_p_src,
          (const cuDoubleComplex *)g_dav.d_oproj, g_dav.d_dnorm0);
    }
  }
}

void vespaw_gpu_dav_init_subspace(int nb, void *h_subblk1, void *h_subblk2) {
  if (!g_dav.active || !g_dav.has_proj_gpu || nb <= 0) return;
  size_t prod_bytes = (size_t)nb * (size_t)nb * sizeof(cuDoubleComplex);
  void *d_sub1 = arena_get(SLOT_Z, prod_bytes);
  void *d_sub2 = arena_get(SLOT_Y, prod_bytes);
  dav_apply_do_gpu(nb, g_dav.d_prb, g_dav.d_oproj, nullptr);
  dav_pw_scalarproduct_dev(0, 0, nb, 1, 0, nb, 0, 0, d_sub1);
  if (g_dav.proj_is_real) {
    size_t rbytes = (size_t)nb * (size_t)nb * sizeof(double);
    void *d_r = arena_get(SLOT_PRO_TMP1, rbytes);
    dav_pw_scalarproduct_dev(0, 0, nb, 0, 0, nb, 1, 1, d_r);
    dav_add_proj_overlap_dev(nb, g_dav.d_prb, nb, g_dav.d_oproj, 1, d_r);
    size_t ntot = (size_t)nb * (size_t)nb;
    kernel_r8_to_c8<<<(unsigned)block_grid_1d(ntot, 256), 256, 0, g_stream>>>(
        ntot, (const double *)d_r, (cuDoubleComplex *)d_sub2);
  } else {
    dav_pw_scalarproduct_dev(0, 0, nb, 0, 0, nb, 1, 0, d_sub2);
    dav_add_proj_overlap_dev(nb, g_dav.d_prb, nb, g_dav.d_oproj, 0, d_sub2);
  }
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_subblk1, d_sub1, prod_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_subblk2, d_sub2, prod_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  g_dav_h2d_pending = 0;
}

void vespaw_gpu_dav_residual_norm_proj(int nact, const double *h_eps,
                                       double *h_rnorm2) {
  if (!g_dav.active || !g_dav.has_proj_gpu || nact <= 0 || nact > g_dav.nb) return;
  size_t eb = (size_t)nact * sizeof(double);
  void *d_eps = arena_get(SLOT_OCC, eb);
  void *d_rn = arena_get(SLOT_RHO, eb);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_eps, h_eps, eb, cudaMemcpyHostToDevice, g_stream));

  int ng = g_dav.ng;
  int ngl = g_dav.ngl;
  int npro = g_dav.npro;
  dim3 grd_axpy((unsigned)block_grid_1d((size_t)ng, 256), (unsigned)nact);
  kernel_dav_residual_axpy<<<grd_axpy, 256, 0, g_stream>>>(
      ng, nact, (const double *)d_eps,
      (const cuDoubleComplex *)g_dav.buf[1],
      (const cuDoubleComplex *)g_dav.buf[0],
      (cuDoubleComplex *)g_dav.buf[4]);

  dav_apply_do_gpu(nact, g_dav.d_prb, g_dav.d_oproj, (const double *)d_eps);

  ProCacheEntry &pe = g_procache_lru[g_procache_active_slot];
  pe.last_used = ++g_procache_clock;
  const cuDoubleComplex *d_pro = (const cuDoubleComplex *)pe.d_pro;
  if (g_dav.proj_is_real) {
    double one_r = 1.0;
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                    2 * ngl, nact, npro,
                                    &one_r,
                                    (const double *)d_pro, 2 * ngl,
                                    (const double *)g_dav.d_oproj, npro,
                                    &one_r,
                                    (double *)g_dav.buf[4], 2 * ngl));
    ++g_real_gemm_calls;
  } else {
    cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                    ngl, nact, npro,
                                    &one, d_pro, ngl,
                                    (const cuDoubleComplex *)g_dav.d_oproj, npro,
                                    &one, (cuDoubleComplex *)g_dav.buf[4], ngl));
  }

  VESPAW_CUDA_CHECK(cudaMemsetAsync(d_rn, 0, eb, g_stream));
  int dch = compute_reduce_chunks((size_t)ngl, nact);
  kernel_dotdiag_c8<<<dim3((unsigned)dch, (unsigned)nact), 256, 0, g_stream>>>(
      ngl, 1, nact, g_dav.tsuper, g_dav.ngamma, g_dav.gweight1,
      (const cuDoubleComplex *)g_dav.buf[4],
      (const cuDoubleComplex *)g_dav.buf[4],
      (double *)d_rn);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_rnorm2, d_rn, eb, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  g_dav_h2d_pending = 0;
}

void vespaw_gpu_dav_projections_gpu(int nact) {
  if (!g_dav.active || !g_dav.has_proj_gpu || nact <= 0) return;
  ProCacheEntry &pe = g_procache_lru[g_procache_active_slot];
  pe.last_used = ++g_procache_clock;
  const cuDoubleComplex *d_pro = (const cuDoubleComplex *)pe.d_pro;
  int ngl = g_dav.ngl;
  int npro = g_dav.npro;
  const cuDoubleComplex *d_d = (const cuDoubleComplex *)g_dav.buf[2];
  dim3 blk(16, 16);
  dim3 grd1((unsigned)((npro + 15) / 16), (unsigned)((nact + 15) / 16));
  if (g_dav.proj_is_real) {
    double alpha_r = g_dav.tsuper ? 1.0 : g_dav.gweight1;
    double zero_r = 0.0;
    VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
                                    npro, nact, 2 * ngl,
                                    &alpha_r,
                                    (const double *)d_pro, 2 * ngl,
                                    (const double *)d_d, 2 * ngl,
                                    &zero_r,
                                    (double *)g_dav.d_pd, npro));
    if (g_dav.tsuper) {
      kernel_adjust_tsuper_r8<<<grd1, blk, 0, g_stream>>>(
          npro, nact, ngl, 1, g_dav.ngamma, g_dav.gweight1,
          d_pro, d_d, (double *)g_dav.d_pd);
    }
    ++g_real_gemm_calls;
  } else {
    cuDoubleComplex alpha = make_cuDoubleComplex(g_dav.tsuper ? 1.0 : g_dav.gweight1, 0.0);
    cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);
    VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_C, CUBLAS_OP_N,
                                    npro, nact, ngl,
                                    &alpha, d_pro, ngl, d_d, ngl,
                                    &zero, (cuDoubleComplex *)g_dav.d_pd, npro));
    if (g_dav.tsuper) {
      kernel_adjust_tsuper_gweight<<<grd1, blk, 0, g_stream>>>(
          npro, nact, ngl, 1, g_dav.tsuper, g_dav.ngamma, g_dav.gweight1,
          d_pro, d_d, (cuDoubleComplex *)g_dav.d_pd);
    }
  }
}

void vespaw_gpu_dav_ortho_and_rnorm(int nact, int nlock, int lb_1based,
                                    void *h_rnormc, double *h_dnorm0) {
  if (!g_dav.active || !g_dav.has_proj_gpu || nact <= 0) return;
  for (int ipass = 0; ipass < 2; ++ipass) {
    if (nlock > 0) {
      dav_ortho_step_gpu(lb_1based - 1, nlock, nact);
    }
    dav_ortho_step_gpu(0, nact, nact);
  }
  if (g_dav.d_minusg) {
    dav_symmetrize_tinv_pair(nact, g_dav.buf[2], g_dav.buf[3]);
  }
  size_t prod_bytes = (size_t)nact * (size_t)nact * sizeof(cuDoubleComplex);
  void *d_rnorm = arena_get(SLOT_Z, prod_bytes);
  if (g_dav.proj_is_real) {
    size_t rbytes = (size_t)nact * (size_t)nact * sizeof(double);
    void *d_r = arena_get(SLOT_PRO_TMP1, rbytes);
    dav_pw_scalarproduct_dev(2, 0, nact, 2, 0, nact, 1, 1, d_r);
    dav_add_proj_overlap_dev(nact, g_dav.d_pd, nact, g_dav.d_oproj, 1, d_r);
    size_t ntot = (size_t)nact * (size_t)nact;
    kernel_r8_to_c8<<<(unsigned)block_grid_1d(ntot, 256), 256, 0, g_stream>>>(
        ntot, (const double *)d_r, (cuDoubleComplex *)d_rnorm);
  } else {
    dav_pw_scalarproduct_dev(2, 0, nact, 2, 0, nact, 1, 0, d_rnorm);
    dav_add_proj_overlap_dev(nact, g_dav.d_pd, nact, g_dav.d_oproj, 0, d_rnorm);
  }
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_rnormc, d_rnorm, prod_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_dnorm0, g_dav.d_dnorm0,
                                    (size_t)nact * sizeof(double),
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  g_dav_h2d_pending = 0;
}

void vespaw_gpu_dav_subh_blocks(int nact, void *h_subblk2, void *h_subblk3) {
  if (!g_dav.active || nact <= 0) return;
  size_t prod_bytes = (size_t)nact * (size_t)nact * sizeof(cuDoubleComplex);
  void *d_sub2 = arena_get(SLOT_Z, prod_bytes);
  void *d_sub3 = arena_get(SLOT_Y, prod_bytes);
  dav_pw_scalarproduct_dev(0, 0, nact, 3, 0, nact, 0, 0, d_sub2);
  dav_pw_scalarproduct_dev(2, 0, nact, 3, 0, nact, 0, 0, d_sub3);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_subblk2, d_sub2, prod_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_subblk3, d_sub3, prod_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  g_dav_h2d_pending = 0;
}

void vespaw_gpu_dav_finish_packed(int nact, const int *h_iact, int nlock,
                                  const int *h_lockidx, int nbh,
                                  void *h_psi_packed, void *h_proj) {
  if (!g_dav.active) return;
  int nb = g_dav.nb;
  int npro = g_dav.npro;
  int ngl = g_dav.ngl;
  size_t mb = (size_t)nb * sizeof(int);
  int *h_inv = (int *)pinned_get(mb);
  for (int c = 0; c < nb; ++c) h_inv[c] = -1;
  for (int k = 0; k < nact; ++k) h_inv[h_iact[k] - 1] = k;
  for (int j = 0; j < nlock; ++j) h_inv[h_lockidx[j] - 1] = nb - j - 1;
  void *d_inv = arena_get(SLOT_INDEX_MISC, mb);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_inv, h_inv, mb, cudaMemcpyHostToDevice, g_stream));
  if (!g_dav_h2d_ev) {
    VESPAW_CUDA_CHECK(cudaEventCreateWithFlags(&g_dav_h2d_ev, cudaEventDisableTiming));
  }
  VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
  g_dav_h2d_pending = 1;

  dim3 grd((unsigned)block_grid_1d((size_t)g_dav.ng, 256), (unsigned)nb);
  kernel_dav_gather_cols<<<grd, 256, 0, g_stream>>>(
      (size_t)g_dav.ng, nb, (const int *)d_inv,
      (const cuDoubleComplex *)g_dav.buf[0],
      (cuDoubleComplex *)g_dav.buf[4]);

  size_t packed_bytes = (size_t)g_dav.ng * (size_t)nbh * sizeof(cuDoubleComplex);
  PsiCacheEntry *ps = psi_cache_acquire(h_psi_packed, packed_bytes);
  if (nbh == nb) {
    if (ps) {
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(ps->d_buf, g_dav.buf[4], packed_bytes,
                                        cudaMemcpyDeviceToDevice, g_stream));
    } else {
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_psi_packed, g_dav.buf[4], packed_bytes,
                                        cudaMemcpyDeviceToHost, g_stream));
    }
  } else {
    void *d_dst = ps ? ps->d_buf : arena_get(SLOT_X, packed_bytes);
    dim3 grd_pk((unsigned)block_grid_1d((size_t)ngl, 256), (unsigned)nbh);
    kernel_dav_packsuper<<<grd_pk, 256, 0, g_stream>>>(
        ngl, nb, nbh,
        (const cuDoubleComplex *)g_dav.buf[4],
        (cuDoubleComplex *)d_dst);
    if (!ps) {
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_psi_packed, d_dst, packed_bytes,
                                        cudaMemcpyDeviceToHost, g_stream));
    }
  }

  int did_d2h_sync = 0;
  if (g_dav.has_proj_gpu && h_proj) {
    dim3 grd_p((unsigned)block_grid_1d((size_t)npro, 256), (unsigned)nb);
    dim3 blk_t(16, 16);
    dim3 grd_t((unsigned)((npro + 15) / 16), (unsigned)((nb + 15) / 16));
    size_t out_bytes = (size_t)nb * (size_t)npro * sizeof(cuDoubleComplex);
    void *d_out_p = arena_get(SLOT_PRO_TMP1, out_bytes);
    if (g_dav.proj_is_real) {
      kernel_dav_gather_cols_r8<<<grd_p, 256, 0, g_stream>>>(
          (size_t)npro, nb, (const int *)d_inv,
          (const double *)g_dav.d_prb, (double *)g_dav.d_pwork);
      kernel_transpose_r8_to_c8<<<grd_t, blk_t, 0, g_stream>>>(
          npro, nb, (const double *)g_dav.d_pwork, (cuDoubleComplex *)d_out_p);
    } else {
      kernel_dav_gather_cols<<<grd_p, 256, 0, g_stream>>>(
          (size_t)npro, nb, (const int *)d_inv,
          (const cuDoubleComplex *)g_dav.d_prb,
          (cuDoubleComplex *)g_dav.d_pwork);
      kernel_transpose_c8<<<grd_t, blk_t, 0, g_stream>>>(
          npro, nb, (const cuDoubleComplex *)g_dav.d_pwork,
          (cuDoubleComplex *)d_out_p);
    }
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_proj, d_out_p, out_bytes,
                                      cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    did_d2h_sync = 1;
  } else if (!ps) {
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    did_d2h_sync = 1;
  }
  if (ps) {
    ps->h_ptr = h_psi_packed;
    ps->bytes = packed_bytes;
    ps->hash = 0ULL;
    ps->dirty = 1;
    ps->last_used = ++g_psi_cache_clock;
    ps->valid = 1;
  }
  if (did_d2h_sync) {
    g_dav_h2d_pending = 0;
  } else {
    if (!g_dav_h2d_ev) {
      VESPAW_CUDA_CHECK(cudaEventCreateWithFlags(&g_dav_h2d_ev, cudaEventDisableTiming));
    }
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
  }
  g_dav.has_proj_gpu = 0;
  g_dav.active = 0;
}

void vespaw_gpu_dav_finish_proj(int nact, const int *h_iact, int nlock,
                                const int *h_lockidx, void *h_psi,
                                void *h_proj) {
  if (!g_dav.active) return;
  int nb = g_dav.nb;
  int npro = g_dav.npro;
  size_t mb = (size_t)nb * sizeof(int);
  int *h_inv = (int *)pinned_get(mb);
  for (int c = 0; c < nb; ++c) h_inv[c] = -1;
  for (int k = 0; k < nact; ++k) h_inv[h_iact[k] - 1] = k;
  for (int j = 0; j < nlock; ++j) h_inv[h_lockidx[j] - 1] = nb - j - 1;
  void *d_inv = arena_get(SLOT_INDEX_MISC, mb);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_inv, h_inv, mb, cudaMemcpyHostToDevice, g_stream));
  if (!g_dav_h2d_ev) {
    VESPAW_CUDA_CHECK(cudaEventCreateWithFlags(&g_dav_h2d_ev, cudaEventDisableTiming));
  }
  VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
  g_dav_h2d_pending = 1;

  dim3 grd((unsigned)block_grid_1d((size_t)g_dav.ng, 256), (unsigned)nb);
  kernel_dav_gather_cols<<<grd, 256, 0, g_stream>>>(
      (size_t)g_dav.ng, nb, (const int *)d_inv,
      (const cuDoubleComplex *)g_dav.buf[0],
      (cuDoubleComplex *)g_dav.buf[4]);
  size_t colset_bytes = (size_t)g_dav.ng * (size_t)nb * sizeof(cuDoubleComplex);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_psi, g_dav.buf[4], colset_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));

  if (g_dav.has_proj_gpu && h_proj) {
    dim3 grd_p((unsigned)block_grid_1d((size_t)npro, 256), (unsigned)nb);
    dim3 blk_t(16, 16);
    dim3 grd_t((unsigned)((npro + 15) / 16), (unsigned)((nb + 15) / 16));
    size_t out_bytes = (size_t)nb * (size_t)npro * sizeof(cuDoubleComplex);
    void *d_out_p = arena_get(SLOT_PRO_TMP1, out_bytes);
    if (g_dav.proj_is_real) {
      kernel_dav_gather_cols_r8<<<grd_p, 256, 0, g_stream>>>(
          (size_t)npro, nb, (const int *)d_inv,
          (const double *)g_dav.d_prb, (double *)g_dav.d_pwork);
      kernel_transpose_r8_to_c8<<<grd_t, blk_t, 0, g_stream>>>(
          npro, nb, (const double *)g_dav.d_pwork, (cuDoubleComplex *)d_out_p);
    } else {
      kernel_dav_gather_cols<<<grd_p, 256, 0, g_stream>>>(
          (size_t)npro, nb, (const int *)d_inv,
          (const cuDoubleComplex *)g_dav.d_prb,
          (cuDoubleComplex *)g_dav.d_pwork);
      kernel_transpose_c8<<<grd_t, blk_t, 0, g_stream>>>(
          npro, nb, (const cuDoubleComplex *)g_dav.d_pwork,
          (cuDoubleComplex *)d_out_p);
    }
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_proj, d_out_p, out_bytes,
                                      cudaMemcpyDeviceToHost, g_stream));
  }
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  g_dav_h2d_pending = 0;
  g_dav.has_proj_gpu = 0;
  g_dav.active = 0;
}

void vespaw_gpu_dav_finish(int nact, const int *h_iact, int nlock,
                           const int *h_lockidx, void *h_psi) {
  if (!g_dav.active) return;
  int nb = g_dav.nb;
  size_t mb = (size_t)nb * sizeof(int);
  int *h_inv = (int *)pinned_get(mb);
  for (int c = 0; c < nb; ++c) h_inv[c] = -1;
  for (int k = 0; k < nact; ++k) h_inv[h_iact[k] - 1] = k;
  for (int j = 0; j < nlock; ++j) h_inv[h_lockidx[j] - 1] = nb - j - 1;
  void *d_inv = arena_get(SLOT_INDEX_MISC, mb);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_inv, h_inv, mb, cudaMemcpyHostToDevice, g_stream));
  dim3 grd((unsigned)block_grid_1d((size_t)g_dav.ng, 256), (unsigned)nb);
  kernel_dav_gather_cols<<<grd, 256, 0, g_stream>>>(
      (size_t)g_dav.ng, nb, (const int *)d_inv,
      (const cuDoubleComplex *)g_dav.buf[0],
      (cuDoubleComplex *)g_dav.buf[4]);
  size_t colset_bytes = (size_t)g_dav.ng * (size_t)nb * sizeof(cuDoubleComplex);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_psi, g_dav.buf[4], colset_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  g_dav_h2d_pending = 0;
  g_dav.active = 0;
}

void vespaw_gpu_force_nonlocal(int ngl, int ndim, int nbh, int nat, int npro,
                               int tsuper, int tinv, double gweight,
                               const double *h_gvec, const int *h_minusg,
                               const void *h_psi, const void *h_dedproj,
                               const int *h_pro_to_atom, double *h_force,
                               int *done_out) {
  if (done_out) *done_out = 0;
  if (!g_gpu_enabled || ngl <= 0 || ndim <= 0 || nbh <= 0 || nat <= 0 || npro <= 0 ||
      g_procache_active_slot < 0 || g_procache_active_slot >= PRO_CACHE_MAX_SLOTS) {
    return;
  }
  ProCacheEntry &pe = g_procache_lru[g_procache_active_slot];
  if (!pe.valid || !pe.d_pro || pe.ngl != ngl || pe.npro != npro) return;
  pe.last_used = ++g_procache_clock;
  const cuDoubleComplex *d_pro = (const cuDoubleComplex *)pe.d_pro;

  int nb_eff = ndim * nbh;
  size_t psi_bytes = (size_t)ngl * (size_t)nb_eff * sizeof(cuDoubleComplex);
  size_t gvec_bytes = 3 * (size_t)ngl * sizeof(double);
  size_t map_bytes = (size_t)npro * sizeof(int);
  size_t force_bytes = 3 * (size_t)nat * sizeof(double);

  void *d_gvec = arena_get(SLOT_GVEC, gvec_bytes);
  void *d_map = arena_get(SLOT_INDEX_MISC, map_bytes);
  void *d_force = arena_get(SLOT_RHO, force_bytes);
  const int *d_minusg = nullptr;
  if (!tsuper && tinv && h_minusg != nullptr) {
    size_t mg_bytes = (size_t)ngl * sizeof(int);
    void *d_mg_rw = arena_get(SLOT_MINUSG, mg_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_mg_rw, h_minusg, mg_bytes, cudaMemcpyHostToDevice, g_stream));
    d_minusg = (const int *)d_mg_rw;
  }

  const void *d_psi = psi_cache_put_host(h_psi, psi_bytes);
  if (!d_psi) {
    void *d_tmp = arena_get(SLOT_X, psi_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_psi, psi_bytes, cudaMemcpyHostToDevice, g_stream));
    d_psi = d_tmp;
  }
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_gvec, h_gvec, gvec_bytes, cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_map, h_pro_to_atom, map_bytes, cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemsetAsync(d_force, 0, force_bytes, g_stream));

  size_t force_tile_bytes = g_vram_free_init / 32;
  if (force_tile_bytes > (512ULL << 20)) force_tile_bytes = (512ULL << 20);
  if (force_tile_bytes < (64ULL << 20)) force_tile_bytes = (64ULL << 20);
  int max_bpro = (4 * g_sm_count > 256) ? (4 * g_sm_count) : 256;
  int b_pro = (int)(force_tile_bytes / ((size_t)ngl * sizeof(cuDoubleComplex)));
  if (b_pro > max_bpro) b_pro = max_bpro;
  if (b_pro < 16) b_pro = 16;
  if (b_pro > npro) b_pro = npro;

  void *d_dedpro = arena_get(SLOT_Y, (size_t)ngl * (size_t)b_pro * sizeof(cuDoubleComplex));
  const cuDoubleComplex *hd_all = (const cuDoubleComplex *)h_dedproj;
  size_t all_elems = (size_t)nb_eff * (size_t)npro;
  int use_real_all = (tsuper || is_matrix_real_c8(hd_all, all_elems)) ? 1 : 0;
  void *d_all = nullptr;
  if (use_real_all) {
    dav_sync_pending_pinned();
    size_t rb_all = all_elems * sizeof(double);
    double *h_pin = (double *)pinned_get(rb_all);
    pack_real_c8_to_r8(hd_all, h_pin, all_elems);
    d_all = arena_get(SLOT_PRO_TMP1, rb_all);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_all, h_pin, rb_all, cudaMemcpyHostToDevice, g_stream));
    if (!g_dav_h2d_ev) {
      VESPAW_CUDA_CHECK(cudaEventCreateWithFlags(&g_dav_h2d_ev, cudaEventDisableTiming));
    }
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
  } else {
    dav_sync_pending_pinned();
    size_t cb_all = all_elems * sizeof(cuDoubleComplex);
    void *h_pin = pinned_get(cb_all);
    memcpy(h_pin, hd_all, cb_all);
    d_all = arena_get(SLOT_PRO_TMP1, cb_all);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_all, h_pin, cb_all, cudaMemcpyHostToDevice, g_stream));
    if (!g_dav_h2d_ev) {
      VESPAW_CUDA_CHECK(cudaEventCreateWithFlags(&g_dav_h2d_ev, cudaEventDisableTiming));
    }
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
  }
  double scale = (tsuper ? 4.0 : 2.0) * gweight;

  for (int ipro0 = 0; ipro0 < npro; ipro0 += b_pro) {
    int nblk = npro - ipro0;
    if (nblk > b_pro) nblk = b_pro;
    size_t off_elems = (size_t)ipro0 * (size_t)nb_eff;

    if (use_real_all) {
      const double *d_tile = (const double *)d_all + off_elems;
      double one_r = 1.0, zero_r = 0.0;
      VESPAW_CUBLAS_CHECK(cublasDgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                      2 * ngl, nblk, nb_eff,
                                      &one_r,
                                      (const double *)d_psi, 2 * ngl,
                                      d_tile, nb_eff,
                                      &zero_r,
                                      (double *)d_dedpro, 2 * ngl));
      ++g_real_gemm_calls;
    } else {
      const cuDoubleComplex *d_tile = (const cuDoubleComplex *)d_all + off_elems;
      cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0), zero = make_cuDoubleComplex(0.0, 0.0);
      VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                      ngl, nblk, nb_eff,
                                      &one,
                                      (const cuDoubleComplex *)d_psi, ngl,
                                      d_tile, nb_eff,
                                      &zero,
                                      (cuDoubleComplex *)d_dedpro, ngl));
    }

    int fch = compute_reduce_chunks((size_t)ngl, nblk);
    kernel_force_pro_reduce<<<dim3((unsigned)fch, (unsigned)nblk), 256, 0, g_stream>>>(
        ngl, nblk, ipro0, scale,
        (const int *)d_map, d_minusg, (const double *)d_gvec, d_pro,
        (const cuDoubleComplex *)d_dedpro, (double *)d_force);
  }

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_force, d_force, force_bytes, cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  g_dav_h2d_pending = 0;
  if (done_out) *done_out = 1;
}

/* ========================================================================= */
/* Batched GPU exact-exchange (FOCK_APPLYEXACT) kernels and API              */
/* ========================================================================= */

__global__ void kernel_fock_pair_rhor(int nrl, int nr1, int nr2, int nr3,
                                      int ndim, int nb1, int mb,
                                      const cuDoubleComplex *phi,
                                      const cuDoubleComplex *psir,
                                      const double *g0,
                                      cuDoubleComplex *rhor) {
  int ir = blockIdx.x * blockDim.x + threadIdx.x;
  int col = blockIdx.y; /* col = k + nb1 * im */
  if (ir >= nrl || col >= nb1 * mb) return;

  int k = col % nb1;
  int im = col / nb1;
  int nrld = nrl * ndim;

  cuDoubleComplex sum = make_cuDoubleComplex(0.0, 0.0);
  for (int is = 0; is < ndim; ++is) {
    cuDoubleComplex pm = phi[(size_t)ir + (size_t)is * (size_t)nrl + (size_t)im * (size_t)nrld];
    cuDoubleComplex pk = psir[(size_t)ir + (size_t)is * (size_t)nrl + (size_t)k * (size_t)nrld];
    /* CONJG(pm) * pk */
    double re = cuCreal(pm) * cuCreal(pk) + cuCimag(pm) * cuCimag(pk);
    double im_p = cuCreal(pm) * cuCimag(pk) - cuCimag(pm) * cuCreal(pk);
    sum = make_cuDoubleComplex(cuCreal(sum) + re, cuCimag(sum) + im_p);
  }

  double gx = g0[3 * im + 0];
  double gy = g0[3 * im + 1];
  double gz = g0[3 * im + 2];
  if (fabs(gx) > 0.5 || fabs(gy) > 0.5 || fabs(gz) > 0.5) {
    int i1 = ir % nr1;
    int t = ir / nr1;
    int i2 = t % nr2;
    int i3 = t / nr2;
    const double two_pi = 6.283185307179586476925286766559;
    double ang = two_pi * (gx * ((double)i1 / (double)nr1) +
                           gy * ((double)i2 / (double)nr2) +
                           gz * ((double)i3 / (double)nr3));
    double s, c;
    sincos(ang, &s, &c);
    double re = cuCreal(sum) * c - cuCimag(sum) * s;
    double im_p = cuCreal(sum) * s + cuCimag(sum) * c;
    sum = make_cuDoubleComplex(re, im_p);
  }
  rhor[(size_t)ir + (size_t)col * (size_t)nrl] = sum;
}

__global__ void kernel_fock_vker_mul(int nglf, int nfft,
                                     const double *vker,
                                     cuDoubleComplex *rhog) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  int col = blockIdx.y;
  if (ig >= nglf || col >= nfft) return;
  double v = vker[ig];
  cuDoubleComplex z = rhog[(size_t)ig + (size_t)col * (size_t)nglf];
  rhog[(size_t)ig + (size_t)col * (size_t)nglf] =
      make_cuDoubleComplex(cuCreal(z) * v, cuCimag(z) * v);
}

__global__ void kernel_fock_acc_add(int nrl, int nr1, int nr2, int nr3,
                                    int ndim, int nb1, int mb,
                                    const cuDoubleComplex *phi,
                                    const double *w,
                                    const double *g0,
                                    const cuDoubleComplex *rhor,
                                    cuDoubleComplex *acc) {
  int ir = blockIdx.x * blockDim.x + threadIdx.x;
  int sk = blockIdx.y; /* sk = is + ndim * k */
  if (ir >= nrl || sk >= ndim * nb1) return;

  int is = sk % ndim;
  int k = sk / ndim;
  int nrld = nrl * ndim;

  int i1 = ir % nr1;
  int t = ir / nr1;
  int i2 = t % nr2;
  int i3 = t / nr2;
  double f1 = (double)i1 / (double)nr1;
  double f2 = (double)i2 / (double)nr2;
  double f3 = (double)i3 / (double)nr3;
  const double two_pi = 6.283185307179586476925286766559;

  size_t acc_idx = (size_t)ir + (size_t)is * (size_t)nrl + (size_t)k * (size_t)nrld;
  cuDoubleComplex sum = acc[acc_idx];

  for (int im = 0; im < mb; ++im) {
    cuDoubleComplex pot = rhor[(size_t)ir + (size_t)(k + nb1 * im) * (size_t)nrl];
    double gx = g0[3 * im + 0];
    double gy = g0[3 * im + 1];
    double gz = g0[3 * im + 2];
    if (fabs(gx) > 0.5 || fabs(gy) > 0.5 || fabs(gz) > 0.5) {
      double ang = two_pi * (gx * f1 + gy * f2 + gz * f3);
      double s, c;
      sincos(ang, &s, &c);
      /* pot * CONJG(exp(i*ang)) = pot * (c - i*s) */
      double pre = cuCreal(pot) * c + cuCimag(pot) * s;
      double pim = cuCimag(pot) * c - cuCreal(pot) * s;
      pot = make_cuDoubleComplex(pre, pim);
    }
    cuDoubleComplex pm = phi[(size_t)ir + (size_t)is * (size_t)nrl + (size_t)im * (size_t)nrld];
    double wm = w[im];
    /* w * pm * pot */
    double re = cuCreal(pm) * cuCreal(pot) - cuCimag(pm) * cuCimag(pot);
    double pim = cuCreal(pm) * cuCimag(pot) + cuCimag(pm) * cuCreal(pot);
    sum = make_cuDoubleComplex(cuCreal(sum) + wm * re, cuCimag(sum) + wm * pim);
  }
  acc[acc_idx] = sum;
}

void vespaw_gpu_fock_begin(int nrl, int ndim, int nb1, int nocc_total,
                           const void *h_psir, int *active_out) {
  if (active_out) *active_out = 0;
  if (!g_gpu_enabled || nrl <= 0 || ndim <= 0 || nb1 <= 0 || nocc_total <= 0 || !h_psir) {
    return;
  }
  if ((size_t)nrl * (size_t)nb1 * (size_t)nocc_total < g_min_fft_elems) {
    return;
  }
  size_t bytes = (size_t)nrl * (size_t)ndim * (size_t)nb1 * sizeof(cuDoubleComplex);
  if (bytes > g_fock_psir_cap) {
    free_fock_workspace();
    VESPAW_CUDA_CHECK(cudaMalloc(&g_fock_psir, bytes));
    g_fock_psir_cap = bytes;
    VESPAW_CUDA_CHECK(cudaMalloc(&g_fock_acc, bytes));
    g_fock_acc_cap = bytes;
  }
  g_fock_nrl = nrl;
  g_fock_ndim = ndim;
  g_fock_nb1 = nb1;
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_fock_psir, h_psir, bytes,
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemsetAsync(g_fock_acc, 0, bytes, g_stream));
  if (active_out) *active_out = 1;
}

void vespaw_gpu_fock_qbatch(int nglf, int nr1, int nr2, int nr3, int nstripelx,
                            const int *igtostripe, const int *istripetoyz,
                            int lmxctot, double gweight, const void *h_cg,
                            const double *h_vker, int nm_q,
                            const void *h_phir_q, const double *h_w_q,
                            const double *h_g0_q, const void *h_qall_q,
                            void *h_xall_q) {
  if (!g_gpu_enabled || g_fock_nrl <= 0 || nglf <= 0 || nm_q <= 0 ||
      g_fock_nrl != nr1 * nr2 * nr3) {
    return;
  }
  int nrl = g_fock_nrl;
  int ndim = g_fock_ndim;
  int nb1 = g_fock_nb1;
  int nrld = nrl * ndim;

  GsetCacheEntry *ge = gset_cache_get(nglf, nr1, nr2, nr3, nstripelx,
                                      igtostripe, istripetoyz);
  const int *d_idx3d = ge->d_idx3d;
  const int *d_grid2g = ge->d_grid2g;

  size_t vker_bytes = (size_t)nglf * sizeof(double);
  void *d_vker = arena_get(SLOT_POT, vker_bytes);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_vker, h_vker, vker_bytes,
                                    cudaMemcpyHostToDevice, g_stream));

  void *d_cg = nullptr;
  if (lmxctot > 0 && h_cg) {
    size_t cg_bytes = (size_t)nglf * (size_t)lmxctot * sizeof(cuDoubleComplex);
    d_cg = arena_get(SLOT_Z, cg_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_cg, h_cg, cg_bytes,
                                      cudaMemcpyHostToDevice, g_stream));
  }

  int max_fft = compute_fft_batch_bands(nrl, 1, nm_q * nb1);
  int mb_max = max_fft / nb1;
  if (mb_max < 1) mb_max = 1;
  if (mb_max > nm_q) mb_max = nm_q;
  int nfft_max = mb_max * nb1;

  void *d_rhor = arena_get(SLOT_X, (size_t)nrl * (size_t)nfft_max * sizeof(cuDoubleComplex));
  void *d_rhog = arena_get(SLOT_Y, (size_t)nglf * (size_t)nfft_max * sizeof(cuDoubleComplex));
  void *d_phi = arena_get(SLOT_WORK, (size_t)nrld * (size_t)mb_max * sizeof(cuDoubleComplex));
  void *d_w = arena_get(SLOT_OCC, (size_t)mb_max * sizeof(double));
  void *d_g0 = arena_get(SLOT_GVEC, 3 * (size_t)mb_max * sizeof(double));
  size_t comp_stride = (size_t)(lmxctot > 0 ? lmxctot : 1) * (size_t)nb1;
  void *d_qall = nullptr;
  void *d_xall = nullptr;
  if (lmxctot > 0) {
    size_t cbytes = comp_stride * (size_t)mb_max * sizeof(cuDoubleComplex);
    d_qall = arena_get(SLOT_PRO_TMP1, cbytes);
    d_xall = arena_get(SLOT_PRO_TMP2, cbytes);
  }

  int threads = 256;
  double scale_rtog = 1.0 / (double)nrl;
  cuDoubleComplex cg_alpha = make_cuDoubleComplex(1.0 / gweight, 0.0);
  cuDoubleComplex one = make_cuDoubleComplex(1.0, 0.0);
  cuDoubleComplex zero = make_cuDoubleComplex(0.0, 0.0);

  for (int m0 = 0; m0 < nm_q; m0 += mb_max) {
    int mb = nm_q - m0;
    if (mb > mb_max) mb = mb_max;
    int nfft = mb * nb1;

    VESPAW_CUDA_CHECK(cudaMemcpyAsync(
        d_phi, (const cuDoubleComplex *)h_phir_q + (size_t)m0 * (size_t)nrld,
        (size_t)nrld * (size_t)mb * sizeof(cuDoubleComplex),
        cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(
        d_w, h_w_q + m0, (size_t)mb * sizeof(double),
        cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(
        d_g0, h_g0_q + 3 * (size_t)m0, 3 * (size_t)mb * sizeof(double),
        cudaMemcpyHostToDevice, g_stream));

    dim3 grd_r((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)nfft);
    kernel_fock_pair_rhor<<<grd_r, threads, 0, g_stream>>>(
        nrl, nr1, nr2, nr3, ndim, nb1, mb,
        (const cuDoubleComplex *)d_phi, (const cuDoubleComplex *)g_fock_psir,
        (const double *)d_g0, (cuDoubleComplex *)d_rhor);

    cufftHandle plan = get_cached_cufft_plan(3, nr3, nr2, nr1, 1, nrl, nfft);
    VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_rhor,
                                    (cufftDoubleComplex *)d_rhor, CUFFT_FORWARD));

    dim3 grd_g((unsigned)block_grid_1d((size_t)nglf, threads), (unsigned)nfft);
    kernel_gather_idx3d_scaled<<<grd_g, threads, 0, g_stream>>>(
        nglf, nrl, nfft, scale_rtog, d_idx3d,
        (const cuDoubleComplex *)d_rhor, (cuDoubleComplex *)d_rhog);

    if (lmxctot > 0) {
      size_t qbytes = comp_stride * (size_t)mb * sizeof(cuDoubleComplex);
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(
          d_qall, (const cuDoubleComplex *)h_qall_q + (size_t)m0 * comp_stride,
          qbytes, cudaMemcpyHostToDevice, g_stream));
      VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
                                      nglf, nfft, lmxctot,
                                      &cg_alpha,
                                      (const cuDoubleComplex *)d_cg, nglf,
                                      (const cuDoubleComplex *)d_qall, lmxctot,
                                      &one,
                                      (cuDoubleComplex *)d_rhog, nglf));
    }

    kernel_fock_vker_mul<<<grd_g, threads, 0, g_stream>>>(
        nglf, nfft, (const double *)d_vker, (cuDoubleComplex *)d_rhog);

    if (lmxctot > 0) {
      size_t xbytes = comp_stride * (size_t)mb * sizeof(cuDoubleComplex);
      VESPAW_CUBLAS_CHECK(cublasZgemm(g_cublas, CUBLAS_OP_C, CUBLAS_OP_N,
                                      lmxctot, nfft, nglf,
                                      &one,
                                      (const cuDoubleComplex *)d_cg, nglf,
                                      (const cuDoubleComplex *)d_rhog, nglf,
                                      &zero,
                                      (cuDoubleComplex *)d_xall, lmxctot));
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(
          (cuDoubleComplex *)h_xall_q + (size_t)m0 * comp_stride,
          d_xall, xbytes, cudaMemcpyDeviceToHost, g_stream));
    }

    dim3 grd_fill((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)((nfft + 3) / 4));
    kernel_fill_grid3d_from_psi<<<grd_fill, threads, 0, g_stream>>>(
        nglf, nrl, nfft, d_grid2g,
        (const cuDoubleComplex *)d_rhog, (cuDoubleComplex *)d_rhor);

    VESPAW_CUFFT_CHECK(cufftExecZ2Z(plan, (cufftDoubleComplex *)d_rhor,
                                    (cufftDoubleComplex *)d_rhor, CUFFT_INVERSE));

    dim3 grd_acc((unsigned)block_grid_1d((size_t)nrl, threads), (unsigned)(ndim * nb1));
    kernel_fock_acc_add<<<grd_acc, threads, 0, g_stream>>>(
        nrl, nr1, nr2, nr3, ndim, nb1, mb,
        (const cuDoubleComplex *)d_phi, (const double *)d_w, (const double *)d_g0,
        (const cuDoubleComplex *)d_rhor, (cuDoubleComplex *)g_fock_acc);
  }
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
}

void vespaw_gpu_fock_end(void *h_acc) {
  if (!g_gpu_enabled || g_fock_nrl <= 0 || !g_fock_acc || !h_acc) return;
  size_t bytes = (size_t)g_fock_nrl * (size_t)g_fock_ndim * (size_t)g_fock_nb1 * sizeof(cuDoubleComplex);
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(h_acc, g_fock_acc, bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
}

/* ========================================================================= */
/* GPU-accelerated reciprocal-space Hartree solver (POTENTIAL_HARTREE)       */
/* ========================================================================= */

__global__ void kernel_hartree_build_e(int ngl, int nat_chunk,
                                       const int *d_igvec,
                                       const double *d_sf_params,
                                       cuDoubleComplex *d_E) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  int k = blockIdx.y;
  if (ig >= ngl || k >= nat_chunk) return;
  double gr1 = d_sf_params[4 * k + 0];
  double gr2 = d_sf_params[4 * k + 1];
  double gr3 = d_sf_params[4 * k + 2];
  double rk  = d_sf_params[4 * k + 3];
  int i0 = d_igvec[3 * ig + 0];
  int i1 = d_igvec[3 * ig + 1];
  int i2 = d_igvec[3 * ig + 2];
  double phi = -(gr1 * (double)i0 + gr2 * (double)i1 + gr3 * (double)i2 + rk);
  double s, c;
  sincos(phi, &s, &c);
  d_E[(size_t)k * (size_t)ngl + (size_t)ig] = make_cuDoubleComplex(c, s);
}

__global__ void kernel_hartree_loop1_accum(
    int ngl, int lmrx, int lmrxx, int isp,
    const int *d_is_imag, const double *d_ylmofg,
    const double *d_g0, const double *d_v0, const double *d_vbarg,
    const cuDoubleComplex *d_S,
    cuDoubleComplex *d_rho2, cuDoubleComplex *d_pot) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  if (ig >= ngl) return;
  const double *ylm_col = d_ylmofg + (size_t)ig * (size_t)lmrxx;
  double sum_re = 0.0;
  double sum_im = 0.0;
  for (int lm = 0; lm < lmrx; ++lm) {
    double y = ylm_col[lm];
    cuDoubleComplex s = d_S[(size_t)lm * (size_t)ngl + (size_t)ig];
    if (d_is_imag[lm] == 0) {
      sum_re += y * s.x;
      sum_im += y * s.y;
    } else {
      sum_re -= y * s.y;
      sum_im += y * s.x;
    }
  }
  cuDoubleComplex s0 = d_S[(size_t)lmrx * (size_t)ngl + (size_t)ig];
  size_t sp_idx = (size_t)isp * (size_t)ngl + (size_t)ig;
  double g0 = d_g0[sp_idx];
  double v0 = d_v0[sp_idx];
  double vbarg = d_vbarg[sp_idx];
  cuDoubleComplex r2 = d_rho2[ig];
  cuDoubleComplex pt = d_pot[ig];
  r2.x += sum_re * g0;
  r2.y += sum_im * g0;
  pt.x += sum_re * v0 + vbarg * s0.x;
  pt.y += sum_im * v0 + vbarg * s0.y;
  d_rho2[ig] = r2;
  d_pot[ig] = pt;
}

__global__ void kernel_hartree_energy_vg(
    int ngl, int ngamma0, double vb, double fpi,
    const double *d_g2, const cuDoubleComplex *d_rho,
    cuDoubleComplex *d_rho2, cuDoubleComplex *d_pot,
    cuDoubleComplex *d_vg, double *d_scalars) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  double val = 0.0;
  if (ig < ngl) {
    cuDoubleComplex rho_g = d_rho[ig];
    cuDoubleComplex rho2_g = d_rho2[ig];
    cuDoubleComplex pot_g = d_pot[ig];
    cuDoubleComplex vg_g;
    if (ig == ngamma0) {
      double rhob = -rho2_g.x;
      d_scalars[1] = rhob;
      vg_g = make_cuDoubleComplex(-vb, 0.0);
      val = 0.5 * (rho_g.x * pot_g.x + rho_g.y * pot_g.y + rhob * vb);
      d_pot[ig] = make_cuDoubleComplex(pot_g.x + vg_g.x, pot_g.y + vg_g.y);
      d_vg[ig] = vg_g;
      d_rho2[ig] = make_cuDoubleComplex(rho_g.x + rhob, rho_g.y);
    } else {
      double fac = fpi / d_g2[ig];
      vg_g = make_cuDoubleComplex(rho2_g.x * fac, rho2_g.y * fac);
      val = 0.5 * (rho2_g.x * vg_g.x + rho2_g.y * vg_g.y) +
            (rho_g.x * pot_g.x + rho_g.y * pot_g.y);
      d_pot[ig] = make_cuDoubleComplex(pot_g.x + vg_g.x, pot_g.y + vg_g.y);
      d_vg[ig] = vg_g;
      d_rho2[ig] = rho_g;
    }
  }
  double bsum = block_reduce_sum_r8(val);
  if (threadIdx.x == 0 && bsum != 0.0) {
    atomicAdd(&d_scalars[0], bsum);
  }
}

__global__ void kernel_hartree_build_w_vqlm(
    int ngl, int lmrx, int lmrxx, int isp, int ngamma0,
    const double *d_cval, const int *d_is_imag, const double *d_ylmofg,
    const double *d_g0, const double *d_v0,
    const cuDoubleComplex *d_vg, const cuDoubleComplex *d_rho2,
    cuDoubleComplex *d_W) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  if (ig >= ngl) return;
  size_t sp_idx = (size_t)isp * (size_t)ngl + (size_t)ig;
  double g0 = d_g0[sp_idx];
  double v0 = d_v0[sp_idx];
  cuDoubleComplex vg = d_vg[ig];
  cuDoubleComplex r2 = d_rho2[ig];
  double a_r = g0 * vg.x + v0 * r2.x;
  double a_i = -(g0 * vg.y + v0 * r2.y);
  const double *ylm_col = d_ylmofg + (size_t)ig * (size_t)lmrxx;
  for (int lm = 0; lm < lmrx; ++lm) {
    double cy = d_cval[lm] * ylm_col[lm];
    if (lm == 0 && ig == ngamma0) cy *= 0.5;
    double wr, wi;
    if (d_is_imag[lm] == 0) {
      wr = cy * a_r;
      wi = -cy * a_i;
    } else {
      wr = -cy * a_i;
      wi = -cy * a_r;
    }
    d_W[(size_t)lm * (size_t)ngl + (size_t)ig] = make_cuDoubleComplex(wr, wi);
  }
}

__global__ void kernel_hartree_scatter_vqlm(
    int lmrx, int lmrxx, int n_chunk,
    const int *d_atom_order_chunk, const double *d_R_tmp,
    double *d_vqlm) {
  int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n_chunk) return;
  int iat = d_atom_order_chunk[k];
  const double *src = d_R_tmp + (size_t)k * (size_t)lmrx;
  double *dst = d_vqlm + (size_t)iat * (size_t)lmrxx;
  for (int lm = 0; lm < lmrx; ++lm) {
    dst[lm] = src[lm];
  }
}

__global__ void kernel_hartree_build_w_force(
    int ngl, int lmrx, int lmrxx, int isp, int alpha, double y0,
    const double *d_cval, const int *d_is_imag, const double *d_ylmofg,
    const double *d_gvec, const double *d_g0, const double *d_v0,
    const double *d_vbarg, const cuDoubleComplex *d_vg,
    const cuDoubleComplex *d_rho2, const cuDoubleComplex *d_rho,
    cuDoubleComplex *d_W) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  if (ig >= ngl) return;
  double ga = d_gvec[3 * (size_t)ig + alpha];
  size_t sp_idx = (size_t)isp * (size_t)ngl + (size_t)ig;
  double g0 = d_g0[sp_idx];
  double v0 = d_v0[sp_idx];
  double vbarg = d_vbarg[sp_idx];
  cuDoubleComplex vg = d_vg[ig];
  cuDoubleComplex r2 = d_rho2[ig];
  cuDoubleComplex rho = d_rho[ig];
  double a_r = g0 * vg.x + v0 * r2.x;
  double a_i = -(g0 * vg.y + v0 * r2.y);
  const double *ylm_col = d_ylmofg + (size_t)ig * (size_t)lmrxx;
  for (int lm = 0; lm < lmrx; ++lm) {
    double gcy = ga * d_cval[lm] * ylm_col[lm];
    double wr, wi;
    if (d_is_imag[lm] == 0) {
      wr = -gcy * a_i;
      wi = -gcy * a_r;
    } else {
      wr = -gcy * a_r;
      wi =  gcy * a_i;
    }
    d_W[(size_t)lm * (size_t)ngl + (size_t)ig] = make_cuDoubleComplex(wr, wi);
  }
  double by = vbarg * y0;
  double b_r = by * rho.x;
  double b_i = -by * rho.y;
  d_W[(size_t)lmrx * (size_t)ngl + (size_t)ig] =
      make_cuDoubleComplex(-ga * b_i, -ga * b_r);
}

__global__ void kernel_hartree_accum_force(
    int lmrx, int lmrxx, int n_chunk, int alpha,
    const int *d_atom_order_chunk, const double *d_qlm_raw,
    const double *d_R_tmp, double *d_force) {
  int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= n_chunk) return;
  int iat = d_atom_order_chunk[k];
  int ld = lmrx + 1;
  const double *src = d_R_tmp + (size_t)k * (size_t)ld;
  const double *qlm = d_qlm_raw + (size_t)iat * (size_t)lmrxx;
  double f = src[lmrx];
  for (int lm = 0; lm < lmrx; ++lm) {
    f += qlm[lm] * src[lm];
  }
  d_force[3 * (size_t)iat + alpha] = f;
}

void vespaw_gpu_hartree(int lmrxx, int lrxx, int ngl, int nsp, int nat,
                        int ngamma, double gweight,
                        const int *h_ispecies, const int *h_lmrx,
                        const double *h_gbas_sf, const double *h_kvec_sf,
                        const int *h_igvec_sf, const double *h_tau0,
                        const double *h_g2, const double *h_gvec,
                        const double *h_ylmofg, const double *h_g0,
                        const double *h_v0, const double *h_vbarg,
                        const void *h_rho, const double *h_qlm,
                        void *h_pot, double *h_vqlm, double *h_force,
                        double *ehartree_out, double *rhob_out,
                        int *done_out) {
  if (done_out) *done_out = 0;
  if (!g_gpu_enabled || ngl <= 0 || nat <= 0 || nsp <= 0 || lmrxx <= 0 || lrxx < 0) {
    return;
  }
  if (!h_ispecies || !h_lmrx || !h_gbas_sf || !h_kvec_sf || !h_igvec_sf ||
      !h_tau0 || !h_g2 || !h_gvec || !h_ylmofg || !h_g0 || !h_v0 || !h_vbarg ||
      !h_rho || !h_qlm || !h_pot || !h_vqlm || !h_force ||
      !ehartree_out || !rhob_out) {
    return;
  }

  size_t work = (size_t)ngl * (size_t)nat * (size_t)lmrxx;
  size_t min_work = g_gpu_force ? 1ULL : (g_is_integrated ? 2000000ULL : 250000ULL);
  if (work < min_work) return;

  /* Validate indices and find max lmrx */
  int max_lmrx = 0;
  for (int isp = 0; isp < nsp; ++isp) {
    if (h_lmrx[isp] < 0 || h_lmrx[isp] > lmrxx) return;
    if (h_lmrx[isp] > max_lmrx) max_lmrx = h_lmrx[isp];
  }
  for (int iat = 0; iat < nat; ++iat) {
    int sp = h_ispecies[iat];
    if (sp < 1 || sp > nsp) return;
  }

  static int e_limit_init = 0;
  static size_t e_cache_limit_bytes = (256ULL << 20);
  if (!e_limit_init) {
    size_t mb = parse_env_size("VESPAW_GPU_HARTREE_E_MB", 256);
    e_cache_limit_bytes = mb << 20;
    e_limit_init = 1;
  }

  const double pi = 4.0 * atan(1.0);
  const double fpi = 4.0 * pi;
  const double y0 = 1.0 / sqrt(fpi);
  const int ngamma0 = ngamma - 1;
  const double two_gw = 2.0 * gweight;

  /* Ensure host metadata buffers */
  hartree_ensure_host((void **)&g_hartree.h_sp_offset, &g_hartree.h_sp_offset_cap,
                      (size_t)nsp * sizeof(int));
  hartree_ensure_host((void **)&g_hartree.h_sp_count, &g_hartree.h_sp_count_cap,
                      (size_t)nsp * sizeof(int));
  hartree_ensure_host((void **)&g_hartree.h_qaug_off, &g_hartree.h_qaug_off_cap,
                      (size_t)nsp * sizeof(size_t));

  /* Check static G-space cache */
  int mid_ig = ngl / 2;
  int end_ig = ngl - 1;
  int g_hit = g_hartree.g_valid &&
              g_hartree.ngl == ngl &&
              g_hartree.nsp == nsp &&
              g_hartree.lmrxx == lmrxx &&
              g_hartree.lrxx == lrxx &&
              memcmp(g_hartree.gbas_sf, h_gbas_sf, 9 * sizeof(double)) == 0 &&
              memcmp(g_hartree.kvec_sf, h_kvec_sf, 3 * sizeof(double)) == 0 &&
              g_hartree.h_lmrx != nullptr &&
              memcmp(g_hartree.h_lmrx, h_lmrx, (size_t)nsp * sizeof(int)) == 0 &&
              g_hartree.s_g2_0 == h_g2[0] &&
              g_hartree.s_g2_mid == h_g2[mid_ig] &&
              g_hartree.s_g2_end == h_g2[end_ig] &&
              g_hartree.s_g0_0 == h_g0[0] &&
              g_hartree.s_v0_0 == h_v0[0] &&
              g_hartree.s_vbarg_0 == h_vbarg[0] &&
              g_hartree.s_ylm_0 == h_ylmofg[0] &&
              g_hartree.s_ig0[0] == h_igvec_sf[0] &&
              g_hartree.s_ig0[1] == h_igvec_sf[1] &&
              g_hartree.s_ig0[2] == h_igvec_sf[2] &&
              g_hartree.s_ig_end[0] == h_igvec_sf[3 * end_ig + 0] &&
              g_hartree.s_ig_end[1] == h_igvec_sf[3 * end_ig + 1] &&
              g_hartree.s_ig_end[2] == h_igvec_sf[3 * end_ig + 2];

  if (!g_hit) {
    hartree_ensure_dev((void **)&g_hartree.d_igvec, &g_hartree.d_igvec_cap,
                       3 * (size_t)ngl * sizeof(int));
    hartree_ensure_dev((void **)&g_hartree.d_g2, &g_hartree.d_g2_cap,
                       (size_t)ngl * sizeof(double));
    hartree_ensure_dev((void **)&g_hartree.d_gvec, &g_hartree.d_gvec_cap,
                       3 * (size_t)ngl * sizeof(double));
    hartree_ensure_dev((void **)&g_hartree.d_ylmofg, &g_hartree.d_ylmofg_cap,
                       (size_t)lmrxx * (size_t)ngl * sizeof(double));
    hartree_ensure_dev((void **)&g_hartree.d_g0, &g_hartree.d_g0_cap,
                       (size_t)ngl * (size_t)nsp * sizeof(double));
    hartree_ensure_dev((void **)&g_hartree.d_v0, &g_hartree.d_v0_cap,
                       (size_t)ngl * (size_t)nsp * sizeof(double));
    hartree_ensure_dev((void **)&g_hartree.d_vbarg, &g_hartree.d_vbarg_cap,
                       (size_t)ngl * (size_t)nsp * sizeof(double));
    hartree_ensure_dev((void **)&g_hartree.d_cval, &g_hartree.d_cval_cap,
                       (size_t)lmrxx * sizeof(double));
    hartree_ensure_dev((void **)&g_hartree.d_is_imag, &g_hartree.d_is_imag_cap,
                       (size_t)lmrxx * sizeof(int));

    double *h_cval = (double *)malloc((size_t)lmrxx * sizeof(double));
    int *h_is_imag = (int *)malloc((size_t)lmrxx * sizeof(int));
    if (!h_cval || !h_is_imag) {
      free(h_cval);
      free(h_is_imag);
      return;
    }
    int lm = 0;
    double c = 1.0;
    for (int l = 0; l <= lrxx && lm < lmrxx; ++l) {
      if (l == 0) {
        c = 1.0;
      } else if (l & 1) {
        c = -c / (double)(2 * l + 1);
      } else {
        c = c / (double)(2 * l + 1);
      }
      int im = (l & 1);
      for (int m = -l; m <= l && lm < lmrxx; ++m) {
        h_cval[lm] = c;
        h_is_imag[lm] = im;
        ++lm;
      }
    }
    for (; lm < lmrxx; ++lm) {
      h_cval[lm] = 0.0;
      h_is_imag[lm] = 0;
    }

    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_igvec, h_igvec_sf,
                                      3 * (size_t)ngl * sizeof(int),
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_g2, h_g2,
                                      (size_t)ngl * sizeof(double),
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_gvec, h_gvec,
                                      3 * (size_t)ngl * sizeof(double),
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_ylmofg, h_ylmofg,
                                      (size_t)lmrxx * (size_t)ngl * sizeof(double),
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_g0, h_g0,
                                      (size_t)ngl * (size_t)nsp * sizeof(double),
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_v0, h_v0,
                                      (size_t)ngl * (size_t)nsp * sizeof(double),
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_vbarg, h_vbarg,
                                      (size_t)ngl * (size_t)nsp * sizeof(double),
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_cval, h_cval,
                                      (size_t)lmrxx * sizeof(double),
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_is_imag, h_is_imag,
                                      (size_t)lmrxx * sizeof(int),
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
    free(h_cval);
    free(h_is_imag);

    hartree_ensure_host((void **)&g_hartree.h_lmrx, &g_hartree.h_lmrx_cap,
                        (size_t)nsp * sizeof(int));
    memcpy(g_hartree.h_lmrx, h_lmrx, (size_t)nsp * sizeof(int));
    memcpy(g_hartree.gbas_sf, h_gbas_sf, 9 * sizeof(double));
    memcpy(g_hartree.kvec_sf, h_kvec_sf, 3 * sizeof(double));
    g_hartree.ngl = ngl;
    g_hartree.nsp = nsp;
    g_hartree.lmrxx = lmrxx;
    g_hartree.lrxx = lrxx;
    g_hartree.s_g2_0 = h_g2[0];
    g_hartree.s_g2_mid = h_g2[mid_ig];
    g_hartree.s_g2_end = h_g2[end_ig];
    g_hartree.s_g0_0 = h_g0[0];
    g_hartree.s_v0_0 = h_v0[0];
    g_hartree.s_vbarg_0 = h_vbarg[0];
    g_hartree.s_ylm_0 = h_ylmofg[0];
    g_hartree.s_ig0[0] = h_igvec_sf[0];
    g_hartree.s_ig0[1] = h_igvec_sf[1];
    g_hartree.s_ig0[2] = h_igvec_sf[2];
    g_hartree.s_ig_end[0] = h_igvec_sf[3 * end_ig + 0];
    g_hartree.s_ig_end[1] = h_igvec_sf[3 * end_ig + 1];
    g_hartree.s_ig_end[2] = h_igvec_sf[3 * end_ig + 2];
    g_hartree.g_valid = 1;
    g_hartree.e_valid = 0;
  }

  /* Group atoms by species */
  for (int isp = 0; isp < nsp; ++isp) g_hartree.h_sp_count[isp] = 0;
  for (int iat = 0; iat < nat; ++iat) g_hartree.h_sp_count[h_ispecies[iat] - 1]++;
  int off = 0;
  size_t qaug_total = 0;
  for (int isp = 0; isp < nsp; ++isp) {
    g_hartree.h_sp_offset[isp] = off;
    g_hartree.h_qaug_off[isp] = qaug_total;
    int n_sp = g_hartree.h_sp_count[isp];
    off += n_sp;
    qaug_total += (size_t)n_sp * (size_t)(h_lmrx[isp] + 1);
  }
  if (qaug_total == 0) qaug_total = 1;

  size_t e_full_bytes = (size_t)ngl * (size_t)nat * sizeof(cuDoubleComplex);
  int use_cached_e = (e_cache_limit_bytes > 0 && e_full_bytes <= e_cache_limit_bytes);
  int nat_tile = nat;
  if (!use_cached_e) {
    size_t tile_budget = (128ULL << 20);
    if (e_cache_limit_bytes > 0 && e_cache_limit_bytes < tile_budget) {
      tile_budget = e_cache_limit_bytes;
    }
    size_t per_atom = (size_t)ngl * sizeof(cuDoubleComplex);
    nat_tile = (int)(tile_budget / per_atom);
    if (nat_tile < 1) nat_tile = 1;
    if (nat_tile > nat) nat_tile = nat;
  }

  int e_hit = g_hartree.e_valid &&
              g_hartree.e_cached_mode == use_cached_e &&
              g_hartree.e_nat == nat &&
              g_hartree.e_ngl == ngl &&
              g_hartree.e_nsp == nsp &&
              g_hartree.h_tau0 != nullptr &&
              g_hartree.h_ispecies != nullptr &&
              memcmp(g_hartree.h_tau0, h_tau0, 3 * (size_t)nat * sizeof(double)) == 0 &&
              memcmp(g_hartree.h_ispecies, h_ispecies, (size_t)nat * sizeof(int)) == 0;

  /* Allocate/grow per-call device work buffers */
  size_t ngl_z = (size_t)ngl * sizeof(cuDoubleComplex);
  size_t qlm_bytes = (size_t)lmrxx * (size_t)nat * sizeof(double);
  size_t force_bytes = 3 * (size_t)nat * sizeof(double);
  size_t qaug_bytes = qaug_total * sizeof(double);
  size_t sf_bytes = 4 * (size_t)nat * sizeof(double);
  size_t atom_ord_bytes = (size_t)nat * sizeof(int);
  size_t e_alloc_bytes = use_cached_e
      ? e_full_bytes
      : (size_t)ngl * (size_t)nat_tile * sizeof(cuDoubleComplex);
  size_t s_bytes = 2 * (size_t)ngl * (size_t)(max_lmrx + 1) * sizeof(double);
  size_t rtmp_bytes = (size_t)(max_lmrx + 1) * (size_t)nat_tile * sizeof(double);

  hartree_ensure_dev((void **)&g_hartree.d_E, &g_hartree.d_E_cap, e_alloc_bytes);
  hartree_ensure_dev((void **)&g_hartree.d_sf_params, &g_hartree.d_sf_params_cap, sf_bytes);
  hartree_ensure_dev((void **)&g_hartree.d_atom_order, &g_hartree.d_atom_order_cap, atom_ord_bytes);
  hartree_ensure_dev((void **)&g_hartree.d_rho, &g_hartree.d_rho_cap, ngl_z);
  hartree_ensure_dev((void **)&g_hartree.d_rho2, &g_hartree.d_rho2_cap, ngl_z);
  hartree_ensure_dev((void **)&g_hartree.d_pot, &g_hartree.d_pot_cap, ngl_z);
  hartree_ensure_dev((void **)&g_hartree.d_vg, &g_hartree.d_vg_cap, ngl_z);
  hartree_ensure_dev((void **)&g_hartree.d_q_aug, &g_hartree.d_q_aug_cap, qaug_bytes);
  hartree_ensure_dev((void **)&g_hartree.d_qlm_raw, &g_hartree.d_qlm_raw_cap, qlm_bytes);
  hartree_ensure_dev((void **)&g_hartree.d_S, &g_hartree.d_S_cap, s_bytes);
  hartree_ensure_dev((void **)&g_hartree.d_R_tmp, &g_hartree.d_R_tmp_cap, rtmp_bytes);
  hartree_ensure_dev((void **)&g_hartree.d_vqlm, &g_hartree.d_vqlm_cap, qlm_bytes);
  hartree_ensure_dev((void **)&g_hartree.d_force, &g_hartree.d_force_cap, force_bytes);
  hartree_ensure_dev((void **)&g_hartree.d_scalars, &g_hartree.d_scalars_cap, 2 * sizeof(double));

  /* Build atom_order if e_hit is false */
  if (!e_hit) {
    hartree_ensure_host((void **)&g_hartree.h_atom_order, &g_hartree.h_atom_order_cap, atom_ord_bytes);
    hartree_ensure_host((void **)&g_hartree.h_tau0, &g_hartree.h_tau0_cap,
                        3 * (size_t)nat * sizeof(double));
    hartree_ensure_host((void **)&g_hartree.h_ispecies, &g_hartree.h_ispecies_cap, atom_ord_bytes);
    int cur_off[256];
    int *cursor = (nsp <= 256) ? cur_off : (int *)malloc((size_t)nsp * sizeof(int));
    if (!cursor) return;
    for (int isp = 0; isp < nsp; ++isp) cursor[isp] = g_hartree.h_sp_offset[isp];
    for (int iat = 0; iat < nat; ++iat) {
      int isp = h_ispecies[iat] - 1;
      g_hartree.h_atom_order[cursor[isp]++] = iat;
    }
    if (cursor != cur_off) free(cursor);
  }

  /* Compute exact cval on host (tiny: lmrxx <= 49) for building Q_aug */
  double cval_stack[64];
  double *cval_host = (lmrxx <= 64) ? cval_stack : (double *)malloc((size_t)lmrxx * sizeof(double));
  if (!cval_host) return;
  {
    int lm = 0;
    double c = 1.0;
    for (int l = 0; l <= lrxx && lm < lmrxx; ++l) {
      if (l == 0) c = 1.0;
      else if (l & 1) c = -c / (double)(2 * l + 1);
      else c = c / (double)(2 * l + 1);
      for (int m = -l; m <= l && lm < lmrxx; ++m) cval_host[lm++] = c;
    }
    for (; lm < lmrxx; ++lm) cval_host[lm] = 0.0;
  }

  /* Compute single pinned staging buffer layout (no realloc while DMA active) */
  auto align16 = [](size_t x) { return (x + 15ULL) & ~15ULL; };
  size_t off_rho      = 0;
  size_t off_qaug     = align16(off_rho + ngl_z);
  size_t off_qlm      = align16(off_qaug + qaug_bytes);
  size_t off_sf       = align16(off_qlm + qlm_bytes);
  size_t off_aord     = align16(off_sf + (e_hit ? 0 : sf_bytes));
  size_t off_h2d_end  = align16(off_aord + (e_hit ? 0 : atom_ord_bytes));
  size_t off_pot_out  = off_h2d_end;
  size_t off_vqlm_out = align16(off_pot_out + ngl_z);
  size_t off_frc_out  = align16(off_vqlm_out + qlm_bytes);
  size_t off_scl_out  = align16(off_frc_out + force_bytes);
  size_t pin_total    = align16(off_scl_out + 2 * sizeof(double));

  /* Ensure prior Davidson async H2D from shared pinned buffer has completed */
  dav_sync_pending_pinned();
  uint8_t *pin = (uint8_t *)pinned_get(pin_total);
  memcpy(pin + off_rho, h_rho, ngl_z);
  memcpy(pin + off_qlm, h_qlm, qlm_bytes);

  /* Pack Q_aug grouped by species */
  double *h_qaug = (double *)(pin + off_qaug);
  for (int isp = 0; isp < nsp; ++isp) {
    int n_sp = g_hartree.h_sp_count[isp];
    if (n_sp <= 0) continue;
    int lmrx = h_lmrx[isp];
    int sp0 = g_hartree.h_sp_offset[isp];
    double *dst = h_qaug + g_hartree.h_qaug_off[isp];
    for (int k = 0; k < n_sp; ++k) {
      int iat = g_hartree.h_atom_order[sp0 + k];
      const double *qlm_i = h_qlm + (size_t)iat * (size_t)lmrxx;
      for (int lm = 0; lm < lmrx; ++lm) {
        dst[(size_t)lm * (size_t)n_sp + (size_t)k] = cval_host[lm] * qlm_i[lm];
      }
      dst[(size_t)lmrx * (size_t)n_sp + (size_t)k] = y0;
    }
  }
  if (cval_host != cval_stack) free(cval_host);

  /* Compute vb on host in O(nat) */
  double vb = 0.0;
  if (ngamma0 >= 0 && ngamma0 < ngl) {
    for (int iat = 0; iat < nat; ++iat) {
      int isp = h_ispecies[iat] - 1;
      vb += h_qlm[(size_t)iat * (size_t)lmrxx + 0] * y0 *
            h_v0[(size_t)isp * (size_t)ngl + (size_t)ngamma0];
    }
  }

  /* Ensure any prior async pinned DMA on g_dav_h2d_ev is done? Wait: separate stream uses same g_stream in FIFO order */
  /* Async H2D uploads */
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_rho, pin + off_rho, ngl_z,
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_rho2, g_hartree.d_rho, ngl_z,
                                    cudaMemcpyDeviceToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemsetAsync(g_hartree.d_pot, 0, ngl_z, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_q_aug, pin + off_qaug, qaug_bytes,
                                    cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_qlm_raw, pin + off_qlm, qlm_bytes,
                                    cudaMemcpyHostToDevice, g_stream));

  int threads = 256;
  unsigned grid_g = (unsigned)block_grid_1d((size_t)ngl, threads);

  if (!e_hit) {
    double kartk[3];
    for (int c = 0; c < 3; ++c) {
      kartk[c] = h_gbas_sf[c + 0] * h_kvec_sf[0] +
                 h_gbas_sf[c + 3] * h_kvec_sf[1] +
                 h_gbas_sf[c + 6] * h_kvec_sf[2];
    }
    double *h_sf = (double *)(pin + off_sf);
    for (int k = 0; k < nat; ++k) {
      int iat = g_hartree.h_atom_order[k];
      double tx = h_tau0[3 * (size_t)iat + 0];
      double ty = h_tau0[3 * (size_t)iat + 1];
      double tz = h_tau0[3 * (size_t)iat + 2];
      h_sf[4 * k + 0] = h_gbas_sf[0] * tx + h_gbas_sf[1] * ty + h_gbas_sf[2] * tz;
      h_sf[4 * k + 1] = h_gbas_sf[3] * tx + h_gbas_sf[4] * ty + h_gbas_sf[5] * tz;
      h_sf[4 * k + 2] = h_gbas_sf[6] * tx + h_gbas_sf[7] * ty + h_gbas_sf[8] * tz;
      h_sf[4 * k + 3] = tx * kartk[0] + ty * kartk[1] + tz * kartk[2];
    }
    memcpy(pin + off_aord, g_hartree.h_atom_order, atom_ord_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_sf_params, pin + off_sf, sf_bytes,
                                      cudaMemcpyHostToDevice, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(g_hartree.d_atom_order, pin + off_aord, atom_ord_bytes,
                                      cudaMemcpyHostToDevice, g_stream));
    if (use_cached_e) {
      dim3 grd_e(grid_g, (unsigned)nat);
      kernel_hartree_build_e<<<grd_e, threads, 0, g_stream>>>(
          ngl, nat, g_hartree.d_igvec, g_hartree.d_sf_params, g_hartree.d_E);
    }
    memcpy(g_hartree.h_tau0, h_tau0, 3 * (size_t)nat * sizeof(double));
    memcpy(g_hartree.h_ispecies, h_ispecies, atom_ord_bytes);
    g_hartree.e_cached_mode = use_cached_e;
    g_hartree.e_nat = nat;
    g_hartree.e_ngl = ngl;
    g_hartree.e_nsp = nsp;
    g_hartree.e_valid = 1;
  }

  const double one_r8 = 1.0;
  const double zero_r8 = 0.0;

  /* Loop 1: RHO2 and POT */
  for (int isp = 0; isp < nsp; ++isp) {
    int n_sp = g_hartree.h_sp_count[isp];
    if (n_sp <= 0) continue;
    int lmrx = h_lmrx[isp];
    int sp0 = g_hartree.h_sp_offset[isp];
    const double *d_q_sp = g_hartree.d_q_aug + g_hartree.h_qaug_off[isp];
    for (int k0 = 0; k0 < n_sp; k0 += nat_tile) {
      int n_tile = n_sp - k0;
      if (n_tile > nat_tile) n_tile = nat_tile;
      const cuDoubleComplex *d_E_ptr;
      if (use_cached_e) {
        d_E_ptr = g_hartree.d_E + (size_t)(sp0 + k0) * (size_t)ngl;
      } else {
        dim3 grd_e(grid_g, (unsigned)n_tile);
        kernel_hartree_build_e<<<grd_e, threads, 0, g_stream>>>(
            ngl, n_tile, g_hartree.d_igvec,
            g_hartree.d_sf_params + 4 * (size_t)(sp0 + k0), g_hartree.d_E);
        d_E_ptr = g_hartree.d_E;
      }
      VESPAW_CUBLAS_CHECK(cublasDgemm(
          g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
          2 * ngl, lmrx + 1, n_tile,
          &one_r8,
          (const double *)d_E_ptr, 2 * ngl,
          d_q_sp + (size_t)k0, n_sp,
          &zero_r8,
          g_hartree.d_S, 2 * ngl));
      kernel_hartree_loop1_accum<<<grid_g, threads, 0, g_stream>>>(
          ngl, lmrx, lmrxx, isp,
          g_hartree.d_is_imag, g_hartree.d_ylmofg,
          g_hartree.d_g0, g_hartree.d_v0, g_hartree.d_vbarg,
          (const cuDoubleComplex *)g_hartree.d_S,
          g_hartree.d_rho2, g_hartree.d_pot);
    }
  }

  /* Energy, VG, POT += VG, RHOB, and RHO2 update for Loop 2 */
  VESPAW_CUDA_CHECK(cudaMemsetAsync(g_hartree.d_scalars, 0, 2 * sizeof(double), g_stream));
  kernel_hartree_energy_vg<<<grid_g, threads, 0, g_stream>>>(
      ngl, ngamma0, vb, fpi,
      g_hartree.d_g2, g_hartree.d_rho,
      g_hartree.d_rho2, g_hartree.d_pot,
      g_hartree.d_vg, g_hartree.d_scalars);

  /* Loop 2: VQLM and FORCE */
  VESPAW_CUDA_CHECK(cudaMemsetAsync(g_hartree.d_vqlm, 0, qlm_bytes, g_stream));
  VESPAW_CUDA_CHECK(cudaMemsetAsync(g_hartree.d_force, 0, force_bytes, g_stream));

  for (int isp = 0; isp < nsp; ++isp) {
    int n_sp = g_hartree.h_sp_count[isp];
    if (n_sp <= 0) continue;
    int lmrx = h_lmrx[isp];
    int sp0 = g_hartree.h_sp_offset[isp];
    if (use_cached_e) {
      const cuDoubleComplex *d_E_sp = g_hartree.d_E + (size_t)sp0 * (size_t)ngl;
      const int *d_ord_sp = g_hartree.d_atom_order + sp0;
      unsigned grid_sp = (unsigned)block_grid_1d((size_t)n_sp, threads);
      if (lmrx > 0) {
        kernel_hartree_build_w_vqlm<<<grid_g, threads, 0, g_stream>>>(
            ngl, lmrx, lmrxx, isp, ngamma0,
            g_hartree.d_cval, g_hartree.d_is_imag, g_hartree.d_ylmofg,
            g_hartree.d_g0, g_hartree.d_v0,
            g_hartree.d_vg, g_hartree.d_rho2,
            (cuDoubleComplex *)g_hartree.d_S);
        VESPAW_CUBLAS_CHECK(cublasDgemm(
            g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
            lmrx, n_sp, 2 * ngl,
            &two_gw,
            g_hartree.d_S, 2 * ngl,
            (const double *)d_E_sp, 2 * ngl,
            &zero_r8,
            g_hartree.d_R_tmp, lmrx));
        kernel_hartree_scatter_vqlm<<<grid_sp, threads, 0, g_stream>>>(
            lmrx, lmrxx, n_sp, d_ord_sp, g_hartree.d_R_tmp, g_hartree.d_vqlm);
      }
      for (int alpha = 0; alpha < 3; ++alpha) {
        kernel_hartree_build_w_force<<<grid_g, threads, 0, g_stream>>>(
            ngl, lmrx, lmrxx, isp, alpha, y0,
            g_hartree.d_cval, g_hartree.d_is_imag, g_hartree.d_ylmofg,
            g_hartree.d_gvec, g_hartree.d_g0, g_hartree.d_v0, g_hartree.d_vbarg,
            g_hartree.d_vg, g_hartree.d_rho2, g_hartree.d_rho,
            (cuDoubleComplex *)g_hartree.d_S);
        VESPAW_CUBLAS_CHECK(cublasDgemm(
            g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
            lmrx + 1, n_sp, 2 * ngl,
            &two_gw,
            g_hartree.d_S, 2 * ngl,
            (const double *)d_E_sp, 2 * ngl,
            &zero_r8,
            g_hartree.d_R_tmp, lmrx + 1));
        kernel_hartree_accum_force<<<grid_sp, threads, 0, g_stream>>>(
            lmrx, lmrxx, n_sp, alpha, d_ord_sp,
            g_hartree.d_qlm_raw, g_hartree.d_R_tmp, g_hartree.d_force);
      }
    } else {
      for (int k0 = 0; k0 < n_sp; k0 += nat_tile) {
        int n_tile = n_sp - k0;
        if (n_tile > nat_tile) n_tile = nat_tile;
        const int *d_ord_tile = g_hartree.d_atom_order + sp0 + k0;
        unsigned grid_t = (unsigned)block_grid_1d((size_t)n_tile, threads);
        dim3 grd_e(grid_g, (unsigned)n_tile);
        kernel_hartree_build_e<<<grd_e, threads, 0, g_stream>>>(
            ngl, n_tile, g_hartree.d_igvec,
            g_hartree.d_sf_params + 4 * (size_t)(sp0 + k0), g_hartree.d_E);
        if (lmrx > 0) {
          kernel_hartree_build_w_vqlm<<<grid_g, threads, 0, g_stream>>>(
              ngl, lmrx, lmrxx, isp, ngamma0,
              g_hartree.d_cval, g_hartree.d_is_imag, g_hartree.d_ylmofg,
              g_hartree.d_g0, g_hartree.d_v0,
              g_hartree.d_vg, g_hartree.d_rho2,
              (cuDoubleComplex *)g_hartree.d_S);
          VESPAW_CUBLAS_CHECK(cublasDgemm(
              g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
              lmrx, n_tile, 2 * ngl,
              &two_gw,
              g_hartree.d_S, 2 * ngl,
              (const double *)g_hartree.d_E, 2 * ngl,
              &zero_r8,
              g_hartree.d_R_tmp, lmrx));
          kernel_hartree_scatter_vqlm<<<grid_t, threads, 0, g_stream>>>(
              lmrx, lmrxx, n_tile, d_ord_tile, g_hartree.d_R_tmp, g_hartree.d_vqlm);
        }
        for (int alpha = 0; alpha < 3; ++alpha) {
          kernel_hartree_build_w_force<<<grid_g, threads, 0, g_stream>>>(
              ngl, lmrx, lmrxx, isp, alpha, y0,
              g_hartree.d_cval, g_hartree.d_is_imag, g_hartree.d_ylmofg,
              g_hartree.d_gvec, g_hartree.d_g0, g_hartree.d_v0, g_hartree.d_vbarg,
              g_hartree.d_vg, g_hartree.d_rho2, g_hartree.d_rho,
              (cuDoubleComplex *)g_hartree.d_S);
          VESPAW_CUBLAS_CHECK(cublasDgemm(
              g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
              lmrx + 1, n_tile, 2 * ngl,
              &two_gw,
              g_hartree.d_S, 2 * ngl,
              (const double *)g_hartree.d_E, 2 * ngl,
              &zero_r8,
              g_hartree.d_R_tmp, lmrx + 1));
          kernel_hartree_accum_force<<<grid_t, threads, 0, g_stream>>>(
              lmrx, lmrxx, n_tile, alpha, d_ord_tile,
              g_hartree.d_qlm_raw, g_hartree.d_R_tmp, g_hartree.d_force);
        }
      }
    }
  }

  /* Single D2H & sync */
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_pot_out, g_hartree.d_pot, ngl_z,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_vqlm_out, g_hartree.d_vqlm, qlm_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_frc_out, g_hartree.d_force, force_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_scl_out, g_hartree.d_scalars, 2 * sizeof(double),
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));

  memcpy(h_pot, pin + off_pot_out, ngl_z);
  memcpy(h_vqlm, pin + off_vqlm_out, qlm_bytes);
  memcpy(h_force, pin + off_frc_out, force_bytes);
  double *scl = (double *)(pin + off_scl_out);
  *ehartree_out = scl[0] * two_gw;
  *rhob_out = scl[1];
  if (done_out) *done_out = 1;
}

static void dav_ensure_host_buf(void **ptr, size_t *cap, size_t need) {
  if (need <= *cap) return;
  void *np = realloc(*ptr, need);
  if (!np) {
    fprintf(stderr, "VESPAW host realloc failed (%zu bytes)\n", need);
    fflush(stderr);
    exit(1);
  }
  *ptr = np;
  *cap = need;
}

void vespaw_gpu_dav_subspace_step(int nact, int nlock, int lb_1based,
                                  int update_h, double dcancel, double ecanon,
                                  double *h_epsact, int *done_out) {
  if (done_out) *done_out = 0;
  if (!g_dav.active || !g_dav.has_proj_gpu || !g_dav.proj_is_real ||
      nact <= 0 || !h_epsact) {
    return;
  }

  /* Step A: 2-pass Gram-Schmidt ortho + fused compact TINV pair sym + RNORM */
  for (int ipass = 0; ipass < 2; ++ipass) {
    if (nlock > 0) {
      dav_ortho_step_gpu(lb_1based - 1, nlock, nact);
    }
    dav_ortho_step_gpu(0, nact, nact);
  }
  if (g_dav.d_minusg) {
    dav_symmetrize_tinv_pair(nact, g_dav.buf[2], g_dav.buf[3]);
  }

  size_t aa_elems = (size_t)nact * (size_t)nact;
  size_t aa_bytes = aa_elems * sizeof(double);
  size_t a_bytes = (size_t)nact * sizeof(double);
  void *d_rnorm = arena_get(SLOT_PRO_TMP1, aa_bytes);
  dav_pw_scalarproduct_dev(2, 0, nact, 2, 0, nact, 1, 1, d_rnorm);
  dav_add_proj_overlap_dev(nact, g_dav.d_pd, nact, g_dav.d_oproj, 1, d_rnorm);

  int use_gpu_subh = (g_gpu_force || (2 * nact >= g_min_eig_n));

  if (!g_dav_h2d_ev) {
    VESPAW_CUDA_CHECK(cudaEventCreateWithFlags(&g_dav_h2d_ev, cudaEventDisableTiming));
  }
  if (!g_dav_rnorm_ev) {
    VESPAW_CUDA_CHECK(cudaEventCreateWithFlags(&g_dav_rnorm_ev, cudaEventDisableTiming));
  }
  if (!g_dav_subh_ev) {
    VESPAW_CUDA_CHECK(cudaEventCreateWithFlags(&g_dav_subh_ev, cudaEventDisableTiming));
  }

  /* Single pinned staging buffer with disjoint 16-byte-aligned regions */
  auto align16 = [](size_t x) { return (x + 15ULL) & ~15ULL; };
  size_t off_rnorm   = 0;
  size_t off_dnorm0  = align16(off_rnorm + aa_bytes);
  size_t off_sub2    = align16(off_dnorm0 + a_bytes);
  size_t off_sub3    = align16(off_sub2 + aa_bytes);
  size_t off_tx1     = align16(off_sub3 + aa_bytes);
  size_t off_tx2     = align16(off_tx1 + aa_bytes);
  size_t off_eps_in  = align16(off_tx2 + aa_bytes);
  size_t off_eps_out = align16(off_eps_in + a_bytes);
  size_t off_info    = align16(off_eps_out + a_bytes);
  size_t pin_total   = align16(off_info + sizeof(int));

  dav_sync_pending_pinned();
  uint8_t *pin = (uint8_t *)pinned_get(pin_total);

  /* Queue RNORM + DNORM0 D2H and record event */
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_rnorm, d_rnorm, aa_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_dnorm0, g_dav.d_dnorm0, a_bytes,
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_rnorm_ev, g_stream));

  /* Immediately launch SUBBLK2 + SUBBLK3 on GPU (overlaps with CPU GMAT!) */
  double *d_sub2 = (double *)arena_get(SLOT_Z, aa_bytes);
  double *d_sub3 = (double *)arena_get(SLOT_Y, aa_bytes);
  dav_pw_scalarproduct_dev(0, 0, nact, 3, 0, nact, 0, 1, d_sub2);
  dav_pw_scalarproduct_dev(2, 0, nact, 3, 0, nact, 0, 1, d_sub3);
  if (!use_gpu_subh) {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_sub2, d_sub2, aa_bytes,
                                      cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_sub3, d_sub3, aa_bytes,
                                      cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_subh_ev, g_stream));
  }

  /* Ensure host scratch buffers */
  int max_ntot = 2 * nact;
  int max_lwork = 1 + 6 * max_ntot + 2 * max_ntot * max_ntot;
  int max_liwork = 3 + 5 * max_ntot;
  dav_ensure_host_buf((void **)&g_dav.h_sub_gmat, &g_dav.h_sub_gmat_cap, aa_bytes);
  dav_ensure_host_buf((void **)&g_dav.h_sub_geig, &g_dav.h_sub_geig_cap, a_bytes);
  dav_ensure_host_buf((void **)&g_dav.h_sub_cmat, &g_dav.h_sub_cmat_cap, aa_bytes);
  dav_ensure_host_buf((void **)&g_dav.h_sub_h, &g_dav.h_sub_h_cap,
                      (size_t)max_ntot * (size_t)max_ntot * sizeof(double));
  dav_ensure_host_buf((void **)&g_dav.h_sub_eps, &g_dav.h_sub_eps_cap,
                      (size_t)max_ntot * sizeof(double));
  dav_ensure_host_buf((void **)&g_dav.h_sub_tmp, &g_dav.h_sub_tmp_cap, aa_bytes);
  dav_ensure_host_buf((void **)&g_dav.h_sub_work, &g_dav.h_sub_work_cap,
                      (size_t)max_lwork * sizeof(double));
  dav_ensure_host_buf((void **)&g_dav.h_sub_iwork, &g_dav.h_sub_iwork_cap,
                      (size_t)max_liwork * sizeof(int));
  dav_ensure_host_buf((void **)&g_dav.h_sub_goodidx, &g_dav.h_sub_goodidx_cap,
                      (size_t)nact * sizeof(int));
  dav_ensure_host_buf((void **)&g_dav.h_sub_dscale, &g_dav.h_sub_dscale_cap, a_bytes);

  /* CPU GMAT canonical orthogonalization (overlaps with GPU d_sub2 + d_sub3) */
  VESPAW_CUDA_CHECK(cudaEventSynchronize(g_dav_rnorm_ev));
  const double *rnorm = (const double *)(pin + off_rnorm);
  const double *dnorm0 = (const double *)(pin + off_dnorm0);
  int *goodidx = g_dav.h_sub_goodidx;
  double *dscale = g_dav.h_sub_dscale;
  int ngood = 0;
  for (int ic = 0; ic < nact; ++ic) {
    double svarn = rnorm[(size_t)ic * (size_t)nact + (size_t)ic];
    double dn = (dnorm0[ic] > 0.0) ? dnorm0[ic] : 0.0;
    if (svarn <= dcancel * dn || svarn <= 1.0e-30) continue;
    goodidx[ngood] = ic;
    dscale[ngood] = 1.0 / sqrt(svarn);
    ++ngood;
  }

  int nkeep = 0;
  double *cmat = g_dav.h_sub_cmat;
  if (ngood > 0) {
    double *gmat = g_dav.h_sub_gmat;
    double *geig = g_dav.h_sub_geig;
    for (int k = 0; k < ngood; ++k) {
      int gk = goodidx[k];
      double dk = dscale[k];
      for (int ic = 0; ic <= k; ++ic) {
        int gi = goodidx[ic];
        double v = 0.5 * (rnorm[(size_t)gk * (size_t)nact + (size_t)gi] +
                          rnorm[(size_t)gi * (size_t)nact + (size_t)gk]) *
                   dscale[ic] * dk;
        gmat[(size_t)k * (size_t)ngood + (size_t)ic] = v;
        gmat[(size_t)ic * (size_t)ngood + (size_t)k] = v;
      }
    }
    int info = 0;
    dsyevd_("V", "U", &ngood, gmat, &ngood, geig,
            g_dav.h_sub_work, &max_lwork,
            g_dav.h_sub_iwork, &max_liwork, &info);
    if (info != 0) {
      fprintf(stderr, "VESPAW GMAT dsyevd failed: info=%d ngood=%d\n", info, ngood);
      fflush(stderr);
      exit(1);
    }
    memset(cmat, 0, aa_bytes);
    for (int k = 0; k < ngood; ++k) {
      if (geig[k] <= ecanon) continue;
      double inv_sq = 1.0 / sqrt(geig[k]);
      for (int ic = 0; ic < ngood; ++ic) {
        cmat[(size_t)nkeep * (size_t)nact + (size_t)goodidx[ic]] =
            gmat[(size_t)k * (size_t)ngood + (size_t)ic] * dscale[ic] * inv_sq;
      }
      ++nkeep;
    }
  }
  ngood = nkeep;
  int ntot = nact + ngood;

  if (use_gpu_subh) {
    /* Path A: 100% GPU-resident SUBH assembly + cusolverDnDsyevd + device Ritz */
    size_t ntot_bytes = (size_t)ntot * (size_t)ntot * sizeof(double);
    double *d_subh = (double *)arena_get(SLOT_EIG_A, ntot_bytes);
    double *d_w = (double *)arena_get(SLOT_EIG_W, (size_t)ntot * sizeof(double));
    int *d_info = (int *)arena_get(SLOT_EIG_INFO, sizeof(int));

    VESPAW_CUDA_CHECK(cudaMemsetAsync(d_subh, 0, ntot_bytes, g_stream));
    memcpy(pin + off_eps_in, h_epsact, a_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_w, pin + off_eps_in, a_bytes,
                                      cudaMemcpyHostToDevice, g_stream));
    kernel_dav_init_subh_diag<<<(unsigned)block_grid_1d((size_t)nact, 256), 256, 0, g_stream>>>(
        nact, ntot, d_w, d_subh);

    double *d_cmat = nullptr;
    const double one_r = 1.0, zero_r = 0.0;
    if (ngood > 0) {
      size_t cmat_bytes = (size_t)nact * (size_t)ngood * sizeof(double);
      memcpy(pin + off_tx1, cmat, cmat_bytes);
      d_cmat = (double *)arena_get(SLOT_EIG_B, cmat_bytes);
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_cmat, pin + off_tx1, cmat_bytes,
                                        cudaMemcpyHostToDevice, g_stream));
      VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
      g_dav_h2d_pending = 1;

      VESPAW_CUBLAS_CHECK(cublasDgemm(
          g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
          nact, ngood, nact, &one_r,
          d_sub2, nact, d_cmat, nact,
          &zero_r, d_subh + (size_t)nact * (size_t)ntot, ntot));
      double *d_subtmp = (double *)arena_get(SLOT_PRO_TMP1, cmat_bytes);
      VESPAW_CUBLAS_CHECK(cublasDgemm(
          g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
          nact, ngood, nact, &one_r,
          d_sub3, nact, d_cmat, nact,
          &zero_r, d_subtmp, nact));
      VESPAW_CUBLAS_CHECK(cublasDgemm(
          g_cublas, CUBLAS_OP_T, CUBLAS_OP_N,
          ngood, ngood, nact, &one_r,
          d_cmat, nact, d_subtmp, nact,
          &zero_r, d_subh + (size_t)nact * (size_t)ntot + (size_t)nact, ntot));
      dim3 blk_s(16, 16);
      dim3 grd_s((unsigned)((ngood + 15) / 16), (unsigned)((ngood + 15) / 16));
      kernel_dav_symmetrize_subh_br<<<grd_s, blk_s, 0, g_stream>>>(
          nact, ngood, ntot, d_subh);
    }

    int lwork = 0;
    VESPAW_CUSOLVER_CHECK(cusolverDnDsyevd_bufferSize(
        g_cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER,
        ntot, d_subh, ntot, d_w, &lwork));
    void *d_eig_work = arena_get(SLOT_EIG_WORK, (size_t)lwork * sizeof(double));
    VESPAW_CUSOLVER_CHECK(cusolverDnDsyevd(
        g_cusolver, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER,
        ntot, d_subh, ntot, d_w, (double *)d_eig_work, lwork, d_info));
    ++g_real_eig_calls;

    VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_eps_out, d_w, a_bytes,
                                      cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_info, d_info, sizeof(int),
                                      cudaMemcpyDeviceToHost, g_stream));
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_subh_ev, g_stream));

    double *d_t2 = nullptr;
    if (ngood > 0) {
      d_t2 = (double *)arena_get(SLOT_PRO_TMP1, aa_bytes);
      VESPAW_CUBLAS_CHECK(cublasDgemm(
          g_cublas, CUBLAS_OP_N, CUBLAS_OP_N,
          nact, nact, ngood, &one_r,
          d_cmat, nact, d_subh + (size_t)nact, ntot,
          &zero_r, d_t2, nact));
    }
    dav_contract_ritz_dev_r8(nact, (ngood > 0) ? nact : 0,
                             d_subh, ntot, d_t2, nact, update_h);

    /* Wait only for eigenvals + info; Ritz contraction keeps running async! */
    VESPAW_CUDA_CHECK(cudaEventSynchronize(g_dav_subh_ev));
    g_dav_h2d_pending = 0;
    int info = *(const int *)(pin + off_info);
    if (info != 0) {
      fprintf(stderr, "VESPAW GPU SUBH cusolverDnDsyevd failed: info=%d ntot=%d\n", info, ntot);
      fflush(stderr);
      exit(1);
    }
    memcpy(h_epsact, pin + off_eps_out, a_bytes);
  } else {
    /* Path B: Overlapped CPU SUBH + direct real dgemm_/dsyevd_ + pinned real H2D */
    VESPAW_CUDA_CHECK(cudaEventSynchronize(g_dav_subh_ev));
    const double *sub2 = (const double *)(pin + off_sub2);
    const double *sub3 = (const double *)(pin + off_sub3);
    double *subh = g_dav.h_sub_h;
    double *subeps = g_dav.h_sub_eps;
    memset(subh, 0, (size_t)ntot * (size_t)ntot * sizeof(double));
    for (int k = 0; k < nact; ++k) {
      subh[(size_t)k * (size_t)ntot + (size_t)k] = h_epsact[k];
    }
    const double one_r = 1.0, zero_r = 0.0;
    if (ngood > 0) {
      dgemm_("N", "N", &nact, &ngood, &nact, &one_r,
             sub2, &nact, cmat, &nact, &zero_r,
             subh + (size_t)nact * (size_t)ntot, &ntot);
      dgemm_("N", "N", &nact, &ngood, &nact, &one_r,
             sub3, &nact, cmat, &nact, &zero_r,
             g_dav.h_sub_tmp, &nact);
      dgemm_("T", "N", &ngood, &ngood, &nact, &one_r,
             cmat, &nact, g_dav.h_sub_tmp, &nact, &zero_r,
             subh + (size_t)nact * (size_t)ntot + (size_t)nact, &ntot);
      for (int j = 0; j < ngood; ++j) {
        for (int i = 0; i < j; ++i) {
          size_t ij = (size_t)(nact + j) * (size_t)ntot + (size_t)(nact + i);
          size_t ji = (size_t)(nact + i) * (size_t)ntot + (size_t)(nact + j);
          double v = 0.5 * (subh[ij] + subh[ji]);
          subh[ij] = v;
          subh[ji] = v;
        }
      }
    }
    int info = 0;
    dsyevd_("V", "U", &ntot, subh, &ntot, subeps,
            g_dav.h_sub_work, &max_lwork,
            g_dav.h_sub_iwork, &max_liwork, &info);
    if (info != 0) {
      fprintf(stderr, "VESPAW CPU SUBH dsyevd failed: info=%d ntot=%d\n", info, ntot);
      fflush(stderr);
      exit(1);
    }
    memcpy(h_epsact, subeps, a_bytes);

    double *h_t1 = (double *)(pin + off_tx1);
    double *h_t2 = (double *)(pin + off_tx2);
    for (int j = 0; j < nact; ++j) {
      memcpy(h_t1 + (size_t)j * (size_t)nact,
             subh + (size_t)j * (size_t)ntot, a_bytes);
    }
    if (ngood > 0) {
      dgemm_("N", "N", &nact, &nact, &ngood, &one_r,
             cmat, &nact, subh + (size_t)nact, &ntot,
             &zero_r, h_t2, &nact);
    }
    /* Copy T1 (+ T2 if ngood > 0) into SLOT_Y and launch async Ritz */
    size_t h2d_bytes = (ngood > 0) ? (2 * aa_bytes) : aa_bytes;
    double *d_t = (double *)arena_get(SLOT_Y, h2d_bytes);
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_t, h_t1, aa_bytes,
                                      cudaMemcpyHostToDevice, g_stream));
    if (ngood > 0) {
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_t + aa_elems, h_t2, aa_bytes,
                                        cudaMemcpyHostToDevice, g_stream));
    }
    VESPAW_CUDA_CHECK(cudaEventRecord(g_dav_h2d_ev, g_stream));
    g_dav_h2d_pending = 1;
    dav_contract_ritz_dev_r8(nact, (ngood > 0) ? nact : 0,
                             d_t, nact, (ngood > 0) ? (d_t + aa_elems) : nullptr,
                             nact, update_h);
  }
  if (done_out) *done_out = 1;
}

__global__ void kernel_waves_ekin_reduce(
    int ngl, int ndim, int nbh, int nb,
    int tsuper, int tinv, int ngamma0, int tbucket,
    const double * __restrict__ d_f,
    const double * __restrict__ d_g2,
    const double * __restrict__ d_bucket,
    const int * __restrict__ d_minusg,
    const cuDoubleComplex * __restrict__ d_psi,
    double * __restrict__ d_ekin_out) {
  int ig = blockIdx.x * blockDim.x + threadIdx.x;
  double val = 0.0;
  if (ig < ngl) {
    double dmat = 0.0;
    if (tsuper) {
      for (int ib = 0; ib < nbh; ++ib) {
        double fp = d_f[ib];
        if (fp == 0.0) continue;
        double s = 0.0;
        for (int idim = 0; idim < ndim; ++idim) {
          size_t col = ((size_t)ib * (size_t)ndim + (size_t)idim) * (size_t)ngl;
          cuDoubleComplex a = d_psi[col + (size_t)ig];
          s += a.x * a.x + a.y * a.y;
        }
        dmat += fp * s;
      }
      dmat *= (ig == ngamma0) ? 1.0 : 2.0;
    } else if (tinv) {
      int mg = (d_minusg != nullptr) ? (d_minusg[ig] - 1) : -1;
      for (int ib = 0; ib < nbh; ++ib) {
        double f1 = d_f[2 * ib];
        double f2 = (2 * ib + 1 < nb) ? d_f[2 * ib + 1] : 0.0;
        double fp = 0.5 * (f1 + f2);
        double fm = 0.5 * (f1 - f2);
        if (fp == 0.0 && fm == 0.0) continue;
        int do_fm = (fabs(fm) >= 1.0e-12 && mg >= 0 && mg < ngl);
        for (int idim = 0; idim < ndim; ++idim) {
          size_t col = ((size_t)ib * (size_t)ndim + (size_t)idim) * (size_t)ngl;
          cuDoubleComplex a = d_psi[col + (size_t)ig];
          dmat += fp * (a.x * a.x + a.y * a.y);
          if (do_fm) {
            cuDoubleComplex b = d_psi[col + (size_t)mg];
            dmat += fm * (a.x * b.x - a.y * b.y);
          }
        }
      }
    } else {
      for (int ib = 0; ib < nbh; ++ib) {
        double fp = d_f[ib];
        if (fp == 0.0) continue;
        double s = 0.0;
        for (int idim = 0; idim < ndim; ++idim) {
          size_t col = ((size_t)ib * (size_t)ndim + (size_t)idim) * (size_t)ngl;
          cuDoubleComplex a = d_psi[col + (size_t)ig];
          s += a.x * a.x + a.y * a.y;
        }
        dmat += fp * s;
      }
    }
    double w = 0.5 * d_g2[ig] + (tbucket ? d_bucket[ig] : 0.0);
    val = dmat * w;
  }
  double bsum = block_reduce_sum_r8(val);
  if (threadIdx.x == 0 && bsum != 0.0) {
    atomicAdd(d_ekin_out, bsum);
  }
}

void vespaw_gpu_ekin_serial(int ngl, int ndim, int nbh, int nb,
                            int tsuper, int tinv, int ngamma, int tbucket,
                            double gweight, const double *h_f,
                            const double *h_g2, const double *h_bucket,
                            const int *h_minusg, const void *h_psi,
                            double *ekin_out, int *done_out) {
  if (done_out) *done_out = 0;
  if (!g_gpu_enabled || ngl <= 0 || ndim <= 0 || nbh <= 0 || nb <= 0 ||
      !h_f || !h_g2 || !h_psi || !ekin_out) {
    return;
  }
  if (tbucket && !h_bucket) return;

  size_t psi_elems = (size_t)ngl * (size_t)ndim * (size_t)nbh;
  size_t psi_bytes = psi_elems * sizeof(cuDoubleComplex);
  const void *d_psi = psi_cache_lookup(h_psi, psi_bytes);
  if (!d_psi && !g_gpu_force && psi_elems < g_min_vec_elems) {
    return;
  }
  if (!d_psi) {
    d_psi = psi_cache_put_host(h_psi, psi_bytes);
    if (!d_psi) {
      void *d_tmp = arena_get(SLOT_X, psi_bytes);
      VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_tmp, h_psi, psi_bytes,
                                        cudaMemcpyHostToDevice, g_stream));
      d_psi = d_tmp;
    }
  }

  int need_mg = 0;
  if (tinv && !tsuper && h_minusg != nullptr) {
    for (int ib = 0; ib < nbh; ++ib) {
      double f1 = h_f[2 * ib];
      double f2 = (2 * ib + 1 < nb) ? h_f[2 * ib + 1] : 0.0;
      if (fabs(0.5 * (f1 - f2)) >= 1.0e-12) { need_mg = 1; break; }
    }
  }

  auto align16 = [](size_t x) { return (x + 15ULL) & ~15ULL; };
  size_t f_bytes = (size_t)nb * sizeof(double);
  size_t g2_bytes = (size_t)ngl * sizeof(double);
  size_t bkt_bytes = tbucket ? g2_bytes : 0;
  size_t mg_bytes = need_mg ? (size_t)ngl * sizeof(int) : 0;
  size_t off_f = 0;
  size_t off_g2 = align16(off_f + f_bytes);
  size_t off_bkt = align16(off_g2 + g2_bytes);
  size_t off_mg = align16(off_bkt + bkt_bytes);
  size_t off_out = align16(off_mg + mg_bytes);
  size_t pin_bytes = align16(off_out + sizeof(double));

  dav_sync_pending_pinned();
  uint8_t *pin = (uint8_t *)pinned_get(pin_bytes);
  memcpy(pin + off_f, h_f, f_bytes);
  memcpy(pin + off_g2, h_g2, g2_bytes);
  if (tbucket) memcpy(pin + off_bkt, h_bucket, bkt_bytes);
  if (need_mg) memcpy(pin + off_mg, h_minusg, mg_bytes);

  void *d_f = arena_get(SLOT_OCC, f_bytes);
  void *d_g2 = arena_get(SLOT_G2, g2_bytes);
  void *d_bkt = tbucket ? arena_get(SLOT_BUCKET, bkt_bytes) : nullptr;
  void *d_mg = need_mg ? arena_get(SLOT_MINUSG, mg_bytes) : nullptr;
  void *d_out = arena_get(SLOT_RHO, sizeof(double));

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_f, pin + off_f, f_bytes, cudaMemcpyHostToDevice, g_stream));
  VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_g2, pin + off_g2, g2_bytes, cudaMemcpyHostToDevice, g_stream));
  if (tbucket) {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_bkt, pin + off_bkt, bkt_bytes, cudaMemcpyHostToDevice, g_stream));
  }
  if (need_mg) {
    VESPAW_CUDA_CHECK(cudaMemcpyAsync(d_mg, pin + off_mg, mg_bytes, cudaMemcpyHostToDevice, g_stream));
  }
  VESPAW_CUDA_CHECK(cudaMemsetAsync(d_out, 0, sizeof(double), g_stream));

  int threads = 256;
  kernel_waves_ekin_reduce<<<(unsigned)block_grid_1d((size_t)ngl, threads), threads, 0, g_stream>>>(
      ngl, ndim, nbh, nb, tsuper, tinv, ngamma - 1, tbucket,
      (const double *)d_f, (const double *)d_g2, (const double *)d_bkt,
      (const int *)d_mg, (const cuDoubleComplex *)d_psi, (double *)d_out);

  VESPAW_CUDA_CHECK(cudaMemcpyAsync(pin + off_out, d_out, sizeof(double),
                                    cudaMemcpyDeviceToHost, g_stream));
  VESPAW_CUDA_CHECK(cudaStreamSynchronize(g_stream));
  *ekin_out = (*(const double *)(pin + off_out)) * gweight;
  if (done_out) *done_out = 1;
}

} /* extern "C" */
