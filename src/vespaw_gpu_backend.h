#ifndef VESPAW_GPU_BACKEND_H
#define VESPAW_GPU_BACKEND_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Initialize / tear down persistent CUDA runtime, stream, cuBLAS, cuSOLVER, and caches. */
void vespaw_gpu_init(int mpirank, int mpisize, int *enabled_out, int *dev_id_out);
void vespaw_gpu_shutdown(void);
int  vespaw_gpu_is_enabled(void);
void vespaw_gpu_sync(void);
void vespaw_gpu_get_thresholds(int *min_eig_out, int *min_gemm_kops_out);
void vespaw_gpu_set_thresholds(int min_eig, int min_gemm_kops);

/* Batch 1-D, slab-1-D, and 3-D complex double cuFFT wrappers (dir_sign: +1=GTOR, -1=RTOG). */
void vespaw_gpu_fft_1d(int dir_sign, int len, int nfft, const void *h_in, void *h_out,
                       int *done_out);
void vespaw_gpu_fft_slabs(int dir_sign, int len, int nslab, int nr1l, int stride_r1,
                          int nfft, int stride_fft, int ioff, void *h_inout,
                          int *done_out);
void vespaw_gpu_fft_3d(int dir_sign, int n1, int n2, int n3, int nfft,
                       const void *h_in, void *h_out, int *done_out);

/* Serial (ntasks == 1) batched stripe <-> 3-D real-space FFT via single 3-D cuFFT plan. */
void vespaw_gpu_fft_3d_mu(int dir_sign, int ngl, int nrl, int nr1, int nr2, int nr3,
                          int nfft, int nstripelx, const int *igtostripe,
                          const int *istripetoyz, void *h_fofg, void *h_fofr,
                          int *done_out);

/* Fused serial VPSI: scatter + 3-D GTOR FFT + local potential (NDIM=1,2) + RTOG + kinetic + bucket. */
void vespaw_gpu_vpsi_serial(int ngl, int ngl_full, int ndim, int nbh, int nrl,
                            int nr1, int nr2, int nr3, int nstripelx, int tsuper,
                            int tbucket, const int *igtostripe, const int *istripetoyz,
                            const int *minusg, const double *g2, const double *bucket,
                            const double *v, const void *h_psi, void *h_hpsi,
                            int *done_out);

/* GPU interstitial charge density (serial: TSUPER, TINV, complex NDIM=1, and spinor NDIM=2). */
void vespaw_gpu_density_serial(int ngl, int ngl_full, int ndim, int nbh, int nb, int nrl,
                               int nr1, int nr2, int nr3, int nstripelx,
                               int tsuper, int tinv, const double *occ,
                               const int *igtostripe, const int *istripetoyz,
                               const int *minusg, const void *h_ei2kr,
                               const void *h_psi, double *h_rho, int *done_out);

/* GPU meta-GGA kinetic energy density (mode=0: TAU), H_tau|psi> (mode=1), and tau stress (mode=2). */
void vespaw_gpu_tau_serial(int mode, int ngl, int ndim, int nbh, int nb, int nrl,
                           int nr1, int nr2, int nr3, int nstripelx,
                           int tsuper, int tinv, const double *occ,
                           const double *gvec, const double *kvec_cart,
                           const int *igtostripe, const int *istripetoyz,
                           const int *minusg, const double *vtau,
                           const void *h_psi, double *h_tau, void *h_htaupsi,
                           int *done_out);

/* Persistent GPU projector cache (multi-k-point LRU) + GPU <P|PSI> and |PSI> += |P><P|PSI>. */
void vespaw_gpu_set_real_wf(int is_real);
int  vespaw_gpu_will_offload_proj(int ngl, int ndim, int nb, int npro);
void vespaw_gpu_procache_select(const char *gset_id, int id_len, int nat,
                                int ngl, int npro, const double *r, int *hit_out);
void vespaw_gpu_procache_upload(const char *gset_id, int id_len, int nat,
                                int ngl, int npro, const double *r,
                                const void *h_procache);
void vespaw_gpu_invalidate_gset(void);
void vespaw_gpu_projections(int ngl, int ndim, int nb, int npro,
                            int tsuper, int ngamma, double gweight1,
                            const void *h_psi, void *h_propsi, int *done_out);
void vespaw_gpu_addpro(int ngl, int ndim, int nb, int npro,
                       const void *h_propsi, void *h_psi, int *done_out);
void vespaw_gpu_addpro_pair(int ngl, int ndim, int nb, int npro,
                            const void *h_hproj, const void *h_oproj,
                            void *h_hpsi, void *h_opsi, int *done_out);

/* GPU scalar products, batched diagonal inner products, and generic ZGEMM. */
void vespaw_gpu_scalarproduct(int is_hermitian, int ngl, int ndim,
                              int n1, const void *h_f1,
                              int n2, const void *h_f2,
                              int tsuper, int ngamma, double gweight1,
                              void *h_prod, int *done_out);
void vespaw_gpu_scalarproduct_minus(int ngl, int ndim,
                                    int n1, const void *h_f1,
                                    int n2, const void *h_f2,
                                    const int *h_minusg, double gweight1,
                                    void *h_prod, int *done_out);
void vespaw_gpu_addproduct_tinv(int ngl, int ndim, int nbh,
                                void *h_psi, const void *h_x1,
                                const void *h_x2, const int *h_minusg,
                                int *done_out);
void vespaw_gpu_dotdiag(int ngl, int ndim, int n,
                        const void *h_f1, const void *h_f2,
                        int tsuper, int ngamma, double gweight1,
                        double *h_diag, int *done_out);
void vespaw_gpu_zgemm(int transa, int transb, int m, int n, int k,
                      const void *alpha, const void *h_a, int lda,
                      const void *h_b, int ldb, const void *beta,
                      void *h_c, int ldc, int *done_out);

/* cuSOLVER Hermitian dense eigensolvers (ZHEGVD & ZHEEVD above cutoff N >= 64). */
void vespaw_gpu_zhegvd(int n, const void *h_h, const void *h_s,
                       double *h_e, void *h_vec, int *info_out);
void vespaw_gpu_zheevd(int n, const void *h_h, double *h_e,
                       void *h_vec, int *info_out);

/* GPU batched Teter preconditioner and full-projector construction kernel. */
void vespaw_gpu_precondition_teter(int ngl, int ndim, int nact,
                                   const double *h_g2, const double *h_ekin,
                                   const void *h_r, void *h_d, int *done_out);
void vespaw_gpu_expandpro_all(const char *gset_id, int id_len,
                              int ngl, int nat, int nsp, int lmnxx, int lnxx,
                              int lmx, int nbarepro, int npro,
                              const int *h_isp, const int *h_lnx,
                              const int *h_lmnx, const int *h_lox,
                              const double *h_r, const double *h_gvec,
                              const double *h_barepro, const double *h_ylm,
                              int copy_to_host, void *h_procache, int *done_out);

/* Device memory helpers for CUDA-aware MPI or explicit staging. */
void *vespaw_gpu_dev_alloc(size_t bytes);
void  vespaw_gpu_dev_free(void *ptr);
void  vespaw_gpu_h2d(void *d_dst, const void *h_src, size_t bytes);
void  vespaw_gpu_d2h(void *h_dst, const void *d_src, size_t bytes);

/* Device-resident Davidson workspace (Phase 4): 5 buffers PB, HB, D, HD, W on GPU. */
void vespaw_gpu_dav_begin(int ngl, int ngl_full, int ndim, int nb, int npro,
                          int nrl, int nr1, int nr2, int nr3, int nstripelx,
                          int tsuper, int tbucket, int ngamma, double gweight1,
                          const int *igtostripe, const int *istripetoyz,
                          const int *minusg, const double *g2, const double *bucket,
                          const double *v, const void *h_psi, int *active_out);
void vespaw_gpu_dav_set_tau(int ngl, int nrl, const double *h_gvec, const double *h_vtau);
void vespaw_gpu_dav_set_ace(int ngl, int ndim, int nace, const void *h_xig);
void vespaw_gpu_dav_ace_project(int slot_in, int ncol, void *h_apw);
void vespaw_gpu_dav_ace_apply(int slot_out, int ncol, const void *h_a);
void vespaw_gpu_dav_residual_norm(int nact, int npro, const double *h_eps,
                                  const void *h_oproj_negeps, double *h_rnorm2);
void vespaw_gpu_dav_precond_compact(int nact_old, int nsurv, const int *h_surv_src,
                                    int nnew, const int *h_lock_src, int nlock_old);
void vespaw_gpu_dav_projections(int nact, int npro, void *h_pd);
void vespaw_gpu_dav_hpsi(int in_slot, int out_slot, int nact, int npro,
                         const void *h_hproj, int compute_dnorm0,
                         double *h_dnorm0);
void vespaw_gpu_dav_scalarproduct(int slot1, int col1, int n1,
                                  int slot2, int col2, int n2,
                                  int is_hermitian, void *h_prod);
void vespaw_gpu_dav_subtract(int col_p, int nb1, int nb2, const void *h_s);
void vespaw_gpu_dav_contract_ritz(int nact, int nd_cols, const void *h_t1,
                                  const void *h_t2, int update_h);
void vespaw_gpu_dav_finish(int nact, const int *h_iact, int nlock,
                           const int *h_lockidx, void *h_psi);

/* Batched GPU nonlocal projector force kernel (uses active procache slot). */
void vespaw_gpu_force_nonlocal(int ngl, int ndim, int nbh, int nat, int npro,
                               int tsuper, int tinv, double gweight,
                               const double *h_gvec, const int *h_minusg,
                               const void *h_psi, const void *h_dedproj,
                               const int *h_pro_to_atom, double *h_force,
                               int *done_out);

/* Batched GPU exact-exchange (FOCK_APPLYEXACT) pair-density FFT & comp. */
void vespaw_gpu_fock_begin(int nrl, int ndim, int nb1, int nocc_total,
                           const void *h_psir, int *active_out);
void vespaw_gpu_fock_qbatch(int nglf, int nr1, int nr2, int nr3, int nstripelx,
                            const int *igtostripe, const int *istripetoyz,
                            int lmxctot, double gweight, const void *h_cg,
                            const double *h_vker, int nm_q,
                            const void *h_phir_q, const double *h_w_q,
                            const double *h_g0_q, const void *h_qall_q,
                            void *h_xall_q);
void vespaw_gpu_fock_end(void *h_acc);

/* GPU-accelerated reciprocal-space Hartree solver (POTENTIAL_HARTREE). */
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
                        int *done_out);

/* Real symmetric GPU eigensolver (LIB_LAPACK_DSYEV). */
void vespaw_gpu_dsyevd(int n, const double *h_h, double *h_e,
                       double *h_vec, int *info_out);

/* Fused Davidson subspace step (ortho + TINV pair sym + GMAT/SUBH + Ritz). */
void vespaw_gpu_dav_subspace_step(int nact, int nlock, int lb_1based,
                                  int update_h, double dcancel, double ecanon,
                                  double *h_epsact, int *done_out);

/* Flush any dirty GPU-resident PSI0 cache slots back to host memory. */
void vespaw_gpu_psi_sync_host(void);

/* GPU kinetic-energy reduction reusing g_psi_cache (non-stress path). */
void vespaw_gpu_ekin_serial(int ngl, int ndim, int nbh, int nb,
                            int tsuper, int tinv, int ngamma, int tbucket,
                            double gweight, const double *h_f,
                            const double *h_g2, const double *h_bucket,
                            const int *h_minusg, const void *h_psi,
                            double *ekin_out, int *done_out);

#ifdef __cplusplus
}
#endif

#endif /* VESPAW_GPU_BACKEND_H */
