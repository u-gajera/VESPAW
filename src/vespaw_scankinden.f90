!.........1.........2.........3.........4.........5.........6.........7.........8
!***********************************************************************
!**                                                                    **
!**  INTERSTITIAL (PLANE-WAVE) KINETIC-ENERGY-DENSITY CONSTRUCTION FOR **
!**  TRUE SCAN-IN-PAW. MIRRORS WAVES_DENSITY (paw_waves1.f90:4611,     **
!**  read before writing this) AS CLOSELY AS POSSIBLE: SAME SIGNATURE  **
!**  SHAPE, SAME PLANEWAVE$FFT('GTOR',NBH*NDIM,NGL,...) BATCHED-FFT    **
!**  CONVENTION, SAME NDIM=1/NDIM=2 BRANCH STRUCTURE -- BUT BUILDS     **
!**  D(PSI_N)/D(X_D) VIA AN i*G_D MULTIPLICATION IN G-SPACE BEFORE THE **
!**  TRANSFORM, ONCE PER CARTESIAN DIRECTION, SUMMED AFTERWARD (SAME   **
!**  STRUCTURE AS VASP's TAU_PW, ALREADY READ IN THIS PROJECT'S        **
!**  SCAN0r notes, AND AS THE ALREADY-VALIDATED STANDALONE  **
!**  PROTOTYPE SCAN0r notes                   **
!**  verify_interstitial_tau_realpsi.f90, WHICH USED REAL PSI(G) FROM  **
!**  AN INSTRUMENTED RERUN OF THIS EXACT WAVES_VPSI CALL SITE.         **
!**                                                                    **
!**  TAU(R) = (1/2) SUM_N F_N SUM_D |D(PSI_N)/D(X_D)(R)|**2 -- STANDARD**
!**  DEFINITION, SAME CONVENTION AS scan_x_deriv_module.f90's          **
!**  TAU_UNIF=CF*N**(5/3) (10_hamiltonian_tau_spin_and_realpotential/).**
!**                                                                    **
!**  SCOPE CUT, EXPLICIT (MATCHING 10_'s COLLINEAR-ONLY CHOICE):       **
!**  NDIM=1 (SPIN-RESTRICTED OR COLLINEAR-SPIN-POLARIZED, THE ONLY     **
!**  CASE ANY ACTUAL TARGET CALCULATION IN THIS PROJECT USES) IS FULLY **
!**  IMPLEMENTED. TINV (GAMMA-POINT "SUPER WAVE FUNCTION" REAL-VALUED  **
!**  TRICK, WAVES_DENSITY's OWN TINV BRANCH) AND NDIM=2 (NONCOLLINEAR) **
!**  ARE NOT IMPLEMENTED -- BOTH RAISE ERROR$STOP RATHER THAN SILENTLY **
!**  COMPUTE SOMETHING WRONG, MATCHING HOW WAVES_DENSITY ITSELF        **
!**  REFUSES INCOMPATIBLE COMBINATIONS (E.G. TINV+NDIM=2).             **
!**                                                                    **
!**  STATUS: NOT YET CALLED FROM ANYWHERE IN THE PRODUCTION CODE (SAME **
!**  "PORT, NOT YET WIRE INTO THE SCF LOOP" SCOPE AS paw_scantau.f90). **
!***********************************************************************
!
!     ..................................................................
      SUBROUTINE WAVES_KINETICDENSITY(NGL,NRL,NDIM,NB,NBH,F,PSIOFG,TAU)
!     ******************************************************************
!     **  INTERSTITIAL KINETIC-ENERGY DENSITY TAU IN REAL SPACE, SAME  **
!     **  SIGNATURE SHAPE AS WAVES_DENSITY (RHO -> TAU).               **
!     ******************************************************************
      USE VESPAW_GPU_MODULE, ONLY : VESPAW$GPU_ENABLED
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)  :: NGL         ! MAX # PLANE WAVES
      INTEGER(4),INTENT(IN)  :: NRL         ! # R-SPACE POINTS
      INTEGER(4),INTENT(IN)  :: NDIM        ! DIMENSION OF THE WAVE FUNCTION
      INTEGER(4),INTENT(IN)  :: NB          ! # BANDS
      INTEGER(4),INTENT(IN)  :: NBH
      REAL(8)   ,INTENT(IN)  :: F(NB)       ! OCCUPATIONS
      COMPLEX(8),INTENT(IN)  :: PSIOFG(NGL,NDIM,NBH)
      REAL(8)   ,INTENT(OUT) :: TAU(NRL,NDIM**2) ! KINETIC-ENERGY DENSITY IN R-SPACE
      COMPLEX(8),ALLOCATABLE :: PSIOFG_D(:,:,:)
      COMPLEX(8),ALLOCATABLE :: PSIOFR_D(:,:,:)
      REAL(8)   ,ALLOCATABLE :: GVEC(:,:)
      LOGICAL(4)              :: TINV,TGPUDONE
      INTEGER(4)              :: IBH,IR,IDIR,IG,IDIM
      REAL(8)                 :: F1
      REAL(8)                 :: RE,IM
      REAL(8)                 :: VDUMMY_R8(1)
      COMPLEX(8)              :: VDUMMY_C8(1)
      COMPLEX(8),PARAMETER    :: CI=(0.D0,1.D0)
!     ******************************************************************
                               CALL TRACE$PUSH('WAVES_KINETICDENSITY')
!
!     ==================================================================
!     ==  SCOPE CHECKS -- SEE FILE HEADER                             ==
!     ==================================================================
      CALL PLANEWAVE$GETL4('TINV',TINV)
      IF(TINV) THEN
        CALL ERROR$MSG('TINV (SUPER WAVE FUNCTIONS) NOT YET SUPPORTED')
        CALL ERROR$STOP('WAVES_KINETICDENSITY')
      END IF
      IF(NDIM.NE.1) THEN
        CALL ERROR$MSG('ONLY NDIM=1 (COLLINEAR) IS SUPPORTED SO FAR')
        CALL ERROR$I4VAL('NDIM',NDIM)
        CALL ERROR$STOP('WAVES_KINETICDENSITY')
      END IF
      IF(NBH.NE.NB) THEN
        CALL ERROR$MSG('INCONSISTENT NUMBER OF BANDS')
        CALL ERROR$STOP('WAVES_KINETICDENSITY')
      END IF
!
!     ==================================================================
!     ==  GET G-VECTORS FOR THE CURRENTLY-SELECTED PLANE-WAVE BASIS   ==
!     ==================================================================
      ALLOCATE(GVEC(3,NGL))
      CALL PLANEWAVE$GETR8A('GVEC',3*NGL,GVEC)
      IF(VESPAW$GPU_ENABLED()) THEN
        VDUMMY_R8(1)=0.D0
        VDUMMY_C8(1)=(0.D0,0.D0)
        CALL PLANEWAVE$GPU_TAU_TRY(0,NGL,NDIM,NBH,NB,NRL,F,GVEC,VDUMMY_R8 &
     &                            ,PSIOFG,TAU,VDUMMY_C8,TGPUDONE)
        IF(TGPUDONE) THEN
          DEALLOCATE(GVEC)
                               CALL TRACE$POP
          RETURN
        END IF
      END IF
!
!     ==================================================================
!     ==  FOR EACH CARTESIAN DIRECTION: D(PSI)/D(X_D) VIA i*G_D IN    ==
!     ==  G-SPACE, THEN GTOR, THEN ACCUMULATE |D(PSI)/D(X_D)|**2      ==
!     ==================================================================
      ALLOCATE(PSIOFG_D(NGL,NDIM,NBH))
      ALLOCATE(PSIOFR_D(NRL,NDIM,NBH))
      TAU(:,:)=0.D0
      DO IDIR=1,3
        DO IBH=1,NBH
          DO IDIM=1,NDIM
            DO IG=1,NGL
              PSIOFG_D(IG,IDIM,IBH)=CI*GVEC(IDIR,IG)*PSIOFG(IG,IDIM,IBH)
            ENDDO
          ENDDO
        ENDDO
        CALL PLANEWAVE$FFT('GTOR',NBH*NDIM,NGL,PSIOFG_D,NRL,PSIOFR_D)
        DO IBH=1,NB
          F1=F(IBH)
          IF(F1.EQ.0.D0) CYCLE
          DO IR=1,NRL
            RE= REAL(PSIOFR_D(IR,1,IBH),KIND=8)
            IM=AIMAG(PSIOFR_D(IR,1,IBH))
            TAU(IR,1)=TAU(IR,1)+F1*(RE**2+IM**2)
          ENDDO
        ENDDO
      ENDDO
      TAU(:,1)=0.5D0*TAU(:,1)
      DEALLOCATE(GVEC,PSIOFG_D,PSIOFR_D)
                               CALL TRACE$POP
      RETURN
      END
!
!     ..................................................................
      SUBROUTINE WAVES_TAUHPSI(NGL,NRL,NDIM,NBH,VTAU,PSIOFG,HTAUPSI)
!     ******************************************************************
!     **  ADDITIONAL GENERALIZED-KOHN-SHAM HAMILTONIAN TERM REQUIRED   **
!     **  BY A REAL (ORBITAL-TAU-BASED) META-GGA IN THE INTERSTITIAL   **
!     **  REGION:                                                      **
!     **                                                                **
!     **     H_TAU|PSI> = -(1/2) DIV( VTAU(R) GRAD(PSI(R)) )           **
!     **                                                                **
!     **  DERIVATION: E_TAU=INTEGRAL(VTAU*TAU)DR, TAU=(1/2)|GRAD(PSI)|^2**
!     **  (PER BAND, OCCUPATION APPLIED BY THE CALLER LIKE WAVES_VPSI), **
!     **  SO D(E_TAU)/D(PSI*(R)) = -(1/2) DIV(VTAU(R) GRAD(PSI(R))) BY  **
!     **  THE STANDARD FUNCTIONAL-DERIVATIVE/INTEGRATION-BY-PARTS       **
!     **  ARGUMENT (BOUNDARY TERM VANISHES, PERIODIC CELL). VALIDATED   **
!     **  STANDALONE IN PYTHON (FFT-BASED, INDEPENDENT OF THIS FORTRAN  **
!     **  AND OF THE PLANEWAVE OBJECT) AGAINST A DIRECT FINITE          **
!     **  DIFFERENCE OF E_TAU UNDER A RANDOM WAVEFUNCTION PERTURBATION, **
!     **  9.5E-9 RELATIVE AGREEMENT (SCAN0r notes                            **
!     **  SCAN0r notes, a test script) **
!     **  -- CONFIRMS THE SIGN AND FACTOR OF -1/2 BEFORE ANY FORTRAN     **
!     **  EXISTED. THIS ROUTINE IS THE FORTRAN/PLANEWAVE-OBJECT         **
!     **  REALIZATION OF THAT SAME VALIDATED ALGORITHM.                 **
!     **                                                                **
!     **  SAME i*G_D-MULTIPLICATION/FFT TECHNIQUE AS                   **
!     **  WAVES_KINETICDENSITY ABOVE (READ FIRST), APPLIED TWICE: ONCE  **
!     **  FORWARD (GRADIENT, GTOR) PER CARTESIAN DIRECTION, ONCE        **
!     **  BACKWARD (DIVERGENCE, RTOG) AFTER MULTIPLYING BY VTAU(R) IN   **
!     **  REAL SPACE, ACCUMULATING THE THREE DIRECTIONS' CONTRIBUTIONS  **
!     **  IN G-SPACE BEFORE THE FINAL -1/2 SCALING.                    **
!     **                                                                **
!     **  SAME SCOPE CUT AS WAVES_KINETICDENSITY: NDIM=1 ONLY, NO TINV. **
!     **  CALLER (WAVES_VPSI/WAVES_HPSI) MUST ADD HTAUPSI TO ITS OWN    **
!     **  OUTPUT -- THIS ROUTINE DOES NOT TOUCH THE ORDINARY LOCAL-     **
!     **  POTENTIAL OR KINETIC-ENERGY TERMS AT ALL.                    **
!     ******************************************************************
      USE VESPAW_GPU_MODULE, ONLY : VESPAW$GPU_ENABLED
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)  :: NGL          ! MAX # PLANE WAVES
      INTEGER(4),INTENT(IN)  :: NRL          ! # R-SPACE POINTS
      INTEGER(4),INTENT(IN)  :: NDIM         ! DIMENSION OF THE WAVE FUNCTION
      INTEGER(4),INTENT(IN)  :: NBH          ! # BANDS (HALF-FILLED/BUNCHED)
      REAL(8)   ,INTENT(IN)  :: VTAU(NRL)    ! D(EXC)/D(TAU) IN REAL SPACE
      COMPLEX(8),INTENT(IN)  :: PSIOFG(NGL,NDIM,NBH)
      COMPLEX(8),INTENT(OUT) :: HTAUPSI(NGL,NDIM,NBH) ! -1/2 DIV(VTAU GRAD(PSI))
      COMPLEX(8),ALLOCATABLE :: PSIOFG_D(:,:,:)
      COMPLEX(8),ALLOCATABLE :: PSIOFR_D(:,:,:)
      COMPLEX(8),ALLOCATABLE :: WOFG_D(:,:,:)
      REAL(8)   ,ALLOCATABLE :: GVEC(:,:)
      LOGICAL(4)              :: TINV,TGPUDONE
      INTEGER(4)              :: IBH,IR,IDIR,IG
      REAL(8)                 :: VDUMMY_R8(1)
      COMPLEX(8),PARAMETER    :: CI=(0.D0,1.D0)
!     ******************************************************************
                               CALL TRACE$PUSH('WAVES_TAUHPSI')
!
!     ==================================================================
!     ==  SCOPE CHECKS -- SEE FILE HEADER / WAVES_KINETICDENSITY       ==
!     ==================================================================
      CALL PLANEWAVE$GETL4('TINV',TINV)
      IF(TINV) THEN
        CALL ERROR$MSG('TINV (SUPER WAVE FUNCTIONS) NOT YET SUPPORTED')
        CALL ERROR$STOP('WAVES_TAUHPSI')
      END IF
      IF(NDIM.NE.1) THEN
        CALL ERROR$MSG('ONLY NDIM=1 (COLLINEAR) IS SUPPORTED SO FAR')
        CALL ERROR$I4VAL('NDIM',NDIM)
        CALL ERROR$STOP('WAVES_TAUHPSI')
      END IF
!
      ALLOCATE(GVEC(3,NGL))
      CALL PLANEWAVE$GETR8A('GVEC',3*NGL,GVEC)
      IF(VESPAW$GPU_ENABLED()) THEN
        VDUMMY_R8(1)=0.D0
        CALL PLANEWAVE$GPU_TAU_TRY(1,NGL,NDIM,NBH,NBH,NRL,VDUMMY_R8,GVEC &
     &                            ,VTAU,PSIOFG,VDUMMY_R8,HTAUPSI,TGPUDONE)
        IF(TGPUDONE) THEN
          DEALLOCATE(GVEC)
                               CALL TRACE$POP
          RETURN
        END IF
      END IF
!
      ALLOCATE(PSIOFG_D(NGL,NDIM,NBH))
      ALLOCATE(PSIOFR_D(NRL,NDIM,NBH))
      ALLOCATE(WOFG_D(NGL,NDIM,NBH))
      HTAUPSI(:,:,:)=(0.D0,0.D0)
      DO IDIR=1,3
!       == FORWARD: D(PSI)/D(X_IDIR) IN G-SPACE, THEN TO REAL SPACE ====
        DO IBH=1,NBH
          DO IG=1,NGL
            PSIOFG_D(IG,1,IBH)=CI*GVEC(IDIR,IG)*PSIOFG(IG,1,IBH)
          ENDDO
        ENDDO
        CALL PLANEWAVE$FFT('GTOR',NBH*NDIM,NGL,PSIOFG_D,NRL,PSIOFR_D)
!       == MULTIPLY BY VTAU(R) IN REAL SPACE ===========================
        DO IBH=1,NBH
          DO IR=1,NRL
            PSIOFR_D(IR,1,IBH)=VTAU(IR)*PSIOFR_D(IR,1,IBH)
          ENDDO
        ENDDO
!       == BACK TO G-SPACE, ACCUMULATE i*G_IDIR * (THIS DIRECTION) =====
        CALL PLANEWAVE$FFT('RTOG',NBH*NDIM,NGL,WOFG_D,NRL,PSIOFR_D)
        DO IBH=1,NBH
          DO IG=1,NGL
            HTAUPSI(IG,1,IBH)=HTAUPSI(IG,1,IBH)+CI*GVEC(IDIR,IG)*WOFG_D(IG,1,IBH)
          ENDDO
        ENDDO
      ENDDO
      HTAUPSI(:,:,:)=-0.5D0*HTAUPSI(:,:,:)
      DEALLOCATE(GVEC,PSIOFG_D,PSIOFR_D,WOFG_D)
                               CALL TRACE$POP
      RETURN
      END
!
!     ..................................................................
      SUBROUTINE WAVES_TAUSTRESS_KPT(NGL,NRL,NDIM,NB,NBH,F,VTAU,PSIOFG,STRESS)
!     ******************************************************************
!     **  ORBITAL-TAU CONTRIBUTION TO +DE_XC/DEPSILON FOR ONE K-POINT **
!     **  AND SPIN CHANNEL:                                           **
!     **    STRESS(I,J) = - SUM_N F_N INT VTAU(R) *                   **
!     **                    RE[ CONJG(D PSI_N/DX_I) * (D PSI_N/DX_J) ]**
!     ******************************************************************
      USE VESPAW_GPU_MODULE, ONLY : VESPAW$GPU_ENABLED
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)  :: NGL
      INTEGER(4),INTENT(IN)  :: NRL
      INTEGER(4),INTENT(IN)  :: NDIM
      INTEGER(4),INTENT(IN)  :: NB
      INTEGER(4),INTENT(IN)  :: NBH
      REAL(8)   ,INTENT(IN)  :: F(NB)
      REAL(8)   ,INTENT(IN)  :: VTAU(NRL)
      COMPLEX(8),INTENT(IN)  :: PSIOFG(NGL,NDIM,NBH)
      REAL(8)   ,INTENT(OUT) :: STRESS(3,3)
      INTEGER(4),PARAMETER   :: NBBLK=16
      COMPLEX(8),PARAMETER   :: CI=(0.D0,1.D0)
      COMPLEX(8),ALLOCATABLE :: PSIOFG_D(:,:),PSIOFR_D(:,:,:)
      REAL(8)   ,ALLOCATABLE :: GVEC(:,:)
      LOGICAL(4)             :: TINV,TSUPER,TGPUDONE
      INTEGER(4)             :: NR1,NR2,NR3
      INTEGER(4)             :: IB1,IB2,NBACT,IB,IBLOC,IR,IDIR,IG
      REAL(8)                :: CELLVOL,DV,F1,S6(6)
      REAL(8)                :: S11,S12,S13,S22,S23,S33
      REAL(8)                :: R1,I1,R2,I2,R3,I3
      COMPLEX(8)             :: VDUMMY_C8(1)
!     ******************************************************************
                               CALL TRACE$PUSH('WAVES_TAUSTRESS_KPT')
      STRESS(:,:)=0.D0
      CALL PLANEWAVE$GETL4('TINV',TINV)
      CALL PLANEWAVE$GETL4('SUPER',TSUPER)
      IF(TINV.OR.TSUPER) THEN
        CALL ERROR$MSG('TINV/TSUPER NOT SUPPORTED FOR META-GGA TAU STRESS')
        CALL ERROR$STOP('WAVES_TAUSTRESS_KPT')
      END IF
      IF(NDIM.NE.1) THEN
        CALL ERROR$MSG('ONLY NDIM=1 (COLLINEAR) IS SUPPORTED FOR META-GGA TAU STRESS')
        CALL ERROR$I4VAL('NDIM',NDIM)
        CALL ERROR$STOP('WAVES_TAUSTRESS_KPT')
      END IF
      IF(NBH.NE.NB) THEN
        CALL ERROR$MSG('INCONSISTENT NUMBER OF BANDS')
        CALL ERROR$STOP('WAVES_TAUSTRESS_KPT')
      END IF
      ALLOCATE(GVEC(3,NGL))
      CALL PLANEWAVE$GETR8A('GVEC',3*NGL,GVEC)
      CALL PLANEWAVE$GETI4('NR1',NR1)
      CALL PLANEWAVE$GETI4('NR2',NR2)
      CALL PLANEWAVE$GETI4('NR3',NR3)
      CALL PLANEWAVE$GETR8('GWEIGHT',CELLVOL)
      DV=CELLVOL/DBLE(NR1*NR2*NR3)
      IF(VESPAW$GPU_ENABLED()) THEN
        S6(:)=0.D0
        VDUMMY_C8(1)=(0.D0,0.D0)
        CALL PLANEWAVE$GPU_TAU_TRY(2,NGL,NDIM,NBH,NB,NRL,F,GVEC,VTAU &
     &                            ,PSIOFG,S6,VDUMMY_C8,TGPUDONE)
        IF(TGPUDONE) THEN
          STRESS(1,1)=S6(1)*DV; STRESS(1,2)=S6(2)*DV; STRESS(1,3)=S6(3)*DV
          STRESS(2,1)=S6(2)*DV; STRESS(2,2)=S6(4)*DV; STRESS(2,3)=S6(5)*DV
          STRESS(3,1)=S6(3)*DV; STRESS(3,2)=S6(5)*DV; STRESS(3,3)=S6(6)*DV
          DEALLOCATE(GVEC)
                               CALL TRACE$POP
          RETURN
        END IF
      END IF
      ALLOCATE(PSIOFG_D(NGL,NBBLK),PSIOFR_D(NRL,NBBLK,3))
      S11=0.D0; S12=0.D0; S13=0.D0; S22=0.D0; S23=0.D0; S33=0.D0
      DO IB1=1,NB,NBBLK
        IB2=MIN(NB,IB1+NBBLK-1)
        NBACT=IB2-IB1+1
        IF(ALL(F(IB1:IB2).EQ.0.D0)) CYCLE
        DO IDIR=1,3
          DO IBLOC=1,NBACT
            IB=IB1+IBLOC-1
            DO IG=1,NGL
              PSIOFG_D(IG,IBLOC)=CI*GVEC(IDIR,IG)*PSIOFG(IG,1,IB)
            ENDDO
          ENDDO
          CALL PLANEWAVE$FFT('GTOR',NBACT*NDIM,NGL,PSIOFG_D,NRL,PSIOFR_D(1,1,IDIR))
        ENDDO
        DO IBLOC=1,NBACT
          IB=IB1+IBLOC-1
          F1=F(IB)
          IF(F1.EQ.0.D0) CYCLE
          DO IR=1,NRL
            R1=REAL(PSIOFR_D(IR,IBLOC,1),KIND=8); I1=AIMAG(PSIOFR_D(IR,IBLOC,1))
            R2=REAL(PSIOFR_D(IR,IBLOC,2),KIND=8); I2=AIMAG(PSIOFR_D(IR,IBLOC,2))
            R3=REAL(PSIOFR_D(IR,IBLOC,3),KIND=8); I3=AIMAG(PSIOFR_D(IR,IBLOC,3))
            S11=S11-F1*VTAU(IR)*(R1*R1+I1*I1)
            S12=S12-F1*VTAU(IR)*(R1*R2+I1*I2)
            S13=S13-F1*VTAU(IR)*(R1*R3+I1*I3)
            S22=S22-F1*VTAU(IR)*(R2*R2+I2*I2)
            S23=S23-F1*VTAU(IR)*(R2*R3+I2*I3)
            S33=S33-F1*VTAU(IR)*(R3*R3+I3*I3)
          ENDDO
        ENDDO
      ENDDO
      STRESS(1,1)=S11*DV; STRESS(1,2)=S12*DV; STRESS(1,3)=S13*DV
      STRESS(2,1)=S12*DV; STRESS(2,2)=S22*DV; STRESS(2,3)=S23*DV
      STRESS(3,1)=S13*DV; STRESS(3,2)=S23*DV; STRESS(3,3)=S33*DV
      DEALLOCATE(GVEC,PSIOFG_D,PSIOFR_D)
                               CALL TRACE$POP
      RETURN
      END
