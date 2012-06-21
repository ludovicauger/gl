MODULE AEOLUS_GETAMD_MOD
CONTAINS
SUBROUTINE AEOLUS_GETAMD(PTF5,&
&                        PPRESH5, PGEOPH5, &
&                        PPRESF5, PGEOPF5, &
&                        PUF5,    PVF5,    &
&                        PQF5,    PCLWF5,  PCIWF5, PCCF5, &
&                        PRHF5,   PUV10M5,                &
&                        KLEN,    KDLEN                   &
&                       )
!  #[ 

!     Purpose.
!     --------
!       Contains IFS-Aeolus interface routines

!     Author.
!     -------
!        David Tan *ECMWF*

!     Modifications.
!     --------------
!     2007-Mar-23   David Tan         Original
!     2007-May-30   David Tan         Lower rejection flag
!     2007-Jun-01   David Tan         Coding norm compliance
!     2007-Jun-12   David Tan         Set vertco_type@hdr
!     2007-Jul-04   David Tan         Prototype aeolus_getamd
!     2007-Jul-19   David Tan         Aeolus_getamd: tidy variable names
!                                     without skipping L2B obs
!     2007-Sep-25   David Tan         Make zhook_handle local to each routine
!     2007-Nov-04   T.Wilhelmsson
!                   O.Spaniel       removing of severe breaks of coding norms

!     ------------------------------------------------------------------
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG
USE YOMLUN   , ONLY : NULOUT
USE YOMANCS  , ONLY : RMDI
USE YOMDB

!     -------------------------------------------------------------------------
! Type and variable definitions
IMPLICIT NONE
SAVE

!!   Model U/V/T/Q/O3/CLW/CIW/CC/CSW/CRW/CGW at observation points, model levels
!REAL(KIND=JPRB), DIMENSION(KDLEN,0:NFLEVG) ::&
! & ZUF5,ZVF5,PTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,ZQN5, &
! & ZCSWF5,ZCRWF5,ZCGWF5

REAL(KIND=JPRB), INTENT(IN), DIMENSION(KDLEN,0:NFLEVG) :: PPRESH5,PGEOPH5
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KDLEN,NFLEVG)   :: PPRESF5,PGEOPF5

REAL(KIND=JPRB), INTENT(IN), DIMENSION(KDLEN,0:NFLEVG) ::&
 & PUF5,PVF5,PTF5,&
 & PQF5,&
 & PCLWF5,PCIWF5,PCCF5

REAL(KIND=JPRB), INTENT(IN), DIMENSION(KDLEN,NFLEVG) :: PRHF5

INTEGER(KIND=JPIM), PARAMETER :: IDBDY2=2
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KDLEN,IDBDY2) :: PUV10M5

! Local variables
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM),INTENT(IN) :: KLEN
INTEGER(KIND=JPIM),INTENT(IN) :: KDLEN 

! Other local variables
! INTEGER(KIND=JPIM), PARAMETER :: RETR_TYPE_AEOLUS_L1B=0

! Loop counters
INTEGER(KIND=JPIM) :: ILEV
INTEGER(KIND=JPIM) :: iauxmet
INTEGER(KIND=JPIM) :: jauxmet

INTEGER(KIND=JPIM) :: JOBS

REAL(KIND=JPRB) :: zdpe, zdze

#include "openmp_obs.h"

  !  #[
       
  ! 1.0 Preliminaries

  IF (LHOOK) CALL DR_HOOK('AEOLUS_GETAMD_MOD:AEOLUS_GETAMD',0,ZHOOK_HANDLE)

  !  #]

  !  #[
       
  ! 2.0 Obtain Aux Met Data

    WRITE (NULOUT,*) ' aeolus_getamd: not yet implemented'
    WRITE (NULOUT,*) ' aeolus_getamd: size(ptf5(:,1)) = ', size(ptf5(:,1))
    WRITE (NULOUT,*) ' aeolus_getamd: size(ptf5(1,:)) = ', size(ptf5(1,:))
    WRITE (NULOUT,*) ' aeolus_getamd: size(ptf5     ) = ', size(ptf5)

   iauxmet=NFLEVG+1

   OBS_LOOP_THICKNESS: DO JOBS = 1, KLEN

       ! IF( ROBHDR(JOBS,MDB_RETRTYPE_AT_HDR) /= RETR_TYPE_AEOLUS_L1B ) CYCLE OBS_LOOP_THICKNESS

!      ILEV = 0
!        WRITE (NULOUT,'(A,2I4,I3,2F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lid, ph5, zh5, xxx            :', &
!& kset, jobs, ilev, PPRESH5(jobs,ilev), PGEOPH5(jobs,ilev)
!        CALL FLUSH(NULOUT)
!      DO ILEV = 1, NFLEVG
!        WRITE (NULOUT,'(A,2I4,I3,2F11.3,3F10.3)') &
!& ' AeolusL2BP: kset, jobs, ilev, pf5, zf5, tf5, zuf5, zvf5:', &
!& kset, jobs, ilev, PPRESF5(jobs,ilev), PGEOPF5(jobs,ilev), PTF5(jobs,ilev), PUF5(jobs,ilev), PVF5(jobs,ilev)
!      ENDDO
!      CALL FLUSH(NULOUT)
!      ILEV = NFLEVG
!        WRITE (NULOUT,'(A,2I4,A3,2F11.3)') &
!& ' AeolusL2BP: kset, jobs,  sfc,  ps,  zs, xxx            :', &
!& kset, jobs, ' --', PPRESH5(jobs,ilev), PGEOPH5(jobs,ilev)
      DO ILEV = 1, NFLEVG
        zdpe=0.5_JPRB*(PPRESH5(jobs,ilev-1)+PPRESH5(jobs,ilev))-PPRESF5(jobs,ilev)
        zdze=0.5_JPRB*(PGEOPH5(jobs,ilev-1)+PGEOPH5(jobs,ilev))-PGEOPF5(jobs,ilev)
!        WRITE (NULOUT,'(A,2I4,I3,2F11.3,2F10.3)') &
!& ' AeolusL2BP: kset, jobs, ilev, ph5, zh5, dpe, dze       :', &
!& kset, jobs, ilev, PPRESH5(jobs,ilev), PGEOPH5(jobs,ilev), zdpe, zdze
      ENDDO
!      CALL FLUSH(NULOUT)
    ENDDO OBS_LOOP_THICKNESS

!*          1.2.4.m Write aux met data to ODB tables

    ILEV = NFLEVG+1

    OBS_LOOP_SURFACEDATA: DO JOBS = 1, KLEN

        ! IF( ROBHDR(JOBS,MDB_RETRTYPE_AT_HDR) /= RETR_TYPE_AEOLUS_L1B ) CYCLE OBS_LOOP_SURFACEDATA

        iauxmet=NFLEVG+1

       JAUXMET=(JOBS-1)*iauxmet+ILEV

!       IF ( JOBS .EQ. 1 ) THEN
!        WRITE (NULOUT,'(A,2I4,I3,2I11)') &
!& ' AeolusL2BP: kset, jobs,  sfc, mTH, mAH, xxx            :', &
!& kset, jobs, ilev, MDB_TRACK_AT_AEOLUS_HDR, MDB_AZIMUTH_AT_AEOLUS_HDR

!        WRITE (NULOUT,'(A,2I4,A3,2I11)') &
!& ' AeolusL2BP: kset, jobs,  sfc, lkJ, lk+, xxx            :', &
!& kset, jobs, 'h-B', MLNKH2B(JOBS), MLNKH2B(JOBS+1)

!        WRITE (NULOUT,'(A,2I4,A3,2I11)') &
!& ' AeolusL2BP: kset, jobs,  sfc, lk1, lk2, xxx            :', &
!& kset, jobs, 'h2B', MLNK_HDR2BODY(1),MLNK_HDR2BODY(2)

!        WRITE (NULOUT,'(A,2I4,A3,2I11)') &
!& ' AeolusL2BP: kset, jobs,  sfc, lk1, lk2, xxx            :', &
!& kset, jobs, 'h2S', MLNK_HDR2SAT(1),MLNK_HDR2SAT(2)

!        WRITE (NULOUT,'(A,2I4,A3,2I11)') &
!& ' AeolusL2BP: kset, jobs,  sfc, lk1, lk2, xxx            :', &
!& kset, jobs, 'S2A', MLNK_SAT2AEOLUS_HDR(1),MLNK_SAT2AEOLUS_HDR(2)

!        WRITE (NULOUT,'(A,2I4,A3,2I11)') &
!& ' AeolusL2BP: kset, jobs,  sfc, lk1, lk2, xxx            :', &
!& kset, jobs, 'H1B', MLNK_AEOLUS_HDR2AEOLUS_1B(1),MLNK_AEOLUS_HDR2AEOLUS_1B(2)

!        WRITE (NULOUT,'(A,2I4,A3,2I11)') &
!& ' AeolusL2BP: kset, jobs,  sfc, lk1, lk2, xxx            :', &
!& kset, jobs, 'HAM', MLNK_AEOLUS_HDR2AEOLUS_AUXMET(1),MLNK_AEOLUS_HDR2AEOLUS_AUXMET(2)

!        WRITE (NULOUT,'(A,2I4,A3,2I11)') &
!& ' AeolusL2BP: kset, jobs,  sfc, lk1, lk2, xxx            :', &
!& kset, jobs, 'H2B', MLNK_AEOLUS_HDR2AEOLUS_2B(1),MLNK_AEOLUS_HDR2AEOLUS_2B(2)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  sfc, jam, xxx, xxx            :', &
!& kset, jobs, ilev, JAUXMET

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  sfc, mps, +ps, xxx            :', &
!& kset, jobs, ilev, MDB_PNOM_AT_AEOLUS_AUXMET, PPRESH5(JOBS,NFLEVG)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  sfc, mzs, +zs, xxx            :', &
!& kset, jobs, ilev, MDB_ZNOM_AT_AEOLUS_AUXMET, PGEOPH5(JOBS,NFLEVG)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  sfc, mus, +us, xxx            :', &
!& kset, jobs, ilev, MDB_U_AT_AEOLUS_AUXMET, PUV10M5(JOBS,1)
!!& kset, jobs, ilev, MDB_U_AT_AEOLUS_AUXMET, PUF5(JOBS,NFLEVG)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  sfc, mvs, +vs, xxx            :', &
!& kset, jobs, ilev, MDB_V_AT_AEOLUS_AUXMET, PUV10M5(JOBS,2)
!!& kset, jobs, ilev, MDB_V_AT_AEOLUS_AUXMET, PVF5(JOBS,NFLEVG)


!        CALL FLUSH(NULOUT)
!       ENDIF

        SATHDR(JAUXMET, MDB_LEV_AT_AEOLUS_AUXMET ) = 0
        SATHDR(JAUXMET, MDB_PTOP_AT_AEOLUS_AUXMET ) = PPRESH5(JOBS,NFLEVG)
        SATHDR(JAUXMET, MDB_PNOM_AT_AEOLUS_AUXMET ) = PPRESH5(JOBS,NFLEVG)
        SATHDR(JAUXMET, MDB_ZTOP_AT_AEOLUS_AUXMET ) = PGEOPH5(JOBS,NFLEVG)
        SATHDR(JAUXMET, MDB_ZNOM_AT_AEOLUS_AUXMET ) = PGEOPH5(JOBS,NFLEVG)
        SATHDR(JAUXMET, MDB_U_AT_AEOLUS_AUXMET ) = PUV10M5(JOBS,1) ! 0.1_JPRB * PUF5(JOBS,NFLEVG)
        SATHDR(JAUXMET, MDB_V_AT_AEOLUS_AUXMET ) = PUV10M5(JOBS,2) ! 0.1_JPRB * PVF5(JOBS,NFLEVG)
        SATHDR(JAUXMET, MDB_T_AT_AEOLUS_AUXMET) = RMDI
        SATHDR(JAUXMET, MDB_RH_AT_AEOLUS_AUXMET) = RMDI
        SATHDR(JAUXMET, MDB_Q_AT_AEOLUS_AUXMET) = RMDI
        SATHDR(JAUXMET, MDB_CC_AT_AEOLUS_AUXMET) = RMDI
        SATHDR(JAUXMET, MDB_CLWC_AT_AEOLUS_AUXMET) = RMDI
        SATHDR(JAUXMET, MDB_CIWC_AT_AEOLUS_AUXMET) = RMDI
        SATHDR(JAUXMET, MDB_ERROR_T_AT_AEOLUS_AUXMET) = RMDI
        SATHDR(JAUXMET, MDB_ERROR_RH_AT_AEOLUS_AUXMET) = RMDI
        SATHDR(JAUXMET, MDB_ERROR_P_AT_AEOLUS_AUXMET) = 0.5_JPRB ! Only do for surface pressure

      ENDDO OBS_LOOP_SURFACEDATA

    DO ILEV = 1, NFLEVG
      OBS_LOOP_LAYERDATA: DO JOBS = 1, KLEN

       ! IF( ROBHDR(JOBS,MDB_RETRTYPE_AT_HDR) /= RETR_TYPE_AEOLUS_L1B ) CYCLE OBS_LOOP_LAYERDATA

!       WRITE (NULOUT,'(A,I11)') &
!& ' Aeolus_getamd: filling layer data for jobs =           :', &
!& jobs

       JAUXMET=(JOBS-1)*iauxmet+ILEV

!       IF ( JOBS .EQ. 1 ) THEN
!        WRITE (NULOUT,'(A,2I4,I3,I11)') &
!& ' AeolusL2BP: kset, jobs,  lev, JAM, xxx                 :', &
!& kset, jobs, ilev, JAUXMET

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lev, MPt, +Pt, xxx            :', &
!& kset, jobs, ilev, MDB_PTOP_AT_AEOLUS_AUXMET, PPRESH5(JOBS,ILEV-1)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lev, MPn, +Pn, xxx            :', &
!& kset, jobs, ilev, MDB_PNOM_AT_AEOLUS_AUXMET, PPRESF5(JOBS,ILEV)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lev, MZt, +Zt, xxx            :', &
!& kset, jobs, ilev, MDB_ZTOP_AT_AEOLUS_AUXMET, PGEOPH5(JOBS,ILEV-1)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lev, MZn, +Zn, xxx            :', &
!& kset, jobs, ilev, MDB_ZNOM_AT_AEOLUS_AUXMET, PGEOPF5(JOBS,ILEV)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lev, Mux, +us, xxx            :', &
!& kset, jobs, ilev, MDB_U_AT_AEOLUS_AUXMET, PUF5(JOBS,ILEV)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lev, Mvx, +vs, xxx            :', &
!& kset, jobs, ilev, MDB_V_AT_AEOLUS_AUXMET, PVF5(JOBS,ILEV)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lev, MTx, +Tx, xxx            :', &
!& kset, jobs, ilev, MDB_T_AT_AEOLUS_AUXMET, PTF5(JOBS,ILEV)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lev, MRH, +RH, xxx            :', &
!& kset, jobs, ilev, MDB_RH_AT_AEOLUS_AUXMET, PRHF5(JOBS,ILEV)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lev, Mqx, +qx, xxx            :', &
!& kset, jobs, ilev, MDB_Q_AT_AEOLUS_AUXMET, PQF5(JOBS,ILEV)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lev, Mcc, +cc, xxx            :', &
!& kset, jobs, ilev, MDB_CC_AT_AEOLUS_AUXMET, PCCF5(JOBS,ILEV-1)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lev, Mwc, +wc, xxx            :', &
!& kset, jobs, ilev, MDB_CLWC_AT_AEOLUS_AUXMET, PCLWF5(JOBS,ILEV-1)

!        WRITE (NULOUT,'(A,2I4,I3,I11,F11.3)') &
!& ' AeolusL2BP: kset, jobs,  lev, Mic, +ic, xxx            :', &
!& kset, jobs, ilev, MDB_CIWC_AT_AEOLUS_AUXMET, PCIWF5(JOBS,ILEV-1)

!        CALL FLUSH(NULOUT)
!       ENDIF

         SATHDR(JAUXMET, MDB_LEV_AT_AEOLUS_AUXMET ) = ILEV

         SATHDR(JAUXMET, MDB_PTOP_AT_AEOLUS_AUXMET) = PPRESH5(JOBS,ILEV-1)
         SATHDR(JAUXMET, MDB_PNOM_AT_AEOLUS_AUXMET) = PPRESF5(JOBS,ILEV)
         SATHDR(JAUXMET, MDB_ZTOP_AT_AEOLUS_AUXMET) = PGEOPH5(JOBS,ILEV-1)
         SATHDR(JAUXMET, MDB_ZNOM_AT_AEOLUS_AUXMET) = PGEOPF5(JOBS,ILEV)
         SATHDR(JAUXMET, MDB_U_AT_AEOLUS_AUXMET) = RMDI ! PUF5(JOBS,ILEV)
         SATHDR(JAUXMET, MDB_V_AT_AEOLUS_AUXMET) = RMDI ! PVF5(JOBS,ILEV)
         SATHDR(JAUXMET, MDB_T_AT_AEOLUS_AUXMET) = PTF5(JOBS,ILEV)
         SATHDR(JAUXMET, MDB_RH_AT_AEOLUS_AUXMET) = PRHF5( JOBS, ILEV )
         SATHDR(JAUXMET, MDB_Q_AT_AEOLUS_AUXMET) = PQF5(JOBS,ILEV)
         SATHDR(JAUXMET, MDB_CC_AT_AEOLUS_AUXMET) = PCCF5(JOBS,ILEV)
         SATHDR(JAUXMET, MDB_CLWC_AT_AEOLUS_AUXMET) = PCLWF5(JOBS,ILEV)
         SATHDR(JAUXMET, MDB_CIWC_AT_AEOLUS_AUXMET) = PCIWF5(JOBS,ILEV)
         SATHDR(JAUXMET, MDB_ERROR_T_AT_AEOLUS_AUXMET) = 0.8_JPRB
         SATHDR(JAUXMET, MDB_ERROR_RH_AT_AEOLUS_AUXMET) = 0.4_JPRB
         SATHDR(JAUXMET, MDB_ERROR_P_AT_AEOLUS_AUXMET) = RMDI ! not filled in away from surface
      ENDDO OBS_LOOP_LAYERDATA
    ENDDO

  !  #]

  !  #[
       
  ! 3.0 Closing

  IF (LHOOK) CALL DR_HOOK('AEOLUS_GETAMD_MOD:AEOLUS_GETAMD',1,ZHOOK_HANDLE)

  !  #]
END SUBROUTINE AEOLUS_GETAMD
END MODULE AEOLUS_GETAMD_MOD
