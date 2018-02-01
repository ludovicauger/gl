SUBROUTINE CSEKF2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDFPOS)

!**** *CSEKF2*  -  Controls integration job for SEKF at level 2.

!     Purpose.
!     --------
!        Controls integration job for SEKF at level 2.

!**   Interface.
!     ----------
!        *CALL* *CSEKF2

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    SU2YOM - initialize level 2 commons
!     ----------    CNT3

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. Drusch and M. Hamrud *ECMWF*
!        Original : 17-01-07

!     Modifications.
!     --------------
!         2007-11-28 - K. Scipal - Added call to SEKF_PREP_ASCAT
!         2009-02-13 - P. de Rosnay - Offline Jacobians - preliminary dvpt
!         2009-12-15 - P. de Rosnay - Offline Jacobians completed
!         2011-01    - J. Munoz Sabater - Manage SMOS data
!         2012-12    - J. Munoz Sabater - Initialization reordered to allow one namelist for SMOS obs config
!         2013-01    - J. Munoz Sabater - Just one database for all satellite data in SEKF
!      R. El Khatib 31-Aug-2012 new E-zone management
!      K. Yessad (July 2014): Move some variables.
!         2014-04    - P. de Rosnay - bug fix and clode cleaning
!         A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD   , ONLY : FIELDS
USE MTRAJ_MOD    , ONLY : MTRAJ
USE TYPE_MODEL   , ONLY : MODEL
USE PARKIND1     , ONLY : JPRB, JPIM
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMSEKF      , ONLY : N_SEKF_CV, N_SEKF_PT, NSEKFQ, VSM_ANAL_INC,&
 &                        SEKF_INC, SEKF_Q, VSM_INC_L1, VSM_INC_L2, NANAL,&
 &                        VSM_INC_L3, SEKF_DEBUG, SEKF_DEBUG_3D, NREF_BLOCK, NREF_GP,&
 &                        NOBS_SEKF_MAX, SEKF_G, SEKF_J, SEKF_B, SEKF_A, SEKF_F,&
 &                        LUSEKF_REF, LUSE_ASCAT, LUSE_T2M, LUSE_RH2M, LUSE_SMOS,&
 &                        NOBS_SMOS,VOL_SM_FG,NANA_TSTEP,YLASCATOBS,NOBS_ASCAT
USE YOMLUN       , ONLY : NULOUT
USE VARBC_CLASS  , ONLY : CLASS_VARBC
USE FULLPOS      , ONLY : TFPOS

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to CNT3
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL
TYPE(JO_TABLE)   ,INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC
TYPE (TFPOS)        ,INTENT(IN)   , OPTIONAL :: YDFPOS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB),ALLOCATABLE   :: ZGAIN_O(:,:)
REAL(KIND=JPRB),ALLOCATABLE   :: ZOCGR_O(:,:)
REAL(KIND=JPRB),ALLOCATABLE   :: ZBACK_O(:,:)
REAL(KIND=JPRB),ALLOCATABLE   :: ZANER_O(:,:)
REAL(KIND=JPRB),ALLOCATABLE   :: ZANA_O(:,:)

INTEGER(KIND=JPIM) :: JLENG, JBLOCK, JL, JKGLO
INTEGER(KIND=JPIM) :: J1, J2, J3
INTEGER(KIND=JPIM) :: IKINFO(2)
CHARACTER (LEN=5) :: CLWR

!     ------------------------------------------------------------------

#include "closedb.intfb.h"
#include "cnt3.intfb.h"
#include "su2yom.intfb.h"
#include "susekf.intfb.h"
#include "sm_ekf_main.intfb.h"
#include "obsgen.intfb.h"
#include "opendb.intfb.h"
#include "sekf_write.intfb.h"
#include "sekf_prep_ascat.intfb.h"
#include "sekf_prep_smos.intfb.h"
#include "smos_obsop_setup.intfb.h"
#include "smostb_cdfpar.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CSEKF2',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YDEWCOU=>YDMODEL%YREWCOU,YDRIP=>YDMODEL%YRML_GCONF%YRRIP)

ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & LWFRSTIME=>YDEWCOU%LWFRSTIME, NADV_WAVE=>YDEWCOU%NADV_WAVE, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & NSTART=>YDRIP%NSTART, NSTOP=>YDRIP%NSTOP, &
 & SD_VF=>YDSURF%SD_VF, SP_SB=>YDSURF%SP_SB, YSD_VF=>YDSURF%YSD_VF, &
 & YSP_SB=>YDSURF%YSP_SB)
!     ------------------------------------------------------------------

!*       1.    Initialization.
!              ---------------

!*       1.1   Initialize YOMCT2.

CALL SU2YOM(YDRIP)

!*       1.2   Initialize YOMSEKF

WRITE(NULOUT,*) ' CSEKF2: Initialize surface analysis and EKF'

CALL SUSEKF(YDGEOMETRY,YDFIELDS%YRSURF,YDMODEL%YRML_PHY_G%YRDPHY,YDRIP)

!        1.3.  Initialize radiative transfer in L-band & SMOS obs config

 IF (LUSE_SMOS) THEN
    CALL SMOS_OBSOP_SETUP
    WRITE(NULOUT,*) 'CSEKF2: CMEM rad transfer set up'
 ENDIF

!      1.4.  Initialize  output fields

IF (LUSEKF_REF) THEN
  SEKF_INC(:,:,:) = 0._JPRB
  SEKF_Q(:,:,:) = 0._JPRB
  SEKF_DEBUG_3D(:,:,:) = 0._JPRB
  SEKF_G(:,:,:) = 0._JPRB
  SEKF_J(:,:,:) = 0._JPRB
  SEKF_B(:,:,:) = 0._JPRB
  SEKF_A(:,:,:) = 0._JPRB
  SEKF_F(:,:,:) = 0._JPRB

!      1.5.  Open ODB-database to retrieve satellite data
!            For SMOS it needs to be opened at this level
!            as SQL queries are carried out in step-2

  IF (LUSE_ASCAT.OR.LUSE_SMOS) THEN
     CALL OPENDB('ECMA','OLD',IKINFO,2)
     WRITE(NULOUT,*) ' CSEKF2: ODB database open for satellite data'
  ENDIF

!     ------------------------------------------------------------------

!*       2.    Call level 3 control routine.
!              -----------------------------
! J1 = 1 (N_SEKF_PT = 0) is the fg run with unperturbed initial conditions.
! The following runs use perturbed soil moisture values.
! At the end of this step, the soil moisture and screen level parameter data
! sets are availbale for each time step (in NPROMA chunks ...)

  WRITE(NULOUT,*) ' CSEKF2: Perform fg and perturbation runs'


    DO J1 = 1,N_SEKF_CV + 1
      N_SEKF_PT = J1-1
      LWFRSTIME=.TRUE.
      NADV_WAVE=0_JPIM
      WRITE(NULOUT,*) 'Coupled Jacobians',N_SEKF_PT,LWFRSTIME,NADV_WAVE
      CALL CNT3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDFPOS=YDFPOS)
    ENDDO


  WRITE(NULOUT,*) ' CSEKF2: Finished fg and perturbation runs'

!     ------------------------------------------------------------------

!*       3.    Observation screening and observation operator(s).
!              -----------------------------

  WRITE(NULOUT,*) ' CSEKF2: Observation processing and matching'

! Prepare screen level analyses
  IF (LUSE_T2M .OR. LUSE_RH2M) THEN 
     CALL OBSGEN(YDGEOMETRY,YDRIP)
     WRITE(NULOUT,*) ' CSEKF2: T2M, RH2M observations processed'
  ENDIF

! Prepare ASCAT soil water index
  IF (LUSE_ASCAT) THEN 
     CALL SEKF_PREP_ASCAT(YDGEOMETRY,YDRIP)
     WRITE(NULOUT,*) ' CSEKF2: ASCAT observations processed'
  ENDIF

! Prepare SMOS observed radiances 
  IF (LUSE_SMOS) THEN 
     CALL SMOSTB_CDFPAR 
     CALL SEKF_PREP_SMOS(YDDIM,YDRIP)
     WRITE(NULOUT,*) ' CSEKF2: SMOS observations processed'
  ENDIF

! Close database for satellite data
  IF (LUSE_ASCAT.OR.LUSE_SMOS) CALL CLOSEDB(.TRUE.)

!     ------------------------------------------------------------------

!*       4.    SEKF
!              -----------------------------
! Kalman Filtering, loop over individual grid boxes, 
! compute analysis increments at time t0.

!        4.0      Allocate output fields
!            -----------------------------

  ALLOCATE(ZGAIN_O(N_SEKF_CV,NOBS_SEKF_MAX))
  ALLOCATE(ZOCGR_O(NOBS_SEKF_MAX,N_SEKF_CV))
  ALLOCATE(ZBACK_O(N_SEKF_CV,N_SEKF_CV))
  ALLOCATE(ZANER_O(N_SEKF_CV,N_SEKF_CV))
  ALLOCATE(ZANA_O(NANAL,N_SEKF_CV))

  WRITE(NULOUT,*) 'CSEKF2 Call EKF MAIN'


  DO JKGLO=1,NGPTOT,NPROMA
    JBLOCK=(JKGLO-1)/NPROMA + 1
    JLENG=MIN(NPROMA,NGPTOT-JKGLO+1)
    DO JL=1,JLENG


! Analyse soil moisture over land and non completely dry points 
       IF (SD_VF(JL,YSD_VF%YLSM%MP,JBLOCK) > 0.5) THEN
!      IF (SD_VF(JL,YSD_VF%YLSM%MP,JBLOCK) > 0.5 .and. SP_SB(JL,1,YSP_SB%YQ%MP0,JBLOCK)>0.01) THEN 

        ZGAIN_O(:,:) = 0._JPRB
        ZOCGR_O(:,:) = 0._JPRB
        ZBACK_O(:,:) = 0._JPRB
        ZANER_O(:,:) = 0._JPRB
        ZANA_O(:,:) = 0._JPRB

        VSM_ANAL_INC(:) = 0._JPRB
        SEKF_DEBUG(:) = 0._JPRB

!     4.1      Run the Kalman filter
!              -----------------------------

!        WRITE(NULOUT,*) 'CSEKF2 Call EKF MAIN: JL, JBLOCK:', JL, JBLOCK

        CALL SM_EKF_MAIN(YDMODEL%YRML_PHY_EC%YREPHY,JL,JBLOCK,N_SEKF_CV,NSTART,NSTOP,&
                     & NSEKFQ,VSM_ANAL_INC,SEKF_DEBUG,&
                     & ZGAIN_O,ZBACK_O,ZANER_O,ZOCGR_O,ZANA_O)

!     4.2      Write internal global fields for the final traj
!              -----------------------------------------------

!     Not needed right now, the final trajectory is approximated in 
!     SM_EKF_MAIN ... this is somthing for the future.

        VSM_INC_L1(JL,JBLOCK) = VSM_ANAL_INC(1)
        VSM_INC_L2(JL,JBLOCK) = VSM_ANAL_INC(2)
        VSM_INC_L3(JL,JBLOCK) = VSM_ANAL_INC(3)

!     4.3      Prepare global fields for grib output
!              -----------------------------------------------

        SEKF_Q(JKGLO+JL-1,1,1) = NSEKFQ * 1.0

        DO J1 = 1, 3
          SEKF_INC(JKGLO+JL-1,J1,1) = VSM_ANAL_INC(J1)
        ENDDO

        DO J1 = 1, 24
          SEKF_DEBUG_3D(JKGLO+JL-1,J1,1) = SEKF_DEBUG(J1)
        ENDDO

        DO J1 = 1, N_SEKF_CV
          DO J2 = 1, N_SEKF_CV
            J3 = N_SEKF_CV * (J1-1) + J2
            SEKF_A(JKGLO+JL-1,J3,1) = ZANER_O(J1,J2)
            SEKF_B(JKGLO+JL-1,J3,1) = ZBACK_O(J1,J2)
          ENDDO
        ENDDO
      
        DO J1 = 1, N_SEKF_CV
          DO J2 = 1, NOBS_SEKF_MAX
            J3 = NOBS_SEKF_MAX * (J1-1) + J2
            SEKF_G(JKGLO+JL-1,J3,1) = ZGAIN_O(J1,J2)
          ENDDO
        ENDDO
        
        DO J1 = 1, NOBS_SEKF_MAX
          DO J2 = 1, N_SEKF_CV
            J3 = N_SEKF_CV * (J1-1) + J2
            SEKF_J(JKGLO+JL-1,J3,1) = ZOCGR_O(J1,J2)
          ENDDO
        ENDDO
        
        DO J1 = 1, NANAL
          DO J2 = 1, N_SEKF_CV
            J3 = N_SEKF_CV * (J1-1) + J2
            SEKF_F(JKGLO+JL-1,J3,1) = ZANA_O(J1,J2)
          ENDDO
        ENDDO

      ELSE 
      ! If not analysed, soil moisture remains equal to background
      ! whatever the if condition above is.
        DO J1 = 1, NANAL
          DO J2 = 1, N_SEKF_CV
            J3 = N_SEKF_CV * (J1-1) + J2
            SEKF_F(JKGLO+JL-1,J3,1) = VOL_SM_FG(JL,J2,JBLOCK,NANA_TSTEP(J1),1)
          ENDDO
        ENDDO

      ENDIF
    ENDDO
  ENDDO

  WRITE(NULOUT,*) 'CSEKF2 Finished EKF'

!     4.4      Deallocate output fields
!              -----------------------------

  DEALLOCATE(ZANER_O)
  DEALLOCATE(ZBACK_O)
  DEALLOCATE(ZGAIN_O)
  DEALLOCATE(ZOCGR_O)
  DEALLOCATE(ZANA_O)
  IF(ALLOCATED(NOBS_ASCAT)) DEALLOCATE(NOBS_ASCAT)
  IF(ALLOCATED(YLASCATOBS)) DEALLOCATE(YLASCATOBS)


!     ------------------------------------------------------------------

!*       5.    Create grib output for diagnostics and B-cycling
!              ---------------------------------------------------------
! Write output to grib files

  CLWR = 'SEKF1'

  CALL SEKF_WRITE(YDGEOMETRY,YDRIP,TRIM(CLWR))


!     ------------------------------------------------------------------

!*       6.    Final trajectory with analysed soil moisture at t=0
!              ---------------------------------------------------------
! Something for the future ... currently the update is done within 
! SM_EKF_MAIN

!     ------------------------------------------------------------------

!*       7.    Create grib output for the analyses
!              -----------------------------------
! Produce analysis at times t.

  CLWR = 'SEKF2'

  CALL SEKF_WRITE(YDGEOMETRY,YDRIP,TRIM(CLWR))

ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CSEKF2',1,ZHOOK_HANDLE)
END SUBROUTINE CSEKF2
