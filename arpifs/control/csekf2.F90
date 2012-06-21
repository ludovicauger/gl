SUBROUTINE CSEKF2

!**** *CSEKF2*  -  Controls integration job for SEKF at level 2.
!
!     Purpose.
!     --------
!        Controls integration job for SEKF at level 2.
!
!**   Interface.
!     ----------
!        *CALL* *CSEKF2
!
!        Explicit arguments :
!        --------------------
!        None
!
!        Implicit arguments :
!        --------------------
!        None
!
!     Method.
!     -------
!        See documentation
!
!     Externals.    SU2YOM - initialize level 2 commons
!     ----------    CNT3
!
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!
!     Author.
!     -------
!        M. Drusch and M. Hamrud *ECMWF*
!
!     Modifications.
!     --------------
!        Original : 17-01-07 
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMCT0    ,ONLY : NSTART, NSTOP
USE YOMSEKF   ,ONLY : N_SEKF_CV, N_SEKF_PT
USE YOMLUN    ,ONLY : NULOUT

USE YOMFPG    ,ONLY : RFPGM, RFPNORX, RFPNORY, RFPLA, RFPLO
USE YOMFPEZO  ,ONLY : EFPGM, EFPNORX, EFPNORY

USE SURFACE_FIELDS, ONLY : SP_SB, YSP_SB

! Debug
USE YOMDIM    ,ONLY : NPROMA
USE YOMGEM    ,ONLY : NGPTOT

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: II

! Debug
INTEGER(KIND=JPIM) :: JLENG, JBLOCK, JK, JL, JKGLO
INTEGER(KIND=JPIM) :: JTIME, JRUN, IOTIME

#include "cnt3.intfb.h"
#include "dealsekf.intfb.h"
#include "su2yom.intfb.h"
#include "susekf.intfb.h"
#include "sm_ekf_main.intfb.h"
#include "obsgen.intfb.h"
!     ------------------------------------------------------------------

!*       1.    Initialization.
!              ---------------

!*       1.1   Initialize YOMCT2.

IF (LHOOK) CALL DR_HOOK('CSEKF2',0,ZHOOK_HANDLE)
CALL SU2YOM

!*	 1.2   Initialize YOMSEKF

CALL SUSEKF

!     ------------------------------------------------------------------

!*       2.    Call level 3 control routine.
!              -----------------------------
! II = 1 (N_SEKF_PT = 0) is the fg run with unperturbed initial conditions.
! The following runs use perturbed soil moisture values.
! At the end of this step, the soil moisture and screen level parameter data
! sets are availbale for each time step (in NPROMA chunks ...)

DO II = 1,N_SEKF_CV + 1
  N_SEKF_PT = II-1 
  CALL CNT3
  CALL DEALSEKF
ENDDO

IF (ALLOCATED(RFPGM)) DEALLOCATE(RFPGM)
IF (ALLOCATED(RFPNORX)) DEALLOCATE(RFPNORX)
IF (ALLOCATED(RFPNORY)) DEALLOCATE(RFPNORY)
IF (ALLOCATED(RFPLA)) DEALLOCATE(RFPLA)
IF (ALLOCATED(RFPLO)) DEALLOCATE(RFPLO)
IF (ALLOCATED(EFPGM)) DEALLOCATE(EFPGM)
IF (ALLOCATED(EFPNORX)) DEALLOCATE(EFPNORX)
IF (ALLOCATED(EFPNORY)) DEALLOCATE(EFPNORY)

!     ------------------------------------------------------------------

!*       3.    Observation screening and observation operator(s).
!              -----------------------------
! The first guess / perturbed fields will be compared with the observations
! available. During the SEKF development phase, the analysis will be limited
! to screen level parameters. The corresponding observations are generated from
! the first guess at time steps 1,3, and 5. This part will have to be re-written
! for operational applications. The following subroutine has to be replaced.

CALL OBSGEN

!     ------------------------------------------------------------------

!*       4.    SEKF, etc.
!              -----------------------------
! Kalman Filtering part, loop over individual grid boxes.

DO JKGLO=1,NGPTOT,NPROMA
  JBLOCK=(JKGLO-1)/NPROMA + 1
  JLENG=MIN(NPROMA,NGPTOT-JKGLO+1)
  DO JL=1,JLENG
    IF (SP_SB(JL,1,YSP_SB%YQ%MP0,JBLOCK)>0.0) THEN
      WRITE(NULOUT,*) 'CSEKF2: CALL to SM_EKF_MAIN:', JL, JBLOCK
      CALL SM_EKF_MAIN(JL,JBLOCK,N_SEKF_CV,NSTART,NSTOP)
    ENDIF
  ENDDO
ENDDO
!
!     ------------------------------------------------------------------

!*       N.     Debug section
!               -------------
!
!DO JTIME = NSTART, NSTOP
! IF (JTIME==1) THEN
!! IF (JTIME==1 .OR. JTIME==3 .OR. JTIME==5) THEN
!  IF (JTIME==1) IOTIME = 1
!!  IF (JTIME==3) IOTIME = 2
!!  IF (JTIME==5) IOTIME = 3
!  DO JRUN = 1, N_SEKF_CV + 1
!    IF (JRUN==1) THEN
!    DO JKGLO=1,NGPTOT,NPROMA
!      JBLOCK=(JKGLO-1)/NPROMA + 1
!      JLENG=MIN(NPROMA,NGPTOT-JKGLO+1)
!      DO JK=1,NSLAY
!!      IF (JTIME==1 .AND. JRUN==1 .AND. JK==1) THEN
!        DO JL=1,JLENG
!   IF (JL==4 .AND. JBLOCK==28) THEN
!!          WRITE(NULOUT,*) JL,JBLOCK,JK, VSM_FG_OBS_T(JL,JK,JBLOCK,IOTIME,JRUN), VSM_FG_OBS_H(JL,JK,JBLOCK,IOTIME,JRUN)
!   ENDIF
!!!          WRITE(NULOUT,*) JL,JK,BLOCK,JTIME,JRUN, VOL_SM_FG(JL,JK,BLOCK,JTIME,JRUN)
!!!          WRITE(NULOUT,*) JL,JK,BLOCK,JTIME,JRUN, VOL_SM_FG(JL,JK,BLOCK,JTIME,JRUN), &
!!! &                      VSM_FG_OBS_T(JL,JK,BLOCK,IOTIME,JRUN), VSM_FG_OBS_H(JL,JK,BLOCK,IOTIME,JRUN)
!        ENDDO
!!      ENDIF
!      ENDDO
!    ENDDO
!  ENDIF
!  ENDDO
!!!  ENDIF
!  ENDIF
!ENDDO
!
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CSEKF2',1,ZHOOK_HANDLE)
END SUBROUTINE CSEKF2
