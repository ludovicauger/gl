SUBROUTINE TADJUST(KOBS,KSET,POROG,KSAVE)

!**** TADJUST- MEAN TROPOSPHERIC LAPSE RATE CORRECTION TO THE TEMPERATURE

!     Carla Cardinali        ECMWF           92-15-07

!     PURPOSE
!     -------

!        CORRECTS THE MISMATCH BETWEEN THE HEIGT OF
!        OBSERVED TEMPERATURE VALUE AND THE INTERPOLATED MODEL
!        VALUE AT THE OBSERVATION POINT.

!**   INTERFACE
!     ---------

!        CALL TADJUST(JOBS,KSET,ICOUNTT,IPOST,ZOROG(JOBS))

!              KOBS   : A GIVEN OBSERVATION
!              KSET   : OBS. SET
!              POROG  : MODEL OROGRAPHY
!              KSAVE  : SAVES THE ORIGINAL OBSERVATION FILE (CMA)

!     Modifications:
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     Heikki Jarvinen 95/09/15 - New CMA- file format

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG
USE YOMVNMB  , ONLY : NVNUMB
USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM)               :: KSET ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSAVE 
INTEGER(KIND=JPIM) ::  IVNM, J

REAL(KIND=JPRB) :: ZDIF, ZOROG, ZSTHE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!*
#include "fcobs.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------

!*       1.       CALCULATION OF THE MISMATCH

IF (LHOOK) CALL DR_HOOK('TADJUST',0,ZHOOK_HANDLE)
ZSTHE  = ROBHDR(KOBS,MDBALT)
ZOROG  = POROG / RG
ZDIF   = ZSTHE-ZOROG

!*       1.1      LOOP OVER THE OBS.

DO J= MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
  IVNM = ROBODY(J,MDBVNM)
  IF(IVNM == NVNUMB(10))   THEN

!*       1.2      CALCULATION OF THE CORRECTION

    ROBODY(J,MDBVAR)=ROBODY(J,MDBVAR) +6.5_JPRB*1.E-03_JPRB*ZDIF  * KSAVE
  ENDIF

!*       1.3      CLOSE THE LOOP

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TADJUST',1,ZHOOK_HANDLE)
END SUBROUTINE TADJUST
