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

!     Heikki Jarvinen 95/09/15 - New CMA- file format

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG
USE YOMVNMB  , ONLY : NVNUMB
USE YOMANCS  , ONLY : RMDI
USE YOMDB    , ONLY : MLNKH2B  ,ROBHDR   ,MOBODY   ,ROBODY   ,&
            &         MDBALT   ,MDBVNM   ,MDBVAR


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KOBS
INTEGER_M :: KSAVE
INTEGER_M :: KSET

!     DUMMY REAL SCALARS
REAL_B :: POROG



!     LOCAL INTEGER SCALARS
INTEGER_M :: IBODLN, ICMHLN, IRLN, IVNM, J

!     LOCAL REAL SCALARS
REAL_B :: ZDIF, ZOROG, ZSTHE

!*
#include "fcobs.h"
!     ------------------------------------------------------------------


!*       1.       CALCULATION OF THE MISMATCH

ZSTHE  = ROBHDR(KOBS,MDBALT)
ZOROG  = POROG / RG
ZDIF   = ZSTHE-ZOROG

!*       1.1      LOOP OVER THE OBS.

DO J= MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
  IVNM = MOBODY(J,MDBVNM)
  IF(IVNM == NVNUMB(10))   THEN

!*       1.2      CALCULATION OF THE CORRECTION

    ROBODY(J,MDBVAR)=ROBODY(J,MDBVAR) +6.5_JPRB*1.E-03_JPRB*ZDIF  * KSAVE
  ENDIF

!*       1.3      CLOSE THE LOOP

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE TADJUST
