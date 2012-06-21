SUBROUTINE P_4_SORT(KOBS,POBPPP)

!**** SUBROUTINE P_4_SORT - GET PRESSURE FOR SORTING

!          DRASKO VASILJEVIC ECMWF          16/12/2002

!*    PURPOSE
!     -------

!        PRESORT OBS FOR THINNING/REDUNDANCY

!**   INTERFACE
!     ---------

!     ***CALL*P_4_SORT(KOBS,POBPPP)
!     WHERE KOBS       = OBS POINTER
!           POBPPP     = OBSERVED PRESSURE

!        P_4_SORT IS CALLED BY

!*    METHOD
!     ------


!*    EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCMBDY , ONLY : NCMDACBP ,NCMDACOC ,NCMDPABP ,NCMDPAOC ,&
            &         NCMDREBP ,NCMDREOC ,NCMDBLBP ,NCMDBLOC
USE YOMDB
USE YOMANCS  , ONLY : NMDI     ,RMDI
USE YOMOBS
USE YOMVNMB  , ONLY : NVNUMB

IMPLICIT NONE

!     DUMMY VARIABLES
INTEGER_M, INTENT(IN)   :: KOBS
REAL_B    :: POBPPP
!     LOCAL VARIABLES

LOGICAL :: LLACT, LLPAS, LLREJ, LLBLA

INTEGER_M :: JPR, &
            &IOBS, &
            &ILEN, ICOUNT,  &
            &IVNM, IPASS, JLEV

#include "fcobs.h"

#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------

!        0.       INITIALIZE
!                 ----------
!*
!           0.1   LOCAL VARIABLES


!     ------------------------------------------------------------------

!        2.       SORT OBS PER DATE, TIME, LAT AND LON

IVNM   = NVNUMB( 1)
IPASS  = 1
POBPPP = RMDI
210 CONTINUE
IF(IPASS > 2)  GO TO 3
IF(IPASS == 2) IVNM  = NVNUMB( 8)
LEV_LOOP: DO JLEV = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
  IF(MOBODY(JLEV,MDBVNM) /= IVNM) CYCLE LEV_LOOP
  LLACT = IBITS(MOBODY(JLEV,MDBDSTA), NCMDACBP, NCMDACOC) == 1
  LLPAS = IBITS(MOBODY(JLEV,MDBDSTA), NCMDPABP, NCMDPAOC) == 1
  LLREJ = IBITS(MOBODY(JLEV,MDBDSTA), NCMDREBP, NCMDREOC) == 1
  LLBLA = IBITS(MOBODY(JLEV,MDBDSTA), NCMDBLBP, NCMDBLOC) == 1
  IF((LLPAS .OR. LLREJ .OR. LLBLA) .AND. .NOT.LLACT) CYCLE LEV_LOOP
  POBPPP = ROBODY(JLEV,MDBPPP)
  GO TO 3
ENDDO LEV_LOOP
IPASS = IPASS + 1
GO TO 210

!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
3 CONTINUE
RETURN
END SUBROUTINE P_4_SORT
