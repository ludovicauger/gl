SUBROUTINE HQSCATT(KDLEN,KLEN,KDBDY,KMXBDY,KCMBDY,KOBSTYPE,KVNMRQ)

!**** *HQSCATT* - Choose scat wind nearest the High Resolution background

!     E. ANDERSSON            ECMWF          01/25/00

!     PURPOSE
!     -------

!     Choose scat wind nearest the High Resolution background

!**   INTERFACE
!     ---------
!     *CALL* *HQSCATT(KDLEN,KLEN,KDBDY,KCMBDY,KOBSTYPE,KVNMRQ)
!     WHERE KDLEN   = First dimension, observations
!           KLEN    = Actual number of observations
!           KDBDY   = Second dimension, data
!           KCMBDY  = Number of data in each report
!           KOBSTYPE= Observation type
!           KVNMRQ  = Variable number from NVNUMB table

!        HQSCATT is called from HOP/TL/AD

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Erik Andersson  25/01/00 : Original
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCOCTP , ONLY : NSCATT
USE YOMDB    , ONLY : ROBODY,MLNKH2B,MDBIFC1
USE YOMVAR   , ONLY : NUPTRA

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDLEN,KLEN,KDBDY,KOBSTYPE,KMXBDY
INTEGER_M, DIMENSION(KDLEN), INTENT(IN) :: KCMBDY
INTEGER_M, INTENT(INOUT)  :: KVNMRQ(KDLEN,KDBDY)

INTEGER_M, DIMENSION(KDLEN) :: ICLOSEST
REAL_B, DIMENSION(KDLEN) :: ZDIST_CLOSEST
INTEGER_M :: JOBS,IBODY,JBDY
REAL_B :: ZDEPBU,ZDEPBV,ZDIST

#include "fcobs.h"
!     ------------------------------------------------------------------
!*    1.       Departures from HR background are used to pick one pair of 
!              scat winds
!              ----------------------------------------------------------

IF(KOBSTYPE /= NSCATT) RETURN

ZDIST_CLOSEST(:)=HUGE(ZDIST)
ICLOSEST(:)=0

DO JBDY=1,KMXBDY,2
  DO JOBS = 1,KLEN
    IF(JBDY > KCMBDY(JOBS)) CYCLE
    IF(KCMBDY(JOBS) < 4) CYCLE

    IBODY = MLNKH2B(JOBS)+JBDY-1
    ZDEPBU = ROBODY(IBODY  ,MDBIFC1(NUPTRA+1))
    ZDEPBV = ROBODY(IBODY+1,MDBIFC1(NUPTRA+1))
    ZDIST  = ZDEPBU**2 + ZDEPBV**2

    IF(ZDIST < ZDIST_CLOSEST(JOBS)) THEN
      ZDIST_CLOSEST(JOBS)=ZDIST
      ICLOSEST(JOBS)=JBDY
    ENDIF

  ENDDO
ENDDO

DO JBDY=1,KMXBDY,2
  DO JOBS = 1,KLEN
    IF(JBDY /= ICLOSEST(JOBS)) THEN
      KVNMRQ(JOBS,JBDY)=0
      KVNMRQ(JOBS,JBDY+1)=0
    ENDIF
  ENDDO
ENDDO

RETURN
END SUBROUTINE HQSCATT
