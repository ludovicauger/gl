SUBROUTINE NGENADA(KOBS,KNADA)

!**** SUBROUTINE GENADA - GET NUMBER OF ACTIVE DATA IN THE REPORT

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET NUMBER OF ACTIVE DATA IN THE REPORT

!**   INTERFACE
!     ---------

!     ***CALL NGENADA(KOBS,KNADA)
!     WHERE KOBS  = CURRENT REP POINTER
!           KNADA   = NUMBER OF ACTIVE DATA IN THE REPORT

!        NGENADA IS CALLED BY SUBROUTINE REDUN

!*    METHOD
!     ------

!        LOOP OVER THE REPORT AND COLLECT THE NUMBER OF ACTIVE DATA

!*    EXTERNALS
!     ---------

!        NGEDSTA  - GET DATUM STATUS

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen  12-12-1996 : Renew the subroutine call
!        E. Andersson 16-11-2000 : Vectorize with ODB
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDB
USE YOMCMBDY , ONLY : NCMDACBP ,NCMDACOC ,NCMDPABP ,NCMDPAOC ,&
            &         NCMDREBP ,NCMDREOC ,NCMDBLBP ,NCMDBLOC

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KNADA
INTEGER_M :: KOBS

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

LOGICAL :: LLACT, LLPAS, LLREJ, LLBLA

#include "fcobs.h"
#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------

!        1.       LOOP OVER THE REPORT, DATUM BY DATUM
!                 ------------------------------------
KNADA = 0

DO JL=MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
  LLACT = IBITS(MOBODY(JL,MDBDSTA), NCMDACBP, NCMDACOC) == 1
  LLPAS = IBITS(MOBODY(JL,MDBDSTA), NCMDPABP, NCMDPAOC) == 1
  LLREJ = IBITS(MOBODY(JL,MDBDSTA), NCMDREBP, NCMDREOC) == 1
  LLBLA = IBITS(MOBODY(JL,MDBDSTA), NCMDBLBP, NCMDBLOC) == 1

  IF((LLPAS .OR. LLREJ .OR. LLBLA) .AND. .NOT.LLACT) CYCLE

  KNADA=KNADA+1
ENDDO

RETURN
END SUBROUTINE NGENADA
