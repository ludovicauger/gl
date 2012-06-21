SUBROUTINE PRETSAD(KSET,PTS,PTS5)

!****  PRETSAD  - ADJOINT OF PRETS

!      D. VASILJEVIC             23/06/93       ECMWF

!     PURPOSE
!     -------

!        ADJOINT CALCULATION OF TS INTERPOLATION PREPARATION.

!**   INTERFACE
!     ---------

!        CALL PRETSAD(KSET,
!    3                  PTS,
!    2                  PTS5)

!      WHERE KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!            PTS     = Ts (GRAD)
!            PTS5    = Ts

!        PRETSAD IS CALLED FROM SURFACEO AND UPPERAIR

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------
!        NONE

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NMXLEN
USE YOMMVO   , ONLY : GOSTS
USE YOMOBA   , ONLY : MAPOMM
USE YOMOBSET , ONLY : MLNSET   ,MABNOB


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSET


REAL_B ::PTS5    (NMXLEN          )
REAL_B ::PTS     (NMXLEN          )

!     LOCAL INTEGER SCALARS
INTEGER_M :: IABNOB, IPOSM, JOBS

!*
!-----------------------------------------------------------------------

!         1. ARRAYS INITIALIZATION
!            ---------------------

DO JOBS = 1,MLNSET(KSET)
  IABNOB = MABNOB(JOBS,KSET)
  IPOSM  = MAPOMM(IABNOB)

!*          1.1   FILL OUT THE GRAD, TABLES

  GOSTS (IPOSM) = PTS(JOBS)

!*          1.2   CLOSE THE LOOP

ENDDO
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE PRETSAD


