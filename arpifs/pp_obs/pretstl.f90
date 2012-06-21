SUBROUTINE PRETSTL(KSET,PTS)

!**** PRETS  - PREPARATION FOR THE Ts

!     D. VASILJEVIC      23/06/93       ECMWF
!     (TANGENT LINEAR VERSION - MIKE FISHER ECMWF)

!     PURPOSE
!     -------

!        PRETS PREPARES Ts FOR FURTHER USE

!**   INTERFACE
!     ---------

!        CALL PRETSTL(KSET,PTS)

!        WHERE KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!              PTS     = SURFACE TEMPERATURE

!        PRETSTL IS CALLED FROM UPPERAIR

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


REAL_B ::PTS    (NMXLEN          )

!     LOCAL INTEGER SCALARS
INTEGER_M :: IABNOB, IPOSM, JOBS

!*
!-----------------------------------------------------------------------

!        1.       PREPARATION OF INTERPOLATION
!                 ----------------------------


!*          1.1   FIND OUT RELEVANT ARRAYS FOR EACH OBSERVATION

DO JOBS = 1,MLNSET(KSET)
  IABNOB = MABNOB(JOBS,KSET)
  IPOSM  = MAPOMM(IABNOB)

!*          1.1.1 FILL OUT THE AD HOC ARRAYS WITH THE MODEL VALUES FOR
!                 T AT THE SURFACE..............

  PTS (JOBS)=GOSTS (IPOSM)

!*          1.2   CLOSE THE LOOP FOR EACH OBSERVATION

ENDDO
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE PRETSTL


