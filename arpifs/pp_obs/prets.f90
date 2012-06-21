SUBROUTINE PRETS(KSET,PTS5)

!**** PRETS  - PREPARATION FOR THE Ts

!     D. VASILJEVIC      23/06/93       ECMWF

!     PURPOSE
!     -------

!        PRETS PREPARES Ts FOR FURTHER USE

!**   INTERFACE
!     ---------

!        CALL PRETS(KSET,
!       O             PTS5)

!        WHERE KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!              PTS5    = SURFACE TEMPERATURE

!        PRETS IS CALLED FROM UPPERAIR

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!        NONE

!**   MODIFICATIONS
!     -------------
!     M. Fisher   96-05-16  Fill from GOSTS5, etc. if in tangent linear

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NMXLEN
USE YOMMVO   , ONLY : GOSTS    ,GOSTS5
USE YOMOBA   , ONLY : MAPOMM
USE YOMOBSET , ONLY : MLNSET   ,MABNOB
USE YOMVRTL  , ONLY : LTLINT   ,LOBSTL


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSET


REAL_B ::PTS5    (NMXLEN          )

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

  IF (LTLINT .AND. LOBSTL) THEN
    PTS5 (JOBS)=GOSTS5(IPOSM)
  ELSE
    PTS5 (JOBS)=GOSTS (IPOSM)
  ENDIF

!*          1.2   CLOSE THE LOOP FOR EACH OBSERVATION

ENDDO
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE PRETS


