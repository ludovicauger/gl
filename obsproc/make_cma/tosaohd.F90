SUBROUTINE TOSAOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,&
                   &KHEADER ,PHEADER ,KHEADERL,&
                   &KINSPEC ,KREVENT2                  )

!**** SUBROUTINE TOSAOHD - FILL UP CMA'S SATEM/TOVS REPORT HEADER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CMA SATEM/TOVS REPORT'S HEADER VALUES.

!**   INTERFACE
!     ---------

!        CALL TOSAOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,
!                     KHEADER ,PHEADER ,KHEADERL,
!                     KINSPEC ,KREVENT2                  )
!     WHERE:
!           KOBTYP  = OBS. TYPE
!           KCDTYP  = CODE TYPE
!           KOBSQNO = OBS. TYPE SQ. NO.
!           KCDSQNO = CODE TYPE SQ. NO.
!           KHEADER = REPORT'S HEADER ARRAY
!           PHEADER = REPORT'S HEADER ARRAY
!           KHEADERL= REPORT'S HEADER ARRAY LENGTH
!           KINSPEC = INSTRUMENT SPECIFICATION
!           KREVENT2= REP. EVENTS (PART 2)

!        TOSAOHD IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE APPROPIRIATE WORDS OF A HEADER ARE FILLED UP.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMHDR , ONLY : NCMFHL   ,NCMINS   ,NCMREV2
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KCDSQNO
INTEGER(KIND=JPIM) :: KCDTYP
INTEGER(KIND=JPIM) :: KHEADERL
INTEGER(KIND=JPIM) :: KINSPEC
INTEGER(KIND=JPIM) :: KOBSQNO
INTEGER(KIND=JPIM) :: KOBTYP
INTEGER(KIND=JPIM) :: KREVENT2

REAL(KIND=JPRB) ::PHEADER(KHEADERL)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KHEADER(KHEADERL)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IINSWR, IOFF, IREV2WR, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG






!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             SATEM/TOVS OBSERVATION HEADER (OPTIONAL PART)
!                       ---------------------------------------------

IOFF =  NCMFHL

!*          1.1         INSTRUMENT SPECIFICATION

IINSWR                = IOFF + NCMINS(KCDSQNO,KOBSQNO)
KHEADER(IINSWR)       = KINSPEC

!*          1.2         REPORT's EVENTS 2

IREV2WR               = IOFF + NCMREV2(KCDSQNO,KOBSQNO)
KHEADER(IREV2WR)      = KREVENT2

!*          1.3         ALL THE REST TO BE FILLED AT RUN TIME

!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE TOSAOHD
