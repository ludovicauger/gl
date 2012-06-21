SUBROUTINE PILOTOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,&
                    &KHEADER ,PHEADER ,KHEADERL,&
                    &KINSPEC ,KREVENT2,PANMOMH ,PBAROMH )

!**** SUBROUTINE PILOTOHD - FILL UP CMA'S PILOT REPORT HEADER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CMA PILOT REPORT'S HEADER VALUES.

!**   INTERFACE
!     ---------

!        CALL PILOTOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,
!                      KHEADER ,PHEADER ,KHEADERL,
!                      KINSPEC ,KREVENT2,PANMOMH ,PBAROMH )
!     WHERE:
!           KOBTYP  = OBS. TYPE
!           KCDTYP  = CODE TYPE
!           KOBSQNO = OBS. TYPE SQ. NO.
!           KCDSQNO = CODE TYPE SQ. NO.
!           KHEADER = REPORT'S HEADER ARRAY
!           PHEADER = REPORT'S HEADER ARRAY
!           KHEADERL= REPORT'S HEADER ARRAY LENGTH
!           KINSPEC = INSTRUMENT SPECIFICATION
!           PANMOMH = ANEMOMETER HEIGHT
!           PBAROMH = BAROMETRE HEIGHT

!        PILOTOHD IS CALLED BY SUBROUTINES: SHPPIIN, LANPIIN AND
!     WINPRIN

!     METHOD
!     ------

!        THE APPROPIRIATE WORDS OF A HEADER ARE FILLED UP.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMHDR , ONLY : NCMFHL   ,NCMINS   ,NCMREV2  ,NCMHOANP ,NCMHOBAP
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCDSQNO
INTEGER_M :: KCDTYP
INTEGER_M :: KHEADERL
INTEGER_M :: KINSPEC
INTEGER_M :: KOBSQNO
INTEGER_M :: KOBTYP
INTEGER_M :: KREVENT2

!     DUMMY REAL SCALARS
REAL_B :: PANMOMH
REAL_B :: PBAROMH

REAL_B ::PHEADER(KHEADERL)

!-----------------------------------------------------------------------

INTEGER_M ::KHEADER(KHEADERL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IANMOMH, IBAROMH, IINSWR, IOFF, IREV2WR,&
             &KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG






!-----------------------------------------------------------------------

#include "stmfun2.h"
!*
!-----------------------------------------------------------------------

!        1.             PILOT OBSERVATION HEADER (OPTIONAL PART)
!                       ----------------------------------------

IOFF =  NCMFHL

!*          1.1         INSTRUMENT SPECIFICATION

IINSWR          = IOFF + NCMINS(KCDSQNO,KOBSQNO)
KHEADER(IINSWR) = KINSPEC

!*          1.2         REPORT's EVENTS 2

IREV2WR         = IOFF + NCMREV2(KCDSQNO,KOBSQNO)
KHEADER(IREV2WR)= KREVENT2

!*          1.3         ANEMOMETER HEIGHT

IANMOMH         = IOFF + NCMHOANP
PHEADER(IANMOMH)= PANMOMH

!*          1.4         BAROMETRE HEIGHT

IBAROMH         = IOFF + NCMHOBAP
PHEADER(IBAROMH)= PBAROMH
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE PILOTOHD
