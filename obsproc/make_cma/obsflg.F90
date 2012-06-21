SUBROUTINE OBSFLG(KLTFLG,KLNFLG,KDTFLG,KTMFLG,KALFLG,&
                  &KRPFLG                             )

!**** SUBROUTINE OBSFLG - CREATE OBS. (REPORT) FLAG

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        REPORT'S FLAG CREATION.

!**   INTERFACE
!     ---------

!        CALL OBSFLG(KLTFLG,KLNFLG,KDTFLG,KTMFLG,KALFLG,
!    1               KRPFLG                             )
!     WHERE:
!           KLTFLG  = FLAG ON LATITUDE
!           KLNFLG  = FLAG ON LONGITUDE
!           KDTFLG  = FLAG ON DATE
!           KTMFLG  = FLAG ON TIME
!           KALFLG  = FLAG ON ALTITUDE
!           KRPFLG  = CMA REPORT FLAG

!        OBSFLG IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE CMA FLAG WARD IS PACKED WITH SEVERAL FLAGS STRUCTURES FOR
!     LAT, LON, DATE, TIME AND ALT. EACH FLAG STRUCTURE OCCUPIES 6 BITS.
!     BITS AT POSITION 3 AND 4 ARE HOLDING THE ACTUAL FLAG.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMCMHDR , ONLY : NLTFLBP  ,NLNFLBP  ,NDTFLBP  ,NTMFLBP  ,&
            &NALFLBP  ,NFLGBP

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KALFLG
INTEGER_M :: KDTFLG
INTEGER_M :: KLNFLG
INTEGER_M :: KLTFLG
INTEGER_M :: KRPFLG
INTEGER_M :: KTMFLG


!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLGBP, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG

!     LOCAL INTEGER FUNCTIONS
INTEGER_M :: ICN2FL
INTEGER_M :: INSERT


!     LOCAL REAL FUNCTIONS
REAL_B :: FOEALFA
REAL_B :: FOEEWM
REAL_B :: UCOM
REAL_B :: VCOM



#include "stmfun.h"
!*

!        1.             CMA OBSERVATION FLAGS
!                       ---------------------


!*          1.1         REPORT FLAGS


!*          1.1.1       LATITUDE FLAG

IFLGBP = NLTFLBP + NFLGBP
KRPFLG=INSERT(KRPFLG,KLTFLG,NLTFLBP+NFLGBP)

!*          1.1.2       LONGITUDE FLAG

IFLGBP = NLNFLBP + NFLGBP
KRPFLG=INSERT(KRPFLG,KLNFLG,NLNFLBP+NFLGBP)

!*          1.1.3       DATE FLAG

IFLGBP = NDTFLBP + NFLGBP
KRPFLG=INSERT(KRPFLG,KDTFLG,NDTFLBP+NFLGBP)

!*          1.1.4       TIME FLAG

IFLGBP = NTMFLBP + NFLGBP
KRPFLG=INSERT(KRPFLG,KTMFLG,NTMFLBP+NFLGBP)

!*          1.1.5       ALTITUDE FLAG

IFLGBP = NALFLBP + NFLGBP
KRPFLG=INSERT(KRPFLG,KALFLG,NALFLBP+NFLGBP)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE OBSFLG
