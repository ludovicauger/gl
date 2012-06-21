      SUBROUTINE PILOTOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,
     &                    KHEADER ,PHEADER ,KHEADERL,
     &                    KINSPEC ,KREVENT2                  )

!**** SUBROUTINE PILOTOHD - FILL UP CMA'S PILOT REPORT HEADER

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CMA PILOT REPORT'S HEADER VALUES.

!**   INTERFACE
!     ---------

!        CALL PILOTOHD(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO,
!                      KHEADER ,PHEADER ,KHEADERL,
!                      KINSPEC ,KREVENT2                  )
!     WHERE:
!           KOBTYP  = OBS. TYPE
!           KCDTYP  = CODE TYPE
!           KOBSQNO = OBS. TYPE SQ. NO.
!           KCDSQNO = CODE TYPE SQ. NO.
!           KHEADER = REPORT'S HEADER ARRAY
!           PHEADER = REPORT'S HEADER ARRAY
!           KHEADERL= REPORT'S HEADER ARRAY LENGTH
!           KINSPEC = INSTRUMENT SPECIFICATION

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


      USE YOMCMHDR , ONLY : NCMFHL   ,NCMINS   ,NCMREV2
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC

#include "implic.h"
      REAL
     & PHEADER(KHEADERL)

!-----------------------------------------------------------------------

      INTEGER
     & KHEADER(KHEADERL)

!-----------------------------------------------------------------------

#include "stmfun.h"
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
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE PILOTOHD
