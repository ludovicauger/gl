      SUBROUTINE VERTSIG(CDTYPE,KINDLEV,KVSS)

!**** SUBROUTINE VERTSIG - DERIVE BUFR VERTICAL SOUNDING SIGNIFICANCE

!        JAN HASELER     ECMWF     21/8/92

!     PURPOSE
!     -------

!        DERIVE BUFR VERTICAL SOUNDING SIGNIFICANCE FROM CMA LEVEL
!     INDICATOR

!**   INTERFACE
!     ---------

!        CALL VERTSIG(CDTYPE,KINDLEV,KVSS)

!     WHERE:
!           CDTYPE  = OBS. TYPE
!           KINDLEV = INPUT CMA LEVEL INDICATOR
!           KVSS    = OUTPUT BUFR VERTICAL SOUNDING SIGNIFICANCE

!        VERTSIG IS CALLED BY SUBROUTINES TEMPOUT, PILOTOUT, ETC

!     METHOD
!     ------

!        THE CMA LEVEL INDICATOR HAS THE FOLLOWING FORMAT (WHERE BIT 0
!     IS THE RIGHTMOST BIT):

!        BIT            MEANING
!        ---            -------

!         0        MAXIMUM WIND LEVEL
!         1        TROPOPAUSE LEVEL
!         2        PART D
!         3        PART C
!         4        PART B
!         5        PART A
!         6        SURFACE LEVEL
!         7        SIGNIFICANT WIND LEVEL
!         8        SIGNIFICANT TEMPERATURE LEVEL

!        THE BUFR VERTICAL SOUNDING SIGNIFICANCE (BUFR TABLE 008001)
!     HAS THE FOLLOWING FORMAT (WHERE BIT 0 IS THE RIGHTMOST BIT):

!        BIT            MEANING
!        ---            -------

!         1        SIGNIFICANT WIND LEVEL
!         2        SIGNIFICANT TEMPERATURE LEVEL
!         3        MAXIMUM WIND LEVEL
!         4        TROPOPAUSE LEVEL
!         5        STANDARD LEVEL
!         6        SURFACE LEVEL
!    ALL BITS SET  MISSING VALUE

!-----------------------------------------------------------------------


      USE YOMCMBDY , ONLY : NTMWLBP  ,NTMWLOC  ,NTTROBP  ,NTTROOC  ,
     &            NTDPABP  ,NTDPAOC  ,NTCPABP  ,NTCPAOC  ,NTBPABP  ,
     &            NTBPAOC  ,NTAPABP  ,NTAPAOC  ,NTSURBP  ,NTSUROC  ,
     &            NTSWLBP  ,NTSWLOC  ,NTSTLBP  ,NTSTLOC  ,NPMWLBP  ,
     &            NPMWLOC  ,NPTROBP  ,NPTROOC  ,NPDPABP  ,NPDPAOC  ,
     &            NPCPABP  ,NPCPAOC  ,NPBPABP  ,NPBPAOC  ,NPAPABP  ,
     &            NPAPAOC  ,NPSURBP  ,NPSUROC  ,NPSWLBP  ,NPSWLOC  ,
     &            NPSTLBP  ,NPSTLOC
      USE YOMNUMC  , ONLY : NBITS    ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,EPSMAC

#include "implic.h"
      CHARACTER*(*)
     & CDTYPE

!-----------------------------------------------------------------------

#include "stmfun.h"

!        1.             CONSTRUCT VERTICAL SOUNDING SIGNIFICANCE
!                       ----------------------------------------


!*          1.1         MISSING VALUE

      IF(KINDLEV.EQ.0) THEN
        KVSS=NBITS ( 7)

!*          1.2         EXTRACT INDIVIDUAL BITS FROM CMA LEVEL INDICATOR

      ELSE
        IMAXW  = 0
        ITROP  = 0
        IPARTD = 0
        IPARTC = 0
        IPARTB = 0
        IPARTA = 0
        ISURF  = 0
        ISIGW  = 0
        ISIGT  = 0
        IF(CDTYPE.EQ.'TEMP')        THEN
          IMAXW  = IBITS(KINDLEV,NTMWLBP,NTMWLOC)
          ITROP  = IBITS(KINDLEV,NTTROBP,NTTROOC)
          IPARTD = IBITS(KINDLEV,NTDPABP,NTDPAOC)
          IPARTC = IBITS(KINDLEV,NTCPABP,NTCPAOC)
          IPARTB = IBITS(KINDLEV,NTBPABP,NTBPAOC)
          IPARTA = IBITS(KINDLEV,NTAPABP,NTAPAOC)
          ISURF  = IBITS(KINDLEV,NTSURBP,NTSUROC)
          ISIGW  = IBITS(KINDLEV,NTSWLBP,NTSWLOC)
          ISIGT  = IBITS(KINDLEV,NTSTLBP,NTSTLOC)
        ELSEIF(CDTYPE.EQ.'PILOT')  THEN
          IMAXW  = IBITS(KINDLEV,NPMWLBP,NPMWLOC)
          ITROP  = IBITS(KINDLEV,NPTROBP,NPTROOC)
          IPARTD = IBITS(KINDLEV,NPDPABP,NPDPAOC)
          IPARTC = IBITS(KINDLEV,NPCPABP,NPCPAOC)
          IPARTB = IBITS(KINDLEV,NPBPABP,NPBPAOC)
          IPARTA = IBITS(KINDLEV,NPAPABP,NPAPAOC)
          ISURF  = IBITS(KINDLEV,NPSURBP,NPSUROC)
          ISIGW  = IBITS(KINDLEV,NPSWLBP,NPSWLOC)
          ISIGT  = IBITS(KINDLEV,NPSTLBP,NPSTLOC)
        ENDIF

!*          1.3         STANDARD LEVEL IF PART A OR PART C IS SET

        IF(IPARTA.EQ.1.OR.
     &   IPARTC.EQ.1    ) THEN
          ISTDL=1
        ELSE
          ISTDL=0
        ENDIF

!*          1.4         CONSTRUCT BUFR VERTICAL SOUNDING SIGNIFICANCE
        KVSS = 0
        KVSS = INSERT(KVSS,ISIGW,1)
        KVSS = INSERT(KVSS,ISIGT,2)
        KVSS = INSERT(KVSS,IMAXW,3)
        KVSS = INSERT(KVSS,ITROP,4)
        KVSS = INSERT(KVSS,ISTDL,5)
        KVSS = INSERT(KVSS,ISURF,6)
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE VERTSIG
