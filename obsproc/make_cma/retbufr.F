      SUBROUTINE RETBUFR(KSTATRT,KEND,
     &                   KBUREPR,KBUFREP,PBUFREP,KBUFLEN,
     &                   KOBTYP,KSTTYP,KREPUQN,
     &                   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
     &                   KTDLST,KTDLEN,KTDEXP,KTDEXL,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)

!**** SUBROUTINE RETBUFR - BUFR REPORT RETRIEVAL

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        RETRIEVAL OF BUFR REPORT(S)

!**   INTERFACE
!     ---------

!        CALL RETBUFR(KSTATRT,KEND,
!                     KBUREPR,KBUFREP,PBUFREP,KBUFLEN,
!                     KOBTYP,KSTTYP,KREPUQN,
!                     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
!                     KTDLST,KTDLEN,KTDEXP,KTDEXL,
!                     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)
!     WHERE:
!            KSTART  = START OF BUFR REPORT LOOP
!            KEND    = END OF BUFR REPORT LOOP
!            KBUREPR = ACCUMULATION ARRAY
!            KBUFREP = UNEXPANDED BUFR REPORT(S)
!            KBUFLEN = LEN. OF BUFR REPORT(S)
!            KOBTYP  = BUFR OBS. TYPE
!            KSTTYP  = BUFR SUBTYPE
!            KSUP    = BUFR SUP. ARRAY
!            KSEC0   = BUFR SECTION 0
!            KSEC1   = BUFR SECTION 1
!            KSEC2   = BUFR SECTION 2
!            KSEC3   = BUFR SECTION 3
!            KSEC4   = BUFR SECTION 4
!            KKEY    = BUFR KEY
!            KTDLST  = NON EXPANDED DESCRIPTORS
!            KTDLEN  = LEN. OF KTDLST
!            KTDEXP  = EXPANDED DESCRIPTORS
!            KTDEXL  = LEN. OF KTDEXP
!            PVALUES = EXPANDED VALUES
!            CDNAMES = EXPANDED NAMES
!            CDUNITS = EXPANDED UNITS
!            CDVALS  =
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2

!        RETBUFR IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        RETRIEVAL OF BUFR REPORT(S) FOR REQUESTED OBS./CODE TYPE AND
!     AREA. BEFORE CALLING THIS ROUTINE ONE HAS TO GET HOLD OF A BUFR
!     REPORT.

!     EXTERNALS
!     ---------

!        BUS012  - BUFR SECTIONS 0,1,2 AND SUPPLEMENTATY ARRAY
!        EXPBUFR - EXPAND BUFR
!        ENDRUN  - ABORT
!        BUOCTMAP- MAP OBS./CODE TYPE
!        PRTBUFR - PRINT BUFR REPORT

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NBLATPOS ,NBLONPOS ,
     &            NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,NPSEC3   ,
     &            NPSEC4   ,NPKEY    ,NPELEM
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE COMDIA   , ONLY : RDINLAT  ,RDISLAT  ,RDIWLON  ,RDIELON  ,
     &            NOCTRQ
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDNAMES(NPELEM     )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS(NPELEM     )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS (KDIM1,KDIM2)


!-----------------------------------------------------------------------

      REAL
     & PVALUES(KDIM1,KDIM2)  ,  PBUFREP(KBUFLEN)

!-----------------------------------------------------------------------

      INTEGER
     & KBUFREP(KBUFLEN)

     & ,KSUP   (NPSUP )   ,   KSEC0  (NPSEC0)    ,    KSEC1 (NPSEC1)
     & ,KSEC2  (NPSEC2)   ,   KSEC3  (NPSEC3)    ,    KSEC4 (NPSEC4)
     & ,KKEY   (NPKEY )

     & ,KTDLST (NPELEM)   ,   KTDEXP (NPELEM)

     & ,KBUREPR(NMXBST,NMXBOT)

#include "stmfun.h"

!        1.       PRE-HANDLE BUFR
!                 ---------------


!*          1.1          GET A FEW RETREIVAL PARAMETERS

      IOBTYP   = KOBTYP
      ISTTYP   = KSTTYP
      CALL BUOCTMAP(NOUT,
     &              'CODETOSQ',IOBTYP,ISTTYP,IOBSQNO,ISTSQNO)
      ILAT   = NBLATPOS(ISTSQNO,IOBSQNO)
      ILON   = NBLONPOS(ISTSQNO,IOBSQNO)

!*          1.2          CHECK REQUEST ON OBS./CODE TYPE

      IF(NOCTRQ.EQ.   999)                              GO TO 2
      IF(NOCTRQ.EQ.IOBTYP)                              GO TO 2
      IF(NOCTRQ.NE.ISTTYP)                              GO TO 3
!*
!-----------------------------------------------------------------------


!        2.             EXPAND TO FIND OUT ADDITIONAL RETREIVAL
!                       ---------------------------------------
!                       PARAMETERS AND PRINT
!                       --------------------

 2    CONTINUE

!*          2.1          PRESET


!*          2.2          LOOP OVER REPORTS

      DO JR  =  KSTATRT ,  KEND

!*          2.3          GET POSITION

        ZLAT = PVALUES(ILAT,JR)
        ZLON = PVALUES(ILON,JR)

!*          2.4    CHECK REQUEST ON AREA

        IF(ZLAT   .LT.RDISLAT)                            GO TO 260
        IF(ZLAT   .GT.RDINLAT)                            GO TO 260
        IF(RDIWLON.LT.RDIELON)         THEN
          IF(ZLON.LT.RDIWLON. OR.ZLON.GT.RDIELON)        GO TO 260
        ELSE
          IF(ZLON.LT.RDIWLON.AND.ZLON.GT.RDIELON)        GO TO 260
        ENDIF

!*          2.5    POSITIVE CHECK PRINT IT

        KBUREPR(ISTSQNO,IOBSQNO) = KBUREPR(ISTSQNO,IOBSQNO) + 1
        IFIRST = JR
        ILAST  = JR
        CALL PRTBUFR(IFIRST,ILAST,
     &   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &   KTDLST,KTDLEN,KTDEXP,KTDEXL,
     &   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)

!*          2.6    CLOSE THE LOOP

  260   continue
      ENDDO
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

 3    CONTINUE
      RETURN
      END SUBROUTINE RETBUFR
