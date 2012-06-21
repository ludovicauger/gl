SUBROUTINE RETBUFR(KSTATRT,KEND,&
                   &KBUREPR,KBUFREP,PBUFREP,KBUFLEN,&
                   &KOBTYP,KSTTYP,KREPUQN,&
                   &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, &
                   &KTDLST,KTDLEN,KTDEXP,KTDEXL,&
                   &PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)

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


#include "tsmbkind.h"

USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NBLATPOS ,NBLONPOS ,&
            &NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,NPSEC3   ,&
            &NPSEC4   ,NPKEY    ,NPELEM
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE COMDIA   , ONLY : RDINLAT  ,RDISLAT  ,RDIWLON  ,RDIELON  ,NOCTRQ
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBUFLEN
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KEND
INTEGER_M :: KOBTYP
INTEGER_M :: KREPUQN
INTEGER_M :: KSTATRT
INTEGER_M :: KSTTYP
INTEGER_M :: KTDEXL
INTEGER_M :: KTDLEN

CHARACTER*(*)CDNAMES(NPELEM     )

!-----------------------------------------------------------------------

CHARACTER*(*)CDUNITS(NPELEM     )

!-----------------------------------------------------------------------

CHARACTER*(*)CDVALS (KDIM1,KDIM2)


!-----------------------------------------------------------------------

REAL_B ::PVALUES(KDIM1,KDIM2)  ,  PBUFREP(KBUFLEN)

!-----------------------------------------------------------------------

INTEGER_M ::&
 &KBUFREP(KBUFLEN)&

 &,KSUP   (NPSUP )   ,   KSEC0  (NPSEC0)    ,    KSEC1 (NPSEC1)&
 &,KSEC2  (NPSEC2)   ,   KSEC3  (NPSEC3)    ,    KSEC4 (NPSEC4)&
 &,KKEY   (NPKEY )&

 &,KTDLST (NPELEM)   ,   KTDEXP (NPELEM)&

 &,KBUREPR(NMXBST,NMXBOT)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFIRST, ILAST, ILAT, ILON, IOBSQNO, IOBTYP,&
             &ISTSQNO, ISTTYP, JR, KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG, ZLAT, ZLON

!     LOCAL INTEGER FUNCTIONS
INTEGER_M :: ICN2FL
INTEGER_M :: INSERT


!     LOCAL REAL FUNCTIONS
REAL_B :: FOEALFA
REAL_B :: FOEEWM
REAL_B :: UCOM
REAL_B :: VCOM



#include "stmfun.h"

!        1.       PRE-HANDLE BUFR
!                 ---------------


!*          1.1          GET A FEW RETREIVAL PARAMETERS

IOBTYP   = KOBTYP
ISTTYP   = KSTTYP
CALL BUOCTMAP(NOUT,'CODETOSQ',IOBTYP,ISTTYP,IOBSQNO,ISTSQNO)
ILAT   = NBLATPOS(ISTSQNO,IOBSQNO)
ILON   = NBLONPOS(ISTSQNO,IOBSQNO)

!*          1.2          CHECK REQUEST ON OBS./CODE TYPE

IF(NOCTRQ ==    999)                              GO TO 2
IF(NOCTRQ == IOBTYP)                              GO TO 2
IF(NOCTRQ /= ISTTYP)                              GO TO 3
!*
!-----------------------------------------------------------------------


!        2.             EXPAND TO FIND OUT ADDITIONAL RETREIVAL
!                       ---------------------------------------
!                       PARAMETERS AND PRINT
!                       --------------------

2 CONTINUE

!*          2.1          PRESET


!*          2.2          LOOP OVER REPORTS

DO JR  =  KSTATRT ,  KEND

!*          2.3          GET POSITION

  ZLAT = PVALUES(ILAT,JR)
  ZLON = PVALUES(ILON,JR)

!*          2.4    CHECK REQUEST ON AREA

  IF(ZLAT    < RDISLAT)                            GO TO 260
  IF(ZLAT    > RDINLAT)                            GO TO 260
  IF(RDIWLON < RDIELON)         THEN
    IF(ZLON < RDIWLON.OR.ZLON > RDIELON)        GO TO 260
  ELSE
    IF(ZLON < RDIWLON.AND.ZLON > RDIELON)        GO TO 260
  ENDIF

!*          2.5    POSITIVE CHECK PRINT IT

  KBUREPR(ISTSQNO,IOBSQNO) = KBUREPR(ISTSQNO,IOBSQNO) + 1
  IFIRST = JR
  ILAST  = JR
  CALL PRTBUFR(IFIRST,ILAST,&
   &KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,&
   &KTDLST,KTDLEN,KTDEXP,KTDEXL,&
   &PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)

!*          2.6    CLOSE THE LOOP

  260 continue
ENDDO
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

3 CONTINUE
RETURN
END SUBROUTINE RETBUFR
