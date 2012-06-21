SUBROUTINE RETCMA(KREPORT,PREPORT,KREPLEN,KCMREPR)

!**** SUBROUTINE RETCMA - CMA REPORT RETRIEVAL

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        RETRIEVAL OF CMA REPORT(S)

!**   INTERFACE
!     ---------

!        CALL RETCMA(KREPORT,PREPORT,KREPLEN)
!     WHERE:
!           KREPORT= CMA REPORT
!           PREPORT= CMA REPORT
!           KREPLEN= CMA REPORT LEN.

!        RETREV IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        RETRIEVAL OF CMA REPORT(S) FOR REQUESTED OBS./CODE TYPE,
!     AREA OR OBSERVATION NUMBER. BEFORE CALLING THIS ROUTINE ONE
!     HAS TO GET HOLD OF A CMA REPORT.

!     EXTERNALS
!     ---------

!        CMOCTMAP - MAP CMA OBS./CODE TYPES
!        PRTCMA   - PRINT CMA REPORT

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMA   , ONLY : NMXOTP   ,NMXOCT
USE YOMCMHDR , ONLY : NCMONM   ,NCMOTP   ,NCMOCH   ,NCMLAT   ,&
            &NCMLON   ,NCDTBP   ,NCDTOC
USE YOMNUMC  , ONLY : RADIANS  ,RDEGREE  ,RTT      ,R2ES     ,&
            &R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,&
            &RTICE    ,EPSMAC
USE COMDIA   , ONLY : RDINLAT  ,RDISLAT  ,RDIWLON  ,RDIELON  ,&
            &NOCTRQ   ,NOBNUM
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KREPLEN

REAL_B ::PREPORT(KREPLEN)

!-----------------------------------------------------------------------

INTEGER_M ::KREPORT(KREPLEN),KCMREPR(NMXOCT,NMXOTP)


!     LOCAL INTEGER SCALARS
INTEGER_M :: ICDSQNO, ICDTYP, IOBNUM, IOBTYP, IOTSQNO, KBP, KVAL, KVAR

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



!-----------------------------------------------------------------------

#include "stmfun.h"

!*       1.        PRESET
!                  ------

!*
!-----------------------------------------------------------------------

!        2.        CMA RETREIVAL
!                  -------------

IOBNUM = KREPORT(NCMONM)
IOBTYP = KREPORT(NCMOTP)
!     ICDTYP = IBITS(KREPORT(NCMOCH),NCDTBP,NBITS (NCDTOC))
ICDTYP = IBITS(KREPORT(NCMOCH),NCDTBP,       NCDTOC )
ZLAT   = PREPORT(NCMLAT) * RDEGREE
ZLON   = PREPORT(NCMLON) * RDEGREE

!*          2.0    CHECK REQUEST ON OBS. NO.

IF(NOBNUM == IOBNUM)                          GO TO 230

!*          2.1    CHECK REQUEST ON OBS./CODE TYPE


!*          2.1.1  CHECK IF ANY OBS./CODE TYPE

IF(NOCTRQ ==    999)                          GO TO 220

!*          2.1.2  CHECK IF OBS. TYPE

IOBTYP = KREPORT(NCMOTP)
IF(NOCTRQ == IOBTYP)                          GO TO 220

!*          2.1.3  CHECK IF OBS. TYPE

IF(NOCTRQ /= ICDTYP)                          GO TO 240

!*          2.2    CHECK REQUEST ON AREA

220 CONTINUE
IF(ZLAT    < RDISLAT)                        GO TO 240
IF(ZLAT    > RDINLAT)                        GO TO 240
IF(RDIWLON < RDIELON)         THEN
  IF(ZLON < RDIWLON.OR.ZLON > RDIELON)     GO TO 240
ELSE
  IF(ZLON < RDIWLON.AND.ZLON > RDIELON)    GO TO 240
ENDIF

!*          2.3    POSITIVE CHECK

230 CONTINUE
CALL CMOCTMAP('CODETOSQ',NOUT,IOBTYP,ICDTYP,IOTSQNO,ICDSQNO)
KCMREPR(ICDSQNO,IOTSQNO) = KCMREPR(ICDSQNO,IOTSQNO) + 1

!*          2.3.1  PRINT IT

CALL PRTCMA(PREPORT,KREPORT,KREPLEN)

!*          2.4    EXIT

240 CONTINUE
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

RETURN
END SUBROUTINE RETCMA
