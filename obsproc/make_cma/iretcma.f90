SUBROUTINE IRETCMA(CDRUN   ,&
                   &KREPORT ,PREPORT ,&
                   &KCMPROR ,KCMREPR ,&
                   &PGLOBCMA,KGLOBCMA,KCMAGLE)

!**** SUBROUTINE IRETCMA - PREPARATION OF CMA REPORT RETRIEVAL

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        PREPARATION OF RETRIEVAL OF CMA REPORT(S)

!**   INTERFACE
!     ---------

!        CALL IRETCMA(CDRUN   ,
!                     KREPORT ,PREPORT ,
!                     KCMPROR ,KCMREPR ,
!                     PGLOBCMA,KGLOBCMA,KCMAGLE)
!     WHERE:
!           CDRUN    = RUN TYPE
!           KREPORT  = CMA REPORT
!           PREPORT  = CMA REPORT
!           PGLOBCMA = GLOBAL CMA OBS. ARRAY
!           KGLOBCMA = GLOBAL CMA OBS. ARRAY
!           KCMAGLE  = LEN. OF GLOBAL CMA ARRAY

!        IRETREV IS CALLED BY SUBROUTINE TOOLS, SCANBUFR

!     METHOD
!     ------

!        RETRIEVAL OF CMA REPORT(S) FOR REQUESTED OBS./CODE TYPE,
!     AREA OR OBSERVATION NUMBER. BEFORE CALLING THIS ROUTINE ONE
!     HAS TO GET HOLD OF A CMA REPORT.

!     EXTERNALS
!     ---------

!        CMOCTMAP - MAP CMA OBS./CODE TYPES
!        GETICMAR - GET CMA REPORT
!        RETCMA   - RETREIVE CMA REPORT
!        PRTCMA   - PRINT CMA REPORT

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXOTP   ,NMXOCT   ,NMXCRL
USE YOMGLP   , ONLY : NOCMA
USE YOMCMHDR , ONLY : NCMRLN   ,NCMOTP   ,NCMOCH   ,NCDTBP   ,NCDTOC
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCMAGLE

CHARACTER*(*)CDRUN

!-----------------------------------------------------------------------

REAL_B ::PREPORT (NMXCRL  ),PGLOBCMA(NMXGRCML)


!-----------------------------------------------------------------------

INTEGER_M ::&
 &KREPORT (NMXCRL       )&

 &,KCMPROR (NMXOCT,NMXOTP)   ,   KCMREPR(NMXOCT,NMXOTP)&

 &,KGLOBCMA(NMXGICML     )

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICDSQNO, ICDTYP, IIGLCMAP, IOBTYP, IOTSQNO,&
             &IREPLEN, ISLOT, JCT, JOT, JSLOT, KBP, KVAL, &
             &KVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLEND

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



!-----------------------------------------------------------------------

#include "stmfun.h"

!        1.             PRE-HANDLE CMA
!                       --------------


!*          1.1         PRE SET ACCUMULATION ARRAYS

DO JOT = 1 , NMXOTP
  DO JCT = 1 , NMXOCT
    KCMPROR(JCT,JOT) = 0
    KCMREPR(JCT,JOT) = 0
  ENDDO
ENDDO

!*          1.2         PRE-SET POSITIONS OF GLOBAL CMA

IIGLCMAP= 0
!*
!-----------------------------------------------------------------------

!        2.             READ CMA REPORT IN
!                       ------------------


!*          2.0         LOOP OVER CMA SLOTS

DO JSLOT = 1 , NOCMA
  ISLOT = JSLOT

!*          2.1         LOOP OVER CMA FILE/MEMORY ARRAY

  LLEND = .FALSE.

!*          2.2         GET CMA REPORT

  220 CONTINUE
  IREPLEN = NMXCRL
  CALL GETICMAR(ISLOT   ,&
   &PREPORT ,KREPORT ,IREPLEN ,&
   &PGLOBCMA,KGLOBCMA,IIGLCMAP,KCMAGLE,&
   &LLEND                              )  

!*          2.2.1       CHECK IF END OF FILE/ARRAY

  IF(LLEND)                                    GO TO 270

!*          2.3         GET CMA OBS./CODE TYPE

  IOBTYP = KREPORT(NCMOTP)
  ICDTYP = IBITS(KREPORT(NCMOCH),NCDTBP,       NCDTOC )

!*          2.4         ACCOUNT FOR PROCESSED REPORTS

  CALL CMOCTMAP('CODETOSQ',NOUT,IOBTYP,ICDTYP,IOTSQNO,ICDSQNO)
  KCMPROR(ICDSQNO,IOTSQNO) = KCMPROR(ICDSQNO,IOTSQNO) + 1

!*          2.5         RETREIVE IT

  IREPLEN = KREPORT(NCMRLN )
  CALL RETCMA(KREPORT,PREPORT,IREPLEN,KCMREPR)

!*          2.6         GO FOR NEXT REPORT ON THE FILE

  GO TO 220

!*          2.7         EXIT

  270 continue
ENDDO
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

RETURN
END SUBROUTINE IRETCMA
