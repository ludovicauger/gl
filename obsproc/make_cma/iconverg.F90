SUBROUTINE ICONVERG(CDRUN   ,&
                    &KREPORT ,PREPORT ,&
                    &PGLOBCMA,KGLOBCMA,KCMAGLE,&
                    &KCOIN   ,KCOFAIL ,&
                    &KCVLIN  ,KCVLFAIL,&
                    &KCCIN   ,KCCFAIL          )

!**** SUBROUTINE ICONVERG - PREPARATION FOR CMA CONVERGENCE TEST

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        PREPARATION FOR CMA CONVERGENCE TEST

!**   INTERFACE
!     ---------

!        CALL ICONVERG(CDRUN   ,
!                      KREPORT ,PREPORT ,
!                      PGLOBCMA,KGLOBCMA,KCMAGLE,
!                      KCOIN   ,KCOFAIL ,
!                      KCVLIN  ,KCVLFAIL,
!                      KCCIN   ,KCCFAIL          )
!     WHERE:
!           CDRUN    = RUN TYPE
!           KREPORT  = CMA REPORT
!           PREPORT  = CMA REPORT
!           PGLOBCMA = GLOBAL CMA OBS. ARRAY
!           KGLOBCMA = GLOBAL CMA OBS. ARRAY
!           KCMAGLE  = LEN. OF GLOBAL CMA ARRAY
!           KCOIN    =
!           KCOFAIL  =
!           KCVLIN   =
!           KCVLFAIL =
!           KCCIN    =
!           KCCFAIL  =

!        ICONVERG IS CALLED BY SUBROUTINE TOOLS

!     METHOD
!     ------

!        RETRIEVAL OF CMA REPORT(S) FOR REQUESTED OBS./CODE TYPE,
!     AREA OR OBSERVATION NUMBER. BEFORE CALLING THIS ROUTINE ONE
!     HAS TO GET HOLD OF A CMA REPORT.

!     EXTERNALS
!     ---------

!        CMOCTMAP - MAP CMA OBS./CODE TYPES
!        GETICMAR - GET CMA REPORT
!        CONVERG  - CONVERGENCE TEST

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXUPD   ,NMXOTP   ,&
            &NMXTOCH  ,NMXCRL
USE YOMGLP   , ONLY : NOCMA
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC
USE YOMVNMB  , ONLY : NOVARIB
USE YOMLVLY  , ONLY : NMXSTLV


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCMAGLE

CHARACTER*(*)CDRUN

!-----------------------------------------------------------------------

REAL_B ::PREPORT (NMXCRL  ),PGLOBCMA(NMXGRCML)


!-----------------------------------------------------------------------

INTEGER_M ::&
 &KREPORT (NMXCRL                  )&

 &,KGLOBCMA(NMXGICML                )&

 &,KCOIN   (NMXUPD  ,NMXOTP         )&
 &,KCOFAIL (NMXUPD  ,NMXOTP         )&
 &,KCVLIN  (NMXUPD  ,NMXOTP  ,NOVARIB,NMXSTLV)&
 &,KCVLFAIL(NMXUPD  ,NMXOTP  ,NOVARIB,NMXSTLV)&
 &,KCCIN   (NMXUPD  ,                 NMXTOCH)  &
 &,KCCFAIL (NMXUPD  ,                 NMXTOCH)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IIGLCMAP, IREPLEN, ISLOT, JCH, JLV, JOT,&
             &JSLOT, JUP, JVA, KBP, KVAL, KVAR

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

DO JUP = 1 , NMXUPD
  DO JOT = 1 , NMXOTP
    KCOIN   (JUP,JOT        ) = 0
    KCOFAIL (JUP,JOT        ) = 0
    DO JVA = 1 , NOVARIB
      DO JLV = 1 , NMXSTLV
        KCVLIN  (JUP,JOT,JVA,JLV) = 0
        KCVLFAIL(JUP,JOT,JVA,JLV) = 0
      ENDDO
    ENDDO
  ENDDO
ENDDO

DO JUP = 1 , NMXUPD
  DO JCH = 1 , NMXTOCH
    KCCIN   (JUP,        JCH) = 0
    KCCFAIL (JUP,        JCH) = 0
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

  IF(LLEND)                                    GO TO 250

!*          2.3         CONVERGENCE TEST

  CALL CONVERG(KREPORT,PREPORT ,&
   &KCOIN  ,KCOFAIL ,&
   &KCVLIN ,KCVLFAIL,&
   &KCCIN  ,KCCFAIL  )

!*          2.4         GO FOR NEXT REPORT ON THE FILE

  GO TO 220

!*          2.5         EXIT

  250 CONTINUE

!*          2.6         CLOSE SLOT LOOP

ENDDO
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

RETURN
END SUBROUTINE ICONVERG
