SUBROUTINE CTVTOT(KSTART,KPROF,PT,PQ,PL,PI)

!**** *CTVTOT* - Computes T from 'TV' (TV defined as RT/Rd)

!     Purpose.
!     --------
!           COMPUTES T FROM 'TV'

!**   Interface.
!     ----------
!        *CALL* *CTVTOT(...)

!        Explicit arguments :
!        --------------------
!                              PT(NPROMA,NFLEVG)    - output: T
!                                                  - input: TV
!                              PQ(NPROMA,NFLEVG)    - Q

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Clive Temperton  *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-05-16
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCST   , ONLY : RD


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KSTART



REAL_B :: PT(NPROMA,NFLEVG), PQ(NPROMA,NFLEVG)
REAL_B :: PL(NPROMA,NFLEVG), PI(NPROMA,NFLEVG)

REAL_B :: ZCP(NPROMA,NFLEVG), ZR(NPROMA,NFLEVG), ZKAP(NPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IST, JLEV, JROF

!     ------------------------------------------------------------------
!*       1.    COMPUTES T FROM 'TV'
!              --------------------

IST =KSTART
IEND=KPROF

CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PQ,PI,PL,ZCP,ZR,ZKAP)

DO JLEV = 1, NFLEVG
  DO JROF = IST, IEND
    PT(JROF,JLEV)=RD*PT(JROF,JLEV)/ZR(JROF,JLEV)
  ENDDO
ENDDO
!-----------------------------------------------------------------------
RETURN
END SUBROUTINE CTVTOT
