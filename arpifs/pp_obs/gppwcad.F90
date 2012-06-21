SUBROUTINE GPPWCAD(KPROMA,KSTART,KPROF,KFLEV,PWCH,PQ,PRXP,PQ5,PRXP5)

!**** *GPPWCAD* - Computes half level PWC.

!     Purpose.
!     --------
!           Computes half level PWC, adjoint.

!**   Interface.
!     ----------
!        *CALL* *GPPWCAD(KPROMA,KSTART,KPROF,KFLEV,PWCH,PQ,PRXP
!                                              ,PQ5,PRXP5)

!        Explicit arguments :
!        --------------------
!        KPROMA                      - HORIZ. DIMENSIONING        (INPUT-C)
!        KSTART                      - START OF WORK              (INPUT-C)
!        KPROF                       - DEPTH OF WORK              (INPUT-C)
!        KFLEV                       - NUMBER OF LEVELS           (INPUT-C)
!        PWCH(KPROMA,0:KFLEV)        - HALF LEVEL PWC             (OUTPUT)
!        PQ  (KPROMA,KFLEV)          - HUMIDITY                   (INPUT)
!        PRXP(KPROMA,0:KFLEV,NPPM)  - HALF,FULL AND LN HALF LEVEL
!                                     PRESSURES (SEE PPINIT)   (INPUT)
!        PQ5 (KPROMA,KFLEV)          - HUMIDITY                   (INPUT-T)
!        PRXP5(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF LEVEL
!                                     PRESSURES (SEE PPINIT)   (INPUT)

!        Implicit arguments :    None.
!        --------------------

!     Method.
!     -------
!        See documentation.

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Erik Andersson, based on PP-routines by
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-06-08

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPPM
USE YOMCST   , ONLY : RG


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART


REAL_B :: PWCH  (KPROMA,0:KFLEV)
REAL_B :: PQ    (KPROMA,  KFLEV)
REAL_B :: PRXP(KPROMA,0:KFLEV,NPPM)

REAL_B :: PQ5   (KPROMA,  KFLEV)
REAL_B :: PRXP5(KPROMA,0:KFLEV,NPPM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL, JLEV

!     LOCAL REAL SCALARS
REAL_B :: ZDELP, ZDELP5, ZRGI


!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF LEVEL PWC
!              -----------------------

ZRGI=_ONE_/RG
DO JLEV=KFLEV,1,-1
  DO JL=KSTART,KPROF
    ZDELP5=PRXP5(JL,JLEV,1)-PRXP5(JL,JLEV-1,1)

    PQ(JL,JLEV)=PQ(JL,JLEV)+ZRGI*ZDELP5*PWCH(JL,JLEV)
    ZDELP=ZRGI*PQ5(JL,JLEV)*PWCH(JL,JLEV)
    PWCH(JL,JLEV-1)=PWCH(JL,JLEV-1)+PWCH(JL,JLEV)
    PWCH(JL,JLEV)=_ZERO_

    PRXP(JL,JLEV,1)=PRXP(JL,JLEV,1)+ZDELP
    PRXP(JL,JLEV-1,1)=PRXP(JL,JLEV-1,1)-ZDELP
  ENDDO
ENDDO
DO JL=KSTART,KPROF
  PWCH(JL,0)=_ZERO_
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPPWCAD
