SUBROUTINE GPPWCTL(KPROMA,KSTART,KPROF,KFLEV,PWCH,PQ,PRXP,PQ5,PRXP5)

!**** *GPPWCTL* - Computes half level PWC.

!     Purpose.
!     --------
!           Computes half level PWC, tangent linear.

!**   Interface.
!     ----------
!        *CALL* *GPPWCTL(KPROMA,KSTART,KPROF,KFLEV,PWCH,PQ,PRXP
!                                              ,PQ5,PRXP5)

!        Explicit arguments :
!        --------------------
!        KPROMA                      - HORIZ. DIMENSIONING
!        KSTART                      - START OF WORK
!        KPROF                       - DEPTH OF WORK
!        KFLEV                       - NUMBER OF LEVELS
!        PWCH(KPROMA,0:KFLEV)        - HALF LEVEL PWC             (OUTPUT)
!        PQ  (KPROMA,KFLEV)          - HUMIDITY                   (INPUT)
!        PRXP(KPROMA,0:KFLEV,NPPM)  - HALF,FULL AND LN HALF LEVEL
!                                     PRESSURES (SEE PPINIT)   (INPUT)
!        PQ5 (KPROMA,KFLEV)         - HUMIDITY                   (INPUT-T)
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
DO JL=KSTART,KPROF
  PWCH(JL,0)=_ZERO_
ENDDO
DO JLEV=1,KFLEV
  DO JL=KSTART,KPROF
    ZDELP5=PRXP5(JL,JLEV,1)-PRXP5(JL,JLEV-1,1)
    ZDELP=PRXP(JL,JLEV,1)-PRXP(JL,JLEV-1,1)
    PWCH(JL,JLEV)=PWCH(JL,JLEV-1)&
     &+ ( PQ5(JL,JLEV)*ZDELP &
     &+PQ(JL,JLEV)*ZDELP5 )*ZRGI
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPPWCTL
