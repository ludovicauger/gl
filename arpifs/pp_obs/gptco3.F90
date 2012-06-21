SUBROUTINE GPTCO3(KPROMA,KSTART,KPROF,KFLEV,PDELP,PO3,PDTCO3)

!**** *GPTCO3* - COMPUTES TOTAL COLUMN OZONE

!     Purpose.
!     --------
!           Computes total column ozone.

!**   Interface.
!     ----------
!        *CALL* *GPTCO3(KPROMA,KSTART,KPROF,KFLEV,PDELP,PO3,PDTCO3)

!        Explicit arguments :
!        --------------------
!        KPROMA                     - HORIZ. DIMENSIONING      (INPUT)
!        KSTART                     - START OF WORK            (INPUT)
!        KPROF                      - DEPTH OF WORK            (INPUT)
!        KFLEV                      - NUMBER OF LEVELS         (INPUT)
!        PDELP(KPROMA,0:KFLEV+1)    - PRESSURE ACROSS LAYERS   (INPUT)
!        PO3  (KPROMA,KFLEV)        - OZONE MIXING RATIO       (INPUT)
!        PRXP(KPROMA)               - TOTAL COLUMN OZONE       (OUTPUT)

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
!        Agathe Untch, based on PP-routines by
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-05-22

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,R        ,RMO3


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART


REAL_B :: PDELP  (KPROMA,0:KFLEV+1)
REAL_B :: PO3    (KPROMA,  KFLEV)
REAL_B :: PDTCO3 (KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL, JLEV

!     LOCAL REAL SCALARS
REAL_B :: ZCON, ZRGI


!     ------------------------------------------------------------------

!*       1.    INTEGRATES THE OZONE MIXING RATIO IN THE VERTICAL
!              -------------------------------------------------

ZRGI=_ONE_/RG
DO JL=KSTART,KPROF
  PDTCO3(JL)=_ZERO_
ENDDO
DO JLEV=1,KFLEV
  DO JL=KSTART,KPROF
    PDTCO3(JL)=PDTCO3(JL)+PO3(JL,JLEV)*PDELP(JL,JLEV)
  ENDDO
ENDDO

!        1.1   CHANGE TO DOBSON UNITS (1.e-5 m)


ZCON=ZRGI*R*273.15_JPRB/(RMO3*101325._JPRB)*1.e+8_JPRB
DO JL=KSTART,KPROF
  PDTCO3(JL)=PDTCO3(JL)*ZCON
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPTCO3
