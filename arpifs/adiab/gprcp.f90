SUBROUTINE GPRCP(KPROMA,KSTART,KPROF,KFLEV,PQ,PQI,PQL,PCP,PR,PKAP)

!**** *GPRCP* - Computes Cp, R and R/Cp from Q

!     Purpose.
!     --------
!           COMPUTES CP AND R  AND R/CP FROM Q

!**   Interface.
!     ----------
!        *CALL* *GPRCP(...)

!        Explicit arguments :
!        --------------------
!                              KPROMA    dimensioning
!                              KSTART    start of work
!                              KPROF     depth of work
!                              PQ(KPROMA,KFLEV)    - Q
!                              PQI(KPROMA,KFLEV)   - QICE
!                              PQL(KPROMA,KFLEV)   - QLIQUID
!                              PCP(KPROMA,KFLEV)    - CP
!                              PR(KPROMA,KFLEV)     - R
!                              PKAP(KPROMA,KFLEV)   - KAPPA

!        Implicit arguments :  Physical constants from YOMCST
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-04
!        Modified by E.Bazile 94-05-13 (Liquid Water and Ice)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RD       ,RV       ,RCPD     ,RCPV     ,RCW      ,RCS
USE YOMDIM   , ONLY : LGPL     ,LGPI     ,LSPL     ,LSPI


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART


REAL_B :: PQ(KPROMA,KFLEV),PR(KPROMA,KFLEV),PCP(KPROMA,KFLEV)
REAL_B :: PQI(KPROMA,KFLEV),PQL(KPROMA,KFLEV)
REAL_B :: PKAP(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON

!     ------------------------------------------------------------------

!*       1.    COMPUTES R AND CP AND KAPPA.
!              ----------------------------

DO JLEV=1,KFLEV
  DO JLON=KSTART,KPROF
    PR(JLON,JLEV) =  RD*(_ONE_-PQ(JLON,JLEV))+ RV*PQ(JLON,JLEV)
    PCP(JLON,JLEV)=RCPD*(_ONE_-PQ(JLON,JLEV))+RCPV*PQ(JLON,JLEV)
    IF (LSPL.OR.LGPL) THEN
      PR(JLON,JLEV) =  PR(JLON,JLEV)- RD * PQL(JLON,JLEV)
      PCP(JLON,JLEV)=PCP(JLON,JLEV) - RCPD *&
       &PQL(JLON,JLEV) + RCW*PQL(JLON,JLEV)
    ENDIF
    IF (LSPI.OR.LGPI) THEN
      PR(JLON,JLEV) =  PR(JLON,JLEV)- RD * PQI(JLON,JLEV)
      PCP(JLON,JLEV)=PCP(JLON,JLEV) - RCPD *&
       &PQI(JLON,JLEV) + RCS*PQI(JLON,JLEV)
    ENDIF
    PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP(JLON,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPRCP
