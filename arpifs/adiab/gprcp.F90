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
!
!        INPUT:
!          KPROMA               - dimensioning.
!          KSTART               - start of work.
!          KPROF                - depth of work.
!          KFLEV                - number of layers.
!          PQ(KPROMA,KFLEV)     - specific humidity.
!          PQI(KPROMA,KFLEV)    - ice.
!          PQL(KPROMA,KFLEV)    - liquid water.
!
!        OUTPUT:
!          PCP(KPROMA,KFLEV)    - CP
!          PR(KPROMA,KFLEV)     - R
!          PKAP(KPROMA,KFLEV)   - KAPPA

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
USE YOM_YGFL , ONLY : YL, YI

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN) :: KPROMA
INTEGER_M,INTENT(IN) :: KSTART
INTEGER_M,INTENT(IN) :: KPROF
INTEGER_M,INTENT(IN) :: KFLEV
REAL_B,INTENT(IN)    :: PQ(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PQI(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PQL(KPROMA,KFLEV)

! * OUTPUT:
REAL_B,INTENT(OUT) :: PCP(KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PR(KPROMA,KFLEV)
REAL_B,INTENT(OUT) :: PKAP(KPROMA,KFLEV)

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JLON

!     ------------------------------------------------------------------

!*       1.    COMPUTES R AND CP AND KAPPA.
!              ----------------------------

DO JLEV=1,KFLEV
  IF (YL%LACTIVE.AND.YI%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) =RD*(_ONE_-PQ(JLON,JLEV)-PQL(JLON,JLEV)-PQI(JLON,JLEV))&
                  & +RV*PQ(JLON,JLEV)
      PCP(JLON,JLEV)=RCPD*(_ONE_-PQ(JLON,JLEV)-PQL(JLON,JLEV)-PQI(JLON,JLEV))&
                  & +RCPV*PQ(JLON,JLEV) + RCW*PQL(JLON,JLEV) &
                  & +RCS*PQI(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP(JLON,JLEV)
    ENDDO
  ELSEIF(YL%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) =RD*(_ONE_-PQ(JLON,JLEV)-PQL(JLON,JLEV))&
                  & +RV*PQ(JLON,JLEV)
      PCP(JLON,JLEV)=RCPD*(_ONE_-PQ(JLON,JLEV)-PQL(JLON,JLEV))&
                  & +RCPV*PQ(JLON,JLEV) + RCW*PQL(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP(JLON,JLEV)
    ENDDO
  ELSEIF(YI%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) =RD*(_ONE_-PQ(JLON,JLEV)-PQI(JLON,JLEV))&
                  &+ RV*PQ(JLON,JLEV)
      PCP(JLON,JLEV)=RCPD*(_ONE_-PQ(JLON,JLEV)-PQI(JLON,JLEV)) &
                  & +RCPV*PQ(JLON,JLEV) + RCS*PQI(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP(JLON,JLEV)
    ENDDO
  ELSE
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) =  RD*(_ONE_-PQ(JLON,JLEV))+ RV*PQ(JLON,JLEV)
      PCP(JLON,JLEV)=RCPD*(_ONE_-PQ(JLON,JLEV))+RCPV*PQ(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP(JLON,JLEV)
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPRCP
