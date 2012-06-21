SUBROUTINE GPRCPTL(KPROMA,KSTART,KPROF,KFLEV,PQ,PQI,PQL,PCP,PR,PKAP,PCP5,PR5)

!**** *GPRCPTL* - Computes Cp, R and R/Cp from Q, tangent linear

!     Purpose.
!     --------
!           COMPUTES CP AND R  AND R/CP FROM Q

!**   Interface.
!     ----------
!        *CALL* *GPRCPTL(...)*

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

!        INPUT (trajectory):
!          PCP5(KPROMA,KFLEV)   - CP (trajectory)
!          PR5(KPROMA,KFLEV)    - R (trajectory)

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
!        J.N Thepaut: 92-04-08 . loop indexes (IO scheme)
!        E.Bazile : 94-05-19 : Liquid Water and Ice.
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

! * INPUT (trajectory):
REAL_B,INTENT(IN) :: PCP5(KPROMA,KFLEV)
REAL_B,INTENT(IN) :: PR5(KPROMA,KFLEV)

!     ------------------------------------------------------------------

! * LOCAL:
INTEGER_M :: JLEV, JLON
REAL_B :: ZPCP_R5,ZPCP_R2

!     ------------------------------------------------------------------

!*       1.    COMPUTES R AND CP AND KAPPA.
!              ----------------------------

DO JLEV=1,KFLEV
  IF (YL%LACTIVE.AND.YI%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) = -RD*(PQ(JLON,JLEV)+PQL(JLON,JLEV)+PQI(JLON,JLEV)) &
                &   +  RV*PQ(JLON,JLEV)
      PCP(JLON,JLEV)=-RCPD*(PQ(JLON,JLEV)+PQL(JLON,JLEV)+PQI(JLON,JLEV)) &
                &    +RCPV*PQ(JLON,JLEV)+RCW*PQL(JLON,JLEV)+RCS*PQI(JLON,JLEV)
      ZPCP_R5=_ONE_/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
!     PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP5(JLON,JLEV)&
!      &- (PR5(JLON,JLEV)/PCP5(JLON,JLEV)**2)*PCP(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)*ZPCP_R5 &
                & -PR5(JLON,JLEV)*ZPCP_R2*PCP(JLON,JLEV)
    ENDDO
  ELSEIF(YL%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) = -RD*(PQ(JLON,JLEV)+PQL(JLON,JLEV)) &
                &   +  RV*PQ(JLON,JLEV)
      PCP(JLON,JLEV)=-RCPD*(PQ(JLON,JLEV)+PQL(JLON,JLEV)) &
                &    +RCPV*PQ(JLON,JLEV)+RCW*PQL(JLON,JLEV)
      ZPCP_R5=_ONE_/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
!     PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP5(JLON,JLEV)&
!      &- (PR5(JLON,JLEV)/PCP5(JLON,JLEV)**2)*PCP(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)*ZPCP_R5 &
                & -PR5(JLON,JLEV)*ZPCP_R2*PCP(JLON,JLEV)
    ENDDO
  ELSEIF(YI%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) = -RD*(PQ(JLON,JLEV)+PQI(JLON,JLEV)) &
                &   +  RV*PQ(JLON,JLEV)
      PCP(JLON,JLEV)=-RCPD*(PQ(JLON,JLEV)+PQI(JLON,JLEV)) &
                &    +RCPV*PQ(JLON,JLEV)+RCS*PQI(JLON,JLEV)
      ZPCP_R5=_ONE_/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
!     PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP5(JLON,JLEV)&
!      &- (PR5(JLON,JLEV)/PCP5(JLON,JLEV)**2)*PCP(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)*ZPCP_R5 &
                & -PR5(JLON,JLEV)*ZPCP_R2*PCP(JLON,JLEV)
    ENDDO
  ELSE
    DO JLON=KSTART,KPROF
      PR(JLON,JLEV) = -RD*PQ(JLON,JLEV)+  RV*PQ(JLON,JLEV)
      PCP(JLON,JLEV)=-RCPD*PQ(JLON,JLEV)+RCPV*PQ(JLON,JLEV)
      ZPCP_R5=_ONE_/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
!     PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP5(JLON,JLEV)&
!      &- (PR5(JLON,JLEV)/PCP5(JLON,JLEV)**2)*PCP(JLON,JLEV)
      PKAP(JLON,JLEV)=PR(JLON,JLEV)*ZPCP_R5 &
                & -PR5(JLON,JLEV)*ZPCP_R2*PCP(JLON,JLEV)
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPRCPTL


