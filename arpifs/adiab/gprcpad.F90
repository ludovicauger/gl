SUBROUTINE GPRCPAD(KPROMA,KSTART,KPROF,KFLEV,PQ,PQI,PQL,PCP,PR,PKAP,PCP5,PR5)

!**** *GPRCPAD* - Computes Cp, R and R/Cp from Q, adjoint

!     Purpose.
!     --------
!           COMPUTES CP AND R  AND R/CP FROM Q

!**   Interface.
!     ----------
!        *CALL* *GPRCPAD(..)*

!        Explicit arguments :
!        --------------------
!
!        INPUT:
!          KPROMA               - dimensioning.
!          KSTART               - start of work.
!          KPROF                - depth of work.
!          KFLEV                - number of layers.

!        INPUT/OUTPUT:
!          PQ(KPROMA,KFLEV)     - specific humidity.
!          PQI(KPROMA,KFLEV)    - ice.
!          PQL(KPROMA,KFLEV)    - liquid water.
!          PCP(KPROMA,KFLEV)    - CP
!          PR(KPROMA,KFLEV)     - R

!        OUTPUT:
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
!        E.BAZILE : 94-05-27 : Liquid Water and Ice
!        J.N Thepaut: 94-09-14 . rewriting.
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

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) :: PQ(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PQI(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PQL(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PCP(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) :: PR(KPROMA,KFLEV)

! * OUTPUT:
REAL_B,INTENT(OUT)   :: PKAP(KPROMA,KFLEV)

! * INPUT (trajectory):
REAL_B,INTENT(IN)    :: PCP5(KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PR5(KPROMA,KFLEV)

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
      ZPCP_R5=_ONE_/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
      PR(JLON,JLEV)=PR(JLON,JLEV)+PKAP(JLON,JLEV)*ZPCP_R5
      PCP(JLON,JLEV)=PCP(JLON,JLEV)-&
       &(PR5(JLON,JLEV)*ZPCP_R2)*PKAP(JLON,JLEV)
      PKAP(JLON,JLEV)=_ZERO_
      PQI(JLON,JLEV)=PQI(JLON,JLEV)+(RCS-RCPD)*PCP(JLON,JLEV)
      PQI(JLON,JLEV)=PQI(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQL(JLON,JLEV)=PQL(JLON,JLEV)+(RCW-RCPD)*PCP(JLON,JLEV)
      PQL(JLON,JLEV)=PQL(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQ(JLON,JLEV) =PQ(JLON,JLEV)+(RCPV-RCPD)*PCP(JLON,JLEV)
      PCP(JLON,JLEV)=_ZERO_
      PQ(JLON,JLEV)=PQ(JLON,JLEV)+(RV-RD)*PR(JLON,JLEV)
      PR(JLON,JLEV)=_ZERO_
    ENDDO
  ELSEIF(YL%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      ZPCP_R5=_ONE_/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
      PR(JLON,JLEV)=PR(JLON,JLEV)+PKAP(JLON,JLEV)*ZPCP_R5
      PCP(JLON,JLEV)=PCP(JLON,JLEV)-&
       &(PR5(JLON,JLEV)*ZPCP_R2)*PKAP(JLON,JLEV)
      PKAP(JLON,JLEV)=_ZERO_
      PQL(JLON,JLEV)=PQL(JLON,JLEV)+(RCW-RCPD)*PCP(JLON,JLEV)
      PQL(JLON,JLEV)=PQL(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQ(JLON,JLEV) =PQ(JLON,JLEV)+(RCPV-RCPD)*PCP(JLON,JLEV)
      PCP(JLON,JLEV)=_ZERO_
      PQ(JLON,JLEV)=PQ(JLON,JLEV)+(RV-RD)*PR(JLON,JLEV)
      PR(JLON,JLEV)=_ZERO_
    ENDDO
  ELSEIF(YI%LACTIVE) THEN
    DO JLON=KSTART,KPROF
      ZPCP_R5=_ONE_/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
      PR(JLON,JLEV)=PR(JLON,JLEV)+PKAP(JLON,JLEV)*ZPCP_R5
      PCP(JLON,JLEV)=PCP(JLON,JLEV)-&
       &(PR5(JLON,JLEV)*ZPCP_R2)*PKAP(JLON,JLEV)
      PKAP(JLON,JLEV)=_ZERO_
      PQI(JLON,JLEV)=PQI(JLON,JLEV)+(RCS-RCPD)*PCP(JLON,JLEV)
      PQI(JLON,JLEV)=PQI(JLON,JLEV)-RD*PR(JLON,JLEV)
      PQ(JLON,JLEV) =PQ(JLON,JLEV)+(RCPV-RCPD)*PCP(JLON,JLEV)
      PCP(JLON,JLEV)=_ZERO_
      PQ(JLON,JLEV)=PQ(JLON,JLEV)+(RV-RD)*PR(JLON,JLEV)
      PR(JLON,JLEV)=_ZERO_
    ENDDO
  ELSE
    DO JLON=KSTART,KPROF
      ZPCP_R5=_ONE_/PCP5(JLON,JLEV)
      ZPCP_R2=ZPCP_R5*ZPCP_R5
      PR(JLON,JLEV)=PR(JLON,JLEV)+PKAP(JLON,JLEV)*ZPCP_R5
      PCP(JLON,JLEV)=PCP(JLON,JLEV)-&
       &(PR5(JLON,JLEV)*ZPCP_R2)*PKAP(JLON,JLEV)
      PKAP(JLON,JLEV)=_ZERO_
      PQ(JLON,JLEV) =PQ(JLON,JLEV)+(RCPV-RCPD)*PCP(JLON,JLEV)
      PCP(JLON,JLEV)=_ZERO_
      PQ(JLON,JLEV)=PQ(JLON,JLEV)+(RV-RD)*PR(JLON,JLEV)
      PR(JLON,JLEV)=_ZERO_
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPRCPAD



