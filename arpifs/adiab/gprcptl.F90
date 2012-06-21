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
!     KPROMA               - horizontal dimension
!     KSTART               - beginning of packet
!     KPROF                - number of profiles
!     KFLEV                - vert. dimensioning
!     PQ(KPROMA,KFLEV)    - Q       (input)
!     PQI(KPROMA,KFLEV)   - QI      (input)
!     PQL(KPROMA,KFLEV)   - QL      (input)
!     PCP(KPROMA,KFLEV)    - CP     (output)
!     PR(KPROMA,KFLEV)     - R      (output)
!     PKAP(KPROMA,KFLEV)   - KAPPA  (output)
!     PCP5(KPROMA,KFLEV)    - CP    (input-t)
!     PR5(KPROMA,KFLEV)     - R     (input-t)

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
USE YOMDIM   , ONLY : LGPL     ,LGPI     ,LSPL     ,LSPI


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART


REAL_B :: PQ(KPROMA,KFLEV),PQI(KPROMA,KFLEV),PQL(KPROMA,KFLEV),&
     &PR(KPROMA,KFLEV),PCP(KPROMA,KFLEV)
REAL_B :: PKAP(KPROMA,KFLEV)
REAL_B :: PR5(KPROMA,KFLEV),PCP5(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON
REAL_B :: ZPCP_R5,ZPCP_R2

!     ------------------------------------------------------------------

!*       1.    COMPUTES R AND CP AND KAPPA.
!              ----------------------------

DO JLEV=1,KFLEV
  IF ((LSPL.OR.LGPL).AND.(LSPI.OR.LGPI)) THEN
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
  ELSE IF(LSPL.OR.LGPL) THEN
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
  ELSE IF(LSPI.OR.LGPI) THEN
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


