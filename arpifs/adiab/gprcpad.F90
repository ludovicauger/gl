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
!     KSTART               - beginning of packet
!     KPROMA,KPROF : horiz. dimensioning, depth of work
!     KFLEV     : vert. dimensioning
!     PQ(KPROMA,KFLEV)    - Q       (input)
!     PQI(KPROMA,KFLEV)   - Qi       (input)
!     PQL(KPROMA,KFLEV)   - Ql       (input)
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
!        E.BAZILE : 94-05-27 : Liquid Water and Ice
!        J.N Thepaut: 94-09-14 . rewriting.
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
  ELSE IF(LSPL.OR.LGPL) THEN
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
  ELSE IF(LSPI.OR.LGPI) THEN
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



