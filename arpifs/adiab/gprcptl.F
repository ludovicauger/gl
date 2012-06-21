      SUBROUTINE GPRCPTL(KPROMA,KSTART,KPROF,KFLEV,PQ,PQI,PQL,PCP,PR,
     &                   PKAP,PCP5,PR5)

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

      USE YOMCST   , ONLY : RD       ,RV       ,RCPD     ,RCPV     ,
     &            RCW      ,RCS
      USE YOMDIM   , ONLY : LGPL     ,LGPI     ,LSPL     ,LSPI

      IMPLICIT LOGICAL (L)
      REAL PQ(KPROMA,KFLEV),PQI(KPROMA,KFLEV),PQL(KPROMA,KFLEV),
     &     PR(KPROMA,KFLEV),PCP(KPROMA,KFLEV)
      REAL PKAP(KPROMA,KFLEV)
      REAL PR5(KPROMA,KFLEV),PCP5(KPROMA,KFLEV)
!     ------------------------------------------------------------------

!*       1.    COMPUTES R AND CP AND KAPPA.
!              ----------------------------

      DO JLEV=1,KFLEV
        DO JLON=KSTART,KPROF
          PR(JLON,JLEV) = -RD*PQ(JLON,JLEV)+  RV*PQ(JLON,JLEV)
          PCP(JLON,JLEV)=-RCPD*PQ(JLON,JLEV)+RCPV*PQ(JLON,JLEV)
          IF (LSPL.OR.LGPL) THEN
            PR(JLON,JLEV) =  PR(JLON,JLEV)- RD * PQL(JLON,JLEV)
            PCP(JLON,JLEV)=PCP(JLON,JLEV) - RCPD *
     &        PQL(JLON,JLEV) + RCW*PQL(JLON,JLEV)
          ENDIF
          IF (LSPI.OR.LGPI) THEN
            PR(JLON,JLEV) =  PR(JLON,JLEV)- RD * PQI(JLON,JLEV)
            PCP(JLON,JLEV)=PCP(JLON,JLEV) - RCPD *
     &        PQI(JLON,JLEV) + RCS*PQI(JLON,JLEV)
          ENDIF
          PKAP(JLON,JLEV)=PR(JLON,JLEV)/PCP5(JLON,JLEV)
     &     - (PR5(JLON,JLEV)/PCP5(JLON,JLEV)**2)*PCP(JLON,JLEV)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPRCPTL

