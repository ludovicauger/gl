      SUBROUTINE ZODIFI(KPROMA,KSTART,KPROF,KFLEV,KFPASS,KGL1,KGL2
     &                 ,KSTABUF,PGM
     &                 ,PVORT0,PVIDT0,PUT0,PVT0,PTT0,PQT0,PSVT0
     &                 ,PDELP,PCP,POROG,PSOL,PNEB,PQICE,PQLI,PRH)


      USE YOMDIM   , ONLY : LVOR
      USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD
      USE YOMGEM   , ONLY : NLOEN
      USE YOMZDI   , ONLY : AZIVO    ,AZIDI    ,AZIU     ,AZIV     ,
     &            AZICPT   ,AZIQ     ,AZILQ    ,AZIDELP  ,AZIFSPS  ,
     &            AZISV    ,AZIRH    ,AZINEB   ,AZIQICE  ,AZIQLI
      USE YOMPHY   , ONLY : LNEIGE

#ifdef DOC

!**** *ZODIFI* - ZONAL DIAGNOSTICS OF FIELDS

!     Purpose. ZONAL DIAGNOSTICS OF FIELDS
!     --------

!**   Interface.
!     ----------
!        *CALL* *ZODIFI(KPROMA,KSTART,KPROF,KFLEV,KFPASS,KGL1,KGL2
!                      ,KSTABUF,PGM
!                      ,PVORT0,PVIDT0,PUT0,PVT0,PTT0,PQT0,PSVT0
!    S                 ,PDELP,PCP,POROG,PSOL,PNEB,PQICE,PLI,PRH)

!        Explicit arguments :
!        --------------------

!       KPROMA                 - HORIZONTAL DIMENSION                 (INPUT)
!       KSTART to KPROF        - DEPTH OF WORK                        (INPUT)
!       KFLEV                  - NUMBER OF MODEL LEVELS               (INPUT)
!       KFPASS                 - NUMBER OF PASSIVE SCALARS.           (INPUT)
!       KGL1,KGL2              - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)
!       KSTABUF                - KSTABUF(JGL): FOR LATITUDE JGL       (INPUT)
!                                (JLON=0,JGL) <-> (JROF=KSTABUF(JGL)).
!       PGM(KPROMA)            - MAP FACTOR.                          (INPUT)
!       PVORT0                 - VORTICITY AT INSTANT T.              (INPUT)
!       PVIDT0                 - DIVERGENCE AT INSTANT T.             (INPUT)
!       PUT0                   - U-WIND AT INSTANT T.                 (INPUT)
!       PVT0                   - V-WIND AT INSTANT T.                 (INPUT)
!       PTT0                   - TEMPERATURE AT INSTANT T.            (INPUT)
!       PUT0                   - HUMIDITY AT INSTANT T.               (INPUT)
!       PSVT0                  - PASSIVE SCALARS AT INSTANT T.        (INPUT)
!       PDELP(KPROMA,0:KFLEV+1)- PRESSURE DIFFERENCE ACROSS LAYERS.   (INPUT)
!       PCP  (KPROMA,KFLEV)    - CP.                                  (INPUT)
!       POROG(KPROMA)          - SURFACE OROGRAPHY                    (INPUT)
!       PSOL (KPROMA)          - SURFACE PRESSURE                     (INPUT)
!       PNEB (KPROMA,KFLEV)    - CLOUDINESS                           (INPUT)
!       PQICE(KPROMA,KFLEV)    - SOLID HUMIDITY                       (INPUT)
!       PQLI (KPROMA,KFLEV)    - LIQUID HUMIDITY                      (INPUT)
!       PRH  (KPROMA,KFLEV)    - RELATIVE HUMIDITY                    (INPUT)

!        Implicit arguments :   The grid-point arrays of the model.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None.
!        Called by CPG.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-04
!        Modified 91-05-21 by A.Lasserre-Bigorry (scalar variables)
!        Modified by K. YESSAD: 04/03/1992.
!        Modified by C.Dreveton 92-05-25
!        Modified by C.Dreveton 93-03-29 (solid and liquid humidity)
!        Modified by K. YESSAD 30/12/1993: (adding map factor).
!     ------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER KSTABUF(KGL1:KGL2)
      REAL PGM(KPROMA)
      REAL PVORT0(KPROMA,KFLEV)
      REAL PVIDT0(KPROMA,KFLEV)
      REAL PUT0  (KPROMA,KFLEV)
      REAL PVT0  (KPROMA,KFLEV)
      REAL PTT0  (KPROMA,KFLEV)
      REAL PQT0  (KPROMA,KFLEV)
      REAL PSVT0 (KPROMA,KFLEV,KFPASS)
      REAL PDELP(KPROMA,0:KFLEV+1)
      REAL PCP  (KPROMA,KFLEV)
      REAL POROG(KPROMA)
      REAL PSOL (KPROMA)
      REAL PNEB (KPROMA,KFLEV)
      REAL PQICE(KPROMA,KFLEV)
      REAL PQLI (KPROMA,KFLEV)
      REAL PRH  (KPROMA,KFLEV)
!     LOCAL:
      REAL ZDPSM2 (KPROMA,KFLEV)
      REAL ZDELPCP(KPROMA,KFLEV)
      REAL ZDELPL (KPROMA,KFLEV)
      REAL ZIFSPS (KPROMA)

#include "fcttrm.h"


!     1. COMPUTES AUXILLARY ARRAYS:


      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZDPSM2(JROF,JLEV)=PDELP(JROF,JLEV)/(PGM(JROF)**2)
          ZDELPCP(JROF,JLEV)=ZDPSM2(JROF,JLEV)*PCP(JROF,JLEV)
          IF (LNEIGE) THEN
            ZD=MAX(0.,SIGN(1.,RTT-PTT0(JROF,JLEV)))
          ELSE
            ZD=0.
          ENDIF
          ZDELPL (JROF,JLEV)=ZDPSM2(JROF,JLEV)*FOLH(PTT0(JROF,JLEV),ZD)
        ENDDO
      ENDDO

      DO JROF=KSTART,KPROF
        ZIFSPS (JROF)=PSOL(JROF)*POROG(JROF)/(PGM(JROF)**2)
      ENDDO

!     2: ZONAL DIAGNOSTICS:


      DO JGL=KGL1,KGL2
        IROFS=KSTABUF(JGL)+1
        ILON =NLOEN(JGL)
        DO JLEV=1,KFLEV
          IF (LVOR) THEN
            AZIVO  (JLEV,JGL)=SDOT(ILON,PVORT0(IROFS,JLEV),1
     &       ,ZDPSM2(IROFS,JLEV),1)/ILON
          ENDIF
          AZIDI  (JLEV,JGL)=SDOT(ILON,PVIDT0(IROFS,JLEV),1
     &     ,ZDPSM2(IROFS,JLEV),1)/ILON
          AZIU   (JLEV,JGL)=SDOT(ILON,PUT0  (IROFS,JLEV),1
     &     ,ZDPSM2(IROFS,JLEV),1)/ILON
          AZIV   (JLEV,JGL)=SDOT(ILON,PVT0  (IROFS,JLEV),1
     &     ,ZDPSM2(IROFS,JLEV),1)/ILON
          AZICPT (JLEV,JGL)=SDOT(ILON,PTT0  (IROFS,JLEV),1
     &     ,ZDELPCP(IROFS,JLEV),1)/ILON
          AZIQ   (JLEV,JGL)=SDOT(ILON,PQT0  (IROFS,JLEV),1
     &     ,ZDPSM2(IROFS,JLEV),1)/ILON
          AZILQ  (JLEV,JGL)=SDOT(ILON,PQT0  (IROFS,JLEV),1
     &     ,ZDELPL(IROFS,JLEV),1)/ILON
          AZIDELP(JLEV,JGL)=SSUM(ILON,ZDPSM2(IROFS,JLEV),1)/ILON
        ENDDO
        AZIFSPS(JGL)=SSUM(ILON,ZIFSPS(IROFS),1)/ILON
      ENDDO

!     2.1 ZONAL DIAGNOSTICS OF SCALAR VARIABLES


      DO JVAR=1,KFPASS
        DO JGL=KGL1,KGL2
          IROFS=KSTABUF(JGL)+1
          ILON =NLOEN(JGL)
          DO JLEV=1,KFLEV
            AZISV  (JLEV,JGL,JVAR)=SDOT(ILON,PSVT0(IROFS,JLEV,JVAR),1
     &       ,ZDPSM2(IROFS,JLEV),1)/ILON
          ENDDO
        ENDDO
      ENDDO

!     2.2 ZONAL DIAGNOSTICS OF RELATIVE HUMIDITY AND CLOUDINESS

      DO JGL=KGL1,KGL2
        IROFS=KSTABUF(JGL)+1
        ILON=NLOEN(JGL)
        DO JLEV=1,KFLEV
          AZIRH(JLEV,JGL)=SDOT(ILON,PRH(IROFS,JLEV),1
     &     ,ZDPSM2(IROFS,JLEV),1)/ILON
          AZINEB(JLEV,JGL)=SDOT(ILON,PNEB(IROFS,JLEV),1
     &     ,ZDPSM2(IROFS,JLEV),1)/ILON
          AZIQICE(JLEV,JGL)=SDOT(ILON,PQICE(IROFS,JLEV),1
     &     ,ZDPSM2(IROFS,JLEV),1)/ILON
          AZIQLI(JLEV,JGL)=SDOT(ILON,PQLI(IROFS,JLEV),1
     &     ,ZDPSM2(IROFS,JLEV),1)/ILON
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ZODIFI
