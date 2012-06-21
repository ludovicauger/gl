SUBROUTINE ZODIFI(KPROMA,KSTART,KPROF,KFLEV,KFPASS,KGL1,KGL2 &
                 &,KSTABUF,PGM &
                 &,PVORT0,PVIDT0,PUT0,PVT0,PTT0,PQT0,PSVT0 &
                 &,PDELP,PCP,POROG,PSOL,PNEB,PQICE,PQLI,PRH)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : LVOR
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
            &RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
            &RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
            &RALPD    ,RBETD    ,RGAMD
USE YOMGEM   , ONLY : NLOEN
USE YOMZDI   , ONLY : AZIVO    ,AZIDI    ,AZIU     ,AZIV     ,&
            &AZICPT   ,AZIQ     ,AZILQ    ,AZIDELP  ,AZIFSPS  ,&
            &AZISV    ,AZIRH    ,AZINEB   ,AZIQICE  ,AZIQLI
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


IMPLICIT NONE

!     EXTERNAL REAL FUNCTIONS
REAL_B, EXTERNAL :: RDOT
REAL_B, EXTERNAL :: RSUM



!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KFPASS
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART



!     INPUT:
INTEGER_M :: KSTABUF(KGL1:KGL2)
REAL_B :: PGM(KPROMA)
REAL_B :: PVORT0(KPROMA,KFLEV)
REAL_B :: PVIDT0(KPROMA,KFLEV)
REAL_B :: PUT0  (KPROMA,KFLEV)
REAL_B :: PVT0  (KPROMA,KFLEV)
REAL_B :: PTT0  (KPROMA,KFLEV)
REAL_B :: PQT0  (KPROMA,KFLEV)
REAL_B :: PSVT0 (KPROMA,KFLEV,KFPASS)
REAL_B :: PDELP(KPROMA,0:KFLEV+1)
REAL_B :: PCP  (KPROMA,KFLEV)
REAL_B :: POROG(KPROMA)
REAL_B :: PSOL (KPROMA)
REAL_B :: PNEB (KPROMA,KFLEV)
REAL_B :: PQICE(KPROMA,KFLEV)
REAL_B :: PQLI (KPROMA,KFLEV)
REAL_B :: PRH  (KPROMA,KFLEV)
!     LOCAL:
REAL_B :: ZDPSM2 (KPROMA,KFLEV)
REAL_B :: ZDELPCP(KPROMA,KFLEV)
REAL_B :: ZDELPL (KPROMA,KFLEV)
REAL_B :: ZIFSPS (KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILON, IROFS, JGL, JLEV, JROF, JVAR

!     LOCAL REAL SCALARS
REAL_B :: ZD


#include "fcttrm.h"


!     1. COMPUTES AUXILLARY ARRAYS:


DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZDPSM2(JROF,JLEV)=PDELP(JROF,JLEV)/(PGM(JROF)**2)
    ZDELPCP(JROF,JLEV)=ZDPSM2(JROF,JLEV)*PCP(JROF,JLEV)
    IF (LNEIGE) THEN
      ZD=MAX(_ZERO_,SIGN(_ONE_,RTT-PTT0(JROF,JLEV)))
    ELSE
      ZD=_ZERO_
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
      AZIVO  (JLEV,JGL)=RDOT(ILON,PVORT0(IROFS,JLEV),1 &
       &,ZDPSM2(IROFS,JLEV),1)/ILON
    ENDIF
    AZIDI  (JLEV,JGL)=RDOT(ILON,PVIDT0(IROFS,JLEV),1 &
     &,ZDPSM2(IROFS,JLEV),1)/ILON
    AZIU   (JLEV,JGL)=RDOT(ILON,PUT0  (IROFS,JLEV),1 &
     &,ZDPSM2(IROFS,JLEV),1)/ILON
    AZIV   (JLEV,JGL)=RDOT(ILON,PVT0  (IROFS,JLEV),1 &
     &,ZDPSM2(IROFS,JLEV),1)/ILON
    AZICPT (JLEV,JGL)=RDOT(ILON,PTT0  (IROFS,JLEV),1 &
     &,ZDELPCP(IROFS,JLEV),1)/ILON
    AZIQ   (JLEV,JGL)=RDOT(ILON,PQT0  (IROFS,JLEV),1 &
     &,ZDPSM2(IROFS,JLEV),1)/ILON
    AZILQ  (JLEV,JGL)=RDOT(ILON,PQT0  (IROFS,JLEV),1 &
     &,ZDELPL(IROFS,JLEV),1)/ILON
    AZIDELP(JLEV,JGL)=RSUM(ILON,ZDPSM2(IROFS,JLEV),1)/ILON
  ENDDO
  AZIFSPS(JGL)=RSUM(ILON,ZIFSPS(IROFS),1)/ILON
ENDDO

!     2.1 ZONAL DIAGNOSTICS OF SCALAR VARIABLES


DO JVAR=1,KFPASS
  DO JGL=KGL1,KGL2
    IROFS=KSTABUF(JGL)+1
    ILON =NLOEN(JGL)
    DO JLEV=1,KFLEV
      AZISV  (JLEV,JGL,JVAR)=RDOT(ILON,PSVT0(IROFS,JLEV,JVAR),1 &
       &,ZDPSM2(IROFS,JLEV),1)/ILON
    ENDDO
  ENDDO
ENDDO

!     2.2 ZONAL DIAGNOSTICS OF RELATIVE HUMIDITY AND CLOUDINESS

DO JGL=KGL1,KGL2
  IROFS=KSTABUF(JGL)+1
  ILON=NLOEN(JGL)
  DO JLEV=1,KFLEV
    AZIRH(JLEV,JGL)=RDOT(ILON,PRH(IROFS,JLEV),1,ZDPSM2(IROFS,JLEV),1)/ILON
    AZINEB(JLEV,JGL)=RDOT(ILON,PNEB(IROFS,JLEV),1,ZDPSM2(IROFS,JLEV),1)/ILON
    AZIQICE(JLEV,JGL)=RDOT(ILON,PQICE(IROFS,JLEV),1 &
     &,ZDPSM2(IROFS,JLEV),1)/ILON
    AZIQLI(JLEV,JGL)=RDOT(ILON,PQLI(IROFS,JLEV),1,ZDPSM2(IROFS,JLEV),1)/ILON
  ENDDO
ENDDO

RETURN
END SUBROUTINE ZODIFI
