SUBROUTINE GPGRPTL(KPROMA,KSTART,KPROF ,KFLEV,PVC   ,PVBH &
                  &,PRT5  ,PRT5L  ,PRT5M ,PRE5L ,PRE5M &
                  &,PRPRE5,PRPREF5,PRPP5  ,PLNPR5,PALPH5 &
                  &,POROGL,POROGM &
                  &,PRT   ,PRTL   ,PRTM  ,PREL  ,PREM &
                  &,PRPRE ,PRPREF ,PRPP  ,PLNPR ,PALPH &
                  &,PSGRTL,PSGRTM ,PSGRT5L,PSGRT5M&
                  &) 


#include "tsmbkind.h"

USE YOMDYN   , ONLY : NDLNPR

#ifdef DOC
!**** *GPGRPTL* - Computation of the pressure force

!     Purpose.
!     --------
!               Computation of the pressure force

!**   Interface.
!     ----------
!        *CALL* *GPGRPTL(...

!        Explicit arguments :
!        --------------------
!     KPROMA                 :  horizontal dimension
!     KSTART                 :  start of the packet
!     KPROF                  :  working length
!     KFLEV                  :  number of levels
!     PVC            (KFLEV) :  VA(J)*VB(J-1)-VA(J-1)*VB(J)
!     PVBH         (0:KFLEV) :  VB
!     PRT   (KPROMA,  KFLEV) :  R(air)*temperature
!     PRTL  (KPROMA,  KFLEV) :  zonal component of GRAD(RT)
!     PRTM  (KPROMA,  KFLEV) :  meridional component of GRAD(RT)
!     PREL  (KPROMA)         :  zonal gradient of surface pressure
!     PREM  (KPROMA)         :  meridional gradient of surface pressure
!     PRPRE (KPROMA   KFLEV) :  1./ Pl
!     PRPP  (KPROMA   KFLEV) :  1./ Pl.Pl-1
!     PLNPR (KPROMA   KFLEV) :  Log of Pl/Pl-1
!     PALPH (KPROMA   KFLEV) :  alpha l
!     POROGL(KPROMA)         :  zonal gradient of orography
!     POROGM(KPROMA)         :  meridional gradient of orography
!     PSGRTL(KPROMA,  KFLEV) :  zonal comp. of pressure gradient force
!     PSGRTM(KPROMA,  KFLEV) :  meridional comp. of pressure gradient force
!     PRPREF(KPROMA   KFLEV) :  1./ P(full levels)

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Local variables :
!     -----------------

!          ZGPHL(KFLEV)     : GRAD(PHI) zonal component
!          ZGPHM(KFLEV)     : GRAD(PHI) meridional component

!     Reference.
!     ----------
!        See  documentation Arpege ALGORITHME CHAPITRE 6 paragraphe 6

!     Author.
!     -------
!        Florence Rabier

!     Modifications.
!     --------------
!        Original : 91-11-01
!        Modification: 92-04-10 loop indexes
!        Modified : 94-10-11 by Radmila Bubnova: correction in the case
!                            of the other approximation of d (ln p).
!        Modified : 99-08-24 by C. Temperton: add PSGRT5L, PSGRT5M.
!        Modified : 2000-11  by A. Untch: vertical finite elements
!     ------------------------------------------------------------------
#endif

USE YOMGEM   , ONLY : VDELB,  VBF,  VRDETAH
USE YOMCVER  , ONLY : LVERTFE

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART




REAL_B :: PVC          (KFLEV), PVBH         (0:KFLEV)
REAL_B :: PRT5  (KPROMA,KFLEV)
REAL_B :: PRT5L (KPROMA,KFLEV), PRT5M (KPROMA,  KFLEV)
REAL_B :: PRE5L (KPROMA)      , PRE5M (KPROMA)
REAL_B :: PRPRE5(KPROMA,KFLEV), PRPP5 (KPROMA,  KFLEV)
REAL_B :: PRPREF5(KPROMA,KFLEV)
REAL_B :: PLNPR5(KPROMA,KFLEV), PALPH5(KPROMA,  KFLEV)
REAL_B :: PRT   (KPROMA,KFLEV)
REAL_B :: PRTL  (KPROMA,KFLEV), PRTM  (KPROMA,  KFLEV)
REAL_B :: PREL  (KPROMA)      , PREM  (KPROMA)
REAL_B :: PRPRE (KPROMA,KFLEV), PRPP  (KPROMA,  KFLEV)
REAL_B :: PRPREF(KPROMA,KFLEV)
REAL_B :: PLNPR (KPROMA,KFLEV), PALPH (KPROMA,  KFLEV)
REAL_B :: POROGL(KPROMA)      , POROGM(KPROMA)

REAL_B :: PSGRTL(KPROMA,KFLEV), PSGRTM(KPROMA,  KFLEV)
REAL_B :: PSGRT5L(KPROMA,KFLEV), PSGRT5M(KPROMA,  KFLEV)

!     ------------------------------------------------------------------
REAL_B :: ZGPHL(KPROMA,0:KFLEV), ZGPHM(KPROMA,0:KFLEV)
REAL_B :: ZGPH5L(KPROMA,0:KFLEV), ZGPH5M(KPROMA,0:KFLEV)
REAL_B :: ZINL(KPROMA,KFLEV) , ZINM(KPROMA,KFLEV)
REAL_B :: ZIN5L(KPROMA,KFLEV), ZIN5M(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZGT, ZGT5, ZRDELP, ZRDELP5, ZRT, ZRT5


!     ------------------------------------------------------------------

!*       1.    SUM FOR GRAD(PHI)
!              -----------------

IF(NDLNPR == 0) THEN

  IF(LVERTFE) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZGT5=-PRT5(JROF,JLEV)*(VDELB(JLEV)-PLNPR5(JROF,JLEV)&
         &*VBF(JLEV))*PRPREF5(JROF,JLEV)
        ZGT =-PRT (JROF,JLEV)*(VDELB(JLEV)-PLNPR5(JROF,JLEV)&
         &*VBF(JLEV))*PRPREF5(JROF,JLEV)&
            &-PRT5(JROF,JLEV)*(           -PLNPR (JROF,JLEV)&
         &*VBF(JLEV))*PRPREF5(JROF,JLEV)&
            &-PRT5(JROF,JLEV)*(VDELB(JLEV)-PLNPR5(JROF,JLEV)&
         &*VBF(JLEV))*PRPREF (JROF,JLEV)

        ZIN5L(JROF,JLEV)=(-PLNPR5(JROF,JLEV)*PRT5L(JROF,JLEV)&
         &+ZGT5*PRE5L(JROF))*VRDETAH(JLEV)
        ZIN5M(JROF,JLEV)=(-PLNPR5(JROF,JLEV)*PRT5M(JROF,JLEV)&
         &+ZGT5*PRE5M(JROF))*VRDETAH(JLEV)

        ZINL(JROF,JLEV)=( -PLNPR (JROF,JLEV)*PRT5L(JROF,JLEV)&
         &+ZGT *PRE5L(JROF)&
                         &-PLNPR5(JROF,JLEV)*PRTL (JROF,JLEV)&
         &+ZGT5*PREL (JROF) )*VRDETAH(JLEV)

        ZINM(JROF,JLEV)=( -PLNPR (JROF,JLEV)*PRT5M(JROF,JLEV)&
         &+ZGT *PRE5M(JROF)&
                         &-PLNPR5(JROF,JLEV)*PRTM (JROF,JLEV)&
         &+ZGT5*PREM (JROF) )*VRDETAH(JLEV)
      ENDDO
    ENDDO
    CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZIN5L,ZGPH5L,1)
    CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZIN5M,ZGPH5M,1)
    CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZINL,ZGPHL,1)
    CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZINM,ZGPHM,1)
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PSGRT5L(JROF,JLEV)=ZGPH5L(JROF,JLEV-1)+POROGL(JROF)
        PSGRT5M(JROF,JLEV)=ZGPH5M(JROF,JLEV-1)+POROGM(JROF)
        PSGRTL (JROF,JLEV)=ZGPHL(JROF,JLEV-1)
        PSGRTM (JROF,JLEV)=ZGPHM(JROF,JLEV-1)
      ENDDO
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      ZGPHL(JROF,KFLEV)=_ZERO_
      ZGPHM(JROF,KFLEV)=_ZERO_
      ZGPH5L(JROF,KFLEV)=POROGL(JROF)
      ZGPH5M(JROF,KFLEV)=POROGM(JROF)
    ENDDO

    DO JLEV=KFLEV,2,-1
      DO JROF=KSTART,KPROF
        ZGT5= PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)
        ZGT = PRT5(JROF,JLEV)*PVC(JLEV)*PRPP (JROF,JLEV)&
         &+PRT (JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)
        ZGPH5L(JROF,JLEV-1)=ZGPH5L(JROF,JLEV)&
         &+PLNPR5(JROF,JLEV)*PRT5L(JROF,JLEV)&
         &-ZGT5*PRE5L(JROF)
        ZGPH5M(JROF,JLEV-1)=ZGPH5M(JROF,JLEV)&
         &+PLNPR5(JROF,JLEV)*PRT5M(JROF,JLEV)&
         &-ZGT5*PRE5M(JROF)
        ZGPHL(JROF,JLEV-1)= ZGPHL(JROF,JLEV)&
         &+PLNPR5(JROF,JLEV)*PRTL (JROF,JLEV)&
         &+PLNPR (JROF,JLEV)*PRT5L(JROF,JLEV)&
         &-ZGT5*PREL (JROF)&
         &-ZGT *PRE5L(JROF)
        ZGPHM(JROF,JLEV-1)= ZGPHM(JROF,JLEV)&
         &+PLNPR5(JROF,JLEV)*PRTM (JROF,JLEV)&
         &+PLNPR (JROF,JLEV)*PRT5M(JROF,JLEV)&
         &-ZGT5*PREM (JROF)&
         &-ZGT *PRE5M(JROF)
      ENDDO
    ENDDO
  ENDIF

ELSEIF(NDLNPR == 1) THEN

  DO JLEV=KFLEV,2,-1
    DO JROF=KSTART,KPROF
      ZGT5= PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)*(_ONE_+&
       &_HALF_*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))
      ZGT = (PRT5(JROF,JLEV)*PVC(JLEV)*PRPP (JROF,JLEV)&
       &+PRT (JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV))*(_ONE_+&
       &_HALF_*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))   +&
       &PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)*&
       &(_HALF_*PLNPR(JROF,JLEV)-PALPH(JROF,JLEV))
      ZGPH5L(JROF,JLEV-1)=ZGPH5L(JROF,JLEV)&
       &+PLNPR5(JROF,JLEV)*PRT5L(JROF,JLEV)&
       &-ZGT5*PRE5L(JROF)
      ZGPH5M(JROF,JLEV-1)=ZGPH5M(JROF,JLEV)&
       &+PLNPR5(JROF,JLEV)*PRT5M(JROF,JLEV)&
       &-ZGT5*PRE5M(JROF)
      ZGPHL(JROF,JLEV-1)= ZGPHL(JROF,JLEV)&
       &+PLNPR5(JROF,JLEV)*PRTL (JROF,JLEV)&
       &+PLNPR (JROF,JLEV)*PRT5L(JROF,JLEV)&
       &-ZGT5*PREL (JROF)&
       &-ZGT *PRE5L(JROF)
      ZGPHM(JROF,JLEV-1)= ZGPHM(JROF,JLEV)&
       &+PLNPR5(JROF,JLEV)*PRTM (JROF,JLEV)&
       &+PLNPR (JROF,JLEV)*PRT5M(JROF,JLEV)&
       &-ZGT5*PREM (JROF)&
       &-ZGT *PRE5M(JROF)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE GLOBAL TERM
!              ------------------------------

IF(NDLNPR == 0) THEN

  IF(LVERTFE) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZRT5=PRT5(JROF,JLEV)*VBF(JLEV)*PRPREF5(JROF,JLEV)
        ZRT =PRT (JROF,JLEV)*VBF(JLEV)*PRPREF5(JROF,JLEV)&
           &+PRT5(JROF,JLEV)*VBF(JLEV)*PRPREF (JROF,JLEV)
        PSGRT5L(JROF,JLEV)= PSGRT5L(JROF,JLEV)+ZRT5*PRE5L(JROF)
        PSGRT5M(JROF,JLEV)= PSGRT5M(JROF,JLEV)+ZRT5*PRE5M(JROF)
        PSGRTL(JROF,JLEV)= PSGRTL(JROF,JLEV)&
                &+ZRT *PRE5L(JROF)+ZRT5*PREL(JROF)
        PSGRTM(JROF,JLEV)= PSGRTM(JROF,JLEV)&
                &+ZRT *PRE5M(JROF)+ZRT5*PREM(JROF)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZRT5= PRT5(JROF,JLEV)*PVBH(JLEV)*PRPRE5(JROF,JLEV)
        ZRT = PRT5(JROF,JLEV)*PVBH(JLEV)*PRPRE (JROF,JLEV)&
         &+PRT (JROF,JLEV)*PVBH(JLEV)*PRPRE5(JROF,JLEV)
        PSGRT5L(JROF,JLEV)=ZGPH5L(JROF,JLEV)&
         &+PALPH5(JROF,JLEV)*PRT5L(JROF,JLEV)&
         &+ZRT5*PRE5L(JROF)
        PSGRT5M(JROF,JLEV)=ZGPH5M(JROF,JLEV)&
         &+PALPH5(JROF,JLEV)*PRT5M(JROF,JLEV)&
         &+ZRT5*PRE5M(JROF)
        PSGRTL(JROF,JLEV)= ZGPHL(JROF,JLEV)&
         &+PALPH5(JROF,JLEV)*PRTL (JROF,JLEV)&
         &+PALPH (JROF,JLEV)*PRT5L(JROF,JLEV)&
         &+ZRT5*PREL (JROF) +ZRT*PRE5L(JROF)
        PSGRTM(JROF,JLEV)= ZGPHM(JROF,JLEV)&
         &+PALPH5(JROF,JLEV)*PRTM (JROF,JLEV)&
         &+PALPH (JROF,JLEV)*PRT5M(JROF,JLEV)&
         &+ZRT5*PREM (JROF) +ZRT*PRE5M(JROF)
      ENDDO
    ENDDO
  ENDIF

ELSEIF(NDLNPR == 1) THEN

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZRDELP5 = SQRT(PRPP5(JROF,JLEV))/PLNPR5(JROF,JLEV)
      ZRDELP  = -PLNPR(JROF,JLEV)*SQRT(PRPP5(JROF,JLEV))&
       &/PLNPR5(JROF,JLEV)**2 +_HALF_*PRPP(JROF,JLEV)&
       &/(SQRT(PRPP5(JROF,JLEV))*PLNPR5(JROF,JLEV))
      ZRT5= PRT5(JROF,JLEV)*(PVBH(JLEV)+(_HALF_*PLNPR5(JROF,JLEV)&
       &-PALPH5(JROF,JLEV))*PVC(JLEV)*ZRDELP5)*PRPRE5(JROF,JLEV)
      ZRT = (PRT5(JROF,JLEV)*PRPRE (JROF,JLEV)&
       &+PRT (JROF,JLEV)*PRPRE5(JROF,JLEV))*(PVBH(JLEV)+(_HALF_*&
       &PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))*PVC(JLEV)*ZRDELP5)+&
       &PRT5(JROF,JLEV)*PRPRE5(JROF,JLEV)*((_HALF_*PLNPR(JROF,JLEV)-&
       &PALPH(JROF,JLEV))*PVC(JLEV)*ZRDELP5+(_HALF_*&
       &PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))*PVC(JLEV)*ZRDELP)
      PSGRT5L(JROF,JLEV)=ZGPH5L(JROF,JLEV)&
       &+PALPH5(JROF,JLEV)*PRT5L(JROF,JLEV)&
       &+ZRT5*PRE5L(JROF)
      PSGRT5M(JROF,JLEV)=ZGPH5M(JROF,JLEV)&
       &+PALPH5(JROF,JLEV)*PRT5M(JROF,JLEV)&
       &+ZRT5*PRE5M(JROF)
      PSGRTL(JROF,JLEV)= ZGPHL(JROF,JLEV)&
       &+PALPH5(JROF,JLEV)*PRTL (JROF,JLEV)&
       &+PALPH (JROF,JLEV)*PRT5L(JROF,JLEV)&
       &+ZRT5*PREL (JROF) +ZRT*PRE5L(JROF)
      PSGRTM(JROF,JLEV)= ZGPHM(JROF,JLEV)&
       &+PALPH5(JROF,JLEV)*PRTM (JROF,JLEV)&
       &+PALPH (JROF,JLEV)*PRT5M(JROF,JLEV)&
       &+ZRT5*PREM (JROF) +ZRT*PRE5M(JROF)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPGRPTL
