SUBROUTINE GPGRPAD(KPROMA,KSTART,KPROF ,KFLEV,PVC   ,PVBH &
                  &,PRT5  ,PRT5L  ,PRT5M ,PRE5L ,PRE5M &
                  &,PRPRE5,PRPREF5,PRPP5  ,PLNPR5,PALPH5 &
                  &,PRT   ,PRTL   ,PRTM  ,PREL  ,PREM &
                  &,PRPRE ,PRPREF ,PRPP   ,PLNPR ,PALPH &
                  &,PSGRTL,PSGRTM &
                  &,CDLOCK)


#include "tsmbkind.h"

USE YOMDYN   , ONLY : NDLNPR

#ifdef DOC
!**** *GPGRPAD* - Computation of the pressure force

!     Purpose.
!     --------
!               Computaion of the pressure force

!**   Interface.
!     ----------
!        *CALL* *GPGRPAD(...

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
!        Modified : 2000-12  by A. Untch: vertical finite element scheme
!        Modified : 02-07-09 by C. Fischer: add cdlock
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

! * INPUT-TEST
CHARACTER*7,INTENT(IN) :: CDLOCK


REAL_B, INTENT(IN) :: PVC          (KFLEV), PVBH         (0:KFLEV)
REAL_B, INTENT(IN) :: PRT5  (KPROMA,KFLEV)
REAL_B, INTENT(IN) :: PRT5L (KPROMA,KFLEV), PRT5M (KPROMA,  KFLEV)
REAL_B, INTENT(IN) :: PRE5L (KPROMA)      , PRE5M (KPROMA)
REAL_B, INTENT(IN) :: PRPRE5(KPROMA,KFLEV), PRPP5 (KPROMA,  KFLEV)
REAL_B, INTENT(IN) :: PRPREF5(KPROMA,KFLEV)
REAL_B, INTENT(IN) :: PLNPR5(KPROMA,KFLEV), PALPH5(KPROMA,  KFLEV)
REAL_B, INTENT(INOUT) :: PRT   (KPROMA,KFLEV)
REAL_B, INTENT(INOUT) :: PRTL  (KPROMA,KFLEV), PRTM  (KPROMA,  KFLEV)
REAL_B, INTENT(INOUT) :: PREL  (KPROMA)      , PREM  (KPROMA)
REAL_B, INTENT(INOUT) :: PRPRE (KPROMA,KFLEV), PRPP  (KPROMA,  KFLEV)
REAL_B, INTENT(INOUT) :: PRPREF(KPROMA,KFLEV)
REAL_B, INTENT(INOUT) :: PLNPR (KPROMA,KFLEV), PALPH (KPROMA,  KFLEV)

REAL_B, INTENT(INOUT) :: PSGRTL(KPROMA,KFLEV), PSGRTM(KPROMA,  KFLEV)

!     ------------------------------------------------------------------
REAL_B :: ZGPHL(KPROMA,0:KFLEV), ZGPHM(KPROMA,0:KFLEV)
REAL_B :: ZINL(KPROMA,KFLEV) , ZINM(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZGT, ZGT5, ZRDELP, ZRDELP5, ZRT, ZRT5


!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPGRPAD') CALL ABOR1('GPGRPAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       0.    INITIALISATION OF LOCAL ARRAYS
!              ------------------------------
DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZGPHL(JROF,JLEV)=_ZERO_
    ZGPHM(JROF,JLEV)=_ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE GLOBAL TERM
!              ------------------------------

IF(NDLNPR == 0) THEN

  IF(LVERTFE) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZRT5=PRT5(JROF,JLEV)*VBF(JLEV)*PRPREF5(JROF,JLEV)
        PREM(JROF)=PREM(JROF)+ZRT5*PSGRTM(JROF,JLEV)
        ZRT= PSGRTM(JROF,JLEV)*PRE5M(JROF)
        PREL(JROF)=PREL(JROF)+ZRT5*PSGRTL(JROF,JLEV)
        ZRT=ZRT+ PSGRTL(JROF,JLEV)*PRE5L(JROF)
        PRPREF (JROF,JLEV)=PRPREF (JROF,JLEV)&
         &+PRT5(JROF,JLEV)*VBF(JLEV)*ZRT
        PRT (JROF,JLEV)=PRT (JROF,JLEV)&
         &+ZRT*VBF(JLEV)*PRPREF5(JROF,JLEV)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZRT5= PRT5(JROF,JLEV)*PVBH(JLEV)*PRPRE5(JROF,JLEV)
        ZGPHM(JROF,JLEV)= ZGPHM(JROF,JLEV)+PSGRTM(JROF,JLEV)
        PRTM (JROF,JLEV)= PRTM (JROF,JLEV)+PALPH5(JROF,JLEV)*PSGRTM(JROF,JLEV)
        PREM (JROF     )= PREM (JROF     )+ZRT5 *PSGRTM(JROF,JLEV)
        PALPH(JROF,JLEV)= PALPH(JROF,JLEV)+PRT5M (JROF,JLEV)*PSGRTM(JROF,JLEV)
        ZRT= PRE5M(JROF)*PSGRTM(JROF,JLEV)
        PSGRTM(JROF,JLEV)= _ZERO_
        ZGPHL(JROF,JLEV)= ZGPHL(JROF,JLEV)+PSGRTL(JROF,JLEV)
        PRTL (JROF,JLEV)= PRTL (JROF,JLEV)+PALPH5(JROF,JLEV)*PSGRTL(JROF,JLEV)
        PREL (JROF     )= PREL (JROF     )+ZRT5 *PSGRTL(JROF,JLEV)
        PALPH(JROF,JLEV)= PALPH(JROF,JLEV)+PRT5L (JROF,JLEV)*PSGRTL(JROF,JLEV)
        ZRT= ZRT + PRE5L(JROF)*PSGRTL(JROF,JLEV)
        PSGRTL(JROF,JLEV)= _ZERO_
        PRPRE(JROF,JLEV)= PRPRE(JROF,JLEV)+PRT5  (JROF,JLEV)*PVBH(JLEV)*ZRT
        PRT  (JROF,JLEV)= PRT  (JROF,JLEV)+PRPRE5(JROF,JLEV)*PVBH(JLEV)*ZRT
      ENDDO
    ENDDO
  ENDIF

ELSEIF(NDLNPR == 1) THEN

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZRDELP5=SQRT(PRPP5(JROF,JLEV))/PLNPR5(JROF,JLEV)
      ZRT5= PRT5(JROF,JLEV)*(PVBH(JLEV)+(_HALF_*PLNPR5(JROF,JLEV)&
       &-PALPH5(JROF,JLEV))*PVC(JLEV)*ZRDELP5)*PRPRE5(JROF,JLEV)
      ZGPHM(JROF,JLEV)= ZGPHM(JROF,JLEV)+PSGRTM(JROF,JLEV)
      PRTM (JROF,JLEV)= PRTM (JROF,JLEV)+PALPH5(JROF,JLEV)*PSGRTM(JROF,JLEV)
      PREM (JROF     )= PREM (JROF     )+ZRT5 *PSGRTM(JROF,JLEV)
      PALPH(JROF,JLEV)= PALPH(JROF,JLEV)+PRT5M (JROF,JLEV)*PSGRTM(JROF,JLEV)
      ZRT= PRE5M(JROF)*PSGRTM(JROF,JLEV)
      PSGRTM(JROF,JLEV)= _ZERO_
      ZGPHL(JROF,JLEV)= ZGPHL(JROF,JLEV)+PSGRTL(JROF,JLEV)
      PRTL (JROF,JLEV)= PRTL (JROF,JLEV)+PALPH5(JROF,JLEV)*PSGRTL(JROF,JLEV)
      PREL (JROF     )= PREL (JROF     )+ZRT5 *PSGRTL(JROF,JLEV)
      PALPH(JROF,JLEV)= PALPH(JROF,JLEV)+PRT5L (JROF,JLEV)*PSGRTL(JROF,JLEV)
      ZRT= ZRT + PRE5L(JROF)*PSGRTL(JROF,JLEV)
      PSGRTL(JROF,JLEV)= _ZERO_
      PRPRE(JROF,JLEV)= PRPRE(JROF,JLEV)&
       &+PRT5  (JROF,JLEV)*ZRT*(PVBH(JLEV)+(_HALF_ &
       &*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))&
       &*PVC(JLEV)*ZRDELP5)
      PRT  (JROF,JLEV)= PRT  (JROF,JLEV)&
       &+PRPRE5(JROF,JLEV)*ZRT*(PVBH(JLEV)+(_HALF_ &
       &*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))&
       &*PVC(JLEV)*ZRDELP5)
      PLNPR(JROF,JLEV)=PLNPR(JROF,JLEV)+ZRT*PRPRE5(JROF,JLEV)&
       &*PRT5(JROF,JLEV)*_HALF_*PVC(JLEV)*ZRDELP5
      PALPH(JROF,JLEV)=PALPH(JROF,JLEV)-ZRT*PRPRE5(JROF,JLEV)&
       &*PRT5(JROF,JLEV)*PVC(JLEV)*ZRDELP5
      ZRDELP=ZRT*PRPRE5(JROF,JLEV)*PRT5(JROF,JLEV)&
       &*(_HALF_*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))&
       &*PVC(JLEV)
      PLNPR(JROF,JLEV)=PLNPR(JROF,JLEV)-ZRDELP*SQRT(PRPP5(JROF,&
       &JLEV))&
       &/PLNPR5(JROF,JLEV)**2
      PRPP(JROF,JLEV)=PRPP(JROF,JLEV)+_HALF_*ZRDELP/(PLNPR5(JROF,&
       &JLEV)&
       &*SQRT(PRPP5(JROF,JLEV)))
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       1.    SUM FOR GRAD(PHI)
!              -----------------

IF(NDLNPR == 0) THEN

  IF(LVERTFE) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZGPHM(JROF,JLEV-1)=PSGRTM (JROF,JLEV)
        PSGRTM (JROF,JLEV)=_ZERO_
        ZGPHL(JROF,JLEV-1)=PSGRTL (JROF,JLEV)
        PSGRTL (JROF,JLEV)=_ZERO_
      ENDDO
    ENDDO
    ZGPHL(KSTART:KPROF,KFLEV)=_ZERO_
    ZGPHM(KSTART:KPROF,KFLEV)=_ZERO_
    CALL VERINTAD(KPROMA,KSTART,KPROF,KFLEV,ZINL,ZGPHL,1)
    CALL VERINTAD(KPROMA,KSTART,KPROF,KFLEV,ZINM,ZGPHM,1)
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZGT5=-PRT5(JROF,JLEV)*(VDELB(JLEV)-PLNPR5(JROF,JLEV)&
         &*VBF(JLEV))*PRPREF5(JROF,JLEV)

        PREM (JROF)=PREM (JROF)+ZGT5*ZINM(JROF,JLEV)*VRDETAH(JLEV)
        PRTM (JROF,JLEV)=PRTM (JROF,JLEV)&
         &-PLNPR5(JROF,JLEV)*ZINM(JROF,JLEV)*VRDETAH(JLEV)
        ZGT=ZINM(JROF,JLEV)*PRE5M(JROF)*VRDETAH(JLEV)
        PLNPR (JROF,JLEV)=PLNPR (JROF,JLEV)&
         &-ZINM(JROF,JLEV)*PRT5M(JROF,JLEV)*VRDETAH(JLEV)

        PREL (JROF)=PREL (JROF)+ZGT5*ZINL(JROF,JLEV)*VRDETAH(JLEV)
        PRTL (JROF,JLEV)=PRTL (JROF,JLEV)&
         &-PLNPR5(JROF,JLEV)*ZINL(JROF,JLEV)*VRDETAH(JLEV)
        ZGT=ZGT+ZINL(JROF,JLEV)*PRE5L(JROF)*VRDETAH(JLEV)
        PLNPR (JROF,JLEV)=PLNPR (JROF,JLEV)&
         &-ZINL(JROF,JLEV)*PRT5L(JROF,JLEV)*VRDETAH(JLEV)

        PRPREF (JROF,JLEV)=PRPREF (JROF,JLEV)&
         &-PRT5(JROF,JLEV)*(VDELB(JLEV)-PLNPR5(JROF,JLEV)&
         &*VBF(JLEV))*ZGT
        PLNPR (JROF,JLEV)=PLNPR (JROF,JLEV)&
         &+PRT5(JROF,JLEV)*ZGT*VBF(JLEV)*PRPREF5(JROF,JLEV)
        PRT (JROF,JLEV)=PRT (JROF,JLEV)&
         &-ZGT*(VDELB(JLEV)-PLNPR5(JROF,JLEV)&
         &*VBF(JLEV))*PRPREF5(JROF,JLEV)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=2,KFLEV
      DO JROF=KSTART,KPROF
        ZGT5= PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)
        ZGPHM (JROF,JLEV)= ZGPHM(JROF,JLEV) +ZGPHM(JROF,JLEV-1)
        PRTM  (JROF,JLEV)= PRTM  (JROF,JLEV)&
         &+PLNPR5(JROF,JLEV)*ZGPHM(JROF,JLEV-1)
        PLNPR (JROF,JLEV)= PLNPR (JROF,JLEV)&
         &+PRT5M (JROF,JLEV)*ZGPHM(JROF,JLEV-1)
        PREM  (JROF     )= PREM  (JROF     )-ZGT5*ZGPHM(JROF,JLEV-1)
        ZGT= - PRE5M(JROF)*ZGPHM(JROF,JLEV-1)
        ZGPHL (JROF,JLEV)= ZGPHL(JROF,JLEV) +ZGPHL(JROF,JLEV-1)
        PRTL  (JROF,JLEV)= PRTL  (JROF,JLEV)&
         &+PLNPR5(JROF,JLEV)*ZGPHL(JROF,JLEV-1)
        PLNPR (JROF,JLEV)= PLNPR (JROF,JLEV)&
         &+PRT5L (JROF,JLEV)*ZGPHL(JROF,JLEV-1)
        PREL  (JROF     )= PREL  (JROF     )-ZGT5*ZGPHL(JROF,JLEV-1)
        ZGT=ZGT- PRE5L(JROF)*ZGPHL(JROF,JLEV-1)
        PRPP  (JROF,JLEV)= PRPP  (JROF,JLEV)+PVC(JLEV)*PRT5(JROF,JLEV)*ZGT
        PRT   (JROF,JLEV)= PRT   (JROF,JLEV)+PVC(JLEV)*PRPP5(JROF,JLEV)*ZGT
      ENDDO
    ENDDO
  ENDIF

ELSEIF(NDLNPR == 1) THEN

  DO JLEV=2,KFLEV
    DO JROF=KSTART,KPROF
      ZGT5= PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)*(_ONE_ &
       &+_HALF_*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))
      ZGPHM (JROF,JLEV)= ZGPHM(JROF,JLEV) +ZGPHM(JROF,JLEV-1)
      PRTM  (JROF,JLEV)= PRTM  (JROF,JLEV)&
       &+PLNPR5(JROF,JLEV)*ZGPHM(JROF,JLEV-1)
      PLNPR (JROF,JLEV)= PLNPR (JROF,JLEV)&
       &+PRT5M (JROF,JLEV)*ZGPHM(JROF,JLEV-1)
      PREM  (JROF     )= PREM  (JROF     )-ZGT5*ZGPHM(JROF,JLEV-1)
      ZGT= - PRE5M(JROF)*ZGPHM(JROF,JLEV-1)
      ZGPHL (JROF,JLEV)= ZGPHL(JROF,JLEV) +ZGPHL(JROF,JLEV-1)
      PRTL  (JROF,JLEV)= PRTL  (JROF,JLEV)&
       &+PLNPR5(JROF,JLEV)*ZGPHL(JROF,JLEV-1)
      PLNPR (JROF,JLEV)= PLNPR (JROF,JLEV)&
       &+PRT5L (JROF,JLEV)*ZGPHL(JROF,JLEV-1)
      PREL  (JROF     )= PREL  (JROF     )-ZGT5*ZGPHL(JROF,JLEV-1)
      ZGT=ZGT- PRE5L(JROF)*ZGPHL(JROF,JLEV-1)
      PRPP  (JROF,JLEV)= PRPP  (JROF,JLEV)&
       &+PVC(JLEV)*PRT5(JROF,JLEV)*ZGT &
       &*(_ONE_+_HALF_*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))
      PRT   (JROF,JLEV)= PRT   (JROF,JLEV)&
       &+PVC(JLEV)*PRPP5(JROF,JLEV)*ZGT &
       &*(_ONE_+_HALF_*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))
      PLNPR(JROF,JLEV)=PLNPR(JROF,JLEV)+_HALF_*ZGT*PVC(JLEV)&
       &*PRPP5(JROF,JLEV)*PRT5(JROF,JLEV)
      PALPH(JROF,JLEV)=PALPH(JROF,JLEV)-ZGT*PVC(JLEV)&
       &*PRPP5(JROF,JLEV)*PRT5(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

DO JROF=KSTART,KPROF
  ZGPHL(JROF,KFLEV)=_ZERO_
  ZGPHM(JROF,KFLEV)=_ZERO_
ENDDO
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPGRPAD
