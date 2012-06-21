SUBROUTINE GPSPNG(KSTART,KPROF,&
    &PUT0,PUT0L,PVT0,PVT0L,PDIVT0,PVORT0,&
    &PTT0,PTT0L,PTT0M,PQT0,PQT0L,PQT0M,&
    &PO3T0,PO3T0L,PO3T0M,&
    &PLT0,PLT0L,PLT0M,&
    &PIT0,PIT0L,PIT0M,&
    &PAT0,&
    &PSPD0,PSPD0L,PSPD0M,&
    &PSVD0,PSVD0L,PSVD0M,&
    &PSVT0,PSVT0L,PSVT0M,&
! for vertical velocity calculation
    &POROGL,POROGM,POROGLL,POROGMM,POROGLM,&
    &PSIDPHI &
    &)

!**** *GPSPNG* - Sponge in grid point for plane version of model

!     Purpose.
!     --------
!           Perform "coupling" towards background values in upper
!           troposphere

!**   Interface.
!     ----------
!        *CALL* *GPSPNG(...)

!        Explicit arguments :
!        --------------------
!                              KSTART  - start of work
!                              KPROF   - depth of work
!                              P..T0   - timestep t

!        Implicit arguments :  None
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
!        Jozef Vivoda  *SHMI*

!     Modifications.
!     --------------
!      Original : 15-05-1999
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,NPROMA   ,&
            &LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,LGPA    ,&
            &LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA    ,&
            &LUVDER   ,LGRAQ    ,LVOR     ,NPROMNH
USE YOMCT0   , ONLY : LNHDYN
USE YOMPONG  , ONLY : REPONGF  ,REPONGH  ,RU00     ,RV00     ,RT00     ,RSV00


IMPLICIT NONE

INTEGER_M :: KSTART,KPROF
REAL_B :: PUT0(NPROMA,NFLEVG),PUT0L(NPROMA,NFLEVG)
REAL_B :: PVT0(NPROMA,NFLEVG),PVT0L(NPROMA,NFLEVG)
REAL_B :: PDIVT0(NPROMA,NFLEVG),PVORT0(NPROMA,NFLEVG)
REAL_B :: PTT0(NPROMA,NFLEVG),PTT0L(NPROMA,NFLEVG),PTT0M(NPROMA,NFLEVG)
REAL_B :: PQT0(NPROMA,NFLEVG),PQT0L(NPROMA,NFLEVG),PQT0M(NPROMA,NFLEVG)
REAL_B :: PLT0(NPROMA,NFLEVG),PLT0L(NPROMA,NFLEVG),PLT0M(NPROMA,NFLEVG)
REAL_B :: PIT0(NPROMA,NFLEVG),PIT0L(NPROMA,NFLEVG),PIT0M(NPROMA,NFLEVG)
REAL_B :: PAT0(NPROMA,NFLEVG)
REAL_B :: PO3T0(NPROMA,NFLEVG),PO3T0L(NPROMA,NFLEVG),PO3T0M(NPROMA,NFLEVG)
REAL_B :: PSVT0(NPROMA,NFLEVG,NFPASS),PSVT0L(NPROMA,NFLEVG,NFPASS),&
     &PSVT0M(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPD0(NPROMA,NFLEVG),PSPD0L(NPROMA,NFLEVG),PSPD0M(NPROMA,NFLEVG)
REAL_B :: PSVD0(NPROMA,NFLEVG),PSVD0L(NPROMA,NFLEVG),PSVD0M(NPROMA,NFLEVG)

REAL_B :: POROGL(NPROMA) ,POROGM(NPROMA)
REAL_B :: POROGLL(NPROMNH),POROGMM(NPROMNH)
REAL_B :: POROGLM(NPROMNH)
REAL_B :: PSIDPHI(NFLEVG)

REAL_B :: ZALPHAF,ZALPHAH
INTEGER_M :: JK,JL,JVAR

! * JV variables for NH to perform sponge on vertical velocity
! * JV rather than on pseudovertical divergence

!   ZW(NPROMA,0:NFLEVG)  - g * vertical velocity
!   ZWL(NPROMA,0:NFLEVG) - g * vertical velocity x-derivative
!   ZWM(NPROMA,0:NFLEVG) - g * vertical velocity y-derivative

! LOCAL VARIABLE

REAL_B :: ZW(NPROMA,0:NFLEVG)
REAL_B :: ZWL(NPROMA,0:NFLEVG)
REAL_B :: ZWM(NPROMA,0:NFLEVG)

REAL_B :: ZUT0M,ZVT0M

!*-------------------------------------------------------------------

!*       0. CALCULATE vertical velocity for NH
!           ----------------------------

IF(LNHDYN) THEN
  DO JL=KSTART,KPROF

! * calculate derivatives in y-direction

    ZUT0M = PVT0L (JL,NFLEVG) - PVORT0(JL,NFLEVG)
    ZVT0M = PDIVT0(JL,NFLEVG) - PUT0L (JL,NFLEVG)

! * bottom level

    ZW (JL,NFLEVG)=PUT0 (JL,NFLEVG)*POROGL (JL) +&
     &PVT0 (JL,NFLEVG)*POROGM (JL)

    ZWL(JL,NFLEVG)=PUT0L(JL,NFLEVG)*POROGL (JL) +&
     &PUT0 (JL,NFLEVG)*POROGLL(JL) +&
     &PVT0L(JL,NFLEVG)*POROGM (JL) +&
     &PVT0 (JL,NFLEVG)*POROGLM(JL)

    ZWM(JL,NFLEVG)=ZUT0M            *POROGL (JL) +&
     &PUT0 (JL,NFLEVG)*POROGLM(JL) +&
     &ZVT0M            *POROGM (JL) +&
     &PVT0 (JL,NFLEVG)*POROGMM(JL)

! * free atmosphere except top

    DO JK=NFLEVG,2,-1
      ZW(JL,JK-1)= ZW(JL,JK)+ PSVD0(JL,JK) * PSIDPHI(JK)
      ZWL(JL,JK-1)= ZWL(JL,JK)+ PSVD0L(JL,JK) * PSIDPHI(JK)
      ZWM(JL,JK-1)= ZWM(JL,JK)+ PSVD0M(JL,JK) * PSIDPHI(JK)
    ENDDO

! * top half level

    ZW(JL,0)=ZW(JL,1) + PSVD0(JL,1)*PSIDPHI(1)
    ZWL(JL,0)=ZWL(JL,1) + PSVD0L(JL,1)*PSIDPHI(1)
    ZWM(JL,0)=ZWM(JL,1) + PSVD0M(JL,1)*PSIDPHI(1)

  ENDDO
ENDIF

!*-------------------------------------------------------------------
!*       1. PERFORM SPONGE CALCULATION
!           ----------------------------

! * top level for vertical velocity

IF(LNHDYN)THEN
  DO JL=KSTART,KPROF
    ZALPHAH = _ONE_ - REPONGH(0)
    ZW(JL,0) =ZALPHAH*ZW(JL,0)
    ZWL(JL,0)=ZALPHAH*ZWL(JL,0)
    ZWM(JL,0)=ZALPHAH*ZWM(JL,0)
  ENDDO
ENDIF

DO JK=1,NFLEVG
  ZALPHAF = _ONE_ - REPONGF(JK)
  ZALPHAH = _ONE_ - REPONGH(JK)
  DO JL=KSTART,KPROF
    PUT0(JL,JK)   = ZALPHAF*PUT0(JL,JK)+REPONGF (JK)*RU00
    PVT0(JL,JK)   = ZALPHAF*PVT0(JL,JK)+REPONGF (JK)*RV00
    PDIVT0(JL,JK) = ZALPHAF*PDIVT0(JL,JK)
    IF(LVOR) THEN
      PVORT0(JL,JK) = ZALPHAF*PVORT0(JL,JK)
    ENDIF
    IF(LUVDER) THEN
      PUT0L(JL,JK)   = ZALPHAF*PUT0L(JL,JK)
      PVT0L(JL,JK)   = ZALPHAF*PVT0L(JL,JK)
    ENDIF
    IF(NFTHER >= 1) THEN
      PTT0(JL,JK)   = ZALPHAF*PTT0(JL,JK)+REPONGF (JK)*RT00
      PTT0L(JL,JK)   = ZALPHAF*PTT0L(JL,JK)
      PTT0M(JL,JK)   = ZALPHAF*PTT0M(JL,JK)
    ENDIF
    IF(LSPQ.OR.LGPQ) THEN
      PQT0(JL,JK)   = ZALPHAF*PQT0(JL,JK)
      IF(LGRAQ) THEN
        PQT0L(JL,JK)   = ZALPHAF*PQT0L(JL,JK)
        PQT0M(JL,JK)   = ZALPHAF*PQT0M(JL,JK)
      ENDIF
    ENDIF
    IF(LSPO3.OR.LGPO3) THEN
      PO3T0(JL,JK)   = ZALPHAF*PO3T0(JL,JK)
      PO3T0L(JL,JK)   = ZALPHAF*PO3T0L(JL,JK)
      PO3T0M(JL,JK)   = ZALPHAF*PO3T0M(JL,JK)
    ENDIF
    IF(LSPL.OR.LGPL) THEN
      PLT0(JL,JK)   = ZALPHAF*PLT0(JL,JK)
      IF(LGRAQ) THEN
        PLT0L(JL,JK)   = ZALPHAF*PLT0L(JL,JK)
        PLT0M(JL,JK)   = ZALPHAF*PLT0M(JL,JK)
      ENDIF
    ENDIF
    IF(LSPI.OR.LGPI) THEN
      PIT0(JL,JK)   = ZALPHAF*PIT0(JL,JK)
      IF(LGRAQ) THEN
        PIT0L(JL,JK)   = ZALPHAF*PIT0L(JL,JK)
        PIT0M(JL,JK)   = ZALPHAF*PIT0M(JL,JK)
      ENDIF
    ENDIF
    IF(LSPA.OR.LGPA) THEN
      PAT0(JL,JK)   = ZALPHAF*PAT0(JL,JK)
    ENDIF
    IF(LNHDYN) THEN
      PSPD0(JL,JK)   = ZALPHAF*PSPD0(JL,JK)
      PSPD0L(JL,JK)   = ZALPHAF*PSPD0L(JL,JK)
      PSPD0M(JL,JK)   = ZALPHAF*PSPD0M(JL,JK)

      ZW(JL,JK) =ZALPHAH*ZW(JL,JK)
      ZWL(JL,JK)=ZALPHAH*ZWL(JL,JK)
      ZWM(JL,JK)=ZALPHAH*ZWM(JL,JK)

! * backward transformation into pseudovertical divergence

      PSVD0(JL,JK) = (ZW (JL,JK-1)-ZW (JL,JK))/PSIDPHI(JK)
      PSVD0L(JL,JK) =(ZWL(JL,JK-1)-ZWL(JL,JK))/PSIDPHI(JK)
      PSVD0M(JL,JK) =(ZWM(JL,JK-1)-ZWM(JL,JK))/PSIDPHI(JK)
    ENDIF
  ENDDO
ENDDO

DO JVAR=1,NFPASS
  DO JK=1,NFLEVG
    ZALPHAF = _ONE_ - REPONGF(JK)
    ZALPHAH = _ONE_ - REPONGH(JK)
    DO JL=KSTART,KPROF
      PSVT0(JL,JK,JVAR)   = ZALPHAF*PSVT0(JL,JK,JVAR)+REPONGF (JK)*RSV00
      PSVT0L(JL,JK,JVAR)   = ZALPHAF*PSVT0L(JL,JK,JVAR)
      PSVT0M(JL,JK,JVAR)   = ZALPHAF*PSVT0M(JL,JK,JVAR)
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPSPNG
