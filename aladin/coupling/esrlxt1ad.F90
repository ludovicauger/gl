SUBROUTINE ESRLXT1AD(KPROMA,KSTART,KPROF,KFLEV,KGALEF &
 &,PALFA,PGM &
 &,PUT3,PVT3,PTT3,PQT3,PLT3,PIT3,PSPD3,PSVD3,PSVT3,PSPT3 &
 &,PVIDT3,PUT3L,PVT3L,PTT3L,PTT3M,PSPD3L,PSPD3M,PSPT3L,PSPT3M &
 &,PUT1,PVT1,PTT1,PQT1,PLT1,PIT1,PSPD1,PSVD1,PSVT1,PSPT1)

!**** *ESRLXT1AD* - Adjoint of the Coupling of variables at time t1

!     Purpose : Add the contribution of large-scale fields
!     -------   to obtain modified value of state 1 variable with
!               semi-implicit correction.

!** Interface :
!   ----------
!              *CALL* *ESRLXT1AD(....)
!              Explicit arguments :
!              -------------------
!              KPROMA : first dimension of arrays (horizontal)
!              KFLEV  : number of levels
!              KSTART : beginning of loops (full packet)
!              KPROF  : end of loops       (full packet)
!              KGALEF : number of effective alpha functions

!              PALFA  : alpha functions
!    SENSITIVITIES TO LARGE SCALE FIELDS:
!              PUT3      : zonal wind large scale
!              PVT3      : meridional wind large scale
!              PTT3      : temperature large scale
!              PQT3      : humidity large scale
!              PLT3      : liquid water large scale
!              PIT3      : ice          large scale
!              PSPD3     : pressure deparure   (nh dyn) large scale
!              PSVD3     : vertical divergence (nh dyn) large scale
!              PSVT3     : passiv scalars large scale
!              PSPT3     : surface pressure variable large scale
!    Large scale fields for semi-implicit "sensitive" correction:
!              PVIDT3    : divergence
!              PUT3L
!              PVT3L
!              PTT3L
!              PTT3M
!              PSPD3L
!              PSPD3M
!              PSPT3L
!              PSPT3M
!      SENSITIVITIES TO T1 FIELDS:
!              PUT1      : zonal wind time t1
!              PVT1      : meridional wind time t1
!              PTT1      : temperature time t1
!              PQT1      : humidity time t1
!              PLT1      : liquid water time t1
!              PIT1      : ice          time t1
!              PSPD1     : pressure deparure   (nh dyn) time t1
!              PSVD1     : vertical divergence (nh dyn) time t1
!              PSVT1     : passiv scalars time t1
!              PSPT1     : surface pressure variable time t1

!          Implicit arguments :  Dimensions,
!          -------------------   indirect addressing array for alpha
!     Method.
!     ------
!     Externals.
!     ---------
!            ESEIMPLSAD:  semi-implicit correction on large-scale fields
!     Reference.
!     ---------
!     Gustafsson et al.: "Sensitivity of forecast errors to initial and
!                         lateral boundary conditions"
!     in Tellus, vol. 50A, pp 167-185, 1998
!     Author.
!     ------
!        C. Fischer CNRM/GMAP

!     Modifications.
!     -------------
!        Original : 1998-11-19
!                   after esrlxt1 from cycle AL09
!        C. Fischer 00-07-06 change cdonf4/='N' into /='S' (pred/corr)
!----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,LNHDYN
USE YOMDYN   , ONLY : TDT      ,NCURRENT_ITER
USE YOMDIM   , ONLY : NFPASS   ,LSPL     ,LSPI
USE YEMBICU  , ONLY : NFALFA


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KGALEF
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART




REAL_B :: PALFA (KPROMA,KGALEF)

REAL_B :: PUT3(KPROMA,KFLEV)
REAL_B :: PVT3(KPROMA,KFLEV)
REAL_B :: PTT3(KPROMA,KFLEV)
REAL_B :: PQT3(KPROMA,KFLEV)
REAL_B :: PLT3(KPROMA,KFLEV)
REAL_B :: PIT3(KPROMA,KFLEV)
REAL_B :: PSPD3(KPROMA,KFLEV)
REAL_B :: PSVD3(KPROMA,KFLEV)
REAL_B :: PSVT3(KPROMA,KFLEV,NFPASS)
REAL_B :: PSPT3(KPROMA)
REAL_B :: PVIDT3(KPROMA,KFLEV)
REAL_B :: PUT3L(KPROMA,KFLEV)
REAL_B :: PVT3L(KPROMA,KFLEV)
REAL_B :: PTT3L(KPROMA,KFLEV)
REAL_B :: PTT3M(KPROMA,KFLEV)
REAL_B :: PSPD3L(KPROMA,KFLEV)
REAL_B :: PSPD3M(KPROMA,KFLEV)
REAL_B :: PSPT3L(KPROMA)
REAL_B :: PSPT3M(KPROMA)

REAL_B :: PUT1(KPROMA,KFLEV)
REAL_B :: PVT1(KPROMA,KFLEV)
REAL_B :: PTT1(KPROMA,KFLEV)
REAL_B :: PQT1(KPROMA,KFLEV)
REAL_B :: PLT1(KPROMA,KFLEV)
REAL_B :: PIT1(KPROMA,KFLEV)
REAL_B :: PSPD1(KPROMA,KFLEV)
REAL_B :: PSVD1(KPROMA,KFLEV)
REAL_B :: PSVT1(KPROMA,KFLEV,NFPASS)
REAL_B :: PSPT1(KPROMA)

REAL_B :: ZUSIC(KPROMA,KFLEV)
REAL_B :: ZVSIC(KPROMA,KFLEV)
REAL_B :: ZTSIC(KPROMA,KFLEV)
REAL_B :: ZPDSIC(KPROMA,KFLEV)
REAL_B :: ZVDSIC(KPROMA,KFLEV)
REAL_B :: ZSPSIC(KPROMA)

REAL_B :: PGM(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IALFI, IALFL, IALFP, IALFQ, IALFS, IALFT,&
             &IALFU, IALPD, IALVD, JFLD, JLEV, JPRO, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZDT


!*     MISCELANEOUS INITIALIZATION

ZUSIC(:,:) = _ZERO_
ZVSIC(:,:) = _ZERO_
ZTSIC(:,:) = _ZERO_
ZPDSIC(:,:) = _ZERO_
ZVDSIC(:,:) = _ZERO_
ZSPSIC(:) = _ZERO_

!     POINTERS IN ALPHA FUNCTIONS ARRAYS

IALFU = MIN(NFALFA(1),KGALEF)
IALFT = MIN(NFALFA(2),KGALEF)
IALFQ = MIN(NFALFA(3),KGALEF)
IALFP = MIN(NFALFA(4),KGALEF)
IF (LNHDYN) THEN
  IALPD = MIN(NFALFA(5),KGALEF)
  IALVD = MIN(NFALFA(6),KGALEF)
ENDIF
IF (LSPL) THEN
  IALFL = IALFQ
ENDIF
IF (LSPI) THEN
  IALFI = IALFQ
ENDIF
IALFS = IALFQ

!*
!--------------------------------------------------------------------

!--------------------------------------------------------------------
!     2.  COUPLING

DO JLEV = 1, KFLEV
  DO JROF = KSTART, KPROF
! U-component
    PUT3(JROF,JLEV) =PALFA(JROF,IALFU) * PUT1(JROF,JLEV)
    PUT1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFU))* PUT1(JROF,JLEV)
! V-component
    PVT3(JROF,JLEV) =PALFA(JROF,IALFU) * PVT1(JROF,JLEV)
    PVT1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFU))* PVT1(JROF,JLEV)
! Temperature
    PTT3(JROF,JLEV) =PALFA(JROF,IALFT) * PTT1(JROF,JLEV)
    PTT1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFT))* PTT1(JROF,JLEV)
! Q: specific humidity
    PQT3(JROF,JLEV) =PALFA(JROF,IALFQ) * PQT1(JROF,JLEV)
    PQT1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFQ))* PQT1(JROF,JLEV)
    IF (LNHDYN) THEN
! Pressure departure
      PSPD3(JROF,JLEV) =PALFA(JROF,IALPD) * PSPD1(JROF,JLEV)
      PSPD1(JROF,JLEV)=(_ONE_-PALFA(JROF,IALPD))* PSPD1(JROF,JLEV)
! Vertical divergence
      PSVD3(JROF,JLEV) =PALFA(JROF,IALVD) * PSVD1(JROF,JLEV)
      PSVD1(JROF,JLEV)=(_ONE_-PALFA(JROF,IALVD))* PSVD1(JROF,JLEV)
    ENDIF
  ENDDO
ENDDO

! Surface pressure

DO JROF = KSTART, KPROF
  PSPT3(JROF) =PALFA(JROF,IALFP) * PSPT1(JROF)
  PSPT1(JROF) =(_ONE_-PALFA(JROF,IALFP))* PSPT1(JROF)
ENDDO

! Liquid water

IF (LSPL) THEN
  DO JLEV = 1, KFLEV
    DO JROF = KSTART,KPROF
      PLT3(JROF,JLEV) =PALFA(JROF,IALFL) * PLT1(JROF,JLEV)
      PLT1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFL))* PLT1(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! Ice

IF (LSPI) THEN
  DO JLEV = 1, KFLEV
    DO JROF = KSTART,KPROF
      PIT3(JROF,JLEV) =PALFA(JROF,IALFI) * PIT1(JROF,JLEV)
      PIT1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFI))* PIT1(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! Passive scalars

DO JFLD = 1, NFPASS
  DO JLEV = 1, KFLEV
    DO JROF = KSTART, KPROF
      PSVT3(JROF,JLEV,JFLD) =PALFA(JROF,IALFS) *PSVT1(JROF,JLEV,JFLD)
      PSVT1(JROF,JLEV,JFLD) =(_ONE_-PALFA(JROF,IALFS)) *PSVT1(JROF,JLEV,JFLD)
    ENDDO
  ENDDO
ENDDO

!--------------------------------------------------------------------
!     1. SEMI IMPLICIT CORRECTION ON LARGE SCALE FIELDS

IF(NCONF/100 /= 7.AND.NCURRENT_ITER.EQ.0) THEN
!     No semi implicit corection in case of CANARI and ITERATIVE step

  ZDT=TDT

  DO JLEV=1,KFLEV
    DO JPRO=KSTART,KPROF
      ZUSIC(JPRO,JLEV) = PUT3(JPRO,JLEV)
      ZVSIC(JPRO,JLEV) = PVT3(JPRO,JLEV)
      ZTSIC(JPRO,JLEV) = PTT3(JPRO,JLEV)
      IF(LNHDYN) THEN
        ZPDSIC(JPRO,JLEV) = PSPD3(JPRO,JLEV)
        ZVDSIC(JPRO,JLEV) = PSVD3(JPRO,JLEV)
      ENDIF
    ENDDO
  ENDDO

  DO JPRO=KSTART,KPROF
    ZSPSIC(JPRO) = PSPT3(JPRO)
  ENDDO

  CALL ESEIMPLSAD(KPROMA,KSTART,KPROF,ZDT,PGM &
   &,PUT3 ,PVT3 ,PTT3 ,PSPD3 ,PSVD3 &
   &,PUT3L,PVT3L,PTT3L,PSPD3L,PSPT3L &
   &,PVIDT3     ,PTT3M,PSPD3M,PSPT3M &
   &,ZUSIC,ZVSIC,ZTSIC,ZPDSIC,ZVDSIC,ZSPSIC)
!*
ENDIF

RETURN
END SUBROUTINE ESRLXT1AD
