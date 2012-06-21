SUBROUTINE ESRLXT1 (KPROMA,KSTART,KPROF,KFLEV,KGALEF &
 &,PALFA,PGM &
 &,PUT3,PVT3,PTT3,PQT3,PO3T3,PLT3,PIT3,PSPD3,PSVD3,PSVT3,PSPT3 &
 &,PVIDT3,PUT3L,PVT3L,PTT3L,PTT3M,PSPD3L,PSPD3M,PSPT3L,PSPT3M &
 &,PUT1,PVT1,PTT1,PQT1,PO3T1,PLT1,PIT1,PSPD1,PSVD1,PSVT1,PSPT1)

!**** *ESRLXT1* - Coupling of variables at time t1

!     Purpose : Add the contribution of large-scale fields
!     -------   to obtain modified value of state 1 variable with
!               semi-implicit correction.

!** Interface :
!   ----------
!              *CALL* *ESRLXT1(....)
!              Explicit arguments :
!              -------------------
!              KPROMA : first dimension of arrays (horizontal)
!              KFLEV  : number of levels
!              KSTART : beginning of loops (full packet)
!              KPROF  : end of loops       (full packet)
!              KGALEF : number of effective alpha functions

!              PALFA  : alpha functions
!    LARGE SCALE FIELDS:
!              PUT3      : zonal wind large scale
!              PVT3      : meridional wind large scale
!              PTT3      : temperature large scale
!              PQT3      : humidity large scale
!              PO3T3     : thermodynamical ozone large scale
!              PLT3      : liquid water large scale
!              PIT3      : ice          large scale
!              PSPD3     : pressure deparure   (nh dyn) large scale
!              PSVD3     : vertical divergence (nh dyn) large scale
!              PSVT3     : passiv scalars large scale
!              PSPT3     : surface pressure variable large scale
!          Large scale fields for semi-implicit correction:
!              PVIDT3    : divergence
!              PUT3L
!              PVT3L
!              PTT3L
!              PTT3M
!              PSPD3L
!              PSPD3M
!              PSPT3L
!              PSPT3M
!      T1 FIELDS:
!              PUT1      : zonal wind time t1
!              PVT1      : meridional wind time t1
!              PTT1      : temperature time t1
!              PQT1      : humidity time t1
!              PO3T1     : thermodynamical ozone time t1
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
!            ESEIMPLS:  semi-implicit correction on large-scale fields
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        G. Radnoti CNRM/GMAP
!          /Entirely following the structure in ESRLX by A.J./
!     Modifications.
!     -------------
!        Original : 14/01/1994
!        09/02/95 : R. Bubnova: new variables
!        Modified : 95-06-03  F90-LD
!        Modified : 96-06-12  L.D. ->AL06
!        C. Fischer 00-07-06  change cdonf4/='N' into /='S' (pred/corr)
!        Modified : 01-03-15 M. Szczech  thermodynamical ozone
!        13-10-2002, J. Masek: PC bugfix.
!        A. Bogatchev : 03-05-01 B-level - add npsp in tests
!----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,LNHDYN   ,LPC_FULL
USE YOMDYN   , ONLY : TDT      ,NCURRENT_ITER
USE YOMDIM   , ONLY : NFPASS   ,LSPL     ,LSPI     ,LSPO3
USE YEMBICU  , ONLY : NFALFA

USE YOMMP    , ONLY : NPSP
USE YOMLUN   , ONLY : NULOUT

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
REAL_B :: PO3T3(KPROMA,KFLEV)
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
REAL_B :: PO3T1(KPROMA,KFLEV)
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
INTEGER_M :: IALFI, IALFL, IALFP, IALFQ, IALFO3, IALFS, IALFT,&
             &IALFU, IALPD, IALVD, JFLD, JLEV, JPRO, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZDT


!*     MISCELANEOUS INITIALIZATION

!     POINTERS IN ALPHA FUNCTIONS ARRAYS

IALFU = MIN(NFALFA(1),KGALEF)
IALFT = MIN(NFALFA(2),KGALEF)
IALFQ = MIN(NFALFA(3),KGALEF)
IALFP = MIN(NFALFA(4),KGALEF)
IF (LNHDYN) THEN
  IALPD = MIN(NFALFA(5),KGALEF)
  IALVD = MIN(NFALFA(6),KGALEF)
ENDIF
IF (LSPO3) THEN
  IALFO3 = IALFQ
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

IF(NCONF/100 /= 7.AND.(NCURRENT_ITER.EQ.0.OR.LPC_FULL)) THEN
!     No semi implicit corection in case of CANARI and ITERATIVE step

!     1. SEMI IMPLICIT CORRECTION ON LARGE SCALE FIELDS

  ZDT=TDT

  CALL ESEIMPLS(KPROMA,KSTART,KPROF,ZDT,PGM &
   &,PUT3 ,PVT3 ,PTT3 ,PSPD3 ,PSVD3 &
   &,PUT3L,PVT3L,PTT3L,PSPD3L,PSPT3L &
   &,PVIDT3     ,PTT3M,PSPD3M,PSPT3M &
   &,ZUSIC,ZVSIC,ZTSIC,ZPDSIC,ZVDSIC,ZSPSIC)

  DO JLEV=1,KFLEV
    DO JPRO=KSTART,KPROF
      PUT3(JPRO,JLEV)=PUT3(JPRO,JLEV)+ZUSIC(JPRO,JLEV)
      PVT3(JPRO,JLEV)=PVT3(JPRO,JLEV)+ZVSIC(JPRO,JLEV)
      PTT3(JPRO,JLEV)=PTT3(JPRO,JLEV)+ZTSIC(JPRO,JLEV)
      IF(LNHDYN) THEN
        PSPD3(JPRO,JLEV)=PSPD3(JPRO,JLEV)+ZPDSIC(JPRO,JLEV)
        PSVD3(JPRO,JLEV)=PSVD3(JPRO,JLEV)+ZVDSIC(JPRO,JLEV)
      ENDIF
    ENDDO
  ENDDO

  IF(NPSP==1) THEN
    DO JPRO=KSTART,KPROF
      PSPT3(JPRO)=PSPT3(JPRO)+ZSPSIC(JPRO)
    ENDDO
  ENDIF
!*
ENDIF

!--------------------------------------------------------------------
!     2.  COUPLING

DO JLEV = 1, KFLEV
  DO JROF = KSTART, KPROF
! U-component
    PUT1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFU))* PUT1(JROF,JLEV) +&
     &PALFA(JROF,IALFU) * PUT3(JROF,JLEV)
! V-component
    PVT1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFU))* PVT1(JROF,JLEV) +&
     &PALFA(JROF,IALFU) * PVT3(JROF,JLEV)
! Temperature
    PTT1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFT))* PTT1(JROF,JLEV) +&
     &PALFA(JROF,IALFT) * PTT3(JROF,JLEV)
! Q: specific humidity
    PQT1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFQ))* PQT1(JROF,JLEV) +&
     &PALFA(JROF,IALFQ) * PQT3(JROF,JLEV)
    IF (LNHDYN) THEN
! Pressure departure
      PSPD1(JROF,JLEV)=(_ONE_-PALFA(JROF,IALPD))* PSPD1(JROF,JLEV)+&
       &PALFA(JROF,IALPD) * PSPD3(JROF,JLEV)
! Vertical divergence
      PSVD1(JROF,JLEV)=(_ONE_-PALFA(JROF,IALVD))* PSVD1(JROF,JLEV)+&
       &PALFA(JROF,IALVD) * PSVD3(JROF,JLEV)
    ENDIF
  ENDDO
ENDDO

! Surface pressure

IF(NPSP==1) THEN
  DO JROF = KSTART, KPROF
    PSPT1(JROF) =(_ONE_-PALFA(JROF,IALFP))* PSPT1(JROF) +&
     &PALFA(JROF,IALFP) * PSPT3(JROF)
  ENDDO
ENDIF

! Ozone

IF (LSPO3) THEN
  DO JLEV = 1, KFLEV
    DO JROF = KSTART,KPROF
      PO3T1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFO3))* PO3T1(JROF,JLEV) +&
       &PALFA(JROF,IALFO3) * PO3T3(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! Liquid water

IF (LSPL) THEN
  DO JLEV = 1, KFLEV
    DO JROF = KSTART,KPROF
      PLT1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFL))* PLT1(JROF,JLEV) +&
       &PALFA(JROF,IALFL) * PLT3(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! Ice

IF (LSPI) THEN
  DO JLEV = 1, KFLEV
    DO JROF = KSTART,KPROF
      PIT1(JROF,JLEV) =(_ONE_-PALFA(JROF,IALFI))* PIT1(JROF,JLEV) +&
       &PALFA(JROF,IALFI) * PIT3(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! Passive scalars

DO JFLD = 1, NFPASS
  DO JLEV = 1, KFLEV
    DO JROF = KSTART, KPROF
      PSVT1(JROF,JLEV,JFLD) =(_ONE_-PALFA(JROF,IALFS)) *&
       &PSVT1(JROF,JLEV,JFLD) +&
       &PALFA(JROF,IALFS)*PSVT3(JROF,JLEV,JFLD)
    ENDDO
  ENDDO
ENDDO

RETURN
END SUBROUTINE ESRLXT1
