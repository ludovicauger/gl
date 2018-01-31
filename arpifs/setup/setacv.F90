SUBROUTINE SETACV(YDGEOMETRY, YDMTRAJ, YDFIELDS, YDMODEL, YD_BACKGROUND, YD_JB_STRUCT)

!**** *SETACV*   - Routine to initialize augmented control variable 
!*               common - YOMACV

!     Purpose.
!     --------
!           Initialize YOMACV
!
!**   Interface.
!     ----------
!        *CALL* *SETACV*

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Sebastien Massart ECMWF  2017-10-05

!     Modifications.
!     --------------
!     End Modifications
!     ------------------------------------------------------------------

USE PARKIND1     , ONLY : JPIM, JPRB
USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE MTRAJ_MOD    , ONLY : MTRAJ
USE FIELDS_MOD   , ONLY : FIELDS
USE YOMTRAJ      , ONLY : TRAJ_TYPE
USE YOMJG        , ONLY : TYPE_JB_STRUCT
USE YOMACV       , ONLY : NACV, LACV_LOC_LAP_LNSP, LACV_LOC_LAP_VOD, &
                        & RACVS, RACVE_SQRT_TAP, RACVS_SQRT_TAP, &
                        & RACV_VLOC_MAT, RTAPER_ACV_BOTTOM, RTAPER_ACV_TOP, &
                        & NACV_LOC_VSCALE, LTAPER_ACV_WEIGHT
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK

!     -----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(TRAJ_TYPE)     ,INTENT(IN)    :: YD_BACKGROUND
TYPE(TYPE_JB_STRUCT),INTENT(INOUT) :: YD_JB_STRUCT

REAL(KIND=JPRB)    :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: IACV

!     ------------------------------------------------------------------

#include "suinep.intfb.h"
#include "suprfep.intfb.h"
#include "suineplap.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SETACV',0,ZHOOK_HANDLE)


ASSOCIATE(YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG,NGPTOT=>YDGEM%NGPTOT)
!
!       1.    Set up ensemble perturbation
!
DO IACV = 1, NACV
  CALL SUINEP(YDGEOMETRY,YD_JB_STRUCT,IACV)
ENDDO
!
!       2.    Calculate the global mean profile of background error
!             from the ensemble perturbation
!
CALL SUPRFEP(YDGEOMETRY,YD_JB_STRUCT)
!
!       3.    Apply laplacian (or inverse) to perturbation
!
IF ((LACV_LOC_LAP_LNSP).OR.(LACV_LOC_LAP_VOD)) &
  & CALL SUINEPLAP(YDGEOMETRY,YD_JB_STRUCT)
!
!       4.    Set up ensemble/static weight
!
ALLOCATE(RACVE_SQRT_TAP(NFLEVG))
ALLOCATE(RACVS_SQRT_TAP(NFLEVG))
IF (LTAPER_ACV_WEIGHT) THEN 
  CALL TAPER_WEIGHT_HYBRID()
ELSE   
  RACVS_SQRT_TAP(:) = SQRT(RACVS)
  RACVE_SQRT_TAP(:) = SQRT(1._JPRB - RACVS)
ENDIF  
!
!       5.    Set up vertical localization
!
IF (NACV_LOC_VSCALE>0_JPIM) THEN 
  ALLOCATE(RACV_VLOC_MAT(NGPTOT,NFLEVG,NFLEVG))
  CALL ACV_BUILD_VERTICAL_LOCALISATION()
ENDIF  


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SETACV',1,ZHOOK_HANDLE)

!      -----------------------------------------------------------------

CONTAINS

!      -----------------------------------------------------------------

REAL(KIND=JPRB) FUNCTION TAPER(PR)
 ! Gaspari-Cohn taper function.
 ! r should be positive, and normalized so taper = 0 at r = 1
 ! very close to exp(-(r/c)**2), where c = 0.388

 USE YOMHOOK      , ONLY : LHOOK, DR_HOOK

 IMPLICIT NONE
 
 REAL(KIND=JPRB), INTENT(IN) :: PR
 REAL(KIND=JPRB)             :: ZRR
 REAL(KIND=JPRB)             :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

 IF (LHOOK) CALL DR_HOOK('SETACV:TAPER',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

 ZRR = 2.*PR
 IF (PR <= 0.5_JPRB) THEN
    TAPER = ( ( ( -0.25_JPRB*ZRR +0.5_JPRB )*ZRR +0.625_JPRB )*ZRR -5.0_JPRB/3.0_JPRB )*ZRR**2 + 1.0_JPRB
 ELSEIF (PR < 1.0_JPRB) then
    TAPER = ( ( ( ( ZRR/12.0_JPRB -0.5_JPRB )*ZRR +0.625_JPRB )*ZRR +5.0_JPRB/3.0_JPRB )*ZRR -5.0_JPRB )*ZRR &
          & + 4.0_JPRB - 2.0_JPRB / (3.0_JPRB * ZRR)
 ELSE
    TAPER = 0.
 ENDIF

 IF (LHOOK) CALL DR_HOOK('SETACV:TAPER',1,ZHOOK_HANDLE)

END FUNCTION TAPER

!-----------------------------------------------------------------------

SUBROUTINE TAPER_WEIGHT_HYBRID()

!     ------------------------------------------------------------------

USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMLUN       , ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM)          :: ILEV
REAL(KIND=JPRB)             :: ZHOOK_HANDLE
REAL(KIND=JPRB)             :: ZP_00, ZDIST
REAL(KIND=JPRB),ALLOCATABLE :: ZVA(:), ZVB(:), ZP_REF(:), ZALPHATAPE(:), &
  &  ZACVE_SQUARE(:), ZACVS_SQUARE(:) 

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SETACV:TAPER_WEIGHT_HYBRID',0,ZHOOK_HANDLE)

ASSOCIATE(YDDIMV=>YDGEOMETRY%YRDIMV, YDVAB=>YDGEOMETRY%YRVAB)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)

!
! 1. Build vertical pressure coordinate from reference
! -----------------------------------------------------

  ZP_00  = 101325._JPRB

  ALLOCATE(ZVA(NFLEVG))
  ALLOCATE(ZVB(NFLEVG))
  ALLOCATE(ZP_REF(NFLEVG))

  ZVA(:) = 0.5_JPRB * (YDVAB%VAH(0:NFLEVG-1) + YDVAB%VAH(1:NFLEVG))  
  ZVB(:) = 0.5_JPRB * (YDVAB%VBH(0:NFLEVG-1) + YDVAB%VBH(1:NFLEVG))

  ZP_REF(:) = ZVA(:) + ZVB(:) * ZP_00 

  DEALLOCATE(ZVA)
  DEALLOCATE(ZVB)

!
! 2. Compute the tapering
! -----------------------


  ALLOCATE(ZALPHATAPE(NFLEVG))
  !
  DO ILEV = 1, NFLEVG
    IF (ZP_REF(ILEV) > RTAPER_ACV_BOTTOM) THEN
      ZALPHATAPE(ILEV)= 1._JPRB
    ELSEIF (ZP_REF(ILEV) < RTAPER_ACV_TOP) THEN
      ZALPHATAPE(ILEV)= 0._JPRB
    ELSE 
      ZDIST = ABS(LOG(ZP_REF(ILEV))-LOG(RTAPER_ACV_BOTTOM))/ABS(LOG(RTAPER_ACV_TOP)-LOG(RTAPER_ACV_BOTTOM))
      ZALPHATAPE(ILEV)= TAPER(ZDIST)
    ENDIF  
  ENDDO  
  !
!  DEALLOCATE(ZP_REF)

!
! 3. Apply the tapering
! -----------------------

  ALLOCATE(ZACVE_SQUARE(NFLEVG))
  ALLOCATE(ZACVS_SQUARE(NFLEVG))
  IF (.NOT.ALLOCATED(RACVE_SQRT_TAP)) ALLOCATE(RACVE_SQRT_TAP(NFLEVG))
  IF (.NOT.ALLOCATED(RACVS_SQRT_TAP)) ALLOCATE(RACVS_SQRT_TAP(NFLEVG))
  !
  ZACVE_SQUARE(:) = MAX((1._JPRB - RACVS) * ZALPHATAPE(:), 0._JPRB)
  ZACVS_SQUARE(:) = MAX(1._JPRB - ZACVE_SQUARE(:), 0._JPRB) 
  !
  DEALLOCATE(ZALPHATAPE)
  !
  WRITE(NULOUT,*)'TAPER_WEIGHT_HYBRID'
  WRITE(NULOUT,*)'I   Pressure    Ws^2        We^2        Ws         We'
  DO ILEV = 1, NFLEVG
    RACVE_SQRT_TAP(ILEV) = SQRT(ZACVE_SQUARE(ILEV))
    RACVS_SQRT_TAP(ILEV) = SQRT(ZACVS_SQUARE(ILEV))
    WRITE(NULOUT,'(I3,1X,G11.4,4(1X,G11.4))') ILEV,  ZP_REF(ILEV)*1E-2, &
      & ZACVS_SQUARE(ILEV), ZACVE_SQUARE(ILEV), &
      & RACVS_SQRT_TAP(ILEV), RACVE_SQRT_TAP(ILEV)
  ENDDO  
  !
  DEALLOCATE(ZP_REF)
  DEALLOCATE(ZACVE_SQUARE)
  DEALLOCATE(ZACVS_SQUARE)


!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SETACV:TAPER_WEIGHT_HYBRID',1,ZHOOK_HANDLE)
END SUBROUTINE TAPER_WEIGHT_HYBRID
!-----------------------------------------------------------------------

SUBROUTINE ACV_BUILD_VERTICAL_LOCALISATION()

USE FIELDS_MOD   , ONLY : FIELDS, FIELDS_CREATE, FIELDS_DELETE
USE YOMLUN       , ONLY : NULOUT
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMVAR       , ONLY : NUPTRA
USE VARIABLES_MOD, ONLY : VARIABLES, VARIABLES_CREATE, VARIABLES_DELETE
USE TRAJECTORY_MOD,ONLY : GET_TRAJ_SPEC, GET_TRAJ_GRID

IMPLICIT NONE

TYPE(FIELDS)       :: YL_BG
TYPE(VARIABLES)    :: YL_VARS
INTEGER(KIND=JPIM) :: JKGLO, JK, JL, ISTC, IENDC, IBL
REAL(KIND=JPRB),    ALLOCATABLE :: ZPRSHO(:,:), ZLOGP(:,:), ZCORCOEF(:), ZNORM(:,:)
REAL(KIND=JPRB)              :: ZHOOK_HANDLE

#include "gphpre.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SETACV:ACV_BUILD_VERTICAL_LOCALISATION',0,ZHOOK_HANDLE)

ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDVAB=>YDGEOMETRY%YRVAB)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, NFLEVG=>YDDIMV%NFLEVG, NGPTOT=>YDGEM%NGPTOT)

!
! 1.    Get the background
! -------------------------------------

CALL VARIABLES_CREATE(YL_VARS, .FALSE., .TRUE.)
CALL FIELDS_CREATE(YL_BG,  YDGEOMETRY, YDMODEL, YL_VARS, LDBACKGR=.TRUE.)
CALL GET_TRAJ_SPEC(YDGEOMETRY,YDMODEL%YRML_GCONF%YRDIMF,YD_BACKGROUND,YDFIELDS%YRGMV,YDMTRAJ%YRGMV5,&
  &                 YL_BG%YRSPEC,0,LDBACKGR=.TRUE.)
CALL GET_TRAJ_GRID(YDGEOMETRY,YDMODEL%YRML_GCONF,YD_BACKGROUND,YDFIELDS%YRGMV,YDMTRAJ%YRGMV5, &
                 & YL_BG%YRGMV%GMV,YL_BG%YRGMV%GMVS,YL_BG%YRGFL%GFL,NUPTRA,LDBACKGR=.TRUE.)
!
! 1.    Retrieve the pression
! -------------------------------------

ALLOCATE (ZPRSHO(NPROMA,0:NFLEVG))
ALLOCATE (ZLOGP(NPROMA,1:NFLEVG))
!OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ISTC,IENDC,IBL,ZPRSHO)
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JK=ISTC,IENDC
    ZPRSHO(JK,NFLEVG)= EXP(YL_BG%YRGMV%GMVS(JK,YL_BG%YRGMV%YT0%MSP,IBL))
  ENDDO
  CALL GPHPRE(NPROMA,NFLEVG,ISTC,IENDC,YDVAB,ZPRSHO)
  ZLOGP(ISTC:IENDC,1:NFLEVG) = LOG(ZPRSHO(ISTC:IENDC,1:NFLEVG))
ENDDO
!OMP END PARALLEL DO
DEALLOCATE (ZPRSHO)

!
! 2.    Compute the matrix
! -------------------------------------
!
!OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IENDC,IBL,ZCORCOEF)
DO JKGLO=1,NGPTOT,NPROMA
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  ALLOCATE(ZCORCOEF(1:IENDC))
  DO JK = 1, NFLEVG
    RACV_VLOC_MAT(JKGLO:JKGLO-1+IENDC, JK, JK) = 1._JPRB
    DO JL = JK+1, NFLEVG
      ZCORCOEF(1:IENDC) = &
        & EXP(-(ZLOGP(1:IENDC,JK)-ZLOGP(1:IENDC,JL))**2 &
        & / (2._JPRB * (REAL(NACV_LOC_VSCALE,JPRB) * 1.E-3_JPRB)**2))
      WHERE (ZCORCOEF(1:IENDC) < EPSILON(1._JPRB)) ZCORCOEF(1:IENDC) = 0._JPRB
      RACV_VLOC_MAT(JKGLO:JKGLO-1+IENDC, JK, JL) = ZCORCOEF(1:IENDC)
      RACV_VLOC_MAT(JKGLO:JKGLO-1+IENDC, JL, JK) = ZCORCOEF(1:IENDC)
    ENDDO
  ENDDO
  DEALLOCATE(ZCORCOEF)
ENDDO
!OMP END PARALLEL DO
WRITE(NULOUT,*)' Diagnostics of the average vertical localisation:'
DO JK = 1, NFLEVG
  WRITE(NULOUT,'(137(1X,F4.2))')(&
      & SUM(RACV_VLOC_MAT(:,JL,JK))/NGPTOT,JL=1,NFLEVG)
ENDDO

DEALLOCATE (ZLOGP)

!
! 3.    Compute the Normalisation
! -------------------------------------
!
ALLOCATE(ZNORM(NGPTOT,NFLEVG))
ZNORM(:,:) = 0.0_JPRB
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IENDC,IBL,JK,JL)
DO JKGLO=1,NGPTOT,NPROMA
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JL = 1, NFLEVG
    DO JK = 1, NFLEVG
      ZNORM(JKGLO:JKGLO-1+IENDC, JL) = ZNORM(JKGLO:JKGLO-1+IENDC, JL) + &
        & RACV_VLOC_MAT(JKGLO:JKGLO-1+IENDC, JK, JL)**2
    ENDDO  
  ENDDO  
  ZNORM(JKGLO:JKGLO-1+IENDC,1:NFLEVG) = 1._JPRB/SQRT(ZNORM(JKGLO:JKGLO-1+IENDC,1:NFLEVG))
ENDDO  
!$OMP END PARALLEL DO

WRITE(NULOUT,*)' Diagnostics of the average normalisation'
DO JK = 1, NFLEVG
  WRITE(NULOUT,'(I3,1(1X,F8.4))')&
      & JK, SUM(ZNORM(:,JK))/NGPTOT
ENDDO

!
! 4.    Apply the Normalisation
! -------------------------------------
!

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,IENDC,IBL,JK,JL)
DO JKGLO=1,NGPTOT,NPROMA
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JK = 1, NFLEVG
    DO JL = 1, NFLEVG
      RACV_VLOC_MAT(JKGLO:JKGLO-1+IENDC, JK, JL) = &
        & RACV_VLOC_MAT(JKGLO:JKGLO-1+IENDC, JK, JL) * &
        & ZNORM(JKGLO:JKGLO-1+IENDC, JL)
    ENDDO  
  ENDDO  
ENDDO  
!$OMP END PARALLEL DO

DEALLOCATE(ZNORM)

WRITE(NULOUT,*)' Diagnostics of the average vertical normaliased localisation:'
DO JK = 1, NFLEVG
  WRITE(NULOUT,'(137(1X,F4.2))')(&
      & SUM(RACV_VLOC_MAT(:,JL,JK))/NGPTOT,JL=1,NFLEVG)
ENDDO

!
! 4.    Cleaning
! -------------------------------------
!

CALL VARIABLES_DELETE(YL_VARS)
CALL FIELDS_DELETE(YL_BG)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SETACV:ACV_BUILD_VERTICAL_LOCALISATION',1,ZHOOK_HANDLE)

END SUBROUTINE ACV_BUILD_VERTICAL_LOCALISATION
!-----------------------------------------------------------------------


END SUBROUTINE SETACV
