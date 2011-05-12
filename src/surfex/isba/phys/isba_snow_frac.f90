      MODULE MODI_ISBA_SNOW_FRAC
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
!
!
INTERFACE
!
!
      SUBROUTINE ISBA_SNOW_FRAC(PSNOWSWE, PSNOWRHO, SNOW_SCHEME,        &
                                PSNOWALB, PLAI, PZ0, PVEG,              &
                                PPSNG, PPSNV, PPSNV_A, PPSN             )
!
!
!* Declaration of arguments
REAL, DIMENSION(:,:), INTENT(IN)   :: PSNOWSWE, PSNOWRHO
!                                      PSNOWSWE = snow (& liq. water) content (kg/m2)
!                                      PSNOWRHO = density (kg m-3)
!
REAL, DIMENSION(:), INTENT(IN)     :: PSNOWALB
!                                      PSNOWALB = albedo
!
REAL, DIMENSION(:), INTENT(IN)     :: PLAI, PZ0, PVEG
!                                      PLAI = Leaf Area Index
!                                      PZ0  = roughness length for momentum
!                                      PVEG = vegetation fraction
!
CHARACTER(LEN=*),     INTENT(IN)   :: SNOW_SCHEME
!                                      SNOW_SCHEME = scheme type/option
!
REAL, DIMENSION(:), INTENT(OUT)    :: PPSNG, PPSNV, PPSNV_A, PPSN
!                                      PPSNG   = fraction of the bare ground covered by snow
!                                      PPSNV   = fraction of the vegetation covered by snow
!                                      PPSNV_A = snow free albedo of vegetation for EBA
!                                      PPSN    = fraction of the grid covered by snow
!
!
END SUBROUTINE ISBA_SNOW_FRAC
!
!
! 
END INTERFACE
!
!
!
END MODULE MODI_ISBA_SNOW_FRAC
!
!
!   ############################################################################
      SUBROUTINE ISBA_SNOW_FRAC(PSNOWSWE, PSNOWRHO, SNOW_SCHEME,        &
                                PSNOWALB, PLAI, PZ0, PVEG,              &
                                PPSNG, PPSNV, PPSNV_A, PPSN             )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ############################################################################
!
!!**** *ISBA_SNOW_FRAC*
!!
!!**  PURPOSE
!!    -------
!
!     Calculates snow fractions
!
!!
!!**  METHOD
!!    ------
!
!     1) Calculate total SWE (kg m-2) and snowpack average density (kg m-3)
!
!     2) Snow fractions
!
!!
!!**  AUTHOR
!!    ------
!     S. Riette (from coupling_isban.f90)
!
!!
!!    MODIFICATIONS
!!    -------------
!     Original     06/2009
!!-------------------------------------------------------------------
!
USE MODD_SNOW_PAR,    ONLY: XSNOWDMIN, XRHOSMAX_ES, XRHOSMIN_ES
USE MODE_SURF_SNOW_FRAC
! 
IMPLICIT NONE
!
!* Declaration of arguments
REAL, DIMENSION(:,:), INTENT(IN)   :: PSNOWSWE, PSNOWRHO
!                                      PSNOWSWE = snow (& liq. water) content (kg/m2)
!                                      PSNOWRHO = density (kg m-3)
!
REAL, DIMENSION(:), INTENT(IN)     :: PSNOWALB
!                                      PSNOWALB = albedo
!
REAL, DIMENSION(:), INTENT(IN)     :: PLAI, PZ0, PVEG
!                                      PLAI = Leaf Area Index
!                                      PZ0  = roughness length for momentum
!                                      PVEG = vegetation fraction
!
CHARACTER(LEN=*),     INTENT(IN)   :: SNOW_SCHEME
!                                      SNOW_SCHEME = scheme type/option
!
REAL, DIMENSION(:), INTENT(OUT)    :: PPSNG, PPSNV, PPSNV_A, PPSN
!                                      PPSNG   = fraction of the bare ground covered by snow
!                                      PPSNV   = fraction of the vegetation covered by snow
!                                      PPSNV_A = snow free albedo of vegetation for EBA
!                                      PPSN    = fraction of the grid covered by snow
!
!* Declaration of local variables
!
REAL, DIMENSION(SIZE(PSNOWSWE,1)) :: ZP_SNOWSWE
REAL, DIMENSION(SIZE(PSNOWSWE,1)) :: ZP_SNOWD
REAL, DIMENSION(SIZE(PSNOWSWE,1)) :: ZP_SNOWRHO
INTEGER :: JLAYER
!
!* total SWE (kg m-2) and snowpack average density (kg m-3)
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ISBA_SNOW_FRAC',0,ZHOOK_HANDLE)
ZP_SNOWSWE(:) = 0.
DO JLAYER=1,SIZE(PSNOWSWE,2)
  ZP_SNOWSWE(:) = ZP_SNOWSWE(:) + PSNOWSWE(:,JLAYER)
END DO
IF (SNOW_SCHEME == '3-L') THEN                  
  ZP_SNOWD  (:) = 0.
  DO JLAYER=1,SIZE(PSNOWSWE,2)
    ZP_SNOWD  (:) = ZP_SNOWD  (:) + PSNOWSWE(:,JLAYER) / PSNOWRHO(:,JLAYER)
  END DO
  ZP_SNOWRHO(:) = ZP_SNOWSWE(:)/MAX(XSNOWDMIN,ZP_SNOWD(:))
  ZP_SNOWRHO(:) = MAX(XRHOSMIN_ES,MIN(XRHOSMAX_ES,ZP_SNOWRHO(:)))
ELSE
  ZP_SNOWRHO(:) = PSNOWRHO(:,1)
END IF
!
!* Snow fractions
!
PPSNG(:) = SNOW_FRAC_GROUND(ZP_SNOWSWE)
IF (SNOW_SCHEME=='EBA ' ) THEN
  PPSNV_A(:) = SNOW_FRAC_VEG_A (PPSNG,PLAI,PSNOWALB)
  PPSNV  (:) = PPSNV_A(:)
ELSE
  PPSNV  (:) = SNOW_FRAC_VEG   (PPSNG,ZP_SNOWSWE,PZ0,ZP_SNOWRHO)
ENDIF
!
PPSN(:)      = SNOW_FRAC_NAT(ZP_SNOWSWE,PPSNG,PPSNV,PVEG)
!
IF (LHOOK) CALL DR_HOOK('ISBA_SNOW_FRAC',1,ZHOOK_HANDLE)
END SUBROUTINE ISBA_SNOW_FRAC
