!     #########
SUBROUTINE PREP_CHECK_FLAKE_FIELD(HPROGRAM,HSURF, &
                                YFILE,YFILETYPE, &
                                GFIELD,GSAME_GRID)
!     #################################################################################
!
!!****  *PREP_HOR_FLAKE_FIELD* - Reads, interpolates and prepares a water field
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     S. Malardel
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!      P. Le Moigne 10/2005, Phasage Arome
!!      E. Kourzeneva 09/2010, Make possible to interpolate 
!!                             only lake surface temperature, 
!!                             but not profiles
!!------------------------------------------------------------------
!
!
!
USE MODD_SURF_PAR,     ONLY : XUNDEF
USE MODD_PREP,         ONLY : CINGRID_TYPE, CINTERP_TYPE, XZS_LS, XLAT_OUT, XLON_OUT, &
                               XX_OUT, XY_OUT, CMASK
!
USE MODD_FLAKE_GRID_n, ONLY : XLAT, XLON
!
!
USE MODI_PREP_FLAKE_GRIB
USE MODI_PREP_FLAKE_ASCLLV
USE MODI_PREP_FLAKE_BUFFER
USE MODI_GET_LUOUT
USE MODI_PREP_FLAKE_EXTERN
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
USE MODI_ABOR1_SFX
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
 CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM   ! program calling surf. schemes
 CHARACTER(LEN=7),   INTENT(IN)  :: HSURF      ! type of field
CHARACTER(LEN=6),    INTENT(IN)  :: YFILETYPE  ! type of input file
CHARACTER(LEN=28),   INTENT(IN)  :: YFILE      ! name of file
LOGICAL,             INTENT(OUT) :: GFIELD     ! if the lake field can be read from the file
LOGICAL,             INTENT(OUT) :: GSAME_GRID ! if flake grid is the same as the grid in the file to read 
!
!
!*      0.2    declarations of local variables
!
REAL, POINTER, DIMENSION(:,:) :: ZFIELDIN  ! field to interpolate horizontally
INTEGER                       :: ILUOUT    ! output listing logical unit
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------------
!
!
!*      1.     Reading of input file name and type
!
IF (LHOOK) CALL DR_HOOK('PREP_CHECK_FLAKE_FIELD',0,ZHOOK_HANDLE)

  CALL GET_LUOUT(HPROGRAM,ILUOUT)

CMASK = 'WATER'

!
!-------------------------------------------------------------------------------------
!
!*      2.     Reading of input  configuration (Grid and interpolation type)
!

  IF (YFILETYPE=='ASCLLV') THEN
 !   CALL PREP_FLAKE_ASCLLV(HPROGRAM,HSURF,ILUOUT,ZFIELDIN)
     GFIELD = .FALSE.
     GSAME_GRID = .FALSE.
  ELSE IF (YFILETYPE=='GRIB  ') THEN
!    CALL PREP_FLAKE_GRIB(HPROGRAM,HSURF,YFILE,ILUOUT,ZFIELDIN)
     GFIELD = .FALSE.
     GSAME_GRID = .FALSE.
  ELSE IF (YFILETYPE=='MESONH' .OR. YFILETYPE=='ASCII ' .OR. YFILETYPE=='LFI   ') THEN
!    CALL PREP_FLAKE_EXTERN(HPROGRAM,HSURF,YFILE,YFILETYPE,YFILEPGD,YFILEPGDTYPE,ILUOUT,ZFIELDIN)
     GFIELD = .FALSE.
     GSAME_GRID = .FALSE.
  ELSE IF (YFILETYPE=='BUFFER') THEN
!    CALL PREP_FLAKE_BUFFER(HPROGRAM,HSURF,ILUOUT,ZFIELDIN)
     GFIELD = .FALSE.
     GSAME_GRID = .FALSE.
  ELSE
    CALL ABOR1_SFX('PREP_HOR_FLAKE_FIELD: data file type not supported : '//YFILETYPE)
  END IF
!
!
!
IF (LHOOK) CALL DR_HOOK('PREP_CHECK_FLAKE_FIELD',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE PREP_CHECK_FLAKE_FIELD
