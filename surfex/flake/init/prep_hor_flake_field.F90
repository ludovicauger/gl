!   ############################
    MODULE MODI_PREP_HOR_FLAKE_FIELD
!   ############################
!
INTERFACE
!
SUBROUTINE PREP_HOR_FLAKE_FIELD(HPROGRAM,HSURF,HATMFILE,HATMFILETYPE)
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=7),   INTENT(IN)  :: HSURF     ! type of field
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
END SUBROUTINE PREP_HOR_FLAKE_FIELD
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_HOR_FLAKE_FIELD
!     #################################################################################
SUBROUTINE PREP_HOR_FLAKE_FIELD(HPROGRAM,HSURF,HATMFILE,HATMFILETYPE)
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
!!------------------------------------------------------------------
!
!
!
USE MODD_SURF_PAR,     ONLY : XUNDEF
USE MODD_PREP,         ONLY : CINGRID_TYPE, CINTERP_TYPE, XZS_LS, XLAT_OUT, XLON_OUT, &
                                XX_OUT, XY_OUT, CMASK 
USE MODD_FLAKE_n,      ONLY : XZS, XTS, XT_SNOW, XT_ICE, XT_MNW, XT_WML, &
                               XT_BOT, XT_B1,   &
                               XCT, XH_SNOW, XH_ICE, XH_ML, XH_B1,   &
! Water depth is needed in order to compute XCT. 
!salgado - check if XWATER_DEPTH is initialized during prep!
                             XWATER_DEPTH 
!
USE MODD_FLAKE_GRID_n, ONLY : XLAT, XLON
!
USE MODD_CSTS,       ONLY : XTT
!
USE MODI_READ_PREP_FLAKE_CONF
USE MODI_PREP_FLAKE_GRIB
USE MODI_PREP_FLAKE_ASCLLV
USE MODI_PREP_FLAKE_UNIF
USE MODI_PREP_FLAKE_BUFFER
USE MODI_HOR_INTERPOL
USE MODI_GET_LUOUT
USE MODI_PREP_FLAKE_EXTERN
USE MODI_GET_GRID_COORD
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=7),   INTENT(IN)  :: HSURF     ! type of field
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
!
!*      0.2    declarations of local variables
!
CHARACTER(LEN=6)              :: YFILETYPE ! type of input file
CHARACTER(LEN=28)             :: YFILE     ! name of file
REAL, POINTER, DIMENSION(:,:) :: ZFIELDIN  ! field to interpolate horizontally
REAL, ALLOCATABLE, DIMENSION(:,:) :: ZFIELDOUT ! field interpolated   horizontally
INTEGER                       :: ILUOUT    ! output listing logical unit
!
LOGICAL                       :: GUNIF     ! flag for prescribed uniform field
LOGICAL                       :: GDEFAULT  ! flag for prescribed default field
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------------
!
!
!*      1.     Reading of input file name and type
!
IF (LHOOK) CALL DR_HOOK('MODI_PREP_HOR_FLAKE_FIELD:PREP_HOR_FLAKE_FIELD',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
CALL READ_PREP_FLAKE_CONF(HPROGRAM,HSURF,YFILE,YFILETYPE,HATMFILE,HATMFILETYPE,ILUOUT,GUNIF)
!
CMASK = 'WATER'
!
IF (HSURF(1:2)=='ZS' .AND. YFILETYPE/='GRIB  ' .AND. YFILETYPE/='MESONH' .AND.  &
     YFILETYPE/='BUFFER' .AND. YFILETYPE/='LFI   ' .AND. YFILETYPE/='ASCLLV')  GUNIF = .TRUE. 

GDEFAULT = YFILETYPE=='      ' .AND. .NOT. GUNIF
!
IF (.NOT. GDEFAULT) THEN
!
!-------------------------------------------------------------------------------------
!
!*      2.     Reading of input  configuration (Grid and interpolation type)
!
  IF (GUNIF) THEN
    CALL PREP_FLAKE_UNIF(ILUOUT,HSURF,ZFIELDIN)
  ELSE IF (YFILETYPE=='ASCLLV') THEN
    CALL PREP_FLAKE_ASCLLV(HPROGRAM,HSURF,ILUOUT,ZFIELDIN)
  ELSE IF (YFILETYPE=='GRIB  ') THEN
    CALL PREP_FLAKE_GRIB(HPROGRAM,HSURF,YFILE,ILUOUT,ZFIELDIN)
  ELSE IF (YFILETYPE=='MESONH' .OR. YFILETYPE=='ASCII ' .OR. YFILETYPE=='LFI   ') THEN
    CALL PREP_FLAKE_EXTERN(HPROGRAM,HSURF,YFILE,YFILETYPE,ILUOUT,ZFIELDIN)
  ELSE IF (YFILETYPE=='BUFFER') THEN
    CALL PREP_FLAKE_BUFFER(HPROGRAM,HSURF,ILUOUT,ZFIELDIN)
  END IF
!
!
!*      4.     Horizontal interpolation
!
  !ALLOCATE(ZFIELDOUT(SIZE(XLAT),SIZE(ZFIELDIN,2)))
  ALLOCATE(ZFIELDOUT(SIZE(XLAT),1))
!
  CALL HOR_INTERPOL(ILUOUT,ZFIELDIN,ZFIELDOUT)
!
!*      5.     Return to historical variable
!
  SELECT CASE (HSURF)
   CASE('ZS     ') 
    ALLOCATE(XZS_LS(SIZE(ZFIELDOUT,1)))
    XZS_LS(:) = ZFIELDOUT(:,1)
   CASE('TS     ')
    ALLOCATE(XTS(SIZE(ZFIELDOUT,1)))
    XTS(:) = ZFIELDOUT(:,1)
   CASE('T_SNOW ')
    ALLOCATE(XT_SNOW(SIZE(ZFIELDOUT,1)))
    XT_SNOW(:) = ZFIELDOUT(:,1)
   CASE('T_ICE  ')
    ALLOCATE(XT_ICE(SIZE(ZFIELDOUT,1)))
    XT_ICE(:) = ZFIELDOUT(:,1)
   CASE('T_MNW  ')
    ALLOCATE(XT_MNW(SIZE(ZFIELDOUT,1)))
    XT_MNW(:) = ZFIELDOUT(:,1)
   CASE('T_BOT  ')
    ALLOCATE(XT_BOT(SIZE(ZFIELDOUT,1)))
    XT_BOT(:) = ZFIELDOUT(:,1)
   CASE('T_B1   ')
    ALLOCATE(XT_B1(SIZE(ZFIELDOUT,1)))
    XT_B1(:) = ZFIELDOUT(:,1)
!   CASE('CT     ') !computed in the end of prep_flake.f90
!    ALLOCATE(XCT(SIZE(ZFIELDOUT,1)))
!    XCT(:) = ZFIELDOUT(:,1)
   CASE('H_SNOW ')
    ALLOCATE(XH_SNOW(SIZE(ZFIELDOUT,1)))
    XH_SNOW(:) = ZFIELDOUT(:,1)
   CASE('H_ICE  ')
    ALLOCATE(XH_ICE(SIZE(ZFIELDOUT,1)))
    XH_ICE(:) = ZFIELDOUT(:,1)
   CASE('H_ML   ')
    ALLOCATE(XH_ML(SIZE(ZFIELDOUT,1)))
    XH_ML(:) = ZFIELDOUT(:,1)
   CASE('H_B1   ')
    ALLOCATE(XH_B1(SIZE(ZFIELDOUT,1)))
    XH_B1(:) = ZFIELDOUT(:,1)
  END SELECT
!*      6.     Deallocations
!
  IF (ALL(ZFIELDOUT==XUNDEF)) GDEFAULT = .TRUE.
!
  DEALLOCATE(ZFIELDIN )
  DEALLOCATE(ZFIELDOUT)
!
END IF

!
IF (GDEFAULT) THEN
!
!*      7.    Initial values of FLAKE variables are computed from TS
!             when uniform values are not prescribed 
  IF (HSURF(1:2)/='ZS') WRITE(ILUOUT,*) 'NO FILE FOR FIELD ',HSURF, &
                                         ': UNIFORM DEFAULT FIELD IS PRESCRIBED' 
  SELECT CASE (HSURF)
!   CASE('T_WML  ')  !computed in the end of prep_flake.f90
!    ALLOCATE(XT_WML(SIZE(XTS)))
!    XT_WML(:) = MAX(XTS(:),XTT)
   CASE('T_SNOW ')
    ALLOCATE(XT_SNOW(SIZE(XTS)))
    XT_SNOW(:) = 0.
   CASE('T_ICE  ')
    ALLOCATE(XT_ICE(SIZE(XTS)))
    XT_ICE(:) = MIN(XTS(:),XTT)
   CASE('T_MNW  ')
    ALLOCATE(XT_MNW(SIZE(XTS)))
    XT_MNW(:) = MAX(XTS(:),XTT+4.)
   CASE('T_BOT  ')
    ALLOCATE(XT_BOT(SIZE(XTS)))
    XT_BOT(:) = MAX(XTS(:),XTT+4.)
   CASE('T_B1   ')
    ALLOCATE(XT_B1(SIZE(XTS)))
    XT_B1(:) = MAX(XTS(:),XTT+4.)
!   CASE('CT     ') !computed in the end of prep_flake.f90
!    ALLOCATE(XCT(SIZE(XTS)))
!    XCT(:) =  (XT_WML(:)-XT_MNW(:))/(XT_WML(:)-XT_BOT(:))*XWATER_DEPTH(:)/(1.-XH_ML(:))
   CASE('H_SNOW ')
    ALLOCATE(XH_SNOW(SIZE(XTS)))
    XH_SNOW(:) = 0.
   CASE('H_ICE  ')
    ALLOCATE(XH_ICE(SIZE(XTS)))
    XH_ICE(:) = 0.
    WHERE (XTS < XTT) XH_ICE = 0.01
   CASE('H_ML   ')
    ALLOCATE(XH_ML(SIZE(XTS)))
    XH_ML(:) = XWATER_DEPTH(:)
   CASE('H_B1   ')
    ALLOCATE(XH_B1(SIZE(XTS)))
    XH_B1(:) = 0.1 !salgado - verify if 0.1 is a good default value
  END SELECT
  
END IF
IF (LHOOK) CALL DR_HOOK('MODI_PREP_HOR_FLAKE_FIELD:PREP_HOR_FLAKE_FIELD',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE PREP_HOR_FLAKE_FIELD
