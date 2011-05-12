!   ############################
    MODULE MODI_PREP_FLAKE
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ############################
!
INTERFACE
!
SUBROUTINE PREP_FLAKE(HPROGRAM,HATMFILE,HATMFILETYPE)
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
END SUBROUTINE PREP_FLAKE
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_FLAKE
!     #################################################################################
SUBROUTINE PREP_FLAKE(HPROGRAM,HATMFILE,HATMFILETYPE)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################################
!
!!****  *PREP_FLAKE* - prepares FLAKE fields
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
!!      S. Riette   06/2009 PREP_FLAKE_SBL has no more argument
!!------------------------------------------------------------------
!

!
USE MODI_DEFAULT_PREP_FLAKE
USE MODI_PREP_HOR_FLAKE_FIELD
USE MODI_PREP_VER_FLAKE
USE MODI_PREP_FLAKE_SBL
USE MODI_PREP_OUTPUT_GRID
USE MODI_GET_LUOUT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
USE MODN_PREP_FLAKE
!
USE MODD_SURF_ATM,     ONLY : LNOSOF
USE MODD_PREP,         ONLY : XZS_LS
!
USE MODD_FLAKE_n,      ONLY : XTS, XT_SNOW, XT_ICE, XT_MNW, XT_WML, XT_BOT, XT_B1, &  
                              XCT, XH_SNOW, XH_ICE, XH_ML, XH_B1, &
                              XWATER_DEPTH, LSBL, XZ0
!
USE MODD_FLAKE_GRID_n, ONLY : CGRID, XGRID_PAR, XLAT, XLON
USE MODD_CSTS,       ONLY : XTT
USE MODE_POS_SURF

IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
!
!*      0.2    declarations of local variables
!
INTEGER :: ILUOUT
LOGICAL :: GFOUND         ! Return code when searching namelist
INTEGER :: ILUNAM         ! logical unit of namelist file
!-------------------------------------------------------------------------------------
!
!*      1.     Default of configuration
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_FLAKE',0,ZHOOK_HANDLE)
CALL DEFAULT_PREP_FLAKE
!
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
CALL PREP_OUTPUT_GRID(ILUOUT,CGRID,XGRID_PAR,XLAT,XLON)
!
!-------------------------------------------------------------------------------------
!
!*      2.     Reading and horizontal interpolations
!
!
!*      2.0    Large scale orography
!
CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'ZS     ',HATMFILE,HATMFILETYPE)
!
!*      2.1    FLake variables
!
CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'TS     ',HATMFILE,HATMFILETYPE)
!
CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'T_SNOW ',HATMFILE,HATMFILETYPE)
!
CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'T_ICE  ',HATMFILE,HATMFILETYPE)
!
CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'T_MNW  ',HATMFILE,HATMFILETYPE)
!
CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'T_BOT  ',HATMFILE,HATMFILETYPE)
!
CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'T_B1   ',HATMFILE,HATMFILETYPE)
!
CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'H_SNOW ',HATMFILE,HATMFILETYPE)
!
CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'H_ICE  ',HATMFILE,HATMFILETYPE)
!
CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'H_ML   ',HATMFILE,HATMFILETYPE)
!
CALL PREP_HOR_FLAKE_FIELD(HPROGRAM,'H_B1   ',HATMFILE,HATMFILETYPE)
!-------------------------------------------------------------------------------------
!
CALL CLEAN_PREP_OUTPUT_GRID
!
!*      2.2    Roughness
!
ALLOCATE(XZ0(SIZE(XTS)))
XZ0 = 0.001
!
!-------------------------------------------------------------------------------------

!
!*      3.     Vertical interpolations of all variables
!
IF(LNOSOF)THEN
  WRITE(ILUOUT,*)'No vertical interpolations of all variables for FLAKE'
  WRITE(ILUOUT,*)'      from atmospheric orography to surface orography'
ELSE        
   CALL PREP_VER_FLAKE
ENDIF
!
DEALLOCATE(XZS_LS)
!-------------------------------------------------------------------------------------
!
!*      4.    Compute T_WML and CT 
! variables not included in namelist and not readed from atmospheric files
! in order to be coherent with the other variables
!
ALLOCATE(XT_WML(SIZE(XTS)))
XT_WML(:) = MAX(XTS(:),XTT)
!
ALLOCATE(XCT(SIZE(XTS)))
WHERE (XT_WML(:) /= XT_BOT(:))
  XCT(:) =  (XT_WML(:)-XT_MNW(:))/(XT_WML(:)-XT_BOT(:))/(1.-XH_ML(:)/XWATER_DEPTH(:))
!salgado: the following conditions may introduce some instability in initial
!         profile. TO SEE later
  XCT(:) = MAX(XCT(:),0.5)
  XCT(:) = MIN(XCT(:),0.8)
ELSEWHERE
  XCT(:) = 0.8 !salgado - 0.8 is the maximum value alowed for the shape factor, XCT
               !     This maximum is the limit in the mixing length deepening process
END WHERE
!
!-------------------------------------------------------------------------------------
!
!*      5.    Test if initial conditions are coherent with model assumptions
!             TO DO in a more effective way
!
! IF no UNIF values for XT_MNW and XTS < 0. then compute XT_MNW from assumed XCT
! and XH_ML (and not the inverse, as normal)
WHERE (XH_ICE >0 .AND. XT_MNW == XT_BOT)
  XCT(:) = 0.65
  XH_ML(:) = 3.  !salgado: to verify  
  XT_MNW = XT_WML-XCT*(1.-XH_ML/XWATER_DEPTH)*(XT_WML-XT_BOT)
END WHERE
!
!-------------------------------------------------------------------------------------
!
!*      6.     Preparation of SBL air variables
!
!
LWAT_SBL = .FALSE.
CALL OPEN_NAMELIST(HPROGRAM,'FLAKE ',ILUNAM)
CALL POSNAM(ILUNAM,'NAM_PREP_FLAKE',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_PREP_FLAKE)
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
LSBL = LWAT_SBL
IF (LSBL) CALL PREP_FLAKE_SBL()
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PREP_FLAKE',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_FLAKE
