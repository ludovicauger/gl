!   ############################
    MODULE MODI_PREP_SEAFLUX
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ############################
!
INTERFACE
!
SUBROUTINE PREP_SEAFLUX(HPROGRAM,HATMFILE,HATMFILETYPE)
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
END SUBROUTINE PREP_SEAFLUX
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_SEAFLUX
!     #################################################################################
SUBROUTINE PREP_SEAFLUX(HPROGRAM,HATMFILE,HATMFILETYPE)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################################
!
!!****  *PREP_SEAFLUX* - prepares variables for SEAFLUX scheme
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
!!      S. Riette   06/2009 PREP_SEAFLUX_SBL has no more argument
!!------------------------------------------------------------------
!
!
USE MODI_DEFAULT_PREP_SEAFLUX
USE MODI_PREP_HOR_SEAFLUX_FIELD
USE MODI_PREP_VER_SEAFLUX
USE MODI_PREP_OUTPUT_GRID
USE MODI_PREP_SEAFLUX_SBL
USE MODI_GET_LUOUT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
USE MODN_PREP_SEAFLUX
USE MODD_SEAFLUX_n,      ONLY : XZ0, XSST, LSBL, XZ0H
USE MODD_PREP,           ONLY : XZS_LS
USE MODD_SURF_ATM,       ONLY : LNOSOF
USE MODD_OCEAN_n,        ONLY : LMERCATOR, LCURRENT
USE MODD_SEAFLUX_GRID_n, ONLY : CGRID, XGRID_PAR, XLAT, XLON
!
USE MODE_POS_SURF
!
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
!*      0.     Default of configuration
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_SEAFLUX',0,ZHOOK_HANDLE)
CALL DEFAULT_PREP_SEAFLUX
!
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
CALL PREP_OUTPUT_GRID(ILUOUT,CGRID,XGRID_PAR,XLAT,XLON)
!
!-------------------------------------------------------------------------------------
!
!*      1.     Read namelist
!
LSEA_SBL = .FALSE.
LOCEAN_MERCATOR = .FALSE.
LOCEAN_CURRENT  = .FALSE.
!
CALL OPEN_NAMELIST(HPROGRAM,'SEAFLX',ILUNAM)
CALL POSNAM(ILUNAM,'NAM_PREP_SEAFLUX',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_PREP_SEAFLUX)
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
LSBL = LSEA_SBL
LMERCATOR = LOCEAN_MERCATOR
LCURRENT  = LOCEAN_CURRENT
!-------------------------------------------------------------------------------------
!
!*      2.     Reading and horizontal interpolations
!
!
!*      2.0    Large scale orography
!
CALL PREP_HOR_SEAFLUX_FIELD(HPROGRAM,'ZS     ',HATMFILE,HATMFILETYPE)
!
!*      2.1    Temperature
!
CALL PREP_HOR_SEAFLUX_FIELD(HPROGRAM,'SST    ',HATMFILE,HATMFILETYPE)
!
!*      2.2    Roughness
!
ALLOCATE(XZ0(SIZE(XSST)))
XZ0 = 0.001
!
ALLOCATE(XZ0H(SIZE(XSST)))
XZ0H = XZ0
!
!
!-------------------------------------------------------------------------------------
CALL CLEAN_PREP_OUTPUT_GRID
!-------------------------------------------------------------------------------------
!
!*      3.     Vertical interpolations of all variables
!
IF(LNOSOF)THEN
  WRITE(ILUOUT,*)'No vertical interpolations of all variables for SEAFLUX'
  WRITE(ILUOUT,*)'        from atmospheric orography to surface orography'
ELSE
  CALL PREP_VER_SEAFLUX
ENDIF
!
DEALLOCATE(XZS_LS)
!-------------------------------------------------------------------------------------
!
!*      4.     Preparation of SBL air variables
!
!
IF (LSBL) CALL PREP_SEAFLUX_SBL()
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PREP_SEAFLUX',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_SEAFLUX
