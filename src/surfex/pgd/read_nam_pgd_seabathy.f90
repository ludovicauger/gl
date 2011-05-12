!     ########################
      MODULE MODI_READ_NAM_PGD_SEABATHY
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################
INTERFACE
      SUBROUTINE READ_NAM_PGD_SEABATHY(HPROGRAM, HSEABATHY,             &
                                       HSEABATHYFILETYPE, HNCVARNAME,   &
                                       PUNIF_SEABATHY)
CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM          ! Type of program
CHARACTER(LEN=28),   INTENT(OUT)   :: HSEABATHY         ! file name for bathymetry
CHARACTER(LEN=6),    INTENT(OUT)   :: HSEABATHYFILETYPE ! bathymetry data file type
CHARACTER(LEN=28),   INTENT(OUT)   :: HNCVARNAME        ! variable to read in netcdf
                                                        ! file
REAL,                INTENT(OUT)   :: PUNIF_SEABATHY    ! uniform value of bathymetry
!
!
!
END SUBROUTINE READ_NAM_PGD_SEABATHY
END INTERFACE
END MODULE MODI_READ_NAM_PGD_SEABATHY
!
!
!     ##############################################################
      SUBROUTINE READ_NAM_PGD_SEABATHY(HPROGRAM, HSEABATHY,             &
                                       HSEABATHYFILETYPE, HNCVARNAME,   &
                                       PUNIF_SEABATHY)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##############################################################
!
!!**** *READ_NAM_PGD_SEABATHY* reads namelist for SEABATHY
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    C. Lebeaupin Brossier        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    01/2008
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_SURF_PAR, ONLY : XUNDEF, NUNDEF
!
USE MODI_GET_LUOUT
USE MODI_TEST_NAM_VAR_SURF
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
USE MODE_POS_SURF
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
CHARACTER(LEN=6),    INTENT(IN)    :: HPROGRAM          ! Type of program
CHARACTER(LEN=28),   INTENT(OUT)   :: HSEABATHY         ! file name for bathymetry
CHARACTER(LEN=6),    INTENT(OUT)   :: HSEABATHYFILETYPE ! bathymetry data file type
CHARACTER(LEN=28),   INTENT(OUT)   :: HNCVARNAME        ! variable to read in netcdf
                                                        ! file
REAL,                INTENT(OUT)   :: PUNIF_SEABATHY    ! uniform value of bathymetry
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
INTEGER                           :: ILUOUT    ! output listing logical unit
INTEGER                           :: ILUNAM    ! namelist file logical unit
LOGICAL                           :: GFOUND    ! flag when namelist is present
!
!*    0.3    Declaration of namelists
!            ------------------------
!
CHARACTER(LEN=28)        :: YSEABATHY         ! file name for bathymetry
CHARACTER(LEN=6)         :: YSEABATHYFILETYPE ! bathymetry data file type
CHARACTER(LEN=28)        :: YNCVARNAME        ! variable to read in netcdf
                                              ! file
REAL                     :: XUNIF_SEABATHY    ! uniform value of bathymetry
!
NAMELIST/NAM_SEABATHY/ YSEABATHY, YSEABATHYFILETYPE, YNCVARNAME, XUNIF_SEABATHY
!
!-------------------------------------------------------------------------------
!
!*    1.      Initializations of defaults
!             ---------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_NAM_PGD_SEABATHY',0,ZHOOK_HANDLE)
XUNIF_SEABATHY     = 300.
YSEABATHY          = '                          '
YSEABATHYFILETYPE  = '      '
YNCVARNAME='rose                      '
!
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!-------------------------------------------------------------------------------
!
!*    2.      Reading of namelist
!             -------------------
!
CALL OPEN_NAMELIST(HPROGRAM,'SURF  ',ILUNAM)
!
CALL POSNAM(ILUNAM,'NAM_SEABATHY',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_SEABATHY)
!
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
!-------------------------------------------------------------------------------
!
HSEABATHY         = YSEABATHY         ! file name for bathymetry
HSEABATHYFILETYPE = YSEABATHYFILETYPE ! bathymetry data file type
HNCVARNAME        = YNCVARNAME        ! variable to read in netcdf
PUNIF_SEABATHY    = XUNIF_SEABATHY    ! uniform value of bathymetry
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_NAM_PGD_SEABATHY',1,ZHOOK_HANDLE)
END SUBROUTINE READ_NAM_PGD_SEABATHY
