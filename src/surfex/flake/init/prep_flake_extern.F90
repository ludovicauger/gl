!   #########################
    MODULE MODI_PREP_FLAKE_EXTERN
!   #########################
!
INTERFACE
!
SUBROUTINE PREP_FLAKE_EXTERN(HPROGRAM,HSURF,HFILE,HFILETYPE,KLUOUT,PFIELD)
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=7),   INTENT(IN)  :: HSURF     ! type of field
CHARACTER(LEN=28),  INTENT(IN)  :: HFILE     ! name of file
CHARACTER(LEN=6),   INTENT(IN)  :: HFILETYPE ! type of input file
INTEGER,            INTENT(IN)  :: KLUOUT    ! logical unit of output listing
REAL, POINTER, DIMENSION(:,:) :: PFIELD    ! field to interpolate horizontally
!
END SUBROUTINE PREP_FLAKE_EXTERN
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_FLAKE_EXTERN
!     #################################################################################
SUBROUTINE PREP_FLAKE_EXTERN(HPROGRAM,HSURF,HFILE,HFILETYPE,KLUOUT,PFIELD)
!     #################################################################################
!
USE MODD_TYPE_DATE_SURF
!
USE MODI_PREP_GRID_EXTERN
USE MODI_READ_SURF
USE MODI_OPEN_AUX_IO_SURF
USE MODI_CLOSE_AUX_IO_SURF
!
USE MODD_PREP,       ONLY : CINGRID_TYPE, CINTERP_TYPE
USE MODD_SURF_PAR,   ONLY : XUNDEF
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
CHARACTER(LEN=28),  INTENT(IN)  :: HFILE     ! name of file
CHARACTER(LEN=6),   INTENT(IN)  :: HFILETYPE ! type of input file
INTEGER,            INTENT(IN)  :: KLUOUT    ! logical unit of output listing
REAL,DIMENSION(:,:), POINTER    :: PFIELD    ! field to interpolate horizontally
!
!*      0.2    declarations of local variables
!
!
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
INTEGER           :: IRESP          ! reading return code
!
INTEGER           :: INI            ! total 1D dimension
CHARACTER(LEN=6)  :: YWATER         ! lake scheme
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------------
!
!*      1.     Preparation of IO for reading in the file
!              -----------------------------------------
!
!* Note that all points are read, even those without physical meaning.
!  These points will not be used during the horizontal interpolation step.
!  Their value must be defined as XUNDEF.
!
IF (LHOOK) CALL DR_HOOK('MODI_PREP_FLAKE_EXTERN:PREP_FLAKE_EXTERN',0,ZHOOK_HANDLE)
CALL OPEN_AUX_IO_SURF(HFILE,HFILETYPE,'FULL  ')
!
CALL READ_SURF(HFILETYPE,'WATER',YWATER,IRESP)
!-------------------------------------------------------------------------------------
!
!*      2.     Reading of grid
!              ---------------
!
CALL PREP_GRID_EXTERN(HFILETYPE,KLUOUT,CINGRID_TYPE,CINTERP_TYPE,INI)
!
!
!---------------------------------------------------------------------------------------
SELECT CASE(HSURF)
!---------------------------------------------------------------------------------------
!
!*     3.      Orography
!              ---------
!
  CASE('ZS     ')
    ALLOCATE(PFIELD(INI,1))
    YRECFM='ZS'
    CALL READ_SURF(HFILETYPE,YRECFM,PFIELD(:,1),IRESP,HDIR='A')
!
!*      4.  Sea surface temperature
!           -----------------------
!
  CASE('TS     ')
    ALLOCATE(PFIELD(INI,1))
    YRECFM='TS_WATER'
    CALL READ_SURF(HFILETYPE,YRECFM,PFIELD(:,1),IRESP,HDIR='A')
!
END SELECT
!
!*      5.  FLake variables
!           -----------------------
!
IF (HSURF/='ZS    ' .AND. HSURF/='TS    ') THEN

 IF (YWATER=='FLAKE ') THEN

  SELECT CASE(HSURF)

  CASE('T_SNOW ')
    ALLOCATE(PFIELD(INI,1))
    YRECFM='T_SNOW  '  
    CALL READ_SURF(HFILETYPE,YRECFM,PFIELD(:,1),IRESP,HDIR='A')
!
  CASE('T_ICE  ')
    ALLOCATE(PFIELD(INI,1))
    YRECFM='T_ICE   '  
    CALL READ_SURF(HFILETYPE,YRECFM,PFIELD(:,1),IRESP,HDIR='A')
!
  CASE('T_MNW  ')
    ALLOCATE(PFIELD(INI,1))
    YRECFM='T_MNW   '  
    CALL READ_SURF(HFILETYPE,YRECFM,PFIELD(:,1),IRESP,HDIR='A')
!
  CASE('T_BOT  ')
    ALLOCATE(PFIELD(INI,1))
    YRECFM='T_BOT   '  
    CALL READ_SURF(HFILETYPE,YRECFM,PFIELD(:,1),IRESP,HDIR='A')
!
  CASE('T_B1   ')
    ALLOCATE(PFIELD(INI,1))
    YRECFM='T_B1    '  
    CALL READ_SURF(HFILETYPE,YRECFM,PFIELD(:,1),IRESP,HDIR='A')
!
  CASE('H_SNOW ')
    ALLOCATE(PFIELD(INI,1))
    YRECFM='H_SNOW  '  
    CALL READ_SURF(HFILETYPE,YRECFM,PFIELD(:,1),IRESP,HDIR='A')
!
  CASE('H_ICE  ')
    ALLOCATE(PFIELD(INI,1))
    YRECFM='H_ICE   '  
    CALL READ_SURF(HFILETYPE,YRECFM,PFIELD(:,1),IRESP,HDIR='A')
!
  CASE('H_ML   ')
    ALLOCATE(PFIELD(INI,1))
    YRECFM='H_ML    '  
    CALL READ_SURF(HFILETYPE,YRECFM,PFIELD(:,1),IRESP,HDIR='A')
!
  CASE('H_B1   ')
    ALLOCATE(PFIELD(INI,1))
    YRECFM='H_B1    '  
    CALL READ_SURF(HFILETYPE,YRECFM,PFIELD(:,1),IRESP,HDIR='A')
!
!
!---------------------------------------------------------------------------------------
  END SELECT

 ELSE
!* no Flake field in the input file
  ALLOCATE(PFIELD(INI,1))
  PFIELD = XUNDEF
 END IF
END IF
!-------------------------------------------------------------------------------------
!
!*      6.     End of IO
!              ---------
!
CALL CLOSE_AUX_IO_SURF(HFILE,HFILETYPE)
IF (LHOOK) CALL DR_HOOK('MODI_PREP_FLAKE_EXTERN:PREP_FLAKE_EXTERN',1,ZHOOK_HANDLE)
!
!---------------------------------------------------------------------------------------
!
END SUBROUTINE PREP_FLAKE_EXTERN
