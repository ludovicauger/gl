!     ##########################
      MODULE MODI_READ_PGD_FLAKE_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
      SUBROUTINE READ_PGD_FLAKE_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
!
END SUBROUTINE READ_PGD_FLAKE_n
!
END INTERFACE
END MODULE MODI_READ_PGD_FLAKE_n
!
!     #########################################
      SUBROUTINE READ_PGD_FLAKE_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################################
!
!!****  *READ_PGD_FLAKE_n* - read FLAKE physiographic fields
!!                        
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2003 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_TYPE_DATE_SURF
!
USE MODD_DATA_COVER_PAR, ONLY : JPCOVER
USE MODD_FLAKE_n,      ONLY : XCOVER, XZS,TTIME, LCOVER, &
                          XWATER_DEPTH  , &
                          XWATER_FETCH  , &
                          XT_BS         , &
                          XDEPTH_BS     , &
                          XCOR          , &
                          XALB_WATER    , &
                          XALB_ICE      , &
                          XALB_SNOW     , &
                          XEXTCOEF_WATER, &
                          XEXTCOEF_ICE  , &
                          XEXTCOEF_SNOW 


USE MODD_FLAKE_GRID_n, ONLY : XLAT, XLON, XMESH_SIZE, CGRID, XGRID_PAR, NDIM
!
USE MODI_READ_SURF
USE MODI_READ_GRID
USE MODI_READ_LCOVER
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: IRESP          ! Error code after redding
! 
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
!
!
INTEGER :: JCOVER  ! loop counter on cover types
!-------------------------------------------------------------------------------
!
!* 1D physical dimension
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_PGD_FLAKE_N',0,ZHOOK_HANDLE)
YRECFM='SIZE_WATER'
CALL GET_TYPE_DIM_n('WATER ',NDIM)
!
!
!
!*       2.     Physiographic data fields:
!               -------------------------
!
!* cover classes
!
ALLOCATE(LCOVER(JPCOVER))
CALL READ_LCOVER(HPROGRAM,LCOVER)
!
ALLOCATE(XCOVER(NDIM,JPCOVER))
!
XCOVER=0.
!
DO JCOVER=1,JPCOVER
  WRITE(YRECFM,'(A5,I3.3)') 'COVER',JCOVER
!
  IF (LCOVER(JCOVER)) THEN
      CALL READ_SURF(HPROGRAM,YRECFM,XCOVER(:,JCOVER),IRESP)
   ENDIF
END DO
!
!* orography
!
ALLOCATE(XZS(NDIM))
YRECFM='ZS'
CALL READ_SURF(HPROGRAM,YRECFM,XZS(:),IRESP)
!
!* latitude, longitude 
!
ALLOCATE(XLAT      (NDIM))
ALLOCATE(XLON      (NDIM))
ALLOCATE(XMESH_SIZE(NDIM))
CALL READ_GRID(HPROGRAM,CGRID,XGRID_PAR,XLAT,XLON,XMESH_SIZE,IRESP)
!
!* FLake parameters
!
ALLOCATE(XWATER_DEPTH   (NDIM))
YRECFM='WATER_DEPTH'
CALL READ_SURF(HPROGRAM,YRECFM,XWATER_DEPTH(:),IRESP)
!
ALLOCATE(XWATER_FETCH   (NDIM))
YRECFM='WATER_FETCH'
CALL READ_SURF(HPROGRAM,YRECFM,XWATER_FETCH(:),IRESP)
!
ALLOCATE(XT_BS          (NDIM))
YRECFM='T_BS'
CALL READ_SURF(HPROGRAM,YRECFM,XT_BS(:),IRESP)
!
ALLOCATE(XDEPTH_BS      (NDIM))
YRECFM='DEPTH_BS'
CALL READ_SURF(HPROGRAM,YRECFM,XDEPTH_BS(:),IRESP)
!
ALLOCATE(XEXTCOEF_WATER (NDIM))
YRECFM='EXTCOEF_WAT'
CALL READ_SURF(HPROGRAM,YRECFM,XEXTCOEF_WATER(:),IRESP)
!
! The following variables are not in pgd files. 
! They may not be initialized here ... To see later ...
ALLOCATE(XCOR           (NDIM))
ALLOCATE(XALB_WATER     (NDIM))
ALLOCATE(XALB_ICE       (NDIM))
ALLOCATE(XALB_SNOW      (NDIM))
ALLOCATE(XEXTCOEF_ICE   (NDIM))
ALLOCATE(XEXTCOEF_SNOW  (NDIM))
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_PGD_FLAKE_N',1,ZHOOK_HANDLE)
END SUBROUTINE READ_PGD_FLAKE_n

