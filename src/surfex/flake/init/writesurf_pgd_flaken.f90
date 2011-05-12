!     ##########################
      MODULE MODI_WRITESURF_PGD_FLAKE_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
      SUBROUTINE WRITESURF_PGD_FLAKE_n(HPROGRAM,HWRITE)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling
CHARACTER(LEN=3),  INTENT(IN)  :: HWRITE   ! 'PGD' : only physiographic fields are written
!                                          ! 'ALL' : all fields are written

END SUBROUTINE WRITESURF_PGD_FLAKE_n
!
END INTERFACE
END MODULE MODI_WRITESURF_PGD_FLAKE_n
!
!     ###################################################
      SUBROUTINE WRITESURF_PGD_FLAKE_n(HPROGRAM,HWRITE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###################################################
!
!!****  *WRITESURF_PGD_FLAKE_n* - writes FLAKE fields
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
USE MODD_FLAKE_n,      ONLY : XZS,XCOVER,LCOVER, &
    XWATER_DEPTH,XWATER_FETCH,XT_BS,XDEPTH_BS,XEXTCOEF_WATER
USE MODD_FLAKE_GRID_n, ONLY : XLAT, XLON, XMESH_SIZE, CGRID, XGRID_PAR
!
USE MODD_DATA_COVER_PAR, ONLY : JPCOVER
!
USE MODI_WRITE_SURF
USE MODI_WRITE_GRID
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling
CHARACTER(LEN=3),  INTENT(IN)  :: HWRITE   ! 'PGD' : only physiographic fields are written
!                                          ! 'ALL' : all fields are written

!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: IRESP          ! IRESP  : return-code if a problem appears
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
CHARACTER(LEN=100):: YCOMMENT       ! Comment string
INTEGER           :: JCOVER         ! loop index
!
!-------------------------------------------------------------------------------
!
!
!*       2.     Physiographic data fields:
!               -------------------------
!
!* cover classes
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITESURF_PGD_FLAKE_N',0,ZHOOK_HANDLE)
YRECFM='COVER'
YCOMMENT='(LOGICAL LIST)'
CALL WRITE_SURF(HPROGRAM,YRECFM,LCOVER(:),IRESP,HCOMMENT=YCOMMENT,HDIR='-')
!
DO JCOVER=1,JPCOVER
  WRITE(YRECFM,'(A5,I3.3)') 'COVER',JCOVER
  YCOMMENT='X_Y_'//YRECFM

  IF (LCOVER(JCOVER)) THEN
     CALL WRITE_SURF(HPROGRAM,YRECFM,XCOVER(:,JCOVER),IRESP,HCOMMENT=YCOMMENT)
  END IF

END DO
!
!
!* orography
!
YRECFM='ZS'
YCOMMENT='ZS'
CALL WRITE_SURF(HPROGRAM,YRECFM,XZS(:),IRESP,HCOMMENT=YCOMMENT)
!
!* latitude, longitude
!
CALL WRITE_GRID(HPROGRAM,CGRID,XGRID_PAR,XLAT,XLON,XMESH_SIZE,IRESP)
!
!* FLake parameters
!
YRECFM='WATER_DEPTH'
YCOMMENT='X_Y_'//YRECFM//' (m)'
CALL WRITE_SURF(HPROGRAM,YRECFM,XWATER_DEPTH(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='WATER_FETCH'
YCOMMENT='X_Y_'//YRECFM//' (m)'
CALL WRITE_SURF(HPROGRAM,YRECFM,XWATER_FETCH(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='T_BS'
YCOMMENT='X_Y_'//YRECFM//' (K)'
CALL WRITE_SURF(HPROGRAM,YRECFM,XT_BS(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='DEPTH_BS'
YCOMMENT='X_Y_'//YRECFM//' (m)'
CALL WRITE_SURF(HPROGRAM,YRECFM,XDEPTH_BS(:),IRESP,HCOMMENT=YCOMMENT)
!
YRECFM='EXTCOEF_WAT'
YCOMMENT='X_Y_'//YRECFM//'    '
CALL WRITE_SURF(HPROGRAM,YRECFM,XEXTCOEF_WATER(:),IRESP,HCOMMENT=YCOMMENT)
!
! The following variables are not yet writen 
! XCOR XALB_WATER XALB_ICE XALB_SNOW XEXTCOEF_ICE XEXTCOEF_SNOW 
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('WRITESURF_PGD_FLAKE_N',1,ZHOOK_HANDLE)
END SUBROUTINE WRITESURF_PGD_FLAKE_n
