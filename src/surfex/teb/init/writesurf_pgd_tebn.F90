!     ##########################
      MODULE MODI_WRITESURF_PGD_TEB_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
      SUBROUTINE WRITESURF_PGD_TEB_n(HPROGRAM,HWRITE)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling
CHARACTER(LEN=3),  INTENT(IN)  :: HWRITE   ! 'PGD' : only physiographic fields are written
!                                          ! 'ALL' : all fields are written

END SUBROUTINE WRITESURF_PGD_TEB_n
!
END INTERFACE
END MODULE MODI_WRITESURF_PGD_TEB_n
!
!     ###############################################
      SUBROUTINE WRITESURF_PGD_TEB_n(HPROGRAM,HWRITE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###############################################
!
!!****  *WRITE_PGD_TEB_n* - writes TEB fields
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
!
USE MODD_TEB_n,          ONLY : NROOF_LAYER, NROAD_LAYER, NWALL_LAYER, &
                                XZS,XCOVER, LCOVER, LECOCLIMAP
USE MODD_TEB_GRID_n,     ONLY : XLAT, XLON, XMESH_SIZE, CGRID, XGRID_PAR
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
!
INTEGER           :: JCOVER         ! loop index
!
!-------------------------------------------------------------------------------
!
!*       1.     Dimension initializations:
!               -------------------------
!
!
!* number of roof layers
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITESURF_PGD_TEB_N',0,ZHOOK_HANDLE)
YRECFM='ROOF_LAYER'
YCOMMENT=YRECFM
CALL WRITE_SURF(HPROGRAM,YRECFM,NROOF_LAYER,IRESP,HCOMMENT=YCOMMENT)
!
!* number of road layers
!
YRECFM='ROAD_LAYER'
YCOMMENT=YRECFM
CALL WRITE_SURF(HPROGRAM,YRECFM,NROAD_LAYER,IRESP,HCOMMENT=YCOMMENT)
!
!* number of wall layers
!
YRECFM='WALL_LAYER'
YCOMMENT=YRECFM
CALL WRITE_SURF(HPROGRAM,YRECFM,NWALL_LAYER,IRESP,HCOMMENT=YCOMMENT)
!
!* flag indicating if fields are computed from ecoclimap or not
!
YRECFM='ECOCLIMAP'
YCOMMENT=YRECFM
CALL WRITE_SURF(HPROGRAM,YRECFM,LECOCLIMAP,IRESP,HCOMMENT=YCOMMENT)
!
!
!*       2.     Physiographic data fields:
!               -------------------------
!
!* cover classes
!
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
!-------------------------------------------------------------------------------
IF (.NOT. LECOCLIMAP) CALL WRITESURF_PGD_TEB_PAR_n(HPROGRAM)
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('WRITESURF_PGD_TEB_N',1,ZHOOK_HANDLE)
END SUBROUTINE WRITESURF_PGD_TEB_n
