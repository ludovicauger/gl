!     ##########################
      MODULE MODI_WRITESURF_PGD_SEAFLUX_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
      SUBROUTINE WRITESURF_PGD_SEAFLUX_n(HPROGRAM,HWRITE)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling
CHARACTER(LEN=3),  INTENT(IN)  :: HWRITE   ! 'PGD' : only physiographic fields are written
!                                          ! 'ALL' : all fields are written

END SUBROUTINE WRITESURF_PGD_SEAFLUX_n
!
END INTERFACE
END MODULE MODI_WRITESURF_PGD_SEAFLUX_n
!
!     ###################################################
      SUBROUTINE WRITESURF_PGD_SEAFLUX_n(HPROGRAM,HWRITE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###################################################
!
!!****  *WRITE_SEAFLUX_n* - writes SEAFLUX fields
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
USE MODD_SEAFLUX_n,      ONLY : XZS,XSEABATHY,XCOVER,LCOVER
USE MODD_SEAFLUX_GRID_n, ONLY : XLAT, XLON, XMESH_SIZE, CGRID, XGRID_PAR
USE MODD_DATA_SEAFLUX_n, ONLY : LSST_DATA
!
USE MODD_DATA_COVER_PAR, ONLY : JPCOVER
!
USE MODI_WRITE_SURF
USE MODI_WRITE_GRID
USE MODI_WRITESURF_PGD_SEAF_PAR_n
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
!
!*       2.     Physiographic data fields:
!               -------------------------
!
!* cover classes
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITESURF_PGD_SEAFLUX_N',0,ZHOOK_HANDLE)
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
!* bathymetry
!
YRECFM='BATHY'
YCOMMENT='BATHY'
CALL WRITE_SURF(HPROGRAM,YRECFM,XSEABATHY(:),IRESP,HCOMMENT=YCOMMENT)
!
!* latitude, longitude
!
CALL WRITE_GRID(HPROGRAM,CGRID,XGRID_PAR,XLAT,XLON,XMESH_SIZE,IRESP)
!
!* sst
!
YRECFM='SST_DATA'
YCOMMENT='(LOGICAL)'
CALL WRITE_SURF(HPROGRAM,YRECFM,LSST_DATA,IRESP,HCOMMENT=YCOMMENT)
!
IF (LSST_DATA) CALL WRITESURF_PGD_SEAF_PAR_n(HPROGRAM)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('WRITESURF_PGD_SEAFLUX_N',1,ZHOOK_HANDLE)
END SUBROUTINE WRITESURF_PGD_SEAFLUX_n
