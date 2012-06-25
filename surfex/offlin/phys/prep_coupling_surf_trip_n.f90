!################
MODULE MODI_PREP_COUPLING_SURF_TRIP
!################
!
!
INTERFACE
!
!
      SUBROUTINE PREP_COUPLING_SURF_TRIP(HPROGRAM,KNI,OFLOOD_ISBA,HGRID)
!
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),                 INTENT(IN)  :: HPROGRAM    ! program calling surf. schemes
CHARACTER(LEN=10),                INTENT(IN)  :: HGRID       
LOGICAL,                          INTENT(IN)  :: OFLOOD_ISBA
INTEGER,                          INTENT(IN)  :: KNI         ! Surfex grid dimension
!
END SUBROUTINE PREP_COUPLING_SURF_TRIP
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_COUPLING_SURF_TRIP
!
!     ######spl
      SUBROUTINE PREP_COUPLING_SURF_TRIP(HPROGRAM,KNI,OFLOOD_ISBA,HGRID)
!     ##################################################################
!
!!****  *PREP_COUPLING_SURF_TRIP* - routine to prepare the SURFACE-TRIP coupling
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
!!	B. Decharme   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    05/2008
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODE_COUPLING_VAR_ISBA_TRIP
!
USE MODI_GET_GRID_CONF_ISBA_n
USE MODI_READ_NAM_GRID_TRIP
!
USE MODI_GET_SURF_VAR_n
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),                 INTENT(IN)  :: HPROGRAM    ! program calling surf. schemes
CHARACTER(LEN=10),                INTENT(IN)  :: HGRID       
LOGICAL,                          INTENT(IN)  :: OFLOOD_ISBA
INTEGER,                          INTENT(IN)  :: KNI         ! Surfex grid dimension
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
LOGICAL, DIMENSION(:,:), ALLOCATABLE :: LMASK
!
REAL, DIMENSION(:),   ALLOCATABLE :: ZNATURE, ZGRID_TRIP
!
LOGICAL :: LFLOOD_TRIP
!
REAL    :: ZLONMIN_ISBA
REAL    :: ZLONMIN_TRIP
REAL    :: ZLONMAX_ISBA
REAL    :: ZLONMAX_TRIP
REAL    :: ZLATMIN_ISBA
REAL    :: ZLATMIN_TRIP
REAL    :: ZLATMAX_ISBA
REAL    :: ZLATMAX_TRIP
REAL    :: ZRES_ISBA
REAL    :: ZRES_TRIP
!
INTEGER :: ICOMP_TRIP
INTEGER :: ICOMP_ISBA
!
INTEGER :: ILON_ISBA
INTEGER :: ILON_TRIP
INTEGER :: ILAT_ISBA
INTEGER :: ILAT_TRIP
!
INTEGER :: ILUOUT, JL, K, I, J
!
!-------------------------------------------------------------------------------
!
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!*       1.0   Test ISBA - TRIP grid compatibility
!              -------------------------------------
!
IF(HGRID/="LONLAT REG")THEN
  CALL ABOR1_SFX('PREP_COUPLING_SURF_TRIPN: ISBA-TRIP REQUIRE LONLAT REG GRID')
ENDIF
!
ALLOCATE(ZGRID_TRIP(7))
ZGRID_TRIP(:) = 0.0
CALL READ_NAM_GRID_TRIP(HPROGRAM,ZGRID_TRIP)
!
ZLONMIN_TRIP = ZGRID_TRIP(1)
ZLONMAX_TRIP = ZGRID_TRIP(2)
ZLATMIN_TRIP = ZGRID_TRIP(3)
ZLATMAX_TRIP = ZGRID_TRIP(4)
ZRES_TRIP    = ZGRID_TRIP(5)
ILON_TRIP    = NINT(ZGRID_TRIP(6))
ILAT_TRIP    = NINT(ZGRID_TRIP(7))
!
CALL GET_GRID_CONF_ISBA_n(ZLONMIN_ISBA,ZLONMAX_ISBA,ZLATMIN_ISBA,ZLATMAX_ISBA,ILON_ISBA,ILAT_ISBA,JL)
ZRES_ISBA = (ZLONMAX_ISBA - ZLONMIN_ISBA) / ILON_ISBA
!
DEALLOCATE(ZGRID_TRIP)

!
IF(ZRES_TRIP/=ZRES_ISBA)THEN
  WRITE(ILUOUT,*)'PREP_COUPLING_SURF_TRIPN: TRIP RESOLUTION = ',ZRES_TRIP
  WRITE(ILUOUT,*)'PREP_COUPLING_SURF_TRIPN: ISBA RESOLUTION = ',ZRES_ISBA
  CALL ABOR1_SFX('PREP_COUPLING_SURF_TRIPN: ISBA AND TRIP REQUIRE SAME RESOLUTION GRID')
ENDIF
!
IF(ZLONMIN_ISBA/=ZLONMIN_TRIP.OR.ZLONMAX_ISBA/=ZLONMAX_TRIP)THEN
  CALL ABOR1_SFX('PREP_COUPLING_SURF_TRIPN: WRONG CONFIGURATION FOR LONGITUDE')
ENDIF
!
IF(ZLATMIN_ISBA/=ZLATMIN_TRIP.OR.ZLATMAX_ISBA/=ZLATMAX_TRIP)THEN
  CALL ABOR1_SFX('PREP_COUPLING_SURF_TRIPN: WRONG CONFIGURATION FOR LATITUDE')
ENDIF        
!
!*       2.0   Mask lon/lat SURF - TRIP
!              ------------------------
!
ALLOCATE(ZNATURE(KNI))
ALLOCATE(LMASK(ILON_TRIP,ILAT_TRIP))
!
CALL GET_SURF_VAR_n(HPROGRAM,KNI,PNATURE=ZNATURE)
!
LMASK=.FALSE.
K=0
DO J=1,ILAT_TRIP
   DO I=1,ILON_TRIP
      K=K+1
      IF(ZNATURE(K)>0.0)LMASK(I,J)=.TRUE.
   ENDDO
ENDDO
!
CALL PUT_COUPLING_MASK_ISBA_TRIP_n(LMASK)
!
DEALLOCATE(LMASK)
DEALLOCATE(ZNATURE)
!   
!-------------------------------------------------------------------------------
!
END SUBROUTINE PREP_COUPLING_SURF_TRIP      
