!############################################################################
SUBROUTINE INIT_COUPLING_SURF_TRIP_n(HPROGRAM, KI, KSW, OFLOOD_ISBA, HGRID, &
                                      KDIMTAB, PZENITH, PSW_BANDS, PEMIS,    &
                                      PTSRAD, PDIR_ALB, PSCA_ALB             ) 
!############################################################################
!
!!****  *INIT_COUPLING_SURF_TRIP_n* - routine to test and initialyse the SURFACE-TRIP coupling
!!
!!    PURPOSE
!!    -------
!!
!     For instance, no interpolation between the ISBA and the TRIP grids that
!     must be the same (LAT LON REG 1° or 0.5°). In the near future some
!     interpolation will be added.
!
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
USE MODE_CONVERT
USE MODE_COUPLING_VAR_ISBA_TRIP
!
USE MODI_GET_LUOUT
USE MODI_GET_GRID_CONF_ISBA_n
USE MODI_GET_GRID_CONF_TRIP_n
USE MODI_GET_CONF_TRIP_n
!
USE MODI_GET_SURF_VAR_n
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),                 INTENT(IN)  :: HPROGRAM    ! program calling surf. schemes
CHARACTER(LEN=10),                INTENT(IN)  :: HGRID       
LOGICAL,                          INTENT(IN)  :: OFLOOD_ISBA
INTEGER,                          INTENT(IN)  :: KDIMTAB
INTEGER,                          INTENT(IN)  :: KI         ! Surfex grid dimension
INTEGER,                          INTENT(IN)  :: KSW        ! Number of spectral bands
!
REAL,             DIMENSION(KI),  INTENT(IN)  :: PZENITH   ! solar zenithal angle
REAL,             DIMENSION(KSW), INTENT(IN)  :: PSW_BANDS ! middle wavelength of each band
REAL,             DIMENSION(KI,KSW),INTENT(OUT) :: PDIR_ALB  ! direct albedo for each band
REAL,             DIMENSION(KI,KSW),INTENT(OUT) :: PSCA_ALB  ! diffuse albedo for each band
REAL,             DIMENSION(KI),  INTENT(OUT) :: PEMIS     ! emissivity
REAL,             DIMENSION(KI),  INTENT(OUT) :: PTSRAD    ! radiative temperature
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
LOGICAL, DIMENSION(:,:), ALLOCATABLE :: LMASK
!
REAL, DIMENSION(:),   ALLOCATABLE :: ZNATURE
REAL, DIMENSION(:),   ALLOCATABLE :: ZFFLOOD
REAL, DIMENSION(:),   ALLOCATABLE :: ZPIFLOOD
!
REAL, DIMENSION(:,:),   ALLOCATABLE :: ZFFLOOD_T
REAL, DIMENSION(:,:),   ALLOCATABLE :: ZPIFLOOD_T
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
REAL    :: ZT_COUPLING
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INIT_COUPLING_SURF_TRIP_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!*       1.0   Test ISBA - TRIP option compatibility
!              -------------------------------------
!
CALL GET_CONF_TRIP_n(LFLOOD_TRIP,ZT_COUPLING)
!
ICOMP_TRIP=0
IF(LFLOOD_TRIP)ICOMP_TRIP=1
!
ICOMP_ISBA=0
IF(OFLOOD_ISBA)ICOMP_ISBA=1
!
IF(ICOMP_TRIP/=ICOMP_ISBA)THEN
  WRITE(ILUOUT,*)'INIT_COUPLING_SURF_TRIPN: IN TRIP LFLOODT = ',LFLOOD_TRIP
  WRITE(ILUOUT,*)'INIT_COUPLING_SURF_TRIPN: IN ISBA LFLOOD  = ',OFLOOD_ISBA
  CALL ABOR1_SFX('INIT_COUPLING_SURF_TRIPN: ERROR OF (DE)ACTIVATION OF FLOODING SCHEME')
ENDIF
!
!*       2.0   Test ISBA - TRIP grid compatibility
!              -------------------------------------
!
IF(HGRID/="LONLAT REG")THEN
  CALL ABOR1_SFX('INIT_COUPLING_SURF_TRIPN: ISBA-TRIP REQUIRE LONLAT REG GRID')
ENDIF
!
CALL GET_GRID_CONF_ISBA_n(ZLONMIN_ISBA,ZLONMAX_ISBA,ZLATMIN_ISBA,ZLATMAX_ISBA,ILON_ISBA,ILAT_ISBA,JL)
ZRES_ISBA = (ZLONMAX_ISBA - ZLONMIN_ISBA) / ILON_ISBA
!
CALL GET_GRID_CONF_TRIP_n(ZLONMIN_TRIP,ZLONMAX_TRIP,ZLATMIN_TRIP,ZLATMAX_TRIP,ZRES_TRIP,ILON_TRIP,ILAT_TRIP)
!
IF(ZRES_TRIP/=ZRES_ISBA)THEN
  WRITE(ILUOUT,*)'INIT_COUPLING_SURF_TRIPN: TRIP RESOLUTION = ',ZRES_TRIP
  WRITE(ILUOUT,*)'INIT_COUPLING_SURF_TRIPN: ISBA RESOLUTION = ',ZRES_ISBA
  CALL ABOR1_SFX('INIT_COUPLING_SURF_TRIPN: ISBA AND TRIP REQUIRE SAME RESOLUTION GRID')
ENDIF
!
IF(ZLONMIN_ISBA/=ZLONMIN_TRIP.OR.ZLONMAX_ISBA/=ZLONMAX_TRIP)THEN
   CALL ABOR1_SFX('INIT_COUPLING_SURF_TRIPN: WRONG CONFIGURATION FOR LONGITUDE')
ENDIF
!
IF(ZLATMIN_ISBA/=ZLATMIN_TRIP.OR.ZLATMAX_ISBA/=ZLATMAX_TRIP)THEN
  CALL ABOR1_SFX('INIT_COUPLING_SURF_TRIPN: WRONG CONFIGURATION FOR LATITUDE')
ENDIF        
!
!*       3.0   Mask lon/lat SURF - TRIP
!              ------------------------
!
ALLOCATE(ZNATURE(KI))
ALLOCATE(LMASK(ILON_TRIP,ILAT_TRIP))
!
CALL GET_SURF_VAR_n(HPROGRAM,KI,PNATURE=ZNATURE)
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
DEALLOCATE(ZNATURE)
!  
!*       4.0   Initialyse ISBA - TRIP variable
!              -------------------------------
!
IF(OFLOOD_ISBA.AND.LFLOOD_TRIP)THEN
!
  ALLOCATE(ZFFLOOD      (JL))
  ALLOCATE(ZPIFLOOD     (JL))
!
  ALLOCATE(ZFFLOOD_T    (ILON_TRIP,ILAT_TRIP))
  ALLOCATE(ZPIFLOOD_T   (ILON_TRIP,ILAT_TRIP))
!  
  CALL GET_COUPLING_VAR_TRIP_n(ZFFLOOD_T,ZPIFLOOD_T)
!           
  CALL UN_CONVERT(ZFFLOOD_T ,LMASK,ZFFLOOD )
  CALL UN_CONVERT(ZPIFLOOD_T,LMASK,ZPIFLOOD) 
!   
  CALL PUT_COUPLING_VAR_ISBA_n(PFFLOOD=ZFFLOOD,PPIFLOOD=ZPIFLOOD,PTSTEP=ZT_COUPLING)
! 
  DEALLOCATE(ZFFLOOD     )
  DEALLOCATE(ZPIFLOOD    )
!
  DEALLOCATE(ZFFLOOD_T   )
  DEALLOCATE(ZPIFLOOD_T  )
  DEALLOCATE(LMASK       )
!
  CALL UPDATE_ESM_SURF_ATM_n(HPROGRAM, KI, KSW, PZENITH, PSW_BANDS,   &
                              PTSRAD, PDIR_ALB, PSCA_ALB, PEMIS        ) 
!
ENDIF
IF (LHOOK) CALL DR_HOOK('INIT_COUPLING_SURF_TRIP_N',1,ZHOOK_HANDLE)
!   
!-------------------------------------------------------------------------------
!
END SUBROUTINE INIT_COUPLING_SURF_TRIP_n      
