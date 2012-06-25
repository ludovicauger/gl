!######
SUBROUTINE COUPLING_SURF_TRIP_n (HPROGRAM,KI,KSW,ORESTART,KYEAR,KMONTH,KTRIP, &
                                  PTIME,PDURATION,PZENITH,PSW_BANDS,PEMIS,     &
                                  PTSRAD,PDIR_ALB,PSCA_ALB                     ) 
!###################################################################
!
!!****  *COUPLING_SURF_TRIP_n*  
!!
!!    PURPOSE
!!    -------
!!   
!!    Driver for the coupling between SURFEX and TRIP
!!      
!!    REFERENCE
!!    ---------
!!      
!!    AUTHOR
!!    ------
!!	B. Decharme     
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/02/05 
!!      Modif.      28/05/08 
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODE_CONVERT
USE MODE_COUPLING_VAR_ISBA_TRIP
!
USE MODI_GET_LUOUT
USE MODI_GET_SURF_SIZE_n
USE MODI_GET_CONF_ISBA_n
USE MODI_GET_CONF_TRIP_n
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6), INTENT(IN)         :: HPROGRAM ! program calling surf. schemes
INTEGER,          INTENT(IN)         :: KI       ! Surfex grid dimension
INTEGER,          INTENT(IN)         :: KSW      ! Number of spectral bands
!
LOGICAL, INTENT(IN)                  :: ORESTART ! write restart file
!
INTEGER, INTENT(IN)                  :: KYEAR    ! current year (UTC)
INTEGER, INTENT(IN)                  :: KMONTH   ! current month (UTC)
INTEGER, INTENT(INOUT)               :: KTRIP    ! number of Trip timestep counter
!
REAL,    INTENT(IN)                  :: PTIME    ! current time since start of the run (s)
REAL,    INTENT(IN)                  :: PDURATION! duration of run                     (s)
!
REAL,             DIMENSION(KI),  INTENT(IN)  :: PZENITH   ! solar zenithal angle
REAL,             DIMENSION(KSW), INTENT(IN)  :: PSW_BANDS ! middle wavelength of each band
REAL,             DIMENSION(KI,KSW),INTENT(OUT) :: PDIR_ALB  ! direct albedo for each band
REAL,             DIMENSION(KI,KSW),INTENT(OUT) :: PSCA_ALB  ! diffuse albedo for each band
REAL,             DIMENSION(KI),  INTENT(OUT) :: PEMIS     ! emissivity
REAL,             DIMENSION(KI),  INTENT(OUT) :: PTSRAD    ! radiative temperature
!
!*      0.2    declarations of local variables
!
LOGICAL, DIMENSION(:,:), ALLOCATABLE :: LMASK    ! Mask to convert TRIP variables into ISBA variables or the inverse
!
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZDRAIN   ! Drainage for TRIP      
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZRUNOFF  ! Runoff for TRIP      
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZIFLOOD  ! Flood infiltration for TRIP      
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZEFLOOD ! Flood evaporation for TRIP       
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZPFLOOD  ! Flood interception for TRIP
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZTRIP_FFLOOD ! TRIP flooded fraction
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZTRIP_PIFLOOD! TRIP potential infiltration
!
REAL, DIMENSION(:), ALLOCATABLE      :: ZFFLOOD     ! Flooded fraction for ISBA
REAL, DIMENSION(:), ALLOCATABLE      :: ZPIFLOOD    ! Flood potential infiltration for ISBA
REAL, DIMENSION(:), ALLOCATABLE      :: ZCPL_DRAIN  ! Cumulative drainage from/to ISBA
REAL, DIMENSION(:), ALLOCATABLE      :: ZCPL_RUNOFF ! Cumulative Runoff from/to ISBA
REAL, DIMENSION(:), ALLOCATABLE      :: ZCPL_IFLOOD ! Cumulative infiltration from/to ISBA
REAL, DIMENSION(:), ALLOCATABLE      :: ZCPL_EFLOOD! Cumulative evaporation from/to ISBA
REAL, DIMENSION(:), ALLOCATABLE      :: ZCPL_PFLOOD ! Cumulative interception from/to ISBA
!
LOGICAL :: LTRIP
LOGICAL :: LFLOOD
!
REAL    :: ZTSTEP_COUPLING
!
INTEGER :: INI
INTEGER :: ILON
INTEGER :: ILAT
INTEGER :: ILUOUT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('COUPLING_SURF_TRIP_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
! * 1. Get ISBA and TRIP  configuration
!      
CALL GET_CONF_ISBA_n(LTRIP,LFLOOD)
!
IF (.NOT.LTRIP .AND. LHOOK) CALL DR_HOOK('COUPLING_SURF_TRIP_N',1,ZHOOK_HANDLE)
IF (.NOT.LTRIP) RETURN
!
CALL GET_CONF_TRIP_n(PTSTEP_COUPLING=ZTSTEP_COUPLING)
!
IF(LTRIP.AND.MOD(PTIME,ZTSTEP_COUPLING) == 0)THEN
!
  KTRIP = KTRIP + 1
!
  CALL GET_SURF_SIZE_n('NATURE',INI)
  CALL GET_TRIP_SIZE_n(ILON,ILAT)
!
! * 2. Initialyse local variables
!
  ALLOCATE(LMASK   (ILON,ILAT))
  ALLOCATE(ZDRAIN  (ILON,ILAT))
  ALLOCATE(ZRUNOFF (ILON,ILAT))
  ALLOCATE(ZIFLOOD (ILON,ILAT))
  ALLOCATE(ZEFLOOD(ILON,ILAT))
  ALLOCATE(ZPFLOOD (ILON,ILAT))  
  ALLOCATE(ZCPL_DRAIN    (INI))
  ALLOCATE(ZCPL_RUNOFF   (INI))
  ZDRAIN      = 0.0
  ZRUNOFF     = 0.0
  ZIFLOOD     = 0.0
  ZEFLOOD    = 0.0
  ZPFLOOD     = 0.0
  ZCPL_DRAIN  = 0.0
  ZCPL_RUNOFF = 0.0
!
  IF(LFLOOD)THEN
    ALLOCATE(ZTRIP_FFLOOD (ILON,ILAT))
    ALLOCATE(ZTRIP_PIFLOOD(ILON,ILAT))
    ALLOCATE(ZFFLOOD     (INI))
    ALLOCATE(ZPIFLOOD    (INI))
    ALLOCATE(ZCPL_IFLOOD (INI))
    ALLOCATE(ZCPL_EFLOOD(INI))
    ALLOCATE(ZCPL_PFLOOD (INI))
    ZTRIP_FFLOOD  = 0.0
    ZTRIP_PIFLOOD = 0.0
    ZPIFLOOD      = 0.0
    ZFFLOOD       = 0.0
    ZCPL_IFLOOD   = 0.0
    ZCPL_EFLOOD  = 0.0
    ZCPL_PFLOOD   = 0.0
  ELSE
    ALLOCATE(ZTRIP_FFLOOD (0,0))
    ALLOCATE(ZTRIP_PIFLOOD(0,0))
    ALLOCATE(ZFFLOOD     (0))
    ALLOCATE(ZPIFLOOD    (0))
    ALLOCATE(ZCPL_IFLOOD (0))
    ALLOCATE(ZCPL_EFLOOD(0))
    ALLOCATE(ZCPL_PFLOOD (0))
  ENDIF
!
! * 3. Get ISBA variables for TRIP
!
  CALL GET_COUPLING_MASK_ISBA_TRIP_n(LMASK)
!
  CALL GET_COUPLING_VAR_ISBA_n(PDRAIN=ZCPL_DRAIN,PRUNOFF=ZCPL_RUNOFF)
!
  CALL CONVERT(ZCPL_RUNOFF,LMASK,ZRUNOFF)
  CALL CONVERT(ZCPL_DRAIN ,LMASK,ZDRAIN )
!
  IF(LFLOOD)THEN
!        
    CALL GET_COUPLING_VAR_ISBA_n(PEFLOOD=ZCPL_EFLOOD,PPFLOOD=ZCPL_PFLOOD,PIFLOOD=ZCPL_IFLOOD)
!  
    CALL CONVERT(ZCPL_EFLOOD,LMASK,ZEFLOOD)
    CALL CONVERT(ZCPL_PFLOOD ,LMASK,ZPFLOOD)
    CALL CONVERT(ZCPL_IFLOOD ,LMASK,ZIFLOOD)
!
  ENDIF
!
! * 4. Call Trip coupling
!
  CALL TRIP_INTERFACE(ILUOUT,ILON,ILAT,ORESTART,KYEAR,KMONTH,KTRIP,    &
                       PDURATION,ZRUNOFF,ZDRAIN,ZEFLOOD,ZPFLOOD,ZIFLOOD) 
!
! * 5. Put TRIP variables in ISBA dimenssion and reset cumulatives variables
!
  ZCPL_DRAIN  = 0.0
  ZCPL_RUNOFF = 0.0
!
  CALL PUT_COUPLING_VAR_ISBA_n(PDRAIN=ZCPL_DRAIN,PRUNOFF=ZCPL_RUNOFF)
!  
  IF(LFLOOD)THEN
!        
    ZCPL_EFLOOD = 0.0
    ZCPL_PFLOOD  = 0.0
    ZCPL_IFLOOD  = 0.0
!    
    CALL GET_COUPLING_VAR_TRIP_n(ZTRIP_FFLOOD,ZTRIP_PIFLOOD)
!
    CALL UN_CONVERT(ZTRIP_FFLOOD ,LMASK,ZFFLOOD )
    CALL UN_CONVERT(ZTRIP_PIFLOOD,LMASK,ZPIFLOOD)
!
    CALL PUT_COUPLING_VAR_ISBA_n(PFFLOOD=ZFFLOOD,       &
                                  PPIFLOOD=ZPIFLOOD,     &
                                  PEFLOOD=ZCPL_EFLOOD,   &
                                  PPFLOOD=ZCPL_PFLOOD,   &
                                  PIFLOOD=ZCPL_IFLOOD    ) 
!
! * 6. Update radiative properties with flooding
!
    CALL UPDATE_ESM_SURF_ATM_n(HPROGRAM, KI, KSW, PZENITH, PSW_BANDS,   &
                                PTSRAD, PDIR_ALB, PSCA_ALB, PEMIS        ) 
!
  ENDIF
!
! * 5. Deallocate local variables
!
  DEALLOCATE(LMASK        )
  DEALLOCATE(ZDRAIN       )
  DEALLOCATE(ZRUNOFF      )
  DEALLOCATE(ZCPL_DRAIN   )
  DEALLOCATE(ZCPL_RUNOFF  )
  DEALLOCATE(ZIFLOOD      )
  DEALLOCATE(ZEFLOOD     )
  DEALLOCATE(ZPFLOOD      )
  DEALLOCATE(ZTRIP_FFLOOD )
  DEALLOCATE(ZTRIP_PIFLOOD)
  DEALLOCATE(ZFFLOOD      )
  DEALLOCATE(ZPIFLOOD     )
  DEALLOCATE(ZCPL_IFLOOD  )
  DEALLOCATE(ZCPL_EFLOOD )
  DEALLOCATE(ZCPL_PFLOOD  )
!
ENDIF
IF (LHOOK) CALL DR_HOOK('COUPLING_SURF_TRIP_N',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
END SUBROUTINE COUPLING_SURF_TRIP_n
