!######
SUBROUTINE COUPLING_SURF_TRIP_n (HPROGRAM,ORESTART,KYEAR,KMONTH,KTRIP,PTIME,PDURATION)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6), INTENT(IN)         :: HPROGRAM ! program calling surf. schemes
LOGICAL, INTENT(IN)                  :: ORESTART ! write restart file
!
INTEGER, INTENT(IN)                  :: KYEAR    ! current year (UTC)
INTEGER, INTENT(IN)                  :: KMONTH   ! current month (UTC)
INTEGER, INTENT(INOUT)               :: KTRIP    ! number of Trip timestep counter
!
REAL,    INTENT(IN)                  :: PTIME    ! current time since start of the run (s)
REAL,    INTENT(IN)                  :: PDURATION! duration of run                     (s)
!
!*      0.2    declarations of local variables
!
LOGICAL, DIMENSION(:,:), ALLOCATABLE :: LMASK    ! Mask to convert TRIP variables into ISBA variables or the inverse
!
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZDRAIN   ! Drainage for TRIP      
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZRUNOFF  ! Runoff for TRIP      
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZIFLOOD  ! Flood infiltration for TRIP      
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZLEFLOOD ! Flood evaporation for TRIP       
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZPFLOOD  ! Flood interception for TRIP
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZTRIP_FFLOOD ! TRIP flooded fraction
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZTRIP_HFLOOD ! TRIP flood height
!
REAL, DIMENSION(:), ALLOCATABLE      :: ZFFLOOD     ! Flooded fraction for ISBA
REAL, DIMENSION(:), ALLOCATABLE      :: ZHFLOOD     ! Flood height for ISBA
REAL, DIMENSION(:), ALLOCATABLE      :: ZCPL_DRAIN  ! Cumulative drainage from/to ISBA
REAL, DIMENSION(:), ALLOCATABLE      :: ZCPL_RUNOFF ! Cumulative Runoff from/to ISBA
REAL, DIMENSION(:), ALLOCATABLE      :: ZCPL_IFLOOD ! Cumulative infiltration from/to ISBA
REAL, DIMENSION(:), ALLOCATABLE      :: ZCPL_LEFLOOD! Cumulative evaporation from/to ISBA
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
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('COUPLING_SURF_TRIP_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
! * 1. Get ISBA and TRIP  configuration
!      
CALL GET_CONF_ISBA_n(LTRIP,LFLOOD)
!
IF (.NOT.LTRIP)  THEN 
  IF (LHOOK) CALL DR_HOOK('COUPLING_SURF_TRIP_N',1,ZHOOK_HANDLE)
  RETURN
ENDIF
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
  ALLOCATE(ZLEFLOOD(ILON,ILAT))
  ALLOCATE(ZPFLOOD (ILON,ILAT))  
  ALLOCATE(ZCPL_DRAIN    (INI))
  ALLOCATE(ZCPL_RUNOFF   (INI))
  ZDRAIN      = 0.0
  ZRUNOFF     = 0.0
  ZIFLOOD     = 0.0
  ZLEFLOOD    = 0.0
  ZPFLOOD     = 0.0
  ZCPL_DRAIN  = 0.0
  ZCPL_RUNOFF = 0.0
!
  IF(LFLOOD)THEN
    ALLOCATE(ZTRIP_FFLOOD (ILON,ILAT))
    ALLOCATE(ZTRIP_HFLOOD (ILON,ILAT))
    ALLOCATE(ZFFLOOD     (INI))
    ALLOCATE(ZHFLOOD     (INI))
    ALLOCATE(ZCPL_IFLOOD (INI))
    ALLOCATE(ZCPL_LEFLOOD(INI))
    ALLOCATE(ZCPL_PFLOOD (INI))
    ZTRIP_FFLOOD  = 0.0
    ZTRIP_HFLOOD  = 0.0
    ZHFLOOD       = 0.0
    ZFFLOOD       = 0.0
    ZCPL_IFLOOD   = 0.0
    ZCPL_LEFLOOD  = 0.0
    ZCPL_PFLOOD   = 0.0
  ELSE
    ALLOCATE(ZTRIP_FFLOOD (0,0))
    ALLOCATE(ZTRIP_HFLOOD (0,0))
    ALLOCATE(ZFFLOOD     (0))
    ALLOCATE(ZHFLOOD     (0))
    ALLOCATE(ZCPL_IFLOOD (0))
    ALLOCATE(ZCPL_LEFLOOD(0))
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
    CALL GET_COUPLING_VAR_ISBA_n(PLE_FLOOD=ZCPL_LEFLOOD,PPFLOOD=ZCPL_PFLOOD,PIFLOOD=ZCPL_IFLOOD)
!  
    CALL CONVERT(ZCPL_LEFLOOD,LMASK,ZLEFLOOD)
    CALL CONVERT(ZCPL_PFLOOD ,LMASK,ZPFLOOD)
    CALL CONVERT(ZCPL_IFLOOD ,LMASK,ZIFLOOD)
!
  ENDIF
!
! * 4. Call Trip coupling
!
  CALL TRIP_INTERFACE(ILUOUT,ILON,ILAT,ORESTART,KYEAR,KMONTH,KTRIP,    &
                      PDURATION,ZRUNOFF,ZDRAIN,ZLEFLOOD,ZPFLOOD,ZIFLOOD)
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
    ZCPL_LEFLOOD = 0.0
    ZCPL_PFLOOD  = 0.0
    ZCPL_IFLOOD  = 0.0
!    
    CALL GET_COUPLING_VAR_TRIP_n(ZTRIP_FFLOOD,ZTRIP_HFLOOD)
!
    CALL UN_CONVERT(ZTRIP_FFLOOD ,LMASK,ZFFLOOD)
    CALL UN_CONVERT(ZTRIP_HFLOOD ,LMASK,ZHFLOOD)
!
    CALL PUT_COUPLING_VAR_ISBA_n(PFFLOOD=ZFFLOOD,       &
                                 PHFLOOD=ZHFLOOD,       &
                                 PLE_FLOOD=ZCPL_LEFLOOD,&
                                 PPFLOOD=ZCPL_PFLOOD,   &
                                 PIFLOOD=ZCPL_IFLOOD)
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
  DEALLOCATE(ZLEFLOOD     )
  DEALLOCATE(ZPFLOOD      )
  DEALLOCATE(ZTRIP_FFLOOD )
  DEALLOCATE(ZTRIP_HFLOOD )
  DEALLOCATE(ZFFLOOD      )
  DEALLOCATE(ZHFLOOD      )
  DEALLOCATE(ZCPL_IFLOOD  )
  DEALLOCATE(ZCPL_LEFLOOD )
  DEALLOCATE(ZCPL_PFLOOD  )
!
ENDIF
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COUPLING_SURF_TRIP_N',1,ZHOOK_HANDLE)
END SUBROUTINE COUPLING_SURF_TRIP_n
