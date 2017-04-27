SUBROUTINE GBRAD_OBSOP (YDEPHY,KSTART, KEND, KPROMA, KLEV, &  ! in    : dimensions       
                      & yd_gbrad_phys, yd_gbrad_rr)    ! in/out: 2d/3d fields, FW

!**** Observation operator for 4D-Var with radar rain observations

!     P. Lopez  ECMWF    December 2008

!     1. Call observation operator

!     GBRAD_OBSOP is called from CALLPAR (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMGBRAD, ONLY: GBRAD_PHYS_TYPE, GBRAD_RR_TYPE, &
                  & GBRAD_OK, GBRAD_SEA, GBRAD_RR_LOW, &
                  & REPSLOG, RR_MIN 
USE YOMVAR  , ONLY: NSIM4D
USE YOMCT0  , ONLY: NCONF, LIFSTRAJ, LSCREEN
USE YOEPHY  , ONLY : TEPHY

IMPLICIT NONE
          
!* Common variables
TYPE(TEPHY)         ,INTENT(INOUT)     :: YDEPHY
INTEGER (KIND=JPIM), INTENT    (IN)    :: KSTART, KEND, KPROMA, KLEV

TYPE (GBRAD_PHYS_TYPE), INTENT (INOUT) :: YD_GBRAD_PHYS (KPROMA)
TYPE (GBRAD_RR_TYPE)  , INTENT (INOUT) :: YD_GBRAD_RR   (KPROMA)

! Local variables
REAL    (KIND=JPRB) :: ZCONV, ZPREC_MMH, ZLOGRR_MIN
INTEGER (KIND=JPIM) :: IPROF, INPROF, I
INTEGER (KIND=JPIM), DIMENSION (KPROMA) :: JPROF

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    

IF (LHOOK) CALL DR_HOOK ('GBRAD_OBSOP',0,ZHOOK_HANDLE)
  
! Conversion factor from mm over accumulation period to mm/h
ZCONV=3600._JPRB/FLOAT(YDEPHY%NPRACCL)
! Equivalent of rr_min in log-space
ZLOGRR_MIN=LOG(RR_MIN + REPSLOG)

!* Land/sea mask screening in first high res. trajectory or at beginning of minimization
IF ( (LSCREEN .AND. LIFSTRAJ) .OR. (NCONF == 131 .AND. NSIM4D == 0) ) THEN
! print*,'Rejecting sea points'
  DO I = KSTART, KEND
    !* Reject sea points (resolution dependent) 
    IF (YD_GBRAD_PHYS (I) % LSM < 0.5_JPRB)&
      & YD_GBRAD_RR (I) % SCREEN = IBSET (YD_GBRAD_RR (I) % SCREEN, GBRAD_SEA)
  ENDDO
ENDIF

!* Screening in low resolution trajectory at beginning of minimization
IF ( NCONF == 131 .AND. NSIM4D == 0 ) THEN
! print*,'Rejecting too low rain values'
  DO I = KSTART, KEND
    !* Screen out low precipitation points (mean obs in log-space is used here)
    IF ( YD_GBRAD_PHYS (I) % PRECS * ZCONV < RR_MIN .OR.&
        & YD_GBRAD_RR (I) % OBS < ZLOGRR_MIN )&
        & YD_GBRAD_RR (I) % SCREEN = IBSET (YD_GBRAD_RR (I) % SCREEN, GBRAD_RR_LOW)
  ENDDO
ENDIF

!* Extract active profiles
INPROF    = 0
JPROF (:) = 0
DO I = KSTART, KEND
  IF ( GBRAD_OK(YD_GBRAD_RR (I) % SCREEN) ) THEN 
    INPROF = INPROF + 1
    JPROF (INPROF) = I
  ENDIF
ENDDO

! Define first-guess surface precipitation (log-space)
DO IPROF = 1, INPROF
  I = JPROF (IPROF) 
  ZPREC_MMH = YD_GBRAD_PHYS (I) % PRECS * ZCONV
  YD_GBRAD_RR (I) % FW = LOG(ZPREC_MMH + REPSLOG)
ENDDO

IF (LHOOK) CALL DR_HOOK ('GBRAD_OBSOP',1,ZHOOK_HANDLE) 

END SUBROUTINE GBRAD_OBSOP
