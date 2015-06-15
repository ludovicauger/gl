SUBROUTINE RAINGG_OBSOP (KSTART, KEND, KPROMA, KLEV, &  ! in    : dimensions       
                      & yd_raingg_phys, yd_raingg_rr)    ! in/out: 2d/3d fields, FW

!**** Observation operator for 4D-Var with rain gauge observations

!     P. Lopez  ECMWF    August 2012

!     1. Call observation operator

!     RAINGG_OBSOP is called from CALLPAR (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMRAINGG, ONLY: RAINGG_PHYS_TYPE, RAINGG_RR_TYPE, &
                   & RAINGG_OK, RAINGG_SEA, RAINGG_RR_LOW, &
                   & REPSLOG, RR_MIN, NACCLX, KACCL
USE YOMVAR  , ONLY: NSIM4D
USE YOMCT0  , ONLY: NCONF, LIFSTRAJ, LSCREEN

IMPLICIT NONE
          
!* Common variables
INTEGER (KIND=JPIM), INTENT    (IN)    :: KSTART, KEND, KPROMA, KLEV

TYPE (RAINGG_PHYS_TYPE), INTENT (INOUT) :: YD_RAINGG_PHYS (KPROMA)
TYPE (RAINGG_RR_TYPE)  , INTENT (INOUT) :: YD_RAINGG_RR   (KPROMA)

! Local variables
REAL    (KIND=JPRB) :: ZCONV, ZPREC_MMH, ZLOGRR_MIN
INTEGER (KIND=JPIM) :: IPROF, INPROF, I, IACCL
INTEGER (KIND=JPIM), DIMENSION (KPROMA) :: JPROF

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    

IF (LHOOK) CALL DR_HOOK ('RAINGG_OBSOP',0,ZHOOK_HANDLE)
  
! Equivalent of rr_min in log-space
ZLOGRR_MIN=LOG(RR_MIN + REPSLOG)

! Loop over possible accumulation lengths
DO IACCL = 1, NACCLX

  ! Conversion factor from mm over accumulation period to mm/h
  ZCONV=1.0_JPRB/FLOAT(KACCL(IACCL))

  !* Land/sea mask screening in first high res. trajectory or at beginning of minimization
  IF ( (LSCREEN .AND. LIFSTRAJ) .OR. (NCONF == 131 .AND. NSIM4D == 0) ) THEN
  !  print*,'Rejecting sea points'
    DO I = KSTART, KEND
      !* Reject sea points (resolution dependent) 
      IF (YD_RAINGG_PHYS (I) % LSM < 0.05_JPRB) &
        & YD_RAINGG_RR (I) % SCREEN (IACCL) = IBSET (YD_RAINGG_RR (I) % SCREEN (IACCL), RAINGG_SEA)
    ENDDO
  ENDIF
  
  !* Screening in low resolution trajectory at beginning of minimization
  IF ( NCONF == 131 .AND. NSIM4D == 0 ) THEN
  !  print*,'Rejecting too low rain values'
    DO I = KSTART, KEND
      !* Screen out low precipitation points (mean obs in log-space is used here)
!LLL      if ( yd_raingg_phys (i) % precs (iaccl) * zconv < rr_min .or. &
!LLL          & yd_raingg_rr (i) % obs (iaccl) < zlogrr_min ) &
!LLL          & yd_raingg_rr (i) % screen (iaccl) = ibset (yd_raingg_rr (i) % screen (iaccl), raingg_rr_low)
      IF ( YD_RAINGG_PHYS (I) % PRECS (IACCL) * ZCONV < RR_MIN .AND. &
         & YD_RAINGG_RR (I) % OBS (IACCL) < ZLOGRR_MIN ) &
         & YD_RAINGG_RR (I) % SCREEN (IACCL) = IBSET (YD_RAINGG_RR (I) % SCREEN (IACCL), RAINGG_RR_LOW)
    ENDDO
  ENDIF
  
  !* Extract active profiles
  INPROF    = 0
  JPROF (:) = 0
  DO I = KSTART, KEND
    IF ( RAINGG_OK(YD_RAINGG_RR (I) % SCREEN (IACCL)) ) THEN 
      INPROF = INPROF + 1
      JPROF (INPROF) = I
    ENDIF
  ENDDO
  
  ! Define first-guess surface precipitation (log-space)
  DO IPROF = 1, INPROF
    I = JPROF (IPROF) 
    ZPREC_MMH = YD_RAINGG_PHYS (I) % PRECS (IACCL) * ZCONV
    YD_RAINGG_RR (I) % FW (IACCL) = LOG(ZPREC_MMH + REPSLOG)
  ENDDO

! Loop over possible accumulation lengths
ENDDO

IF (LHOOK) CALL DR_HOOK ('RAINGG_OBSOP',1,ZHOOK_HANDLE) 

END SUBROUTINE RAINGG_OBSOP
