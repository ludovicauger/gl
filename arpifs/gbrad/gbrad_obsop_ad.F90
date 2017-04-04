SUBROUTINE GBRAD_OBSOP_AD (YDEPHY,KSTART, KEND, KPROMA, KLEV, &         ! in    : dimensions       
                         & yd_gbrad_phys_fw, yd_gbrad_phys_ad, &
                         & yd_gbrad_rr)                          ! in/out: 2d/3d fields, FW, AD

!**** Observation operator for 4D-Var with radar rain observations (adjoint)

!     P. Lopez  ECMWF    December 2008

!     1. Call adjoint of observation operator

!     GBRAD_OBSOP_AD is called from CALLPARAD (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMGBRAD, ONLY: GBRAD_PHYS_TYPE, GBRAD_RR_TYPE, &
                  & GBRAD_OK, REPSLOG  
USE YOEPHY  , ONLY : TEPHY

IMPLICIT NONE
          
!* Common variables
TYPE(TEPHY)         ,INTENT(INOUT)     :: YDEPHY
INTEGER (KIND=JPIM), INTENT    (IN)    :: KSTART, KEND, KPROMA, KLEV

TYPE (GBRAD_PHYS_TYPE), INTENT (INOUT) :: YD_GBRAD_PHYS_FW (KPROMA)
TYPE (GBRAD_PHYS_TYPE), INTENT (INOUT) :: YD_GBRAD_PHYS_AD (KPROMA)
TYPE (GBRAD_RR_TYPE)  , INTENT (INOUT) :: YD_GBRAD_RR      (KPROMA)

! Local variables
REAL    (KIND=JPRB) :: ZCONV, ZPREC_MMH_FW, ZPREC_MMH_AD
INTEGER (KIND=JPIM) :: IPROF, INPROF, I
INTEGER (KIND=JPIM), DIMENSION (KPROMA) :: JPROF

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    

IF (LHOOK) CALL DR_HOOK ('GBRAD_OBSOP_AD',0,ZHOOK_HANDLE)
  
! Conversion factor from mm over accumulation period to mm/h
ZCONV=3600._JPRB/FLOAT(YDEPHY%NPRACCL)

!* Extract active profiles
INPROF    = 0
JPROF (:) = 0
DO I = KSTART, KEND
  IF ( GBRAD_OK(YD_GBRAD_RR (I) % SCREEN) ) THEN 
    INPROF = INPROF + 1
    JPROF (INPROF) = I
  ENDIF
ENDDO

! Define first-guess and adjoint of surface precipitation (log-space)
DO IPROF = 1, INPROF
  I = JPROF (IPROF) 

  ! Trajectory
  ZPREC_MMH_FW = YD_GBRAD_PHYS_FW (I) % PRECS * ZCONV
  YD_GBRAD_RR (I) % FW = LOG(ZPREC_MMH_FW + REPSLOG)

  ! Adjoint of forward operator
  ZPREC_MMH_AD = YD_GBRAD_RR (I) % AD / (ZPREC_MMH_FW + REPSLOG)
  YD_GBRAD_RR (I) % AD = 0.0_JPRB

  YD_GBRAD_PHYS_AD (I) % PRECS = YD_GBRAD_PHYS_AD (I) % PRECS + ZPREC_MMH_AD * ZCONV
  ZPREC_MMH_AD = 0.0_JPRB
   
ENDDO

IF (LHOOK) CALL DR_HOOK ('GBRAD_OBSOP_AD',1,ZHOOK_HANDLE) 

END SUBROUTINE GBRAD_OBSOP_AD
