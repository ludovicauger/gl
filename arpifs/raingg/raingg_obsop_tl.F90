SUBROUTINE RAINGG_OBSOP_TL (KSTART, KEND, KPROMA, KLEV, &       ! in    : dimensions       
                         & yd_raingg_phys_fw, yd_raingg_phys_tl, &
                         & yd_raingg_rr)                        ! in/out: 2d/3d fields, FW, TL

!**** Observation operator for 4D-Var with rain gauge observations (tangent-linear)

!     P. Lopez  ECMWF    August 2012

!     1. Call TL of observation operator

!     RAINGG_OBSOP_TL is called from CALLPARTL (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMRAINGG, ONLY: RAINGG_PHYS_TYPE, RAINGG_RR_TYPE, &
                  & RAINGG_OK, REPSLOG, NACCLX, KACCL

IMPLICIT NONE
          
!* Common variables
INTEGER (KIND=JPIM), INTENT    (IN)    :: KSTART, KEND, KPROMA, KLEV

TYPE (RAINGG_PHYS_TYPE), INTENT (INOUT) :: YD_RAINGG_PHYS_FW (KPROMA)
TYPE (RAINGG_PHYS_TYPE), INTENT (INOUT) :: YD_RAINGG_PHYS_TL (KPROMA)
TYPE (RAINGG_RR_TYPE)  , INTENT (INOUT) :: YD_RAINGG_RR      (KPROMA)

! Local variables
REAL    (KIND=JPRB) :: ZCONV, ZPREC_MMH_FW, ZPREC_MMH_TL
INTEGER (KIND=JPIM) :: IPROF, INPROF, I, IACCL
INTEGER (KIND=JPIM), DIMENSION (KPROMA) :: JPROF

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    

IF (LHOOK) CALL DR_HOOK ('RAINGG_OBSOP_TL',0,ZHOOK_HANDLE)
  
! Loop over possible accumulation lengths
DO IACCL = 1, NACCLX

  ! Conversion factor from mm over accumulation period to mm/h
  ZCONV=1.0_JPRB/FLOAT(KACCL(IACCL))
  
  !* Extract active profiles
  INPROF    = 0
  JPROF (:) = 0
  DO I = KSTART, KEND
    IF ( RAINGG_OK(YD_RAINGG_RR (I) % SCREEN (IACCL)) ) THEN 
      INPROF = INPROF + 1
      JPROF (INPROF) = I
    ENDIF
  ENDDO
  
  ! Define first-guess and TL perturbation of surface precipitation (log-space)
  DO IPROF = 1, INPROF
    I = JPROF (IPROF) 
  
    ZPREC_MMH_FW = YD_RAINGG_PHYS_FW (I) % PRECS (IACCL) * ZCONV
    ZPREC_MMH_TL = YD_RAINGG_PHYS_TL (I) % PRECS (IACCL) * ZCONV
  
    YD_RAINGG_RR (I) % FW (IACCL) = LOG(ZPREC_MMH_FW + REPSLOG)
    YD_RAINGG_RR (I) % TL (IACCL) = ZPREC_MMH_TL / (ZPREC_MMH_FW + REPSLOG)
  
  ENDDO

! Loop over possible accumulation lengths
ENDDO

IF (LHOOK) CALL DR_HOOK ('RAINGG_OBSOP_TL',1,ZHOOK_HANDLE) 

END SUBROUTINE RAINGG_OBSOP_TL
