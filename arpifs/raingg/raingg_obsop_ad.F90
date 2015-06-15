SUBROUTINE RAINGG_OBSOP_AD (KSTART, KEND, KPROMA, KLEV, &         ! in    : dimensions       
                         & yd_raingg_phys_fw, yd_raingg_phys_ad, &
                         & yd_raingg_rr)                          ! in/out: 2d/3d fields, FW, AD

!**** Observation operator for 4D-Var with rain gauge observations (adjoint)

!     P. Lopez  ECMWF    August 2012

!     1. Call adjoint of observation operator

!     RAINGG_OBSOP_AD is called from CALLPARAD (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMRAINGG, ONLY: RAINGG_PHYS_TYPE, RAINGG_RR_TYPE, RAINGG_OK, &
                  & REPSLOG, NACCTOT, KACCLT, NACCST, NACCEND
USE YOMCT3  , ONLY: NSTEP

IMPLICIT NONE
          
!* Common variables
INTEGER (KIND=JPIM), INTENT    (IN)    :: KSTART, KEND, KPROMA, KLEV

TYPE (RAINGG_PHYS_TYPE), INTENT (INOUT) :: YD_RAINGG_PHYS_FW (KPROMA)
TYPE (RAINGG_PHYS_TYPE), INTENT (INOUT) :: YD_RAINGG_PHYS_AD (KPROMA)
TYPE (RAINGG_RR_TYPE)  , INTENT (INOUT) :: YD_RAINGG_RR      (KPROMA)

! Local variables
REAL    (KIND=JPRB) :: ZCONV, ZPREC_MMH_FW, ZPREC_MMH_AD
INTEGER (KIND=JPIM) :: IPROF, INPROF, I, IACC
INTEGER (KIND=JPIM), DIMENSION (KPROMA) :: JPROF

REAL (KIND=JPRB) :: ZHOOK_HANDLE
    

IF (LHOOK) CALL DR_HOOK ('RAINGG_OBSOP_AD',0,ZHOOK_HANDLE)
  
! Loop over possible accumulations.
DO IACC = 1, NACCTOT
  
  ! Conversion factor from mm over accumulation period to mm/h.
  ZCONV=1.0_JPRB/FLOAT(KACCLT(IACC))
  
  ! Check whether current time step lies within rain accumulation window.
  IF (NSTEP >= NACCST(IACC) .AND. NSTEP <= NACCEND(IACC)) THEN

    !* Extract active profiles.
    INPROF    = 0
    JPROF (:) = 0
    DO I = KSTART, KEND
      IF ( RAINGG_OK (YD_RAINGG_RR (I) % SCREENAD (IACC)) ) THEN 
        INPROF = INPROF + 1
        JPROF (INPROF) = I
      ENDIF
    ENDDO
    
    ! Define first-guess and adjoint of surface precipitation (log-space).
    DO IPROF = 1, INPROF
      I = JPROF (IPROF) 
    
      ! Trajectory
      ZPREC_MMH_FW = YD_RAINGG_PHYS_FW (I) % PRECSAD (IACC) * ZCONV
    
      ! Adjoint of forward operator
      ZPREC_MMH_AD = YD_RAINGG_RR (I) % AD (IACC) / (ZPREC_MMH_FW + REPSLOG)
      YD_RAINGG_RR (I) % AD (IACC) = 0.0_JPRB
    
      YD_RAINGG_PHYS_AD (I) % PRECSAD (IACC) = YD_RAINGG_PHYS_AD (I) % PRECSAD (IACC) &
                                          & + ZPREC_MMH_AD * ZCONV
    ENDDO

  ! Check whether current time step lies within rain accumulation window.
  ENDIF

! Loop over possible accumulation lengths.
ENDDO

IF (LHOOK) CALL DR_HOOK ('RAINGG_OBSOP_AD',1,ZHOOK_HANDLE) 

END SUBROUTINE RAINGG_OBSOP_AD
