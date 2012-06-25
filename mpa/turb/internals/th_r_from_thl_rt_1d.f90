!     ######spl
      SUBROUTINE TH_R_FROM_THL_RT_1D(HFRAC_ICE,PFRAC_ICE,PP,             &
                                  PTHL, PRT, PTH, PRV, PRL, PRI       )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################
!
!
!!****  *TH_R_FROM_THL_RT_1D* - computes the non-conservative variables
!!                          from conservative variables
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!    
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!      Julien PERGAUD      * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original         13/03/06
!!
!! --------------------------------------------------------------------------
!       
!*      0. DECLARATIONS
!          ------------
!
USE MODD_PARAMETERS
USE MODD_CST
!USE MODI_COMPUTE_FRAC_ICE_1D
!
IMPLICIT NONE
!
!
!*      0.1  declarations of arguments
!
CHARACTER*1           , INTENT(IN) :: HFRAC_ICE
REAL, DIMENSION(:), INTENT(INOUT) :: PFRAC_ICE
REAL, DIMENSION(:), INTENT(IN) :: PP          ! Pressure
REAL, DIMENSION(:), INTENT(IN) :: PTHL    ! thetal (or thetal tendency) to
                                             ! transform into th (or tendency)
REAL, DIMENSION(:),INTENT(IN)  :: PRT    ! Total mixing ratios (or tendency) to
                                             ! transform into rv,rc and ri
                                             ! (or its tendency)
REAL, DIMENSION(:), INTENT(OUT):: PTH    ! th (or th_l tendency)
REAL, DIMENSION(:), INTENT(OUT):: PRV    ! vapor mixing ratio (or its tendency)
REAL, DIMENSION(:), INTENT(OUT):: PRL    ! vapor mixing ratio (or its tendency)
REAL, DIMENSION(:), INTENT(OUT):: PRI    ! vapor mixing ratio (or its tendency)

!
!-------------------------------------------------------------------------------
!
!       0.2  declaration of local variables
!
INTEGER                       :: II,JJ,IEND
! Loop control
REAL                          :: ZCOEF,Z1COEF,ZXRDRV,ZFPP,ZEXP
REAL, DIMENSION(SIZE(PP,1))   :: ZEXN
REAL, DIMENSION(SIZE(PTHL,1)) :: ZRVSAT,ZCPH
REAL, DIMENSION(SIZE(PTHL,1)) :: ZT,ZLOVCPEXN
REAL, DIMENSION(SIZE(PTHL,1)) :: ZFOES,ZQSAT  ! saturation vapor
                                                        ! pressure
                                                        ! (Pascal)
!----------------------------------------------------------------------------
!
!*      1 Initialisation 
!         --------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('TH_R_FROM_THL_RT_1D',0,ZHOOK_HANDLE)
ZCOEF = 0.8
Z1COEF = 1 - 0.8
PRL(:)=0.
PRI(:)=0.
PRV(:)=PRT(:)
PTH(:)=PTHL(:)
ZEXP=XRD/XCPD
ZEXN(:)=(PP(:)/XP00) ** (ZEXP)
!
!       2 Iteration
!         ---------

ZXRDRV=XRD/XRV
IEND=SIZE(PTHL,1)
!cdir NOVECTOR
DO II=1,20
  DO JJ=1,IEND
    ZT(JJ)=PTH(JJ)*ZEXN(JJ)
    IF (ZT(JJ) > 273.15) THEN
! warm cloud
     
      ZFOES(JJ) = EXP( XALPW - XBETAW/ZT(JJ) - XGAMW*LOG(ZT(JJ))  )
      ZFPP = ZFOES(JJ)/PP(JJ)
      ZQSAT(JJ) = ZXRDRV*ZFPP / (1.+(ZXRDRV-1.)*ZFPP)
      ZRVSAT(JJ) = Z1COEF*ZQSAT(JJ)*(1+PRT(JJ))+ZCOEF*PRV(JJ)
      PRV(JJ) = PRV(JJ)-MAX(0.,PRV(JJ)-ZRVSAT(JJ))
      PRL(JJ) = PRT(JJ)-PRV(JJ)

      !       2.1 Cph
      ZCPH(JJ) = XCPD+ XCPV * PRV(JJ)+ XCL * PRL(JJ) 
      
      !       2.2 L/Cp/EXN
      ZLOVCPEXN(JJ) = (XLVTT + (XCPV-XCL) * (ZT(JJ)-XTT)) &
                        /(ZCPH(JJ)*ZEXN(JJ))
      PTH(JJ) = PTHL(JJ)+ZLOVCPEXN(JJ)*PRL(JJ)
    ELSE
! cold shallow cloud not yet coded 
! probleme also for the highest level of fire case
      PRL(JJ)=0.
      PRV(JJ)=PRT(JJ)
      PTH(JJ)=PTHL(JJ)
     ENDIF
   ENDDO
ENDDO

   
IF (LHOOK) CALL DR_HOOK('TH_R_FROM_THL_RT_1D',1,ZHOOK_HANDLE)
END SUBROUTINE TH_R_FROM_THL_RT_1D
