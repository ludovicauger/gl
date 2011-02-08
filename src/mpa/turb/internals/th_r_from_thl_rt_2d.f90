!     ######spl
      SUBROUTINE TH_R_FROM_THL_RT_2D(HFRAC_ICE,PFRAC_ICE,PP,             &
                                  PTHL, PRT, PTH, PRV, PRL, PRI       )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################
!
!
!!****  *TH_R_FROM_THL_RT_2D* - computes the non-conservative variables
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
!USE MODI_COMPUTE_FRAC_ICE_2D
!
IMPLICIT NONE
!
!
!*      0.1  declarations of arguments
!
CHARACTER*1         , INTENT(IN) :: HFRAC_ICE
REAL, DIMENSION(:,:), INTENT(INOUT) :: PFRAC_ICE
REAL, DIMENSION(:,:), INTENT(IN) :: PP          ! Pressure
REAL, DIMENSION(:,:), INTENT(IN) :: PTHL    ! thetal (or thetal tendency) to
                                             ! transform into th (or tendency)
REAL, DIMENSION(:,:),INTENT(IN)  :: PRT    ! Total mixing ratios (or tendency) to
                                             ! transform into rv,rc and ri
                                             ! (or its tendency)
REAL, DIMENSION(:,:), INTENT(OUT):: PTH    ! th (or th_l tendency)
REAL, DIMENSION(:,:), INTENT(OUT):: PRV    ! vapor mixing ratio (or its tendency)
REAL, DIMENSION(:,:), INTENT(OUT):: PRL    ! vapor mixing ratio (or its tendency)
REAL, DIMENSION(:,:), INTENT(OUT):: PRI    ! vapor mixing ratio (or its tendency)

!
!-------------------------------------------------------------------------------
!
!       0.2  declaration of local variables
!
INTEGER                :: II
! Loop control
REAL                                         :: ZCOEF,ZXRDRV
REAL, DIMENSION(SIZE(PP,1),SIZE(PP,2))       :: ZEXN
REAL, DIMENSION(SIZE(PTHL,1),SIZE(PTHL,2))   :: ZRVSAT,ZCPH
REAL, DIMENSION(SIZE(PTHL,1),SIZE(PTHL,2))   :: ZT,ZLOVCPEXN,ZLOSCPEXN
REAL, DIMENSION(SIZE(PTHL,1),SIZE(PTHL,2))   :: ZFOES,ZQSAT
!----------------------------------------------------------------------------
!
!*      1 Initialisation 
!         --------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('TH_R_FROM_THL_RT_2D',0,ZHOOK_HANDLE)
ZCOEF = 0.8
ZXRDRV=XRD/XRV
PRL(:,:)=0.
PRV(:,:)=PRT(:,:)
PTH(:,:)=PTHL(:,:)
ZEXN(:,:)=(PP(:,:)/XP00) ** (XRD/XCPD)
!
!       2 Iteration
!         ---------

!cdir NOVECTOR
    DO II=1,20
      ZT(:,:)=PTH(:,:)*ZEXN(:,:)
where (ZT(:,:) > 273.15)
! warm cloud
      ZFOES(:,:) = EXP( XALPW - XBETAW/ZT(:,:) - XGAMW*LOG(ZT(:,:))  )
      ZQSAT(:,:) = ZXRDRV*ZFOES(:,:)/PP(:,:) &
        & / (1.+(ZXRDRV-1.)*ZFOES(:,:)/PP(:,:))
      ZRVSAT = (1-ZCOEF)*ZQSAT(:,:)*(1+PRT)+(ZCOEF)*PRV(:,:)
      PRV(:,:) =PRV(:,:)-MAX(0.,PRV(:,:)-ZRVSAT(:,:))
      PRL(:,:) = PRT(:,:) - PRV(:,:)
      !       2.1 Cph
      ZCPH(:,:) = XCPD + XCPV * PRV(:,:)+ XCL * PRL(:,:)
      
      !       2.2 L/Cp/EXN
      ZLOVCPEXN(:,:) = (XLVTT + (XCPV-XCL) * (ZT(:,:)-XTT)) &
                        /(ZCPH*ZEXN(:,:))
      ZLOSCPEXN(:,:) = (XLSTT + (XCPV-XCI) * (ZT(:,:)-XTT)) &
                        /(ZCPH*ZEXN(:,:))
      PTH(:,:)=PTHL(:,:)+ZLOVCPEXN*PRL(:,:)
elsewhere
! cold shallow cloud not yet coded 
! probleme also for the highest level of fire case
      PRL(:,:)=0.
      PRV(:,:)=PRT(:,:)
      PTH(:,:)=PTHL(:,:)
endwhere   
    ENDDO
   
IF (LHOOK) CALL DR_HOOK('TH_R_FROM_THL_RT_2D',1,ZHOOK_HANDLE)
END SUBROUTINE TH_R_FROM_THL_RT_2D
