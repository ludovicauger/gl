!#################
MODULE MODI_CLS_2M
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!#################
!
INTERFACE
!
       SUBROUTINE CLS_2M( PTA, PQA, PPA, PPS, PHT,    &
                          PCD, PCH, PRI,              &
                          PTS, PHU, PZ0H,             &
                          PT2M, PQ2M, PHU2M           )

REAL, DIMENSION(:), INTENT(IN)       :: PTA    ! atmospheric temperature
REAL, DIMENSION(:), INTENT(IN)       :: PQA    ! atmospheric humidity
REAL, DIMENSION(:), INTENT(IN)       :: PPA    ! atmospheric level pressure
REAL, DIMENSION(:), INTENT(IN)       :: PPS    ! surface pressure
REAL, DIMENSION(:), INTENT(IN)       :: PHT    ! atmospheric level height (temp)
REAL, DIMENSION(:), INTENT(IN)       :: PCD    ! drag coefficient for momentum
REAL, DIMENSION(:), INTENT(IN)       :: PCH    ! drag coefficient for heat
REAL, DIMENSION(:), INTENT(IN)       :: PRI    ! Richardson number
REAL, DIMENSION(:), INTENT(IN)       :: PTS    ! surface temperature
REAL, DIMENSION(:), INTENT(IN)       :: PHU    ! near-surface humidity
REAL, DIMENSION(:), INTENT(IN)       :: PZ0H   ! roughness length for heat
!
REAL, DIMENSION(:), INTENT(OUT)      :: PT2M   ! temperature at 2 meters
REAL, DIMENSION(:), INTENT(OUT)      :: PQ2M   ! specific humidity at 2 meters
REAL, DIMENSION(:), INTENT(OUT)      :: PHU2M  ! relative humidity at 2 meters
!
END SUBROUTINE CLS_2M
!
END INTERFACE
!
END MODULE MODI_CLS_2M
!
!     #####################################################################
       SUBROUTINE CLS_2M( PTA, PQA, PPA, PPS, PHT,    &
                          PCD, PCH, PRI,              &
                          PTS, PHU, PZ0H,             &
                          PT2M, PQ2M, PHU2M           )
       USE PARKIND1, ONLY : JPRB
       USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #####################################################################
!
!!****  *PARAMCLS*  
!!
!!    PURPOSE
!!    -------
!
!         
!     
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!
!!    USE MODD_CST
!!    USE MODD_GROUND_PAR
!!
!!      
!!    REFERENCE
!!    ---------
!!
!!      
!!    AUTHOR
!!    ------
!!
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      Original    26/10/98
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,     ONLY : XG, XCPD, XKARMAN
USE MODD_SURf_PAR, ONLY : XUNDEF
!
USE MODE_THERMOS
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!
REAL, DIMENSION(:), INTENT(IN)       :: PTA    ! atmospheric temperature
REAL, DIMENSION(:), INTENT(IN)       :: PQA    ! atmospheric humidity
REAL, DIMENSION(:), INTENT(IN)       :: PPA    ! atmospheric level pressure
REAL, DIMENSION(:), INTENT(IN)       :: PPS    ! surface pressure
REAL, DIMENSION(:), INTENT(IN)       :: PHT    ! atmospheric level height (temp)
REAL, DIMENSION(:), INTENT(IN)       :: PCD    ! drag coefficient for momentum
REAL, DIMENSION(:), INTENT(IN)       :: PCH    ! drag coefficient for heat
REAL, DIMENSION(:), INTENT(IN)       :: PRI    ! Richardson number
REAL, DIMENSION(:), INTENT(IN)       :: PTS    ! surface temperature
REAL, DIMENSION(:), INTENT(IN)       :: PHU    ! near-surface humidity
REAL, DIMENSION(:), INTENT(IN)       :: PZ0H   ! roughness length for heat
!
REAL, DIMENSION(:), INTENT(OUT)      :: PT2M   ! temperature at 2 meters
REAL, DIMENSION(:), INTENT(OUT)      :: PQ2M   ! specific humidity at 2 meters
REAL, DIMENSION(:), INTENT(OUT)      :: PHU2M  ! relative humidity at 2 meters
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(SIZE(PTA)) :: ZBNH,ZBH,ZRS
REAL, DIMENSION(SIZE(PTA)) :: ZLOGS,ZCORS,ZIV
REAL, DIMENSION(SIZE(PTA)) :: ZQSATA, ZHUA
REAL, DIMENSION(SIZE(PTA)) :: ZQSAT2M, ZP2M, ZQS, ZQSATS
CHARACTER(LEN=2)           :: YHUMIDITY
!
REAL :: ZHT =  2. ! reference level for temperature and moisture
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CLS_2M',0,ZHOOK_HANDLE)
PT2M (:) = XUNDEF
PQ2M(:)  = XUNDEF
PHU2M(:) = XUNDEF
!
ZBNH   (:) = 0.
ZBH    (:) = 0.
ZRS    (:) = 0.
ZLOGS  (:) = 0.
ZCORS  (:) = 0.
ZIV    (:) = 0.
ZQSATA (:) = 0.
ZHUA   (:) = 0.
ZQSATS (:) = 0.
ZP2M   (:) = 0.
ZQSAT2M(:) = 0.
ZQS    (:) = 0.
!
!*      1.     preparatory calculations
!              ------------------------
!
ZBNH(:)=LOG( PHT(:)/PZ0H(:))
!
ZBH(:)=XKARMAN*SQRT( PCD(:) )/PCH(:) 
!
ZRS(:)=MIN(ZHT/PHT(:),1.)
!
ZLOGS(:)=LOG(1.+ZRS(:)*(EXP(ZBNH(:)) -1.))
!
!*      2.     Stability effects
!              -----------------
!
WHERE (PRI(:)>=0.)
  ZCORS(:)=ZRS(:)*(ZBNH(:)-ZBH(:))
END WHERE
!
WHERE (PRI(:)< 0.)
  ZCORS(:)=LOG(1.+ZRS(:)*(EXP(MAX(0.,ZBNH(:)-ZBH(:)))-1.))
END WHERE
!
!*      3.     Interpolation of thermodynamical variables
!              ------------------------------------------
!
ZIV=MAX(0.,MIN(1.,(ZLOGS(:)-ZCORS(:))/ZBH(:)))
PT2M(:)=PTS(:)+ZIV(:)*(PTA(:)-PTS(:))
!
!*      4.     Interpolation of relative humidity
!              ----------------------------------
!
!* choice of interpolated variable
!
YHUMIDITY='Q '
!
ZP2M(:) = PPS(:) + ZHT/PHT(:) * (PPA(:)-PPS(:))
ZQSAT2M(:) = QSAT(PT2M(:),ZP2M(:))
!
IF (YHUMIDITY=='Q ') THEN
!        
  ZQSATS(:) = QSAT(PTS(:),PPS(:))
  ZQS(:)    = PHU(:)*ZQSATS(:)
  PQ2M(:)   = ZQS(:)+ZIV(:)*(PQA(:)-ZQS(:))
  PHU2M(:)  = PQ2M(:) / ZQSAT2M(:)
!
ELSE IF (YHUMIDITY=='HU') THEN
!        
  ZQSATA(:) = QSAT(PTA(:),PPA(:))
  ZHUA(:)   = PQA(:) / ZQSATA(:)
  PHU2M(:)  = PHU(:)+ZIV(:)*(ZHUA(:)-PHU(:))
  PQ2M(:)   = PHU2M(:) * ZQSAT2M(:)
!
END IF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('CLS_2M',1,ZHOOK_HANDLE)
END SUBROUTINE CLS_2M

