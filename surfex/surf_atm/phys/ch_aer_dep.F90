!######################
MODULE MODI_CH_AER_DEP 
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
  !######################
  !
  INTERFACE
     !
     !#############################################################
     SUBROUTINE CH_AER_DEP (PSVT, PFSVT,  PUSTAR,& 
                    PRESA, PTA, PRHODREF)
     !#############################################################
       !
       !
       REAL, DIMENSION(:,:),   INTENT(IN)     :: PSVT       ! friction velocity
       REAL, DIMENSION(:,:),   INTENT(INOUT)  :: PFSVT      ! flux
       REAL, DIMENSION(:),     INTENT(IN)  :: PUSTAR       ! friction velocity
       REAL, DIMENSION(:),     INTENT(IN)  :: PRESA        ! aerodynamical resistance
       REAL, DIMENSION(:),     INTENT(IN)  :: PTA          ! theta
       REAL, DIMENSION(:),     INTENT(IN)  :: PRHODREF     ! air density
       !
       !
     END SUBROUTINE CH_AER_DEP
     !
  END INTERFACE
  !
END MODULE MODI_CH_AER_DEP
!
!
!
!###########################################################
     SUBROUTINE CH_AER_DEP (PSVT, PFSVT,  PUSTAR,& 
                    PRESA, PTA, PRHODREF)
     USE PARKIND1, ONLY : JPRB
     USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!###########################################################
  !
  !!                   
  !!                       
  !!
  !!    PURPOSE
  !!    -------
  !!      
  !!    Compute dry deposition velocity for aerosol species 
  !!
  !!    AUTHOR
  !!    ------
  !!      P.Tulet      * CNRM *
  !!
  !!    MODIFICATIONS
  !!    -------------
  !!      Original      20/02/05 
  !!
  !-------------------------------------------------------------------------------
  !
  !*       0.    DECLARATIONS
  !              ------------
  !
  USE MODE_AER_SURF
  USE MODI_CH_AER_VELGRAV1D
  USE MODD_CHS_AEROSOL
  !
  IMPLICIT NONE
  !
  !*       0.1   Declarations of dummy arguments :
  !
       REAL, DIMENSION(:,:),   INTENT(IN)    :: PSVT       ! friction velocity
       REAL, DIMENSION(:,:),   INTENT(INOUT) :: PFSVT      ! flux
       REAL, DIMENSION(:),     INTENT(IN)    :: PUSTAR       ! friction velocity
       REAL, DIMENSION(:),     INTENT(IN)    :: PRESA        ! aerodynamical resistance
       REAL, DIMENSION(:),     INTENT(IN)    :: PTA          ! ait temperature
       REAL, DIMENSION(:),     INTENT(IN)    :: PRHODREF     ! air density
  !
  !
  !*       0.2   Declarations of local variables :
  !
  REAL , DIMENSION(SIZE(PSVT,1), JPIN) :: ZRD ! surface  resistance
  REAL , DIMENSION(SIZE(PSVT,1), JPIN) :: ZVD  
  REAL , DIMENSION(SIZE(PSVT,1), JPIN) :: Stn ! Stockes number
  REAL , DIMENSION(SIZE(PSVT,1), JPIN) :: Sc
  REAL , DIMENSION(SIZE(PSVT,1))      :: WCn
  REAL , DIMENSION(SIZE(PSVT,1))      :: ZUSTAR, ZRESA
  REAL , DIMENSION(SIZE(PSVT,1), JPIN):: ZWORK
  REAL , DIMENSION(SIZE(PSVT,1),NSP+NCARB+NSOA,JPMODE):: ZCTOTA, ZCCTOT
  REAL, DIMENSION(SIZE(PSVT,1),JPMODE):: ZRHOP
  REAL, DIMENSION(SIZE(PSVT,1)) :: ZNU
  REAL, DIMENSION(SIZE(PSVT,1),JPIN)     :: Dg,zvs,zvsg, zdsg
  REAL, DIMENSION(SIZE(PSVT,1))        :: ZMU
  REAL, DIMENSION(SIZE(PSVT,1),JPIN)   :: ZVGK, ZDPK
  REAL, DIMENSION(SIZE(PSVT,1),JPMODE) :: ZSIG, ZRG, ZN
  REAL, DIMENSION(SIZE(PSVT,1),JPMODE) :: ZVG, ZDG
  REAL, DIMENSION(SIZE(PSVT,1), SIZE(PSVT,2)) :: ZSVT
  REAL, DIMENSION(SIZE(PSVT,1))        :: ZSUM
  REAL, DIMENSION(NSP+NCARB+NSOA)      :: ZRHOI
  INTEGER :: JJ, JSV, JN
  INTEGER :: M6I, M6J
  REAL :: ZDEN2MOL, ZG


  !
  !============================================================================
  !
  !            Primilary
  !            ---------
  !Default values
  !--------------
! Cf Ackermann (all to black carbon except water)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CH_AER_DEP',0,ZHOOK_HANDLE)
ZRHOI(:) = 1.8e3
ZRHOI(JP_AER_H2O) = 1.0e3   ! water

ZDEN2MOL = 1E-6 * XAVOGADRO / XMD
ZG       = 9.80665
ZMU(:) = 0.
ZVGK(:,:) = 0.
ZVG (:,:) = 0.
ZDPK(:,:) = 0.
ZUSTAR(:) = MAX(PUSTAR(:), 1.E-20)
ZRESA(:) = MIN(MAX(PRESA(:),   1.E-20), 9999.)
! molec./m3 to part/part
DO JSV=1,SIZE(PSVT,2)
ZSVT(:,JSV) = PSVT(:,JSV) * XMD / (XAVOGADRO * PRHODREF(:))
ENDDO
ZSVT(:,:) = MAX(ZSVT(:,:),1E-40)

CALL PPP2AERO_SURF(ZSVT, PRHODREF, PSIG1D=ZSIG, PRG1D=ZRG, PN1D=ZN, PCTOTA=ZCTOTA)

ZRHOP(:,:) = 0.
DO JN=1,JPMODE
  ZSUM(:)=0.
  DO JJ=1,NSP+NCARB+NSOA
   ZSUM(:)=ZSUM(:)+ZCTOTA(:,JJ,JN)/ZRHOI(JJ)
  END DO

  DO JJ=1,NSP+NCARB+NSOA
   ZCCTOT(:,JJ,JN) = ZCTOTA(:,JJ,JN)/ZRHOI(JJ)/ZSUM(:)
   ZRHOP(:,JN)=ZRHOP(:,JN)+ZCCTOT(:,JJ,JN)*ZRHOI(JJ)
  ENDDO
ENDDO

CALL CH_AER_VELGRAV1D(ZSIG, ZRG, PTA, PRHODREF, ZRHOP, ZMU, ZVGK,ZDPK, ZVG, ZDG)

Dg(:,:)  = MAX(ZDPK(:,:),1.E-40)
zvs(:,:) = MAX(ZVGK(:,:),1.E-20)
ZNU(:)   = ZMU(:)/PRHODREF(:)
DO JN=1,JPMODE
DO JJ= 0,2
zvsg(:,3*JN+JJ-2) =  MAX(ZVG(:,JN),1.E-20)
zdsg(:,3*JN+JJ-2) =  MAX(ZDG(:,JN),1.E-40)
END DO
END DO

!     compute Schmidt number
!     ----------------------
  DO  JN=1,JPIN
      !Sc(:,JN)= ZNU(:)/Dg(:,JN)
      Sc(:,JN)= ZNU(:)/zdsg(:,JN)
  END DO

!Scale for convective velocity 
! WCn(:) = MAX((PTKE(:) - 4.65* ZUSTAR(:)**2)/0.3, 1.E-20)


        ! verifier l'echelle convective sinon laisser la formulation de seinfeld
!    WHERE (WCn(:,:) /= XUNDEF)
!     WCn(:,:) = SQRT(WCn(:,:))
!    ELSEWHERE
     WCn(:) = 0.
!    END WHERE
!
!
Stn(:,:) =0.
ZVD(:,:) = 0.
ZWORK(:,:) = 0.
  DO  JN=1,JPIN
     Stn(:,JN)= zvsg(:,JN)*ZUSTAR(:)**2/(ZG*ZNU(:))
     ZRD(:,JN) = (Sc(:,JN)**(-2./3.)+ 10**(-3./Stn(:,JN)))&
         * (1 + 0.24 * WCn(:)**2 /ZUSTAR(:)**2) &
         * ZUSTAR(:)
     ZRD(:,JN) = ZUSTAR(:) * (Sc(:,JN)**(-2./3.)+ &
                              10**(-3./Stn(:,JN))) 
     ZRD(:,JN) = MAX(ZRD(:,JN),1.E-10) 
     ZRD(:,JN) = 1. / ZRD(:,JN) 
     ZWORK(:,JN)= ZRESA(:) + ZRD(:,JN) +&
     ZRESA(:)*ZRD(:,JN)*zvs(:,JN)
     ZWORK(:,JN)= MAX(ZWORK(:,JN), 1.E-10)
     ZWORK(:,JN)= zvs(:,JN) + 1./ ZWORK(:,JN)
        !         deposition velocity for each cover type
        !         ----------------------------------------
     ZVD(:,JN) = ZVD(:,JN) + ZWORK(:,JN)
  END DO


  M6I=0
  M6J=0
  IF (LVARSIGI) M6I=1
  IF (LVARSIGJ) M6J=1
  DO JSV=1,SIZE(PSVT,2)-1-(2*JPMODE+M6I+M6J),2 ! mass deposition for I mode
  PFSVT(:,JSV) =  PFSVT(:,JSV) - PSVT(:,JSV)  * ZVD(:,2)
  ENDDO
  DO JSV=2,SIZE(PSVT,2)-(2*JPMODE+M6I+M6J),2   ! mass deposition for J mode
  PFSVT(:,JSV) =  PFSVT(:,JSV) - PSVT(:,JSV)  * ZVD(:,5)
  ENDDO
  ! number particles deposition I
  JSV = SIZE(PSVT,2)-(1+M6I+M6J)
  PFSVT(:,JSV) = PFSVT(:,JSV) - PSVT(:,JSV)  * ZVD(:,1)
  ! number particles deposition J
  JSV = SIZE(PSVT,2)-(M6I+M6J)
  PFSVT(:,JSV) = PFSVT(:,JSV) - PSVT(:,JSV)  * ZVD(:,4)
  ! m6 deposition I
  JSV = SIZE(PSVT,2)-M6J
  IF (LVARSIGI) PFSVT(:,JSV) = PFSVT(:,JSV) - PSVT(:,JSV)  * ZVD(:,3)
  ! m6 deposition J
  JSV = SIZE(PSVT,2)
  IF (LVARSIGJ) PFSVT(:,JSV) = PFSVT(:,JSV) - PSVT(:,JSV)  * ZVD(:,6)
!							       	       
!---------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('CH_AER_DEP',1,ZHOOK_HANDLE)
END SUBROUTINE CH_AER_DEP
