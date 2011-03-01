!     ######spl
      SUBROUTINE COMPUTE_MF_CLOUD(KKE,KKL,KRRL,HMF_CLOUD,PRC_UP,PW_UP,PEMF, &
                                  PTHL_UP, PRT_UP, PFRAC_UP, PTHLM, PRTM,   &
                                  PATHETA, PAMOIST, PDZZ, KKLCL,            &
                                  PRC_MF,PCF_MF,PSIGMF                      )

      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################
!!
!!****  *COMPUTE_MF_CLOUD* - 
!!       compute diagnostic subgrid cumulus cloud caracteristics
!!
!!    PURPOSE
!!    -------
!!****  The purpose of this routine is to compute the cloud fraction and 
!!      the mean cloud content associated with clouds described by the 
!!      mass flux scheme
!!
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!      
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!     REFERENCE
!!     ---------
!!
!!
!!     AUTHOR
!!     ------
!! --------------------------------------------------------------------------
!
!*      0. DECLARATIONS
!          ------------
!
USE MODD_CST

USE MODD_CMFSHALL

USE MODI_SHUMAN_MF

IMPLICIT NONE

!*                    1.1  Declaration of Arguments
!
!
!
INTEGER,                INTENT(IN)   :: KKE          ! uppest atmosphere physical index
INTEGER,                INTENT(IN)   :: KKL          ! +1 if grid goes from ground to atmosphere top, -1 otherwise
INTEGER,                  INTENT(IN)   ::  KRRL         ! number of liquid water var.
CHARACTER (LEN=4),        INTENT(IN)   ::  HMF_CLOUD    ! Type of statistical cloud
                                                        ! scheme
REAL, DIMENSION(:,:),   INTENT(IN)   ::  PRC_UP,PW_UP,PEMF ! updraft characteritics
REAL, DIMENSION(:,:),   INTENT(IN)   ::  PTHL_UP, PRT_UP   ! rc,w,Mass Flux,Thetal,rt
REAL, DIMENSION(:,:),   INTENT(IN)   ::  PFRAC_UP          ! Updraft Fraction
REAL, DIMENSION(:,:),   INTENT(IN)   ::  PTHLM, PRTM       ! cons. var. at t-dt
REAL, DIMENSION(:,:),   INTENT(IN)   ::  PATHETA, PAMOIST, PDZZ
INTEGER, DIMENSION(:),  INTENT(IN)   ::  KKLCL          ! index of updraft condensation level
REAL, DIMENSION(:,:),   INTENT(OUT)  ::  PRC_MF, PCF_MF ! cloud content and
                                                          ! cloud fraction for MF scheme
REAL, DIMENSION(:,:),   INTENT(OUT)  ::  PSIGMF ! SQRT(variance) for statistical cloud scheme

!
!                       1.2  Declaration of local variables
!
REAL, DIMENSION(SIZE(PTHLM,1),SIZE(PTHLM,2)) ::  ZFLXZ
INTEGER  :: JI,JK
!------------------------------------------------------------------------

!                     1. INITIALISATION

!                     2.1 Internal domain

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('COMPUTE_MF_CLOUD',0,ZHOOK_HANDLE)
PCF_MF = 0.
PRC_MF = 0.

PSIGMF = 0.

IF (HMF_CLOUD == 'DIRE') THEN
!
!                    Direct cloud scheme
!        This scheme may be activated only if the selected updraft model
!        gives the updraft fraction as an output
!        

! attention, les variables de l'updraft sont en niveaux flux
! ils faut les passer aux niveaux masse pour calculer PRC_MF et PCF_MF
DO JI=1,SIZE(PCF_MF,1)

DO JK=KKLCL(JI),KKE,KKL

PCF_MF(JI,JK ) = XKCF_MF *0.5* (       &
  &    PFRAC_UP(JI,JK) +  PFRAC_UP(JI,JK+KKL) )
PRC_MF(JI,JK)  = 0.5* XKCF_MF * ( PFRAC_UP(JI,JK)*PRC_UP(JI,JK)  &
                         + PFRAC_UP(JI,JK+KKL)*PRC_UP(JI,JK+KKL) )


END DO
END DO


ELSEIF (HMF_CLOUD == 'STAT') THEN

!                    Statistical scheme
! With this option, a formulation for the computation of the variance of the departure 
! to saturation is proposed. This variance is used to compute the cloud fraction and 
! the mean convective cloud content from the PDF proposed by Bougeault (81, 82) and 
! Bechtold et al (95).


!
!----------------------------------------------------------------------------
!
!*      6. COMPUTE SIGMA_MF (saturation deviation variance)
!          Soares et al (2004) formulation
!          ------------------------------------------------
!
!
IF (KRRL > 0)  THEN
!
!*       6.1 contribution from <THl THl> 
!

!
    ZFLXZ(:,:) = -2 * XTAUSIGMF * PEMF(:,:)*(PTHL_UP(:,:)-MZM_MF(KKL,PTHLM(:,:))) * GZ_M_W_MF(KKL,PTHLM,PDZZ)
!
!   Avoid negative values
    ZFLXZ(:,:) = MAX(0.,ZFLXZ(:,:))


    PSIGMF(:,:) = MZF_MF(KKL,ZFLXZ(:,:)) * PATHETA(:,:)**2 

! 
!
!*       6.2  contribution from <Rnp Rnp>
!
!
!
!
    ZFLXZ(:,:) = -2 * XTAUSIGMF * PEMF(:,:)*(PRT_UP(:,:)-MZM_MF(KKL,PRTM(:,:))) * GZ_M_W_MF(KKL,PRTM(:,:),PDZZ) 
!
!   Avoid negative values
    ZFLXZ(:,:) = MAX(0.,ZFLXZ(:,:))
!

    PSIGMF(:,:) = PSIGMF(:,:) + PAMOIST(:,:) **2 * MZF_MF(KKL,ZFLXZ(:,:))
!
!        6.3  Vertical part of Sigma_s
!

! Extrapolate PSIGMF at the ground and at the top
  PSIGMF(:,1)   = PSIGMF(:,2)
  PSIGMF(:,SIZE(PSIGMF,2)) = PSIGMF(:,SIZE(PSIGMF,2)-1)
!

  PSIGMF(:,:) =  SQRT( MAX (PSIGMF(:,:) , 1.E-12) )

END IF
ELSEIF  (HMF_CLOUD == 'NONE') THEN
! No CONVECTIVE CLOUD SCHEME
ELSE
!callabortstop
CALL ABORT
STOP
ENDIF

IF (LHOOK) CALL DR_HOOK('COMPUTE_MF_CLOUD',1,ZHOOK_HANDLE)

CONTAINS
      FUNCTION GZ_M_W_MF(KL,PY,PDZZ) RESULT(PGZ_M_W)
!
!!****  *GZ_M_W * - Compute the gradient along z direction for a 
!!       variable localized at a mass point
!!
!              
!                    dzm(PY)  
!       PGZ_M_W =    ------- 
!                     d*zz        
!-------------------------------------------------------------------------------
!
INTEGER,                INTENT(IN)   :: KL          ! +1 if grid goes from ground to atmosphere top, -1 otherwise
REAL, DIMENSION(:,:), INTENT(IN)  :: PDZZ ! Metric coefficient d*zz
REAL, DIMENSION(:,:), INTENT(IN)  :: PY   ! variable at mass localization
REAL, DIMENSION(SIZE(PY,1),SIZE(PY,2)) :: PGZ_M_W  ! result at flux
                                                   ! side
!
INTEGER  IKU
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('COMPUTE_MF_CLOUD:GZ_M_W_MF',0,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
!
!*       1.    COMPUTE THE GRADIENT ALONG Z
!              -----------------------------
!
IKU=SIZE(PY,2)
IF (KL==1) THEN  ! vertical grid from bottom to top of atmosphere
PGZ_M_W(:,2:IKU) =  (PY(:,2:IKU)-PY(:,1:IKU-1))  &
                           / PDZZ(:,2:IKU)
PGZ_M_W(:,1)=-999.
ELSE ! vertical grid from top to bottom of atmosphere
PGZ_M_W(:,1:IKU-1) =  (PY(:,1:IKU-1)-PY(:,2:IKU))  &
                           / PDZZ(:,1:IKU-1)
PGZ_M_W(:,IKU)=-999.
END IF
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COMPUTE_MF_CLOUD:GZ_M_W_MF',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
END FUNCTION GZ_M_W_MF

END SUBROUTINE COMPUTE_MF_CLOUD
