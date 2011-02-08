!     #################################################################
      SUBROUTINE COMPUTE_MF_CLOUD(KRRL,HMF_CLOUD,PRC_UP,PW_UP,PEMF,         &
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
USE MODD_PARAMETERS
USE MODD_CST

USE MODD_CMFSHALL


USE MODI_GRADIENT_U
USE MODI_GRADIENT_V
USE MODI_GRADIENT_W
USE MODI_GRADIENT_M
USE MODI_SHUMAN

IMPLICIT NONE

!*                    1.1  Declaration of Arguments
!
!
!
INTEGER,                  INTENT(IN)   ::  KRRL         ! number of liquid water var.
CHARACTER (LEN=4),        INTENT(IN)   ::  HMF_CLOUD    ! Type of statistical cloud
                                                        ! scheme
REAL, DIMENSION(:,:,:),   INTENT(IN)   ::  PRC_UP,PW_UP,PEMF ! updraft characteritics
REAL, DIMENSION(:,:,:),   INTENT(IN)   ::  PTHL_UP, PRT_UP   ! rc,w,Mass Flux,Thetal,rt
REAL, DIMENSION(:,:,:),   INTENT(IN)   ::  PFRAC_UP          ! Updraft Fraction
REAL, DIMENSION(:,:,:),   INTENT(IN)   ::  PTHLM, PRTM       ! cons. var. at t-dt
REAL, DIMENSION(:,:,:),   INTENT(IN)   ::  PATHETA, PAMOIST, PDZZ
INTEGER, DIMENSION(:,:),  INTENT(IN)   ::  KKLCL          ! index of updraft condensation level
REAL, DIMENSION(:,:,:),   INTENT(OUT)  ::  PRC_MF, PCF_MF ! cloud content and
                                                          ! cloud fraction for MF scheme
REAL, DIMENSION(:,:,:),   INTENT(OUT)  ::  PSIGMF ! SQRT(variance) for statistical cloud scheme

!
!                       1.2  Declaration of local variables
!
REAL, DIMENSION(SIZE(PTHLM,1),SIZE(PTHLM,2),SIZE(PTHLM,3)) ::  ZFLXZ
INTEGER  :: IKU, IKB, IKE, JI,JJ,JK
!------------------------------------------------------------------------

!                     1. INITIALISATION

!                     2.1 Internal domain

! Internal Domain
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('COMPUTE_MF_CLOUD',0,ZHOOK_HANDLE)
IKU=SIZE(PTHLM,3)
IKB=1+JPVEXT
IKE=IKU-JPVEXT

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

!cdir NOVECTOR
DO JK=1,IKE
DO JJ=1,SIZE(PCF_MF,2)
DO JI=1,SIZE(PCF_MF,1)

IF ( JK>=KKLCL(JI,JJ) ) THEN

PCF_MF(JI,JJ,JK ) = XKCF_MF *0.5* (       &
  &    PFRAC_UP(JI,JJ,JK) +  PFRAC_UP(JI,JJ,JK+1) )
PRC_MF(JI,JJ,JK)  = 0.5* XKCF_MF * ( PFRAC_UP(JI,JJ,JK)*PRC_UP(JI,JJ,JK)  &
                         + PFRAC_UP(JI,JJ,JK+1)*PRC_UP(JI,JJ,JK+1) )

ENDIF

END DO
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
    ZFLXZ(:,:,:) = -2 * XTAUSIGMF * PEMF(:,:,:)*(PTHL_UP(:,:,:)-MZM(PTHLM(:,:,:))) * GZ_M_W(PTHLM,PDZZ)
!
!   Avoid negative values
    ZFLXZ(:,:,:) = MAX(0.,ZFLXZ(:,:,:))


    PSIGMF(:,:,:) = MZF(ZFLXZ(:,:,:)) * PATHETA(:,:,:)**2 

! 
!
!*       6.2  contribution from <Rnp Rnp>
!
!
!
!
    ZFLXZ(:,:,:) = -2 * XTAUSIGMF * PEMF(:,:,:)*(PRT_UP(:,:,:)-MZM(PRTM(:,:,:))) * GZ_M_W(PRTM(:,:,:),PDZZ) 
!
!   Avoid negative values
    ZFLXZ(:,:,:) = MAX(0.,ZFLXZ(:,:,:))
!

    PSIGMF(:,:,:) = PSIGMF(:,:,:) + PAMOIST(:,:,:) **2 * MZF(ZFLXZ(:,:,:))
!
!        6.3  Vertical part of Sigma_s
!

! Extrapolate PSIGMF at the ground and at the top
  PSIGMF(:,:,1)   = PSIGMF(:,:,IKB)
  PSIGMF(:,:,IKE+1) = PSIGMF(:,:,IKE)
!

  PSIGMF(:,:,:) =  SQRT( MAX (PSIGMF(:,:,:) , 1.E-12) )

END IF
ELSEIF  (HMF_CLOUD == 'NONE') THEN
! No CONVECTIVE CLOUD SCHEME
ELSE
!callabortstop
CALL ABORT
STOP
ENDIF

IF (LHOOK) CALL DR_HOOK('COMPUTE_MF_CLOUD',1,ZHOOK_HANDLE)
END SUBROUTINE COMPUTE_MF_CLOUD

