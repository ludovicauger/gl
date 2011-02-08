!     ######spl
      SUBROUTINE  ARO_SHALLOW_MF( KLON,KLEV, KRR, KRRL, KRRI,KSV,     &
                HMF_UPDRAFT, HMF_CLOUD, OMIXUV,                       &
                KTCOUNT, PTSTEP,                                      &
                PZZ, PZZF,                                            &
                PRHODJ, PRHODREF,                                     &
                PPABSM, PEXNM,                                        &
                PSFTH,PSFRV,                                          &
                PTHM,PRM,                                             &
                PUM,PVM,PTKEM,PSVM,                                   &
                PMF_UP,PTHETAL_UP,PTHETAV_UP,PRT_UP,                  &
                PRC_UP,PRI_UP,PU_UP,PV_UP,                            &
                PRTHS,PRRS,                                           &
                PRUS,PRVS,PRSVS,                                      &
                PSIGMF,PRC_MF,PCF_MF,PFLXZTHVMF                      &
                 )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################################################################
!
!!****  * -  interface to call SHALLOW_MF : 
!!             computation of turbulence "mass flux" fluxes and their divergence
!!
!!
!!
!!    PURPOSE
!!    -------
!!      
!!     
!!
!!
!!**  METHOD
!!    ------
!!      
!!      
!!
!!    EXTERNAL
!!    --------
!!      Subroutine SHALLOW_MF (routine de MesoNH)
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE 
!!    ---------
!!
!!      Documentation AROME
!!
!!    AUTHOR
!!    ------
!!    S.Malardel
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    07/2006
!!      Y. Seity : new arguments for EDMF scheme 04/2009
!!                                  
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_PARAMETERS
!
USE MODI_SHALLOW_MF
!
IMPLICIT NONE
!
!*       0.1   Declarations of dummy arguments :
!
!
!
INTEGER,                  INTENT(IN)   :: KLON     !NPROMA under CPG
INTEGER,                  INTENT(IN)   :: KLEV     !Number of vertical levels 
INTEGER,                  INTENT(IN)   :: KRR      ! Number of moist variables 
INTEGER,                  INTENT(IN)   :: KRRL     ! Number of liquide water variables 
INTEGER,                  INTENT(IN)   :: KRRI     ! Number of ice variables 
INTEGER,                  INTENT(IN)   :: KSV      ! Number of passive scalar variables
!
CHARACTER (LEN=4), INTENT(IN)   :: HMF_UPDRAFT  ! Type of Mass Flux Scheme
CHARACTER (LEN=4), INTENT(IN)   :: HMF_CLOUD    ! Type of statistical cloud scheme
LOGICAL,                        INTENT(IN)   :: OMIXUV    ! True if mixing of momentum
!
INTEGER,                  INTENT(IN)   :: KTCOUNT  ! Temporal loop counter
REAL,                     INTENT(IN)   :: PTSTEP   ! Time step 
!
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN)   :: PZZ     ! Height of layer boundaries 
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN)   :: PZZF    ! Height of level

REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN)   :: PRHODJ  ! Dry density * Jacobian
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN)   :: PRHODREF  ! Dry density
!
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN)   :: PPABSM      ! Pressure at time t-1
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN)   :: PEXNM   ! Exner function
!
! normal surface fluxes of theta and Rv 
REAL, DIMENSION(KLON,1),          INTENT(IN)   ::  PSFTH,PSFRV
!   prognostic variables at t- deltat
!
!   thermodynamical variables which are transformed in conservative var.
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN)   ::  PTHM       ! pot. temp.
REAL, DIMENSION(KLON,1,KLEV+2,KRR), INTENT(IN) ::  PRM         ! mixing ratio 
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN)   ::  PUM,PVM       ! momentum
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(IN)   ::  PTKEM
REAL, DIMENSION(KLON,1,KLEV+2,KSV), INTENT(IN) ::  PSVM         ! passive scalar 
! variables for EDMF scheme
REAL, DIMENSION(KLON,1,KLEV+2),INTENT(IN) :: PMF_UP,PTHETAL_UP,PRT_UP,PRC_UP,PRI_UP
REAL, DIMENSION(KLON,1,KLEV+2),INTENT(IN) :: PU_UP,PV_UP,PTHETAV_UP 
!
!
! sources of potential temperature
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(INOUT) :: PRTHS
! Source terms for all water kinds
REAL, DIMENSION(KLON,1,KLEV+2,KRR), INTENT(INOUT) ::  PRRS
! sources of momentum
REAL, DIMENSION(KLON,1,KLEV+2),   INTENT(INOUT) :: PRUS,PRVS
! Source of passive scalars
REAL, DIMENSION(KLON,1,KLEV+2,KSV), INTENT(INOUT) ::  PRSVS
 
! Sigma_s at time t+1 : square root of the variance of the deviation to the 
! saturation 
REAL, DIMENSION(KLON,1,KLEV+2), INTENT(OUT)     ::  PSIGMF, PRC_MF,PCF_MF
REAL, DIMENSION(KLON,1,KLEV+2), INTENT(OUT)     ::  PFLXZTHVMF

!
!
!*       0.2   Declarations of local variables :
!
INTEGER :: JRR           ! Loop index for the moist          
INTEGER :: IIB           ! Define the physical domain
INTEGER :: IIE           !   
INTEGER :: IJB           !
INTEGER :: IJE           !
INTEGER :: IKB           !
INTEGER :: IKE           !
INTEGER :: JL, JK
!
INTEGER ::II
!
!
REAL, DIMENSION(size(PRHODJ,1),1,size(PRHODJ,3))   :: PDZZ

REAL          ::  PIMPL        ! degree of implicitness
!
!
!  
!------------------------------------------------------------------------------
!
!*       1.     PRELIMINARY COMPUTATIONS
!   	        ------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ARO_SHALLOW_MF',0,ZHOOK_HANDLE)
IIB=1+JPHEXT
IIE=SIZE(PZZ,1) - JPHEXT
IJB=1+JPHEXT
IJE=SIZE(PZZ,2) - JPHEXT
IKB=1+JPVEXT
IKE=SIZE(PZZ,3) - JPVEXT

!
!  
!------------------------------------------------------------------------------
!
!*       2.   INITIALISATION 
! 
!  	      ---------------  


PIMPL=1.
!PIMPL=0.
! tableau a recalculer a chaque pas de temps
! attention, PDZZ est l'altitude entre deux niveaux (et pas l'épaisseur de la couche)

DO JL = IIB,IIE
   DO JK = IKB , IKE+1
      PDZZ(JL,1,JK)=PZZF(JL,1,JK)-PZZF(JL,1,JK-1)
   ENDDO
   PDZZ(JL,1,1)=-999.
ENDDO
!
!  
!------------------------------------------------------------------------------
!
!
!*       3.   MULTIPLICATION PAR RHODJ 
!             POUR OBTENIR LES TERMES SOURCES DE MESONH
! 
!  	      -----------------------------------------------

PRTHS(:,:,:) = PRTHS(:,:,:)*PRHODJ(:,:,:)
PRUS(:,:,:) = PRUS(:,:,:)*PRHODJ(:,:,:)
PRVS(:,:,:) = PRVS(:,:,:)*PRHODJ(:,:,:)


DO JRR=1,KRR
  PRRS(:,:,:,JRR) = PRRS(:,:,:,JRR)*PRHODJ(:,:,:)
END DO

DO JRR=1,KSV
  PRSVS(:,:,:,JRR) = PRSVS(:,:,:,JRR)*PRHODJ(:,:,:)
END DO
!
!  
!------------------------------------------------------------------------------
!
!
!*       4.   APPEL DE LA TURBULENCE MESONH
! 
!  	      ---------------------------------
   
  CALL SHALLOW_MF(KRR, KRRL, KRRI,                         &
      HMF_UPDRAFT, HMF_CLOUD, OMIXUV,                      &
      .FALSE.,.FALSE.,' ','TOTO',                          &
      PIMPL, KTCOUNT, PTSTEP,                              &
      PDZZ, PZZ,                                           &
      PRHODJ,PRHODREF,                                     &
      PPABSM,PEXNM,                                        &
      PSFTH,PSFRV,                                         &
      PTHM,PRM,PUM,PVM,PTKEM,PSVM,                         &
      PMF_UP,PTHETAL_UP,PRT_UP,PTHETAV_UP,                 &
      PRC_UP,PRI_UP,PU_UP, PV_UP,                          &
      PRTHS,PRRS,PRUS,PRVS,PRSVS,                          &
      PSIGMF,PRC_MF,PCF_MF,PFLXZTHVMF )
 
!
!  
!------------------------------------------------------------------------------
!
!
!*       5.   DIVISION PAR RHODJ DES TERMES SOURCES DE MESONH
!             (on obtient des termes homogènes à des tendances)
! 
!  	      -----------------------------------------------

PRTHS(:,:,:) = PRTHS(:,:,:)/PRHODJ(:,:,:)
PRUS(:,:,:) = PRUS(:,:,:)/PRHODJ(:,:,:)
PRVS(:,:,:) = PRVS(:,:,:)/PRHODJ(:,:,:)

DO JRR=1,KRR
  PRRS(:,:,:,JRR) = PRRS(:,:,:,JRR)/PRHODJ(:,:,:)
END DO

! Transformation du RC_UP en QC_UP


IF (LHOOK) CALL DR_HOOK('ARO_SHALLOW_MF',1,ZHOOK_HANDLE)
END SUBROUTINE ARO_SHALLOW_MF
