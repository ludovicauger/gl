!     ######spl
      SUBROUTINE  ARO_SHALLOW_MF(KKL, KLON,KLEV, KRR, KRRL, KRRI,KSV,     &
                HMF_UPDRAFT, HMF_CLOUD, OMIXUV,                       &
                ONOMIXLG,KSV_LGBEG,KSV_LGEND,                         &
                KTCOUNT, PTSTEP,                                      &
                PZZ, PZZF,                                            &
                PRHODJ, PRHODREF,                                     &
                PPABSM, PEXNM,                                        &
                PSFTH,PSFRV,                                          &
                PTHM,PRM,                                             &
                PUM,PVM,PTKEM,PSVM,                                   &
                PDUDT_TURB,PDVDT_TURB,                                &
                PDTHLDT_TURB,PDRTDT_TURB,PDSVDT_TURB,                 &
                PDUDT_MF,PDVDT_MF,                                    &
                PDTHLDT_MF,PDRTDT_MF,PDSVDT_MF,                       &
                PSIGMF,PRC_MF,PCF_MF,PFLXZTHVMF,                      &
                PTHL_UP,PRT_UP,PRV_UP,PRC_UP,PRI_UP,                  &
                PU_UP, PV_UP, PTHV_UP, PW_UP, PFRAC_UP,PEMF)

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
INTEGER,                  INTENT(IN)   :: KKL      ! +1 if grid goes from ground to 
                                                   ! atmosphere top, -1 otherwise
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
LOGICAL,                INTENT(IN)   :: ONOMIXLG  ! False if mixing of lagrangian tracer
INTEGER,                INTENT(IN)   :: KSV_LGBEG ! first index of lag. tracer
INTEGER,                INTENT(IN)   :: KSV_LGEND ! last  index of lag. tracer

INTEGER,                  INTENT(IN)   :: KTCOUNT  ! Temporal loop counter
REAL,                     INTENT(IN)   :: PTSTEP   ! Time step 
!
REAL, DIMENSION(KLON,KLEV+2),   INTENT(IN)   :: PZZ     ! Height of layer boundaries 
REAL, DIMENSION(KLON,KLEV+2),   INTENT(IN)   :: PZZF    ! Height of level

REAL, DIMENSION(KLON,KLEV+2),   INTENT(IN)   :: PRHODJ  ! Dry density * Jacobian
REAL, DIMENSION(KLON,KLEV+2),   INTENT(IN)   :: PRHODREF  ! Dry density
!
REAL, DIMENSION(KLON,KLEV+2),   INTENT(IN)   :: PPABSM      ! Pressure at time t-1
REAL, DIMENSION(KLON,KLEV+2),   INTENT(IN)   :: PEXNM   ! Exner function
!
! normal surface fluxes of theta and Rv 
REAL, DIMENSION(KLON),          INTENT(IN)   ::  PSFTH,PSFRV
!   prognostic variables at t- deltat
!
!   thermodynamical variables which are transformed in conservative var.
REAL, DIMENSION(KLON,KLEV+2),   INTENT(IN)   ::  PTHM       ! pot. temp.
REAL, DIMENSION(KLON,KLEV+2,KRR), INTENT(IN) ::  PRM         ! mixing ratio 
REAL, DIMENSION(KLON,KLEV+2),   INTENT(IN)   ::  PUM,PVM       ! momentum
REAL, DIMENSION(KLON,KLEV+2),   INTENT(IN)   ::  PTKEM
REAL, DIMENSION(KLON,KLEV+2,KSV), INTENT(IN) ::  PSVM         ! passive scalar 
                                                             ! variables for EDMF scheme
REAL, DIMENSION(:,:),   INTENT(IN) ::  PDUDT_TURB   ! tendency of U   by turbulence only
REAL, DIMENSION(:,:),   INTENT(IN) ::  PDVDT_TURB   ! tendency of V   by turbulence only
REAL, DIMENSION(:,:),   INTENT(IN) ::  PDTHLDT_TURB ! tendency of thl by turbulence only
REAL, DIMENSION(:,:),   INTENT(IN) ::  PDRTDT_TURB  ! tendency of rt  by turbulence only
REAL, DIMENSION(:,:,:), INTENT(IN) ::  PDSVDT_TURB  ! tendency of Sv  by turbulence only
REAL, DIMENSION(:,:),   INTENT(OUT)::  PDUDT_MF     ! tendency of U   by massflux scheme
REAL, DIMENSION(:,:),   INTENT(OUT)::  PDVDT_MF     ! tendency of V   by massflux scheme
REAL, DIMENSION(:,:),   INTENT(OUT)::  PDTHLDT_MF   ! tendency of thl by massflux scheme
REAL, DIMENSION(:,:),   INTENT(OUT)::  PDRTDT_MF    ! tendency of rt  by massflux scheme
REAL, DIMENSION(:,:,:), INTENT(OUT)::  PDSVDT_MF    ! tendency of Sv  by massflux scheme

REAL, DIMENSION(:,:),   INTENT(OUT)   ::  PSIGMF,PRC_MF,PCF_MF ! cloud info for the cloud scheme
REAL, DIMENSION(:,:), INTENT(OUT)     ::  PFLXZTHVMF           ! Thermal production for TKE scheme
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PTHL_UP   ! Thl updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PRT_UP    ! Rt  updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PRV_UP    ! Vapor updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PU_UP     ! U wind updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PV_UP     ! V wind updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PRC_UP    ! cloud content updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PRI_UP    ! ice content   updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PTHV_UP   ! Thv   updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PW_UP     ! vertical speed updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PFRAC_UP  ! updraft fraction
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PEMF      ! updraft mass flux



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
INTEGER :: JI, JJ, JL, JK !
INTEGER ::II
INTEGER, DIMENSION(size(PRHODJ,1)) :: IKLCL,IKETL,IKCTL 
REAL,DIMENSION(size(PRHODJ,1),size(PRHODJ,2)) :: ZFLXZTHMF,ZFLXZRMF,ZFLXZUMF,ZFLXZVMF 
REAL,DIMENSION(size(PRHODJ,1),size(PRHODJ,2)) :: ZEMF,ZDETR,ZENTR
!
!
REAL, DIMENSION(size(PRHODJ,1),size(PRHODJ,2))   :: ZDZZ

REAL          ::  ZIMPL        ! degree of implicitness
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
IJE=1 - JPHEXT
IKB=1+JPVEXT
IKE=SIZE(PZZ,2) - JPVEXT

!
!  
!------------------------------------------------------------------------------
!
!*       2.   INITIALISATION 
! 
!  	      ---------------  


ZIMPL=1.
!ZIMPL=0.
! tableau a recalculer a chaque pas de temps
! attention, ZDZZ est l'altitude entre deux niveaux (et pas l'épaisseur de la couche)

DO JL = IIB,IIE
   DO JK = IKB , IKE+1
      ZDZZ(JL,JK)=PZZF(JL,JK)-PZZF(JL,JK-1)
   ENDDO
   ZDZZ(JL,1)=-999.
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

!  
!------------------------------------------------------------------------------
!
!
!*       4.   APPEL DE LA TURBULENCE MESONH
! 
!  	      ---------------------------------
   
  CALL SHALLOW_MF(KKB=IKB,KKE=IKE,KKL=KKL,KRR=KRR,KRRL=KRRL,KRRI=KRRI,&
      HMF_UPDRAFT=HMF_UPDRAFT, HMF_CLOUD=HMF_CLOUD,OMIXUV=OMIXUV,     &
      ONOMIXLG=ONOMIXLG,KSV_LGBEG=KSV_LGBEG,KSV_LGEND=KSV_LGEND,      &
      PIMPL_MF=ZIMPL,KTCOUNT=KTCOUNT, PTSTEP=PTSTEP,                  &
      PDZZ=ZDZZ,PZZ=PZZ,                                              &
      PRHODJ=PRHODJ,PRHODREF=PRHODREF,                                &
      PPABSM=PPABSM,PEXNM=PEXNM,                                      &
      PSFTH=PSFTH,PSFRV=PSFRV,                                        &
      PTHM=PTHM,PRM=PRM,PUM=PUM,PVM=PVM,PTKEM=PTKEM,PSVM=PSVM,        &
      PDUDT_TURB=PDUDT_TURB,PDVDT_TURB=PDVDT_TURB,                    &
     PDTHLDT_TURB=PDTHLDT_TURB,PDRTDT_TURB=PDRTDT_TURB,PDSVDT_TURB=PDSVDT_TURB,&
      PDUDT_MF=PDUDT_MF,PDVDT_MF=PDVDT_MF,                                    &
      PDTHLDT_MF=PDTHLDT_MF,PDRTDT_MF=PDRTDT_MF,PDSVDT_MF=PDSVDT_MF,          &
      PSIGMF=PSIGMF,PRC_MF=PRC_MF,PCF_MF=PCF_MF,PFLXZTHVMF=PFLXZTHVMF,        &
     PFLXZTHMF=ZFLXZTHMF,PFLXZRMF=ZFLXZRMF,PFLXZUMF=ZFLXZUMF,PFLXZVMF=ZFLXZVMF,&
      PTHL_UP=PTHL_UP,PRT_UP=PRT_UP,PRV_UP=PRV_UP,PRC_UP=PRC_UP,PRI_UP=PRI_UP,&
      PU_UP=PU_UP, PV_UP=PV_UP, PTHV_UP=PTHV_UP, PW_UP=PW_UP,                 &
      PFRAC_UP=PFRAC_UP,PEMF=PEMF,PDETR=ZDETR,PENTR=ZENTR,                    &
      KKLCL=IKLCL,KKETL=IKETL,KKCTL=IKCTL                  )

 
!
!  
!------------------------------------------------------------------------------
!
!
!*       5.   DIVISION PAR RHODJ DES TERMES SOURCES DE MESONH
!             (on obtient des termes homogènes à des tendances)
! 
!  	      -----------------------------------------------



IF (LHOOK) CALL DR_HOOK('ARO_SHALLOW_MF',1,ZHOOK_HANDLE)
END SUBROUTINE ARO_SHALLOW_MF
