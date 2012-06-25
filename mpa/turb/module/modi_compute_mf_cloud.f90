!     ######spl
     MODULE MODI_COMPUTE_MF_CLOUD
!    ############################
!
INTERFACE
!     #################################################################
      SUBROUTINE COMPUTE_MF_CLOUD(KKE,KKL,KRRL,HMF_CLOUD,PRC_UP,PW_UP,PEMF, &
                                  PTHL_UP, PRT_UP, PFRAC_UP, PTHLM, PRTM,   &
                                  PATHETA, PAMOIST, PDZZ, KKLCL,            &
                                  PRC_MF,PCF_MF,PSIGMF                      )
!     #################################################################
!!
!               
!*               1.1  Declaration of Arguments
!
INTEGER,                INTENT(IN)   :: KKE          ! uppest atmosphere physical index
INTEGER,                INTENT(IN)   :: KKL          ! +1 if grid goes from ground to atmosphere top, -1 otherwise
INTEGER,                  INTENT(IN)   ::  KRRL          ! number of liquid water var.
CHARACTER (LEN=4),        INTENT(IN)   ::  HMF_CLOUD    ! Type of statistical cloud
                                                     ! scheme
REAL, DIMENSION(:,:),   INTENT(IN)   ::  PRC_UP,PW_UP,PEMF ! updraft characteritics
REAL, DIMENSION(:,:),   INTENT(IN)   ::  PTHL_UP, PRT_UP  
REAL, DIMENSION(:,:),   INTENT(IN)   ::  PFRAC_UP     
REAL, DIMENSION(:,:),   INTENT(IN)   ::  PTHLM, PRTM ! cons. var. at t-dt
REAL, DIMENSION(:,:),   INTENT(IN)   ::  PATHETA, PAMOIST, PDZZ
INTEGER, DIMENSION(:),  INTENT(IN)   ::  KKLCL ! index of updraft condensation level
REAL, DIMENSION(:,:),   INTENT(OUT)  ::  PRC_MF, PCF_MF ! cloud content and
                                                          ! cloud fraction for MF scheme
REAL, DIMENSION(:,:),   INTENT(OUT)  ::  PSIGMF ! SQRT(variance) for statistical cloud scheme

END SUBROUTINE COMPUTE_MF_CLOUD

END INTERFACE
!
END MODULE MODI_COMPUTE_MF_CLOUD
