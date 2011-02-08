!     #################################################################
      SUBROUTINE SHALLOW_MF(KRR,KRRL,KRRI,                            &
                HMF_UPDRAFT, HMF_CLOUD, OMIXUV,                       &
                OCLOSE_OUT,OMF_FLX,HFMFILE,HLUOUT,                    &
                PIMPL_MF,KTCOUNT, PTSTEP,                             &
                PDZZ, PZZ,                                            &
                PRHODJ, PRHODREF,                                     &
                PPABSM, PEXNM,                                        &
                PSFTH,PSFRV,                                          &
                PTHM,PRM,PUM,PVM,PTKEM,PSVM,                          &
                PMF_UP,PTHETAL_UP, PRT_UP,PTHETAV_UP,                 &
                PRC_UP, PRI_UP, PU_UP,PV_UP,                          &
                PRTHS,PRRS,PRUS,PRVS,PRSVS,                           &
                PSIGMF,PRC_MF,PCF_MF,PFLXZTHVMF  )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################
!!
!!****  *SHALLOW_MF* - 
!!       
!!
!!    PURPOSE
!!    -------
!!****  The purpose of this routine is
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
USE MODD_CONF
USE MODD_NSV

USE MODD_CMFSHALL
USE MODD_BUDGET


USE MODI_COMPUTE_FUNCTION_THERMO_MF
USE MODI_THL_RT_FROM_TH_R_MF
USE MODI_UPDRAFT_SOPE
USE MODI_MF_TURB
USE MODI_COMPUTE_MF_CLOUD
!USE MODI_DIAGNOS_LES_MF
USE MODI_BUDGET
USE MODI_SHUMAN
!
IMPLICIT NONE

!*                    0.1  Declaration of Arguments
!
!
!
INTEGER,                INTENT(IN)   :: KRR          ! number of moist var.
INTEGER,                INTENT(IN)   :: KRRL         ! number of liquid water var.
INTEGER,                INTENT(IN)   :: KRRI         ! number of ice water var.
CHARACTER (LEN=4),      INTENT(IN)   :: HMF_UPDRAFT  ! Type of Mass Flux Scheme
                                     ! 'NONE' if no parameterization 
CHARACTER (LEN=4),      INTENT(IN)   :: HMF_CLOUD    ! Type of statistical cloud
                                                     ! scheme
LOGICAL,                INTENT(IN)   :: OMIXUV    ! True if mixing of momentum
LOGICAL,                INTENT(IN)   ::  OCLOSE_OUT   ! switch for synchronous
                                                      ! file opening
LOGICAL,                INTENT(IN)   ::  OMF_FLX      ! switch to write the
                                 ! MF fluxes in the synchronous FM-file
CHARACTER(LEN=*),       INTENT(IN)   ::  HFMFILE      ! Name of the output
                                                      ! FM-file
CHARACTER(LEN=*),       INTENT(IN)   ::  HLUOUT       ! Output-listing name for
                                                      ! model n
REAL,                   INTENT(IN)   :: PIMPL_MF     ! degre of implicitness
INTEGER,                INTENT(IN)   :: KTCOUNT      ! Temporal loop counter
REAL,                   INTENT(IN)   :: PTSTEP       ! Double Time step
                                   ! Except for the start instant

REAL, DIMENSION(:,:,:),   INTENT(IN) ::  PZZ         ! Height of flux point
REAL, DIMENSION(:,:,:),   INTENT(IN) ::  PDZZ        ! Metric coefficients
REAL, DIMENSION(:,:,:),   INTENT(IN) ::  PRHODJ      ! dry density * Grid size
REAL, DIMENSION(:,:,:),   INTENT(IN) ::  PRHODREF    ! dry density of the
                                                     ! reference state
REAL, DIMENSION(:,:,:),   INTENT(IN) ::  PPABSM      ! Pressure at time t-1
REAL, DIMENSION(:,:,:),   INTENT(IN) ::  PEXNM       ! Exner function at t-dt

REAL, DIMENSION(:,:),   INTENT(IN)   ::  PSFTH,PSFRV ! normal surface fluxes of theta and Rv 
REAL, DIMENSION(:,:,:), INTENT(IN)   ::  PTHM        ! Theta at t-dt
REAL, DIMENSION(:,:,:,:), INTENT(IN) ::  PRM         ! water var. at t-dt
REAL, DIMENSION(:,:,:),   INTENT(IN) ::  PUM,PVM     ! wind components at t-dt
REAL, DIMENSION(:,:,:),   INTENT(IN) ::  PTKEM       ! tke at t-dt

REAL, DIMENSION(:,:,:,:), INTENT(IN) ::  PSVM        ! scalar variable a t-dt
! new variables for EDMF scheme
REAL, DIMENSION(:,:,:), INTENT(IN)   :: PMF_UP,PTHETAL_UP,PRT_UP,PRC_UP,PRI_UP
REAL, DIMENSION(:,:,:), INTENT(IN)   :: PU_UP,PV_UP,PTHETAV_UP

REAL, DIMENSION(:,:,:),   INTENT(INOUT) ::  PRUS,PRVS,PRTHS ! Meso-NH sources
REAL, DIMENSION(:,:,:,:), INTENT(INOUT) ::  PRRS 

REAL, DIMENSION(:,:,:,:), INTENT(INOUT) ::  PRSVS            ! Scalar sources 

REAL, DIMENSION(:,:,:), INTENT(OUT)     ::  PSIGMF,PRC_MF,PCF_MF ! cloud info for the cloud scheme
REAL, DIMENSION(:,:,:), INTENT(OUT)     ::  PFLXZTHVMF           ! Thermal production for TKE scheme
!
!                     0.2  Declaration of local variables
!
REAL, DIMENSION(SIZE(PTHM,1),SIZE(PTHM,2),SIZE(PTHM,3)) ::     &
          ZTM,                                            &  ! Temperature at t-dt
          ZLVOCPEXN,                                      &  !
          ZLSOCPEXN,                                      &  !
          ZAMOIST,                                        &  !
          ZATHETA,                                        &  !
          ZTHLM,                                          &  !
          ZRTM,                                           &  !
          ZTHVM,ZUMM,ZVMM,                                &  !
          ZTHL_UP,ZRT_UP,ZRV_UP,ZU_UP,ZV_UP,              & ! updraft characteristics
          ZRC_UP,ZRI_UP,ZTHV_UP,ZW_UP,ZFRAC_UP,ZEMF,      & ! 
          ZDETR,ZENTR,ZEMF_O_RHODREF,                     & ! entrainment/detrainment
          ZTHLDT,ZRTDT,ZUDT,ZVDT,                         & ! tendencies
          ZFLXZTHMF,ZFLXZRMF,ZFLXZUMF,ZFLXZVMF   ! fluxes

REAL, DIMENSION(SIZE(PSVM,1),SIZE(PSVM,2),SIZE(PSVM,3),SIZE(PSVM,4)) ::  &
                                          ZSV_UP,&  ! updraft scalar var.
                                          ZSVDT, &  ! tendency for scalar var.
                                          ZFLXZSVMF ! Flux     
INTEGER,DIMENSION(SIZE(PTHM,1),SIZE(PTHM,2))  :: IKLCL,IKETL,IKCTL 
                    ! level of LCL,ETL and CTL

INTEGER :: IKU, IKB, IKE, ISV  
INTEGER :: JI,JJ,JK,JSV                          ! Loop counters
!------------------------------------------------------------------------

!!! 1. Initialisation

! Internal Domain
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SHALLOW_MF',0,ZHOOK_HANDLE)
IKU=SIZE(PTHM,3)
IKB=1+JPVEXT
IKE=IKU-JPVEXT

! number of scalar var
ISV=SIZE(PSVM,4)

  ZUMM=MXF(PUM)
  ZVMM=MYF(PVM)
! Thermodynamics functions

  CALL COMPUTE_FUNCTION_THERMO_MF( KRR,KRRL,KRRI,                   &
                                   PTHM,PRM,PEXNM,PPABSM,           &
                                   ZTM,ZLVOCPEXN,ZLSOCPEXN,         &
                                   ZAMOIST,ZATHETA                  )


! Conservative variables at t-dt

  CALL THL_RT_FROM_TH_R_MF( KRR,KRRL,KRRI,                         &
                                  PTHM, PRM, ZLVOCPEXN, ZLSOCPEXN,       &
                                  ZTHLM, ZRTM                            )

! Virtual potential temperature at t-dt

ZTHVM(:,:,:) = PTHM(:,:,:)*((1.+XRV / XRD *PRM(:,:,:,1))/(1.+ZRTM(:,:,:))) 

!!! 2. Compute updraft

       IF (HMF_UPDRAFT == 'EDKF') THEN

          CALL UPDRAFT_SOPE (KRR,KRRL,KRRI,OMIXUV,                     &
                             PZZ,PDZZ,PSFTH,PSFRV,PPABSM,PRHODREF,     &
                             PTKEM,PTHM,PRM,ZTHLM,ZRTM,ZUMM,ZVMM,PSVM, &
                             ZTHL_UP,ZRT_UP,ZRV_UP,ZU_UP,ZV_UP,ZSV_UP, &
                             ZRC_UP,ZRI_UP,ZTHV_UP,ZW_UP,ZFRAC_UP,ZEMF,&
                             ZDETR,ZENTR,IKLCL,IKETL,IKCTL )

       ELSEIF (HMF_UPDRAFT == 'DUAL') THEN
            ZEMF = PMF_UP
            ZTHL_UP = PTHETAL_UP
            ZRT_UP = PRT_UP
            ZRC_UP = PRC_UP
            ZRI_UP = PRI_UP

! Now including thtv_up from vdfhghtnn (dry and moist updraft)

            ZTHV_UP= PTHETAV_UP
            ZW_UP=0.

! Now including momentum mixing

            ZU_UP= PU_UP
            ZV_UP= PV_UP
           ZFRAC_UP= 0.


       ELSE
         WRITE(*,*) ' STOP'                                                     
         WRITE(*,*) ' MF_UPDRAFT VERSION UNKNOWN : CMF_UPDRAFT =',HMF_UPDRAFT 
 !callabortstop
         CALL ABORT
       ENDIF

!!! 3. Compute fluxes of conservative variables and their divergence = tendency

       ZEMF_O_RHODREF=ZEMF/PRHODREF
       CALL MF_TURB(OMIXUV, PIMPL_MF, KTCOUNT, PTSTEP,                   &
                PDZZ,                                                    &
                PRHODJ,                                                  &
                ZTHLM,ZTHVM,ZRTM,ZUMM,ZVMM,PSVM,                         &
                ZTHLDT,ZRTDT,ZUDT,ZVDT,ZSVDT,                            &
                ZEMF_O_RHODREF,ZTHL_UP,ZTHV_UP,ZRT_UP,ZU_UP,ZV_UP,ZSV_UP,&
                ZFLXZTHMF,PFLXZTHVMF,ZFLXZRMF,ZFLXZUMF,ZFLXZVMF,         &
                ZFLXZSVMF,OCLOSE_OUT,OMF_FLX,HFMFILE,HLUOUT              )

! security in the case HMF_UPDRAFT = 'DUAL'
! to be modified if 'DUAL' is evolving (momentum mixing for example)

       IF ( HMF_UPDRAFT == 'DUAL') THEN
         ! Now thetav_up from vdfhghtnn is used!
         PFLXZTHVMF=0.
         ! Yes/No UV mixing!
!         ZUDT=0.
!         ZVDT=0.
       ENDIF


!!! 4. Externalised LES Diagnostic for Mass Flux Scheme

!      CALL DIAGNOS_LES_MF(ZTHL_UP,ZRT_UP,ZRV_UP,ZRC_UP,ZRI_UP, &
!                          ZU_UP,ZV_UP,ZTHV_UP,ZW_UP,           &
!                          ZFRAC_UP,ZEMF,ZDETR,ZENTR,           &
!                          ZFLXZTHMF,PFLXZTHVMF,ZFLXZRMF,       &
!                          ZFLXZUMF,ZFLXZVMF,                   &
!                          IKLCL,IKETL,IKCTL )
               
!!! 5. Compute diagnostic convective cloud fraction and content
! ! !  ONLY liquid cloud implemented (yet)

      CALL COMPUTE_MF_CLOUD(KRRL,HMF_CLOUD,ZRC_UP,ZW_UP,ZEMF,         &
                            ZTHL_UP,ZRT_UP,ZFRAC_UP,ZTHLM,ZRTM,       &
                            ZATHETA,ZAMOIST,PDZZ,IKLCL,               &
                            PRC_MF,PCF_MF,PSIGMF                      )


!!! 6. Compute source terms for Meso-NH pronostic variables


! As the pronostic variable of Meso-Nh are not (yet) the conservative variables
! the thl tendency is put in th and the rt tendency in rv
! the adjustment will do later the repartition between vapor and cloud
PRTHS(:,:,:)  = PRTHS(:,:,:)  +   &
                  PRHODJ(:,:,:)*ZTHLDT(:,:,:)
PRRS(:,:,:,1) = PRRS(:,:,:,1) +   &
                  PRHODJ(:,:,:)*ZRTDT(:,:,:)
PRUS(:,:,:)   = PRUS(:,:,:)  +MXM(  &
                  PRHODJ(:,:,:)*ZUDT(:,:,:))
PRVS(:,:,:)   = PRVS(:,:,:)  +MYM(  &
                  PRHODJ(:,:,:)*ZVDT(:,:,:)) 

DO JSV=1,ISV 

  IF (LNOMIXLG .AND. JSV >= NSV_LGBEG .AND. JSV<= NSV_LGEND) CYCLE
  
  PRSVS(:,:,:,JSV)   = PRSVS(:,:,:,JSV)  +    &
                  PRHODJ(:,:,:)*ZSVDT(:,:,:,JSV)

END DO                 
!
IF (LBUDGET_TH) CALL BUDGET (PRTHS,4,'MAFL_BU_RTH')
IF (LBUDGET_RV) CALL BUDGET (PRRS(:,:,:,1),6,'MAFL_BU_RRV')
IF (LBUDGET_U) CALL BUDGET (PRUS,1,'MAFL_BU_RU')
IF (LBUDGET_V) CALL BUDGET (PRVS,2,'MAFL_BU_RV')
DO JSV=1,ISV 
 IF (LBUDGET_SV) CALL BUDGET (PRSVS(:,:,:,JSV),12+JSV,'MAFL_BU_RSV')
END DO                 
  

IF (LHOOK) CALL DR_HOOK('SHALLOW_MF',1,ZHOOK_HANDLE)
END SUBROUTINE SHALLOW_MF







