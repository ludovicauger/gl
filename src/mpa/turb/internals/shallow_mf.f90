!     ######spl
      SUBROUTINE SHALLOW_MF(KKB,KKE,KKL,KRR,KRRL,KRRI,                &
                HMF_UPDRAFT, HMF_CLOUD, OMIXUV,                       &
                ONOMIXLG,KSV_LGBEG,KSV_LGEND,                         &
                PIMPL_MF,KTCOUNT, PTSTEP,                             &
                PDZZ, PZZ,                                            &
                PRHODJ, PRHODREF,                                     &
                PPABSM, PEXNM,                                        &
                PSFTH,PSFRV,                                          &
                PTHM,PRM,PUM,PVM,PTKEM,PSVM,                          &
                PDUDT_TURB,PDVDT_TURB,                                &
                PDTHLDT_TURB,PDRTDT_TURB,PDSVDT_TURB,                 &
                PDUDT_MF,PDVDT_MF,                                    &
                PDTHLDT_MF,PDRTDT_MF,PDSVDT_MF,                       &
                PSIGMF,PRC_MF,PCF_MF,PFLXZTHVMF,                      &
                PFLXZTHMF,PFLXZRMF,PFLXZUMF,PFLXZVMF,                 &
                PTHL_UP,PRT_UP,PRV_UP,PRC_UP,PRI_UP,                  &
                PU_UP, PV_UP, PTHV_UP, PW_UP,                         &
                PFRAC_UP,PEMF,PDETR,PENTR,                            &
                KKLCL,KKETL,KKCTL                                     )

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
USE MODD_CST

USE MODD_CMFSHALL

USE MODI_COMPUTE_FUNCTION_THERMO_MF
USE MODI_THL_RT_FROM_TH_R_MF
USE MODI_COMPUTE_UPDRAFT
USE MODI_MF_TURB
USE MODI_COMPUTE_MF_CLOUD
!
IMPLICIT NONE

!*                    0.1  Declaration of Arguments
!
!
!
INTEGER,                INTENT(IN)   :: KKB          ! near ground physical index
INTEGER,                INTENT(IN)   :: KKE          ! uppest atmosphere physical index
INTEGER,                INTENT(IN)   :: KKL          ! +1 if grid goes from ground to atmosphere top, -1 otherwise
INTEGER,                INTENT(IN)   :: KRR          ! number of moist var.
INTEGER,                INTENT(IN)   :: KRRL         ! number of liquid water var.
INTEGER,                INTENT(IN)   :: KRRI         ! number of ice water var.
CHARACTER (LEN=4),      INTENT(IN)   :: HMF_UPDRAFT  ! Type of Mass Flux Scheme
                                     ! 'NONE' if no parameterization 
CHARACTER (LEN=4),      INTENT(IN)   :: HMF_CLOUD    ! Type of statistical cloud
                                                     ! scheme
LOGICAL,                INTENT(IN)   :: OMIXUV    ! True if mixing of momentum
LOGICAL,                INTENT(IN)   :: ONOMIXLG  ! False if mixing of lagrangian tracer
INTEGER,                INTENT(IN)   :: KSV_LGBEG ! first index of lag. tracer
INTEGER,                INTENT(IN)   :: KSV_LGEND ! last  index of lag. tracer
REAL,                   INTENT(IN)   :: PIMPL_MF     ! degre of implicitness
INTEGER,                INTENT(IN)   :: KTCOUNT      ! Temporal loop counter
REAL,                   INTENT(IN)   :: PTSTEP       ! Double Time step
                                   ! Except for the start instant

REAL, DIMENSION(:,:),   INTENT(IN) ::  PZZ         ! Height of flux point
REAL, DIMENSION(:,:),   INTENT(IN) ::  PDZZ        ! Metric coefficients
REAL, DIMENSION(:,:),   INTENT(IN) ::  PRHODJ      ! dry density * Grid size
REAL, DIMENSION(:,:),   INTENT(INOUT) ::  PRHODREF    ! dry density of the
                                                     ! reference state
REAL, DIMENSION(:,:),   INTENT(IN) ::  PPABSM      ! Pressure at time t-1
REAL, DIMENSION(:,:),   INTENT(IN) ::  PEXNM       ! Exner function at t-dt

REAL, DIMENSION(:),   INTENT(IN)   ::  PSFTH,PSFRV ! normal surface fluxes of theta and Rv 
REAL, DIMENSION(:,:), INTENT(IN)   ::  PTHM        ! Theta at t-dt
REAL, DIMENSION(:,:,:), INTENT(IN) ::  PRM         ! water var. at t-dt
REAL, DIMENSION(:,:),   INTENT(IN) ::  PUM,PVM     ! wind components at t-dt
REAL, DIMENSION(:,:),   INTENT(IN) ::  PTKEM       ! tke at t-dt

REAL, DIMENSION(:,:,:), INTENT(IN) ::  PSVM        ! scalar variable a t-dt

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

REAL, DIMENSION(:,:), INTENT(OUT)     ::  PSIGMF,PRC_MF,PCF_MF ! cloud info for the cloud scheme
REAL, DIMENSION(:,:), INTENT(OUT)     ::  PFLXZTHVMF           ! Thermal production for TKE scheme
REAL, DIMENSION(:,:), INTENT(OUT)     ::  PFLXZTHMF
REAL, DIMENSION(:,:), INTENT(OUT)     ::  PFLXZRMF
REAL, DIMENSION(:,:), INTENT(OUT)     ::  PFLXZUMF
REAL, DIMENSION(:,:), INTENT(OUT)     ::  PFLXZVMF
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PTHL_UP   ! Thl updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PRT_UP    ! Rt  updraft characteristics
REAL, DIMENSION(:,:), INTENT(OUT) ::  PRV_UP    ! Vapor updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PU_UP     ! U wind updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PV_UP     ! V wind updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PRC_UP    ! cloud content updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PRI_UP    ! ice content   updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PTHV_UP   ! Thv   updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PW_UP     ! vertical speed updraft characteristics
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PFRAC_UP  ! updraft fraction
REAL, DIMENSION(:,:), INTENT(INOUT) ::  PEMF      ! updraft mass flux
REAL, DIMENSION(:,:), INTENT(OUT) ::  PDETR     ! updraft detrainment
REAL, DIMENSION(:,:), INTENT(OUT) ::  PENTR     ! updraft entrainment
INTEGER,DIMENSION(:), INTENT(OUT) :: KKLCL,KKETL,KKCTL ! level of LCL,ETL and CTL
!
!                     0.2  Declaration of local variables
!
REAL, DIMENSION(SIZE(PTHM,1),SIZE(PTHM,2)) ::     &
          ZTM,                                    & ! Temperature at t-dt
          ZTHM,                                   & ! Pto. temp. at previous internal time step
          ZRVM,                                   &
          ZLVOCPEXN,                              & !
          ZLSOCPEXN,                              & !
          ZAMOIST,                                & !
          ZATHETA,                                & !
          ZTHLM,                                  & !
          ZRTM,                                   & !
          ZTHVM,ZUMM,ZVMM,                        & !
          ZEMF_O_RHODREF,                         & ! entrainment/detrainment
          ZTHLDT,ZRTDT,ZUDT,ZVDT,                 & ! tendencies
          ZBUO_INTEG                                ! integrated buoyancy
REAL, DIMENSION(SIZE(PTHM,1)) ::  ZBL_H             !  BL height

REAL, DIMENSION(SIZE(PRM,1),SIZE(PRM,2),SIZE(PRM,3)) :: &
          ZRM                                       ! moist var. at previous internal time step
REAL, DIMENSION(SIZE(PSVM,1),SIZE(PSVM,2),SIZE(PSVM,3)) ::  &
                                          ZSVM,  &  ! scalar var. at previous internal time step
                                          ZSV_UP,&  ! updraft scalar var.
                                          ZSVDT, &  ! tendency for scalar var.
                                          ZFLXZSVMF ! Flux     

INTEGER :: ISV, JI, JJ  
INTEGER :: JSV                                   ! Loop counters

INTEGER :: ITIME_SPLIT                           ! number of time-spliting steps
INTEGER :: JT                                    ! time loop counter on time spliting
REAL    :: ZTSTEP                                ! time splitting loop time step
LOGICAL :: GENTR_DETR  ! flag to recompute entrainment, detrainment and mass flux
LOGICAL :: GBL_HEIGHT  ! flag to recompute dry BL height
LOGICAL :: GSTART_SPLIT! true if first internal loop of time splitting
LOGICAL :: GEND_SPLIT  ! true if last  internal loop of time splitting
INTEGER :: IUPDRAFT    ! number of times the updraft is recomputed
!                      ! in the entire time splitting loop

REAL, PARAMETER :: XDT_SPLIT   = 180.  ! internal time splitting loop
REAL, PARAMETER :: XDT_UPDRAFT = 900.  ! maximum time before recomputing the updraft
!------------------------------------------------------------------------

!!! 1. Initialisation

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SHALLOW_MF',0,ZHOOK_HANDLE)
! number of scalar var
ISV=SIZE(PSVM,3)

! updraft governing variables
IF (HMF_UPDRAFT == 'EDKF') THEN
  PENTR      = 1.E20
  PDETR      = 1.E20
  PEMF       = 1.E20
  ZBUO_INTEG = 1.E20
ENDIF

! tendencies
PDUDT_MF   = 0.
PDVDT_MF   = 0.
PDTHLDT_MF = 0.
PDRTDT_MF  = 0.
PDSVDT_MF  = 0.

! thermodynamical and Scalars at t-dt
ZUMM(:,:)   = PUM(:,:)
ZVMM(:,:)   = PVM(:,:)
ZTHM(:,:)   = PTHM(:,:)
ZRM (:,:,:) = PRM (:,:,:)
ZSVM(:,:,:) = PSVM(:,:,:)

ZRVM = ZRM(:,:,1)

! Thermodynamics functions

  CALL COMPUTE_FUNCTION_THERMO_MF( KRR,KRRL,KRRI,                   &
                                   PTHM,PRM,PEXNM,PPABSM,           &
                                   ZTM,ZLVOCPEXN,ZLSOCPEXN,         &
                                   ZAMOIST,ZATHETA                  )


! Conservative variables at t-dt

  CALL THL_RT_FROM_TH_R_MF( KRR,KRRL,KRRI,                         &
                                  PTHM, PRM, ZLVOCPEXN, ZLSOCPEXN, &
                                  ZTHLM, ZRTM                      )

! Virtual potential temperature at t-dt

  ZTHVM(:,:) = ZTHM(:,:)*((1.+XRV / XRD *ZRM(:,:,1))/(1.+ZRTM(:,:))) 

! 

!!! 2. Time splitting loop
!!!    -------------------

!* time splitting : internal time step set to a maximum of 180sec. (XDT_SPLIT)
ITIME_SPLIT = INT(PTSTEP/XDT_SPLIT)+1
ZTSTEP = PTSTEP / ITIME_SPLIT

!* number of times of updraft computation in the (complete) time step
IUPDRAFT = INT(PTSTEP/XDT_UPDRAFT)+1

DO JT=1,ITIME_SPLIT
  GSTART_SPLIT = (JT==1)
  GEND_SPLIT   = (JT==ITIME_SPLIT)
  GENTR_DETR = (MOD(JT-1,ITIME_SPLIT/IUPDRAFT+1)==0)


!!! 2. Compute updraft
!!!    ---------------
!

! Updraft
       IF (HMF_UPDRAFT == 'EDKF') THEN
          CALL COMPUTE_UPDRAFT(KKB,KKE,KKL,GENTR_DETR,OMIXUV,          &
                             ONOMIXLG,KSV_LGBEG,KSV_LGEND,             &
                             PZZ,PDZZ,                                 &
                             PSFTH,PSFRV,PPABSM,PRHODREF,              &
                             ZUMM,ZVMM,PTKEM,                          &
                             ZTHM,ZRVM,ZTHLM,ZRTM,ZSVM,                &
                             PTHL_UP,PRT_UP,PRV_UP,PRC_UP,PRI_UP,      &
                             PTHV_UP, PW_UP, PU_UP, PV_UP, ZSV_UP,     &
                             PFRAC_UP,PEMF,PDETR,PENTR,                &
                             ZBUO_INTEG,KKLCL,KKETL,KKCTL              )

       ELSEIF (HMF_UPDRAFT == 'DUAL') THEN
         !Updraft characteristics are already computed and received by interface


       ELSE
         WRITE(*,*) ' STOP'                                                     
         WRITE(*,*) ' NO UPDRAFT MODEL FOR EDKF : CMF_UPDRAFT =',HMF_UPDRAFT 
         CALL ABORT
         STOP

       ENDIF

!!! 5. Compute diagnostic convective cloud fraction and content
!!!    --------------------------------------------------------
!
! ! !  ONLY liquid cloud implemented (yet)

      IF (GEND_SPLIT) &
      CALL COMPUTE_MF_CLOUD(KKE,KKL,KRRL,HMF_CLOUD,PRC_UP,PW_UP,PEMF, &
                            PTHL_UP,PRT_UP,PFRAC_UP,ZTHLM,ZRTM,       &
                            ZATHETA,ZAMOIST,PDZZ,KKLCL,               &
                            PRC_MF,PCF_MF,PSIGMF                      )


!!! 3. Compute fluxes of conservative variables and their divergence = tendency
!!!    ------------------------------------------------------------------------


       ZEMF_O_RHODREF=PEMF/PRHODREF
       CALL MF_TURB(KKB,KKE,KKL, OMIXUV,                                 &
                ONOMIXLG,KSV_LGBEG,KSV_LGEND,                            &
                PIMPL_MF, KTCOUNT, ZTSTEP,                               &
                PDZZ,                                                    &
                PRHODJ,                                                  &
                ZTHLM,ZTHVM,ZRTM,ZUMM,ZVMM,ZSVM,                         &
                ZTHLDT,ZRTDT,ZUDT,ZVDT,ZSVDT,                            &
                ZEMF_O_RHODREF,PTHL_UP,PTHV_UP,PRT_UP,PU_UP,PV_UP,ZSV_UP,&
                PFLXZTHMF,PFLXZTHVMF,PFLXZRMF,PFLXZUMF,PFLXZVMF,         &
                ZFLXZSVMF                                                )


!!! 6. Compute source terms for pronostic variables
!!!    --------------------------------------------

  PDUDT_MF(:,:)  =PDUDT_MF(:,:) + ZUDT(:,:) / ITIME_SPLIT
  PDVDT_MF(:,:)  =PDVDT_MF(:,:) + ZVDT(:,:) / ITIME_SPLIT
  PDTHLDT_MF(:,:)  =PDTHLDT_MF(:,:) + ZTHLDT(:,:) / ITIME_SPLIT
  PDRTDT_MF(:,:)  =PDRTDT_MF(:,:) + ZRTDT(:,:) / ITIME_SPLIT
  PDSVDT_MF(:,:,:)  =PDSVDT_MF(:,:,:) + ZSVDT(:,:,:) / ITIME_SPLIT


!!! 7. End of time splitting loop (if any)
!!!    --------------------------

  !*updates guess of states variables at internal time splitting loop
  ! taking into account only turbulence and mass flux
  !conservative variables
  ZTHLM = ZTHLM + ZTHLDT * ZTSTEP + PDTHLDT_TURB * ZTSTEP
  ZRTM  = ZRTM  + ZRTDT  * ZTSTEP + PDRTDT_TURB   * ZTSTEP
  !non conservative variables: internal time step tendency set into theta and Rv only
  ZTHM  = ZTHM  + ZTHLDT * ZTSTEP + PDTHLDT_TURB * ZTSTEP
  ZRM(:,:,1)  = ZRM(:,:,1)  + ZRTDT  * ZTSTEP + PDRTDT_TURB * ZTSTEP
  ZTHVM(:,:) = ZTHM(:,:)*((1.+XRV / XRD *ZRM(:,:,1))/(1.+ZRTM(:,:))) 
  ! wind variables
  ZUMM  = ZUMM  + ZUDT   * ZTSTEP + PDUDT_TURB * ZTSTEP
  ZVMM  = ZVMM  + ZVDT   * ZTSTEP + PDVDT_TURB * ZTSTEP
  ! scalar variables
  DO JSV=1,ISV 
    IF (ONOMIXLG .AND. JSV >= KSV_LGBEG .AND. JSV<= KSV_LGEND) CYCLE
    ZSVM(:,:,JSV) = ZSVM(:,:,JSV) + ZSVDT(:,:,JSV) * ZTSTEP &
                                    + PDSVDT_TURB(:,:,JSV) * ZTSTEP
  END DO                 
  !
END DO
!
IF (LHOOK) CALL DR_HOOK('SHALLOW_MF',1,ZHOOK_HANDLE)
END SUBROUTINE SHALLOW_MF
