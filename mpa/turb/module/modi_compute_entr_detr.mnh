!    ##############################
     MODULE MODI_COMPUTE_ENTR_DETR
!    ##############################
!
INTERFACE
!
      SUBROUTINE COMPUTE_ENTR_DETR(OTEST,OTESTLCL,HFRAC_ICE, &
                          PFRAC_ICE,KK,PPABSM,PZZ,PDZZ,&
                          PTHVM,PTHLM,PRTM,PW_UP2,&
                          PTHL_UP,PRT_UP,PLUP,&
                          PENTR,PDETR,PBUO_INTEG)

!
!
!
LOGICAL,DIMENSION(:),INTENT(INOUT)  :: OTEST
LOGICAL,DIMENSION(:),INTENT(INOUT)  :: OTESTLCL !test of condensation 
CHARACTER*1                         :: HFRAC_ICE 
REAL, DIMENSION(:)  ,INTENT(INOUT)  :: PFRAC_ICE  
 
INTEGER,      INTENT(IN)      ::  KK  ! level where E and D are computed

!
!    prognostic variables at t- deltat
REAL, DIMENSION(:,:), INTENT(IN) ::  PPABSM    ! Pressure
REAL, DIMENSION(:,:), INTENT(IN) ::  PZZ       !  Height at the flux point
REAL, DIMENSION(:,:), INTENT(IN) ::  PDZZ      !   metrics coefficient
REAL, DIMENSION(:,:), INTENT(IN) ::  PTHVM     ! ThetaV environment 

!
!
!   thermodynamical variables which are transformed in conservative var.
REAL, DIMENSION(:),   INTENT(IN)     ::  PTHLM        ! Thetal
REAL, DIMENSION(:),   INTENT(IN)     ::  PRTM         ! total mixing ratio
REAL, DIMENSION(:,:), INTENT(INOUT)  ::  PW_UP2       ! Vertical velocity^2
REAL, DIMENSION(:),   INTENT(IN)     ::  PTHL_UP,PRT_UP  ! updraft properties
REAL, DIMENSION(:),   INTENT(IN)     ::  PLUP         ! LUP compute from the ground
REAL, DIMENSION(:),   INTENT(INOUT)  ::  PENTR        ! Mass flux entrainment of the updraft
REAL, DIMENSION(:),   INTENT(INOUT)  ::  PDETR        ! Mass flux detrainment of the updraft
REAL, DIMENSION(:),   INTENT(INOUT)  ::  PBUO_INTEG   ! Integrated Buoyancy

!
!
END SUBROUTINE COMPUTE_ENTR_DETR

END INTERFACE
!
END MODULE MODI_COMPUTE_ENTR_DETR

