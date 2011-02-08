!###############
MODULE MODD_TRIP_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!###############
!
!!****  *MODD_TRIP_n - declaration of surface variable for TRIP RRM
!!
!!    PURPOSE
!!    -------
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	B. Decharme   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       21/05/08
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_TRIPMAX, ONLY: JPMODELMAX
!
IMPLICIT NONE

TYPE TRIP_t
!-------------------------------------------------------------------------------
!
! TRIP Options:
!
CHARACTER(LEN=3)               :: CGROUNDW    !Use groundwater scheme
                                              !'DEF' = No groundwater scheme
                                              !'CST' = Constant transfert time
                                              !'VAR' = Textural dependence of transfert time 
!
CHARACTER(LEN=3)               :: CVIT        !Type of stream flow velocity
                                              !'DEF' = Constant velocit = 0.5m/s
                                              !'VAR' = variable velocity
!
LOGICAL                        :: LDIAG_CPL        !if true, dailly output diag
LOGICAL                        :: LTRIP_DIAG_MISC  !if true, more diag for model testing
LOGICAL                        :: LFLOODT          !if true, use TRIP-FLOOD
LOGICAL                        :: LNCPRINT         !Netcdf read/write messages
LOGICAL                        :: LPRINT_TRIP      !Print water budget message
!
REAL                           :: XTRIP_TSTEP
REAL                           :: XTSTEP_COUPLING
!
!-------------------------------------------------------------------------------
!
INTEGER, POINTER, DIMENSION(:,:) :: IGRCN       ! Flow direction (1->8)
INTEGER, POINTER, DIMENSION(:,:) :: ISEQ        ! River sequence
INTEGER                          :: ISEQMAX     ! maximum down flow
INTEGER, POINTER, DIMENSION(:,:) :: INEXTX      ! returns x and y point 
INTEGER, POINTER, DIMENSION(:,:) :: INEXTY      ! of destination grid:
!                                                        8 1 2
!                                                        7   3
!                                                        6 5 4
!-------------------------------------------------------------------------------
!
INTEGER                          :: NRUN        ! Number of coupling during a run
!
!-------------------------------------------------------------------------------
!
! Input river geometry Parameters :
!
REAL, POINTER, DIMENSION(:,:) :: XLEN           ! distance between grids       [m]
REAL, POINTER, DIMENSION(:,:) :: XTAUG          ! ground water transfer time   [s]
REAL, POINTER, DIMENSION(:,:) :: XSLOPEBED      ! river bed slopes             [m/m]
REAL, POINTER, DIMENSION(:,:) :: XWIDTH         ! river widths                 [m]
REAL, POINTER, DIMENSION(:,:) :: XN             ! Manning roughness coeficient [-] (0.03 to 0.065)
REAL, POINTER, DIMENSION(:,:) :: XN_FLOOD       ! Manning coeficient over floodplains  [-] (currently 0.1)
REAL, POINTER, DIMENSION(:,:) :: XHC_BED        ! River bed depth              [m]
!
!-------------------------------------------------------------------------------
!
! Time varing variables :
!
REAL, POINTER, DIMENSION(:,:) :: XSURF_STO        ! river channel storage        [kg]
REAL, POINTER, DIMENSION(:,:) :: XGROUND_STO      ! ground water storage         [kg]
REAL, POINTER, DIMENSION(:,:) :: XFLOOD_STO       ! Floodplain water storage     [kg]
REAL, POINTER, DIMENSION(:,:) :: XHFLOOD          ! Floodplain water depth       [m]
REAL, POINTER, DIMENSION(:,:) :: XFFLOOD          ! Floodplain grid-cell fraction [-]
REAL, POINTER, DIMENSION(:,:) :: XHFLOOD_C        ! Floodplain water depth for coupling with isba
REAL, POINTER, DIMENSION(:,:) :: XFFLOOD_C        ! Floodplain grid-cell fraction for coupling with isba
REAL, POINTER, DIMENSION(:,:) :: XWFLOOD          ! Floodplain width             [m]
REAL, POINTER, DIMENSION(:,:) :: XFLOOD_LEN       ! Floodplain lenght            [m]
!
!-------------------------------------------------------------------------------
!
! Floodplain fonctions :
!
REAL, POINTER, DIMENSION(:,:,:) :: XTAB_F         ! Flood fraction array
REAL, POINTER, DIMENSION(:,:,:) :: XTAB_H         ! Topo height array
REAL, POINTER, DIMENSION(:,:,:) :: XTAB_VF        ! Flood volume array
!
!-------------------------------------------------------------------------------
!
END TYPE TRIP_t
!
TYPE(TRIP_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: TRIP_MODEL
!
CHARACTER(LEN=3), POINTER        :: CGROUNDW=>NULL()
CHARACTER(LEN=3), POINTER        :: CVIT=>NULL()
!
LOGICAL, POINTER                 :: LFLOODT=>NULL()
LOGICAL, POINTER                 :: LDIAG_CPL=>NULL()
LOGICAL, POINTER                 :: LNCPRINT=>NULL()
LOGICAL, POINTER                 :: LPRINT_TRIP=>NULL()
LOGICAL, POINTER                 :: LTRIP_DIAG_MISC=>NULL()
REAL, POINTER                    :: XTSTEP_COUPLING=>NULL()
REAL, POINTER                    :: XTRIP_TSTEP=>NULL()
!
INTEGER, POINTER, DIMENSION(:,:) :: IGRCN=>NULL()       
INTEGER, POINTER, DIMENSION(:,:) :: ISEQ=>NULL()        
INTEGER, POINTER                 :: ISEQMAX=>NULL() 
INTEGER, POINTER, DIMENSION(:,:) :: INEXTX=>NULL()       
INTEGER, POINTER, DIMENSION(:,:) :: INEXTY=>NULL() 
INTEGER, POINTER                 :: NRUN=>NULL()
!
REAL, POINTER, DIMENSION(:,:)    :: XLEN=>NULL()           
REAL, POINTER, DIMENSION(:,:)    :: XTAUG=>NULL()          
REAL, POINTER, DIMENSION(:,:)    :: XSLOPEBED=>NULL()      
REAL, POINTER, DIMENSION(:,:)    :: XWIDTH=>NULL()         
REAL, POINTER, DIMENSION(:,:)    :: XN=>NULL()             
REAL, POINTER, DIMENSION(:,:)    :: XN_FLOOD=>NULL()       
REAL, POINTER, DIMENSION(:,:)    :: XHC_BED=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XSURF_STO=>NULL()        
REAL, POINTER, DIMENSION(:,:)    :: XGROUND_STO=>NULL()      
REAL, POINTER, DIMENSION(:,:)    :: XFLOOD_STO=>NULL()       
REAL, POINTER, DIMENSION(:,:)    :: XHFLOOD=>NULL()          
REAL, POINTER, DIMENSION(:,:)    :: XFFLOOD=>NULL() 
REAL, POINTER, DIMENSION(:,:)    :: XHFLOOD_C=>NULL()          
REAL, POINTER, DIMENSION(:,:)    :: XFFLOOD_C=>NULL()
REAL, POINTER, DIMENSION(:,:)    :: XWFLOOD=>NULL()          
REAL, POINTER, DIMENSION(:,:)    :: XFLOOD_LEN=>NULL() 
!
REAL, POINTER, DIMENSION(:,:,:)    :: XTAB_F=>NULL()         
REAL, POINTER, DIMENSION(:,:,:)    :: XTAB_H=>NULL() 
REAL, POINTER, DIMENSION(:,:,:)    :: XTAB_VF=>NULL() 
!
CONTAINS
!
SUBROUTINE TRIP_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_TRIP_N:TRIP_GOTO_MODEL',0,ZHOOK_HANDLE)
TRIP_MODEL(KFROM)%IGRCN=>IGRCN
TRIP_MODEL(KFROM)%ISEQ=>ISEQ
TRIP_MODEL(KFROM)%INEXTX=>INEXTX
TRIP_MODEL(KFROM)%INEXTY=>INEXTY
TRIP_MODEL(KFROM)%XLEN=>XLEN
TRIP_MODEL(KFROM)%XTAUG=>XTAUG
TRIP_MODEL(KFROM)%XSLOPEBED=>XSLOPEBED
TRIP_MODEL(KFROM)%XWIDTH=>XWIDTH
TRIP_MODEL(KFROM)%XN=>XN
TRIP_MODEL(KFROM)%XN_FLOOD=>XN_FLOOD
TRIP_MODEL(KFROM)%XHC_BED=>XHC_BED
TRIP_MODEL(KFROM)%XSURF_STO=>XSURF_STO
TRIP_MODEL(KFROM)%XGROUND_STO=>XGROUND_STO
TRIP_MODEL(KFROM)%XFLOOD_STO=>XFLOOD_STO
TRIP_MODEL(KFROM)%XHFLOOD=>XHFLOOD
TRIP_MODEL(KFROM)%XFFLOOD=>XFFLOOD
TRIP_MODEL(KFROM)%XHFLOOD_C=>XHFLOOD_C
TRIP_MODEL(KFROM)%XFFLOOD_C=>XFFLOOD_C
TRIP_MODEL(KFROM)%XWFLOOD=>XWFLOOD
TRIP_MODEL(KFROM)%XFLOOD_LEN=>XFLOOD_LEN
TRIP_MODEL(KFROM)%XTAB_F=>XTAB_F
TRIP_MODEL(KFROM)%XTAB_H=>XTAB_H
TRIP_MODEL(KFROM)%XTAB_VF=>XTAB_VF
! Current model is set to model KTO
CGROUNDW=>TRIP_MODEL(KTO)%CGROUNDW
CVIT=>TRIP_MODEL(KTO)%CVIT
LFLOODT=>TRIP_MODEL(KTO)%LFLOODT
LTRIP_DIAG_MISC=>TRIP_MODEL(KTO)%LTRIP_DIAG_MISC
LDIAG_CPL=>TRIP_MODEL(KTO)%LDIAG_CPL
LNCPRINT=>TRIP_MODEL(KTO)%LNCPRINT
LPRINT_TRIP=>TRIP_MODEL(KTO)%LPRINT_TRIP
XTSTEP_COUPLING=>TRIP_MODEL(KTO)%XTSTEP_COUPLING
XTRIP_TSTEP=>TRIP_MODEL(KTO)%XTRIP_TSTEP
NRUN=>TRIP_MODEL(KTO)%NRUN
IGRCN=>TRIP_MODEL(KTO)%IGRCN
ISEQ=>TRIP_MODEL(KTO)%ISEQ
ISEQMAX=>TRIP_MODEL(KTO)%ISEQMAX
INEXTX=>TRIP_MODEL(KTO)%INEXTX
INEXTY=>TRIP_MODEL(KTO)%INEXTY
XLEN=>TRIP_MODEL(KTO)%XLEN
XTAUG=>TRIP_MODEL(KTO)%XTAUG
XSLOPEBED=>TRIP_MODEL(KTO)%XSLOPEBED
XWIDTH=>TRIP_MODEL(KTO)%XWIDTH
XN=>TRIP_MODEL(KTO)%XN
XN_FLOOD=>TRIP_MODEL(KTO)%XN_FLOOD
XHC_BED=>TRIP_MODEL(KTO)%XHC_BED
XSURF_STO=>TRIP_MODEL(KTO)%XSURF_STO
XGROUND_STO=>TRIP_MODEL(KTO)%XGROUND_STO
XFLOOD_STO=>TRIP_MODEL(KTO)%XFLOOD_STO
XHFLOOD=>TRIP_MODEL(KTO)%XHFLOOD
XFFLOOD=>TRIP_MODEL(KTO)%XFFLOOD
XHFLOOD_C=>TRIP_MODEL(KTO)%XHFLOOD_C
XFFLOOD_C=>TRIP_MODEL(KTO)%XFFLOOD_C
XWFLOOD=>TRIP_MODEL(KTO)%XWFLOOD
XFLOOD_LEN=>TRIP_MODEL(KTO)%XFLOOD_LEN
XTAB_F=>TRIP_MODEL(KTO)%XTAB_F
XTAB_H=>TRIP_MODEL(KTO)%XTAB_H
XTAB_VF=>TRIP_MODEL(KTO)%XTAB_VF
IF (LHOOK) CALL DR_HOOK('MODD_TRIP_N:TRIP_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE TRIP_GOTO_MODEL
!
END MODULE MODD_TRIP_n
