!     ######spl
      MODULE MODD_FROMMPA
!     #################
!
!!****  *MODD_FROMMPA* - declaration of variables from mpa used in mse interface
!!
!!    PURPOSE
!!    -------
!       The purpose of this declarative module is to have mse project completely
!       separated from mpa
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
!!	Y. Seity   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    15/12/10    
!!
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
IMPLICIT NONE
!
INTEGER, PARAMETER :: JPMODELMAX_MSE = 8  ! Maximum allowed number of nested models
LOGICAL           :: LCARTESIAN_MSE  ! Logical for cartesian geometry :
                                 !  .TRUE.  = cartesian geometry 
                                 !  .FALSE. = conformal projection
CHARACTER(LEN=6),SAVE :: CPROGRAM_MSE ! CPROGRAM is the program currently running:
!                                 ! 'PGD   ','ADVPGD','NESPGD','REAL  ','IDEAL '
!                                 ! 'MESONH','SPAWN ','DIAG  '
!
LOGICAL      :: LDUST_MSE     = .FALSE.   ! switch to active pronostic dusts
LOGICAL,DIMENSION(JPMODELMAX_MSE)  :: LDEPOS_DST_MSE = .FALSE.    ! switch to DST wet depositon
INTEGER :: NSV_MSE         = 0 ! total number of user scalar variables
INTEGER :: NSV_CHEMBEG_MSE = 0 ! with indices in the range :
INTEGER :: NSV_CHEMEND_MSE = 0 ! NSV_CHEMBEG...NSV_CHEMEND
INTEGER :: NSV_AERBEG_MSE  = 0 ! with indices in the range :
INTEGER :: NSV_AEREND_MSE  = 0 ! NSV_AERBEG...NSV_AEREND
INTEGER :: NSV_DSTBEG_MSE  = 0 ! with indices in the range :
INTEGER :: NSV_DSTEND_MSE  = 0 ! NSV_DSTBEG...NSV_DSTEND
INTEGER :: NSV_DSTDEPBEG_MSE  = 0 ! with indices in the range :
INTEGER :: NSV_DSTDEPEND_MSE  = 0 ! NSV_AERBEG...NSV_AEREND
INTEGER :: NSV_SLTBEG_MSE  = 0 ! with indices in the range :
INTEGER :: NSV_SLTEND_MSE  = 0 ! NSV_SLTBEG...NSV_SLTEND
INTEGER :: NSV_CO2_MSE     = 0 ! index for CO2
LOGICAL      :: LORILAM_MSE     = .FALSE.       ! switch to active aerosols fluxes
! switch which indicates whether chemistry is used or not
LOGICAL :: LUSECHEM_MSE
LOGICAL :: LCH_SURFACE_FLUX_MSE  ! flag indicating whether surface flux
 ! for chemical species shall be calculated using 
 ! CH_SURFACE_FLUX or not (dry deposition and emission)
CHARACTER(LEN=6),ALLOCATABLE :: CSV_MSE(:) ! name of the scalar variables


END MODULE MODD_FROMMPA
