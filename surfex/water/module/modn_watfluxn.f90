!     ##################
      MODULE MODN_WATFLUX_n
!     ##################
!
!!****  *MODN_WATFLUX_n* - declaration of namelist NAM_WATFLUXn
!!
!!    PURPOSE
!!    -------
!       The purpose of this module is to specify  the namelist NAM_WATFLUXn
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!       
!!    AUTHOR
!!    ------
!!	V. Masson    *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004                    
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_DIAG_WATFLUX_n, ONLY: &
         N2M_n => N2M, &
         L2M_MIN_ZS_n => L2M_MIN_ZS, &
         LSURF_BUDGET_n => LSURF_BUDGET, &
         LRAD_BUDGET_n => LRAD_BUDGET, &
         LCOEF_n => LCOEF, &
         LSURF_VARS_n => LSURF_VARS
         
USE MODD_CH_WATFLUX_n, ONLY: &
         CCH_DRY_DEP_n => CCH_DRY_DEP
         

!
IMPLICIT NONE
!
INTEGER  :: N2M
LOGICAL  :: L2M_MIN_ZS
LOGICAL  :: LSURF_BUDGET
LOGICAL  :: LRAD_BUDGET
LOGICAL  :: LCOEF
LOGICAL  :: LSURF_VARS
CHARACTER(LEN=6)  :: CCH_DRY_DEP
!
NAMELIST/NAM_DIAG_SURFn/N2M,L2M_MIN_ZS,LSURF_BUDGET,LRAD_BUDGET, LCOEF, LSURF_VARS
NAMELIST/NAM_CH_WATFLUXn/CCH_DRY_DEP
!
CONTAINS
!
SUBROUTINE INIT_NAM_DIAG_SURFn
  N2M = N2M_n
  L2M_MIN_ZS = L2M_MIN_ZS_n         
  LSURF_BUDGET = LSURF_BUDGET_n
  LRAD_BUDGET = LRAD_BUDGET_n
  LCOEF = LCOEF_n
  LSURF_VARS = LSURF_VARS_n
END SUBROUTINE INIT_NAM_DIAG_SURFn

SUBROUTINE UPDATE_NAM_DIAG_SURFn
  N2M_n = N2M
  L2M_MIN_ZS_n = L2M_MIN_ZS
  LSURF_BUDGET_n = LSURF_BUDGET
  LRAD_BUDGET_n = LRAD_BUDGET
  LCOEF_n = LCOEF
  LSURF_VARS_n = LSURF_VARS
END SUBROUTINE UPDATE_NAM_DIAG_SURFn

SUBROUTINE INIT_NAM_CH_WATFLUXn
  CCH_DRY_DEP = CCH_DRY_DEP_n
END SUBROUTINE INIT_NAM_CH_WATFLUXn

SUBROUTINE UPDATE_NAM_CH_WATFLUXn
  CCH_DRY_DEP_n = CCH_DRY_DEP
END SUBROUTINE UPDATE_NAM_CH_WATFLUXn


END MODULE MODN_WATFLUX_n
