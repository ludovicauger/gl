!     ##################
      MODULE MODN_IDEAL_n
!     ##################
!
!!****  *MODN_IDEAL_n* - declaration of namelist NAM_IDEALn
!!
!!    PURPOSE
!!    -------
!       The purpose of this module is to specify  the namelist NAM_IDEALn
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
!!	P. Le Moigne    *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    04/2009                   
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_DIAG_IDEAL_n, ONLY: &
         N2M_n => N2M, &
         L2M_MIN_ZS_n => L2M_MIN_ZS, &
         LSURF_BUDGET_n => LSURF_BUDGET, &
         LRAD_BUDGET_n => LRAD_BUDGET, &
         LCOEF_n => LCOEF, &
         LSURF_VARS_n => LSURF_VARS
!
IMPLICIT NONE
!
INTEGER  :: N2M
LOGICAL  :: L2M_MIN_ZS         
LOGICAL  :: LSURF_BUDGET
LOGICAL  :: LRAD_BUDGET
LOGICAL  :: LCOEF
LOGICAL  :: LSURF_VARS
!
NAMELIST/NAM_DIAG_SURFn/N2M,L2M_MIN_ZS,LSURF_BUDGET,LRAD_BUDGET, LCOEF, LSURF_VARS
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

END MODULE MODN_IDEAL_n
