!##################
MODULE MODN_SSO_n
!##################
!
!!****  *MODN_SSO_n* - declaration of namelist NAM_SSO_n
!!
!!    PURPOSE
!!    -------
!       The purpose of this module is to specify  the namelist NAM_SSO_n
!     which concern the roughness parameterization for orography.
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
!!      Original    05/2010                    
!!
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_SURF_ATM_SSO_n, ONLY: &
         CROUGH_n => CROUGH,  &
         XFRACZ0_n => XFRACZ0
!
IMPLICIT NONE
!
CHARACTER(LEN=4)  :: CROUGH
REAL  :: XFRACZ0
!
NAMELIST/NAM_SSOn/CROUGH,XFRACZ0
!
CONTAINS
!
SUBROUTINE INIT_NAM_SSOn
  CROUGH = CROUGH_n
  XFRACZ0=XFRACZ0_n
END SUBROUTINE INIT_NAM_SSOn

SUBROUTINE UPDATE_NAM_SSOn
  CROUGH_n = CROUGH
  XFRACZ0_n=XFRACZ0
END SUBROUTINE UPDATE_NAM_SSOn

END MODULE MODN_SSO_n
