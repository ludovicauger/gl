MODULE YOMCUMFS

IMPLICIT NONE

SAVE

!       ----------------------------------------------------------------
!**    ** *YOMCUMFS* CONTAINS VARIABLES FOR SIMPLIFIED CONVECTION SCHEME 
!       ----------------------------------------------------------------

TYPE :: TCUMFS
LOGICAL :: LECUMFS
LOGICAL :: LREGCV
!----------------------------------------------------------------------------
CONTAINS
  PROCEDURE, PASS :: PRINT => PRINT_CONFIGURATION 
END TYPE TCUMFS
!============================================================================

!!TYPE(TCUMFS), POINTER :: YRCUMFS => NULL()

!*    *YOMCUMFS* CONTAINS VARIABLES FOR SIMPLIFIED CONVECTION SCHEME 

!     P. LOPEZ      E.C.M.W.F.    09/01/2002

!     NAME        TYPE     DESCRIPTION
!     ----        ----     -----------

!***  LECUMFS    LOGICAL   SWITCH ON SIMPLIFIED CONVECTIVE MASS-FLUX SCHEME IN TRAJECTORY
!***  LREGCV     LOGICAL   SWITCH ON REGULARIZATIONS OF SIMPLIFIED CONVECTION SCHEME 
!***                       IN TANGENT-LINEAR AND ADJOINT CALCULATIONS

!     ------------------------------------------------------------------
CONTAINS

SUBROUTINE PRINT_CONFIGURATION(SELF, KDEPTH, KOUTNO)
  IMPLICIT NONE
  CLASS(TCUMFS), INTENT(IN) :: SELF
  INTEGER      , INTENT(IN) :: KDEPTH
  INTEGER      , INTENT(IN) :: KOUTNO

  INTEGER :: IDEPTHLOC

  IDEPTHLOC = KDEPTH+2

  WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LECUMFS = ', SELF%LECUMFS
  WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LREGCV = ', SELF%LREGCV
  
END SUBROUTINE PRINT_CONFIGURATION
END MODULE YOMCUMFS
