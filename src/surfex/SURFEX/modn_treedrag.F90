!!
!!    #####################
      MODULE MODN_TREEDRAG
!!    #####################
!!
!!*** *MODN_TREEDRAG*
!!
!!    PURPOSE
!!    -------
!       Namelist to take into account tree drag in the atmospheric model
!              instead of SURFEX. The Z0 forest is therefore reduced to
!              the Z0 grass
!!
!!**  AUTHOR
!!    ------
!!    C.Lac                   *CNRM*
!
!!    MODIFICATIONS
!!    -------------
!!    Original 30/06/11
!!    P. Samuelsson, SMHI  02/2018: Added XZ0_LIMIT
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
USE MODD_TREEDRAG                           
!!
!-----------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!        -----------------
IMPLICIT NONE
SAVE
NAMELIST /NAM_TREEDRAG/  &
     LTREEDRAG, XZ0_LIMIT                                         

!
END MODULE MODN_TREEDRAG
