!     ##################
      MODULE MODD_ASSIM
!     ##################
!
!!****  *MODD_ASSIM - declaration of keys for ISBA assimilation scheme (2DVAR, Bouyssel et al.)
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
!!	L. Jarlan   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       23/02/05
!
!*       0.   DECLARATIONS
!             ------------
!
IMPLICIT NONE

!-------------------------------------------------------------------------------
!
! ISBA assimilation Scheme Options:
!
  LOGICAL                        :: LASSIM   ! Assimilation or not
                                           ! '.TRUE.'
                                           ! '.FALSE.'
  CHARACTER(LEN=5)               :: CASSIM    ! type of correction
!                                          ! 'PLUS ' (default)
!                                          ! 'AVERA'            
!                                          ! '2DVAR'
END MODULE MODD_ASSIM
