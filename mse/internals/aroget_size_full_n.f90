!     ######spl
      SUBROUTINE AROGET_SIZE_FULL_n(HPROGRAM,KDIM_FULL,KSIZE_FULL)
!     #######################################################
!
!!****  *AROGET_SIZE_FULL_n* - routine to get number of points on this processor
!!                             (AROME universe)
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	S.Malardel    *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    05/2004
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
USE MODD_IO_SURF_ARO, ONLY : NKPROMA
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER         ,  INTENT(IN)  :: KDIM_FULL  ! total number of points
INTEGER         ,  INTENT(OUT) :: KSIZE_FULL ! total number of points on this proc
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
! 
KSIZE_FULL = NKPROMA
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE AROGET_SIZE_FULL_n
