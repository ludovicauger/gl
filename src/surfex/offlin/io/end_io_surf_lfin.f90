!     #########################
      MODULE MODI_END_IO_SURF_LFI_n
!     #########################
INTERFACE
      SUBROUTINE END_IO_SURF_LFI_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
!
END SUBROUTINE END_IO_SURF_LFI_n
!
END INTERFACE
END MODULE MODI_END_IO_SURF_LFI_n
!
!     #######################################################
      SUBROUTINE END_IO_SURF_LFI_n(HPROGRAM)
!     #######################################################
!
!!****  *END_IO_SURF_LFI_n* - routine to close IO files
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
!!	S.Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    09/2003 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_SURF_LFI, ONLY : CLUOUT_LFI, CFILE_LFI, NFULL, CMASK
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!
INTEGER :: IRET ! error code
!-------------------------------------------------------------------------------
!
NFULL = 0
!
CMASK = '      '
!
CALL FMCLOS(CFILE_LFI,'KEEP',CLUOUT_LFI,IRET)

!-------------------------------------------------------------------------------
!
END SUBROUTINE END_IO_SURF_LFI_n
