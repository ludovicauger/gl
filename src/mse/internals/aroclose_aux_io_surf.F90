!     ################################
MODULE MODI_AROCLOSE_AUX_IO_SURF
!     ################################
INTERFACE
SUBROUTINE AROCLOSE_AUX_IO_SURF(HFILE,HFILETYPE)

CHARACTER(LEN=28), INTENT(IN)  :: HFILE     ! file name
CHARACTER(LEN=6),  INTENT(IN)  :: HFILETYPE ! main program

END SUBROUTINE AROCLOSE_AUX_IO_SURF
END INTERFACE
END MODULE MODI_AROCLOSE_AUX_IO_SURF

!     #############################################################
SUBROUTINE AROCLOSE_AUX_IO_SURF(HFILE,HFILETYPE)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *CLOSE_AUX_IO_SURF* - chooses the routine to OPENialize IO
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
!!      Y. Seity   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_SURF_ARO,ONLY:CMASK,NMASK

IMPLICIT NONE

CHARACTER(LEN=28), INTENT(IN)  :: HFILE     ! file name
CHARACTER(LEN=6),  INTENT(IN)  :: HFILETYPE ! main program

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROCLOSE_AUX_IO_SURF',0,ZHOOK_HANDLE)

CMASK='      '
DEALLOCATE(NMASK)

IF (LHOOK) CALL DR_HOOK('AROCLOSE_AUX_IO_SURF',1,ZHOOK_HANDLE)
END SUBROUTINE AROCLOSE_AUX_IO_SURF
