!     #############################
      MODULE MODI_CLOSE_FILE_LFI
!     #############################
INTERFACE
      SUBROUTINE CLOSE_FILE_LFI(HPROGRAM,KUNIT )
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(IN)  :: KUNIT    ! logical unit of file
!
END SUBROUTINE CLOSE_FILE_LFI
!
END INTERFACE
END MODULE MODI_CLOSE_FILE_LFI
!
!     #######################################################
      SUBROUTINE CLOSE_FILE_LFI(HPROGRAM,KUNIT )
!     #######################################################
!
!!****  *CLOSE_FILE_LFI* - closes files read by surface in MESOHN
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
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2003 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(IN)  :: KUNIT    ! logical unit of file
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!* closes the file
!  -------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_CLOSE_FILE_LFI:CLOSE_FILE_LFI',0,ZHOOK_HANDLE)
CLOSE(KUNIT)
IF (LHOOK) CALL DR_HOOK('MODI_CLOSE_FILE_LFI:CLOSE_FILE_LFI',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE CLOSE_FILE_LFI
