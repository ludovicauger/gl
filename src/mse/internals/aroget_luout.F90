!     ################################
MODULE MODI_AROGET_LUOUT
!     ################################
INTERFACE
SUBROUTINE AROGET_LUOUT(HPROGRAM,KLUOUT)

CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling GROUND
INTEGER,           INTENT(OUT) :: KLUOUT   ! Logical unit of output listing

END SUBROUTINE AROGET_LUOUT
END INTERFACE
END MODULE MODI_AROGET_LUOUT

!     #############################################################
SUBROUTINE AROGET_LUOUT(HPROGRAM,KLUOUT)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *AROGET_LUOUT* - get output listing logical unit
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
!!      V. Masson   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_SURF_ARO, ONLY : NLUOUT
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling GROUND
INTEGER,           INTENT(OUT) :: KLUOUT   ! Logical unit of output listing
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AROGET_LUOUT',0,ZHOOK_HANDLE)
KLUOUT=NLUOUT
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AROGET_LUOUT',1,ZHOOK_HANDLE)
END SUBROUTINE AROGET_LUOUT
