!     #############################
      MODULE MODI_GET_LUOUT
!     #############################
INTERFACE
      SUBROUTINE GET_LUOUT(HPROGRAM,KLUOUT)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling GROUND
INTEGER,           INTENT(OUT) :: KLUOUT   ! Logical unit of output listing
!
END SUBROUTINE GET_LUOUT
!
END INTERFACE
END MODULE MODI_GET_LUOUT
!
!     #######################################################
      SUBROUTINE GET_LUOUT(HPROGRAM,KLUOUT)
!     #######################################################
!
!!****  *GET_LUOUT* - routine to get output listing logical unit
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
!!      Original    01/2004 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling GROUND
INTEGER,           INTENT(OUT) :: KLUOUT   ! Logical unit of output listing
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_GET_LUOUT:GET_LUOUT',0,ZHOOK_HANDLE)
IF (HPROGRAM=='MESONH') THEN
  CALL MNHGET_LUOUT(HPROGRAM,KLUOUT)
ELSE IF (HPROGRAM=='AROME ') THEN
  CALL AROGET_LUOUT(HPROGRAM,KLUOUT)
ELSE IF (HPROGRAM=='LFI   ') THEN
  CALL LFIGET_LUOUT(HPROGRAM,KLUOUT)
ELSE
  KLUOUT = 10
END IF
IF (LHOOK) CALL DR_HOOK('MODI_GET_LUOUT:GET_LUOUT',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE GET_LUOUT
