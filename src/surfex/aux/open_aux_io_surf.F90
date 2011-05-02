!     #########################
      MODULE MODI_OPEN_AUX_IO_SURF
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################
INTERFACE
      SUBROUTINE OPEN_AUX_IO_SURF(HFILE,HFILETYPE,HMASK)
!
CHARACTER(LEN=28), INTENT(IN)  :: HFILE     ! file name
CHARACTER(LEN=6),  INTENT(IN)  :: HFILETYPE ! main program
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK
!
END SUBROUTINE OPEN_AUX_IO_SURF
!
END INTERFACE
END MODULE MODI_OPEN_AUX_IO_SURF
!
!     #######################################################
      SUBROUTINE OPEN_AUX_IO_SURF(HFILE,HFILETYPE,HMASK)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *OPEN_AUX_IO_SURF* - chooses the routine to OPENialize IO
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
!!      Modified    04/2004 by P. LeMoigne: add HACTION if ASCII mode selected
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=28), INTENT(IN)  :: HFILE     ! file name
CHARACTER(LEN=6),  INTENT(IN)  :: HFILETYPE ! main program
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('OPEN_AUX_IO_SURF',0,ZHOOK_HANDLE)
IF (HFILETYPE=='MESONH') THEN
  CALL MNHOPEN_AUX_IO_SURF(HFILE,HFILETYPE,HMASK)
END IF
!
IF (HFILETYPE=='OFFLIN' ) THEN
  CALL OPEN_AUX_IO_SURF_OL(HFILE,HFILETYPE,HMASK)
ENDIF
!
IF (HFILETYPE=='ASCII ' ) THEN
  CALL OPEN_AUX_IO_SURF_ASC(HFILE,HFILETYPE,HMASK)
ENDIF
!
IF (HFILETYPE=='AROME ' ) THEN
  CALL AROOPEN_AUX_IO_SURF(HFILE,HFILETYPE,HMASK)
ENDIF
!
IF (HFILETYPE=='FA    ' ) THEN
  CALL OPEN_AUX_IO_SURF_FA(HFILE,HFILETYPE,HMASK)
ENDIF
!
IF (HFILETYPE=='LFI   ' ) THEN
  CALL OPEN_AUX_IO_SURF_LFI(HFILE,HFILETYPE,HMASK)
ENDIF
!
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('OPEN_AUX_IO_SURF',1,ZHOOK_HANDLE)
END SUBROUTINE OPEN_AUX_IO_SURF
