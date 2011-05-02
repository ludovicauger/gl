!     #########################
      MODULE MODI_CLOSE_AUX_IO_SURF
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################
INTERFACE
      SUBROUTINE CLOSE_AUX_IO_SURF(HFILE,HFILETYPE)
!
CHARACTER(LEN=28), INTENT(IN)  :: HFILE     ! file name
CHARACTER(LEN=6),  INTENT(IN)  :: HFILETYPE ! main program
!
END SUBROUTINE CLOSE_AUX_IO_SURF
!
END INTERFACE
END MODULE MODI_CLOSE_AUX_IO_SURF
!
!     #######################################################
      SUBROUTINE CLOSE_AUX_IO_SURF(HFILE,HFILETYPE)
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
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CLOSE_AUX_IO_SURF',0,ZHOOK_HANDLE)
IF (HFILETYPE=='MESONH') THEN
  CALL MNHCLOSE_AUX_IO_SURF(HFILE,HFILETYPE)
END IF
!
IF (HFILETYPE=='OFFLIN' ) THEN
  CALL CLOSE_AUX_IO_SURF_OL(HFILE,HFILETYPE)
ENDIF
!
IF (HFILETYPE=='ASCII ' ) THEN
  CALL CLOSE_AUX_IO_SURF_ASC(HFILE,HFILETYPE)
ENDIF
!
IF (HFILETYPE=='AROME ' ) THEN
  CALL AROCLOSE_AUX_IO_SURF(HFILE,HFILETYPE)
ENDIF
!
IF (HFILETYPE=='LFI   ' ) THEN
  CALL CLOSE_AUX_IO_SURF_LFI(HFILE,HFILETYPE)
ENDIF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('CLOSE_AUX_IO_SURF',1,ZHOOK_HANDLE)
END SUBROUTINE CLOSE_AUX_IO_SURF
