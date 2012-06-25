!     #########################
      MODULE MODI_INIT_IO_SURF_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################
INTERFACE
      SUBROUTINE INIT_IO_SURF_n(HPROGRAM,HMASK,HSCHEME,HACTION)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK    ! type of mask
CHARACTER(LEN=6),  INTENT(IN)  :: HSCHEME  ! scheme used
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION  ! action performed ('READ ','WRITE')
!
END SUBROUTINE INIT_IO_SURF_n
!
END INTERFACE
END MODULE MODI_INIT_IO_SURF_n
!
!     #######################################################
      SUBROUTINE INIT_IO_SURF_n(HPROGRAM,HMASK,HSCHEME,HACTION)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!
!!****  *INIT_IO_SURF_n* - chooses the routine to initialize IO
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
!!      Modified    01/2009 by B. Decjharme: add HPROGRAM if FA mode selected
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
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
CHARACTER(LEN=6),  INTENT(IN)  :: HMASK
CHARACTER(LEN=6),  INTENT(IN)  :: HSCHEME  ! scheme used
CHARACTER(LEN=5),  INTENT(IN)  :: HACTION  ! action performed ('READ ','WRITE')
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INIT_IO_SURF_N',0,ZHOOK_HANDLE)
IF (HPROGRAM=='MESONH') THEN
  CALL MNHINIT_IO_SURF_n(HPROGRAM,HMASK,HACTION)
END IF
!
IF (HPROGRAM=='OFFLIN' ) THEN
  CALL INIT_IO_SURF_OL_n(HPROGRAM,HMASK,HSCHEME,HACTION)
ENDIF
!
IF (HPROGRAM=='ASCII ' ) THEN
  CALL INIT_IO_SURF_ASC_n(HMASK,HACTION)
ENDIF
!
IF (HPROGRAM=='TEXTE ' ) THEN
  CALL INIT_IO_SURF_TXT_n(HMASK,HACTION)
ENDIF
!
IF (HPROGRAM=='BINARY' ) THEN
  CALL INIT_IO_SURF_BIN_n(HMASK,HACTION)
ENDIF
!
IF (HPROGRAM=='AROME ' ) THEN
  CALL AROINIT_IO_SURF_n(HPROGRAM,HMASK,HACTION)
ENDIF
!
IF (HPROGRAM=='FA    ' ) THEN
!  CALL INIT_IO_SURF_FA_n(HPROGRAM,HMASK,HACTION)
  CALL INIT_IO_SURF_FA_n(HMASK,HACTION)
ENDIF
!
IF (HPROGRAM=='LFI   ' ) THEN
  CALL INIT_IO_SURF_LFI_n(HMASK,HACTION)
ENDIF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INIT_IO_SURF_N',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_IO_SURF_n
