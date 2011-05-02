!     #########################
      MODULE MODI_OPEN_NAMELIST
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################
INTERFACE
      SUBROUTINE OPEN_NAMELIST(HPROGRAM,HSCHEME,KLUNAM,HFILE)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
CHARACTER(LEN=6),  INTENT(IN)  :: HSCHEME  ! scheme treated
INTEGER,           INTENT(OUT) :: KLUNAM   ! logical unit of namelist
CHARACTER(LEN=28), INTENT(IN), OPTIONAL :: HFILE ! ASCII file to open
!
END SUBROUTINE OPEN_NAMELIST
!
END INTERFACE
END MODULE MODI_OPEN_NAMELIST
!
!     #######################################################
      SUBROUTINE OPEN_NAMELIST(HPROGRAM,HSCHEME,KLUNAM,HFILE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *OPEN_NAMELIST* - routine to open a namelist file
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
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
CHARACTER(LEN=6),  INTENT(IN)  :: HSCHEME  ! scheme treated
INTEGER,           INTENT(OUT) :: KLUNAM   ! logical unit of namelist
CHARACTER(LEN=28), INTENT(IN), OPTIONAL :: HFILE ! ASCII file to open

!
!*       0.2   Declarations of local variables
!              -------------------------------
!
CHARACTER(LEN=28) :: YFILE
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('OPEN_NAMELIST',0,ZHOOK_HANDLE)
IF (PRESENT(HFILE)) THEN
  YFILE = HFILE
ELSE
  YFILE = '                           '
END IF

IF (HPROGRAM=='MESONH') THEN
  CALL MNHOPEN_NAMELIST(HPROGRAM,KLUNAM,YFILE)
ELSE IF (HPROGRAM=='OFFLIN') THEN
  CALL OPEN_NAMELIST_OL(HPROGRAM,KLUNAM,YFILE)
ELSE IF (HPROGRAM=='ASCII ') THEN
  CALL OPEN_NAMELIST_ASC(HPROGRAM,KLUNAM,YFILE)
ELSE IF (HPROGRAM=='AROME ') THEN
  CALL AROOPEN_NAMELIST(HPROGRAM,KLUNAM,YFILE)
ELSE IF (HPROGRAM=='FA    ') THEN
  CALL OPEN_NAMELIST_FA(HPROGRAM,KLUNAM,YFILE)
ELSE IF (HPROGRAM=='LFI   ') THEN
  CALL OPEN_NAMELIST_LFI(HPROGRAM,KLUNAM,YFILE)
END IF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('OPEN_NAMELIST',1,ZHOOK_HANDLE)
END SUBROUTINE OPEN_NAMELIST
