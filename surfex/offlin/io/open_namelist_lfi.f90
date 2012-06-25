!     #############################
      MODULE MODI_OPEN_NAMELIST_LFI
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE OPEN_NAMELIST_LFI(HPROGRAM,KLUNAM,HFILE)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(OUT) :: KLUNAM   ! logical unit of namelist
CHARACTER(LEN=28), INTENT(IN)  :: HFILE ! FAII file to open
!
END SUBROUTINE OPEN_NAMELIST_LFI
!
END INTERFACE
END MODULE MODI_OPEN_NAMELIST_LFI
!
!     #######################################################
      SUBROUTINE OPEN_NAMELIST_LFI(HPROGRAM,KLUNAM,HFILE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *OPEN_NAMELIST_LFI* - opens namelists files for surface (OFFLINE universe)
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
USE MODI_GET_LUOUT
!
USE MODI_OPEN_FILE_LFI
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER,           INTENT(OUT) :: KLUNAM   ! logical unit of namelist
CHARACTER(LEN=28), INTENT(IN)  :: HFILE ! FAII file to open
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
CHARACTER(LEN=28) :: YNAM
!
INTEGER           :: IRESP
!-------------------------------------------------------------------------------
!
!* reading of namelist
!  -------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('OPEN_NAMELIST_LFI',0,ZHOOK_HANDLE)
IF (LEN_TRIM(HFILE)>0) THEN
  YNAM = HFILE
ELSE
  YNAM='OPTIONS.nam'
END IF
!
CALL OPEN_FILE_LFI(KLUNAM,YNAM,"FORMATTED  ","READ     ","      ","REWIND",IRESP)
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('OPEN_NAMELIST_LFI',1,ZHOOK_HANDLE)
END SUBROUTINE OPEN_NAMELIST_LFI
