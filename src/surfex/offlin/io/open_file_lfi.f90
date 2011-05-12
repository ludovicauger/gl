!     #########################
      MODULE MODI_OPEN_FILE_LFI
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################
INTERFACE
      SUBROUTINE OPEN_FILE_LFI(KUNIT,HFILE,HFORM,HACTION,HACCESS,HPOSITION,KRECL)
!
INTEGER,           INTENT(OUT):: KUNIT    ! logical unit
CHARACTER(LEN=28), INTENT(IN) :: HFILE    ! file to open
CHARACTER(LEN=11), INTENT(IN) :: HFORM    ! type of file
CHARACTER(LEN=9),  INTENT(IN) :: HACTION  ! action
CHARACTER(LEN=6),  INTENT(IN) :: HACCESS  ! access type
CHARACTER(LEN=6),  INTENT(IN) :: HPOSITION! position type
INTEGER,           INTENT(IN) :: KRECL    ! record length
!
END SUBROUTINE OPEN_FILE_LFI
!
END INTERFACE
END MODULE MODI_OPEN_FILE_LFI
!
!     #######################################################
      SUBROUTINE OPEN_FILE_LFI(KUNIT,HFILE,HFORM,HACTION,HACCESS,HPOSITION,KRECL)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *OPEN_FILE_LFI* - routine to open a file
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
USE MODD_IO_SURF_LFI, ONLY : CLUOUT_LFI
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER,           INTENT(OUT):: KUNIT    ! logical unit
CHARACTER(LEN=28), INTENT(IN) :: HFILE    ! file to open
CHARACTER(LEN=11), INTENT(IN) :: HFORM    ! type of file
CHARACTER(LEN=9),  INTENT(IN) :: HACTION  ! action
CHARACTER(LEN=6),  INTENT(IN) :: HACCESS  ! access type
CHARACTER(LEN=6),  INTENT(IN) :: HPOSITION! position type
INTEGER,           INTENT(IN) :: KRECL    ! record length
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: ILUOUT
INTEGER :: IRESP
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('OPEN_FILE_LFI',0,ZHOOK_HANDLE)
CALL FMATTR(HFILE,CLUOUT_LFI,KUNIT,IRESP)
!
IF (HFORM=='FORMATTED') THEN
  OPEN(UNIT=KUNIT,FILE=HFILE,ACTION=HACTION,   &
       FORM=HFORM, POSITION=HPOSITION, ERR=100 )
ELSE 
  IF (HACCESS=='DIRECT') THEN
    OPEN(UNIT=KUNIT,FILE=HFILE,ACTION=HACTION,                       &
                 FORM=HFORM,ACCESS=HACCESS,RECL=KRECL, ERR=100       )
  ELSE
    OPEN(UNIT=KUNIT,FILE=HFILE,ACTION=HACTION, &
         FORM=HFORM, ERR=100           )
  END IF
END IF
!
IF (LHOOK) CALL DR_HOOK('OPEN_FILE_LFI',1,ZHOOK_HANDLE)
RETURN
100 CALL GET_LUOUT('LFI   ',ILUOUT)
WRITE(ILUOUT,*) 'Error when opening file ',HFILE
CALL ABOR1_SFX('OPEN_FILE_LFI: ERROR WHEN OPENING FILE '//HFILE)
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('OPEN_FILE_LFI',1,ZHOOK_HANDLE)
END SUBROUTINE OPEN_FILE_LFI
