!     #########################
      MODULE MODI_OPEN_FILE_ASC
!     #########################
INTERFACE
      SUBROUTINE OPEN_FILE_ASC(KUNIT,HFILE,HFORM,HACTION,HACCESS,KRECL)
!
INTEGER,           INTENT(OUT):: KUNIT    ! logical unit
CHARACTER(LEN=28), INTENT(IN) :: HFILE    ! file to open
CHARACTER(LEN=11), INTENT(IN) :: HFORM    ! type of file
CHARACTER(LEN=9),  INTENT(IN) :: HACTION  ! action
CHARACTER(LEN=6),  INTENT(IN) :: HACCESS  ! access type
INTEGER,           INTENT(IN) :: KRECL    ! record length
!
END SUBROUTINE OPEN_FILE_ASC
!
      SUBROUTINE OPEN_FILE_ASC2(KUNIT,HFILE,HFORM,HACTION,HACCESS,KRECL)
!
INTEGER,           INTENT(OUT):: KUNIT    ! logical unit
CHARACTER(LEN=28), INTENT(IN) :: HFILE    ! file to open
CHARACTER(LEN=11), INTENT(IN) :: HFORM    ! type of file
CHARACTER(LEN=9),  INTENT(IN) :: HACTION  ! action
CHARACTER(LEN=6),  INTENT(IN) :: HACCESS  ! access type
INTEGER,           INTENT(IN) :: KRECL    ! record length
!
END SUBROUTINE OPEN_FILE_ASC2
!
END INTERFACE
END MODULE MODI_OPEN_FILE_ASC
!
!     #######################################################
      SUBROUTINE OPEN_FILE_ASC(KUNIT,HFILE,HFORM,HACTION,HACCESS,KRECL)
!     #######################################################
!
!!****  *OPEN_FILE_ASC* - routine to open a file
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
INTEGER,           INTENT(IN) :: KRECL    ! record length
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: ILUOUT
!-------------------------------------------------------------------------------
!
KUNIT = 21
!
IF (HFORM=='FORMATTED') THEN
  OPEN(UNIT=KUNIT,FILE=HFILE,ACTION=HACTION,   &
       FORM=HFORM, ERR=100                     )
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
RETURN
100 CALL ABOR1_SFX('OPEN_FILE_ASC: ERROR WHEN OPENING FILE '//HFILE)
!-------------------------------------------------------------------------------
!
END SUBROUTINE OPEN_FILE_ASC
!
!
!     #######################################################
      SUBROUTINE OPEN_FILE_ASC2(KUNIT,HFILE,HFORM,HACTION,HACCESS,KRECL)
!     #######################################################
!
!!****  *OPEN_FILE_ASC* - routine to open a file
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
INTEGER,           INTENT(IN) :: KRECL    ! record length
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: ILUOUT
!-------------------------------------------------------------------------------
!
KUNIT = 22
!
IF (HFORM=='FORMATTED') THEN
  OPEN(UNIT=KUNIT,FILE=HFILE,ACTION=HACTION,   &
       FORM=HFORM, ERR=100                     )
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
RETURN
100 CALL ABOR1_SFX('OPEN_FILE_ASC2: ERROR WHEN OPENING FILE '//HFILE)
!-------------------------------------------------------------------------------
!
END SUBROUTINE OPEN_FILE_ASC2
