!     #######################################################
      SUBROUTINE IO_BUFF_n(HREC,HACTION,OKNOWN)
!     #######################################################
!
!!****  *IO_BUFF_n* - function to check if the field has already been read/written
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
!!      Original    08/2007 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_IO_BUFF_n, ONLY : CREC, NREC
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=16),  INTENT(IN) :: HREC     ! field to read or write
CHARACTER(LEN=1),   INTENT(IN) :: HACTION  ! 'R' : file being read
                                           ! 'W' : file being written
!
LOGICAL,            INTENT(OUT):: OKNOWN   ! T : field has already been read/written
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: JLOOP
!-------------------------------------------------------------------------------
!
IF (HACTION=='R' .OR. HACTION=='W') THEN
  OKNOWN=.FALSE.
  DO JLOOP=1,NREC
    OKNOWN=(HREC==CREC(JLOOP))
    IF (OKNOWN) RETURN
  END DO
  NREC=NREC+1
  CREC(NREC)=HREC
END IF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE IO_BUFF_n
