!     #######################################################
      SUBROUTINE ATM2SX_FIELD(PFIELD,HNAME)
!     #######################################################
!
!!****  *ATM2SX_FIELD* - routine to send a a field from an atmospheric model to SURFEX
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
!!      Original    03/2005 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
USE MODI_GET_LUOUT
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=*),             INTENT(IN)   :: HNAME        ! name of field
REAL, DIMENSION(:),           INTENT(IN)   :: PFIELD ! array containing the data field
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER                                    :: ILUOUT   ! Logical unit of output listing
INTEGER                                    :: IRET     ! Error code response
!-------------------------------------------------------------------------------
!
CALL GET_LUOUT('AROME ',ILUOUT)
!
CALL PUT_BUFX1(HNAME,SIZE(PFIELD),PFIELD,IRET)
!
IF (IRET /=0) THEN
  WRITE(ILUOUT,*) ' '
  WRITE(ILUOUT,*) 'ERROR'
  WRITE(ILUOUT,*) '-------'
  WRITE(ILUOUT,*) ' '
  WRITE(ILUOUT,*) 'error when burrering article', HNAME,' IRET=',IRET
  WRITE(ILUOUT,*) ' '
  CALL ABOR1_SFX('error when burrering article')
ENDIF
!
END SUBROUTINE ATM2SX_FIELD
