!     #######################################################
      SUBROUTINE ATM2SX_FIELD(PFIELD,HNAME)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
!!      S.Malardel   *Meteo France*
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
REAL(KIND=JPRB), DIMENSION(:),           INTENT(IN)   :: PFIELD ! array containing the data field
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER                                    :: ILUOUT   ! Logical unit of output listing
INTEGER                                    :: IRET     ! Error code response
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('ATM2SX_FIELD',0,ZHOOK_HANDLE)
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
  CALL ABOR1('error when burrering article')
ENDIF
!
IF (LHOOK) CALL DR_HOOK('ATM2SX_FIELD',1,ZHOOK_HANDLE)
END SUBROUTINE ATM2SX_FIELD
