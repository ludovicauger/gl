SUBROUTINE precv (cdpname, kiter)
!****
!               *****************************
!               * OASIS ROUTINE  -  LEVEL C *
!               * -------------     ------- *
!               *****************************

!**** *precv*  - Receive message thru pipes

!     Purpose:
!     -------
!     Receive message on pipe cdpname at iteration kiter

!**   Interface:
!     ---------
!       *CALL*  *precv (cdpname, kiter)*

!     Input:
!     -----
!                cdpname : pipe alias filename (char string)
!                kiter   : coupler iteration number (integer)          

!     Output:
!     ------
!                None

!     Workspace:
!     ---------
!     None

!     Externals:
!     ---------

!     Reference:
!     ---------
!     See OASIS manual (1995)

!     History:
!     -------
!       Version   Programmer     Date      Description
!       -------   ----------     ----      -----------  
!       2.0       L. Terray      95/09/01  created

! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

!* ---------------------------- Argument declarations -------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

CHARACTER(LEN=8)  ,INTENT(IN)    :: CDPNAME 
INTEGER(KIND=JPIM)               :: KITER ! Argument NOT used
INTEGER(KIND=JPIM) :: iter
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

!*    1. Receive message
!        ---------------

IF (LHOOK) CALL DR_HOOK('PRECV',0,ZHOOK_HANDLE)
READ (cdpname,*) iter

!*    4. End of routine
!        --------------
IF (LHOOK) CALL DR_HOOK('PRECV',1,ZHOOK_HANDLE)
END SUBROUTINE precv

