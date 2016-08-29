SUBROUTINE SIPC_ATTACH(CDPOOLNAM,KPOOLHANDLE)

!**** *SIPC_Attach*  

!     Purpose:
!     -------
!     Attach model to pool 'cdpoolnam' having handle 'kpoolhandle' 

!**   Interface:
!     ---------
!       *CALL*  *SIPC_Attach(...)* 

!     Input:
!     -----
!                cdpoolnam   : Pool name

!     Output:
!     ------
!                kpoolhandle : Pool handle

!     Workspace:
!     ---------
!     None

!     Externals:
!     ---------
!     SVIPC_open

!     Author:
!     -------
!      S. Valcke      97/08/25

!     Modifications:
!     --------------
! --------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT

! --------------------------------------------------------------------

IMPLICIT NONE

CHARACTER (LEN = 9),INTENT(IN)   :: CDPOOLNAM
INTEGER(KIND=JPIM) ,INTENT(OUT)  :: KPOOLHANDLE

! --------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IMRC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!* ---------------------------- Poema verses ----------------------------

! %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

!*    1. Initializations
!        ---------------

IF (LHOOK) CALL DR_HOOK('SIPC_ATTACH',0,ZHOOK_HANDLE)
WRITE (NULOUT,*) ' '
WRITE (NULOUT,*) &
 & '           ROUTINE SIPC_Attach '  
WRITE (NULOUT,*) &
 & '           *******************     *******'  
WRITE (NULOUT,*) ' '

!* Zeroes error codes

IMRC = 0

!*    2. Attach to pool 
!        --------------

CALL SVIPC_OPEN(KPOOLHANDLE, CDPOOLNAM, 0, IMRC)

!* Find error if any

IF (IMRC < 0) THEN
  WRITE(NULOUT,*) 'Problem in opening the pool', cdpoolnam
  CALL ABOR1('STOP in SIPC_Attach')
ELSE
  WRITE(NULOUT,*) 'Pool for field exchange is open:', cdpoolnam, kpoolhandle
ENDIF

!*    3. End of routine
!        --------------

WRITE (NULOUT,*) ' '
WRITE (NULOUT,*) &
 & '          --------- End of routine SIPC_Attach ---------'  
CALL FLUSH(NULOUT)
IF (LHOOK) CALL DR_HOOK('SIPC_ATTACH',1,ZHOOK_HANDLE)
END SUBROUTINE SIPC_ATTACH
