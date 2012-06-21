SUBROUTINE SIGCHECK(LDSIGSTOP,LDSIGREST)

!**** *SIGCHECK* - Signal check


!     Purpose.
!     --------
!        Check for external signals requesting creation of restart files

!**   Interface.
!     ----------
!        *CALL* *SIGCHECK(LDSIGSTOP,LDSIGREST)*

!        Explicit arguments : (output)
!        --------------------  
!                LDSIGSTOP: set .TRUE. if stop signal received
!                LDSIGREST: set .TRUE. if restart file signal received

!        Implicit arguments :  LMESSP,MYPROC
!        --------------------

!     Method.
!     -------      Signals are unblocked.
!                  Master process checks flags.
!                  They may be set by signal processor (see IFSSIG)
!                  Values of flags are sent to all other processes

!     Externals.   IFSSIGB, MPE_SEND, MPE_RECV, MPE_BARRIER
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        David Dent  *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-07-29

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMMPI   , ONLY : MINTET
USE YOMCT0   , ONLY : NPROC    ,LMESSP
USE YOMTAG   , ONLY : MTAGSIG
USE YOMRES   , ONLY : NFLSTOP  ,NFLREST
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!     DUMMY LOGICAL SCALARS
LOGICAL LDSIGREST
LOGICAL LDSIGSTOP



!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ILREC, IPROC, IRECD, ITAG, JROC




!     ------------------------------------------------------------------

!         unblock signals

CALL IFSSIGB

!         check for arrival of signals

LDSIGSTOP=.FALSE.

IF(MYPROC == 1) THEN
!        master process checks flags
  IF(NFLREST == 1) THEN
    LDSIGREST=.TRUE.
    WRITE(NULOUT,'(A)')' SIGNAL RECEIVED: WRITE RESTART FILES'
  ENDIF
  IF(NFLSTOP == 1) THEN
    LDSIGSTOP=.TRUE.
    WRITE(NULOUT,'(A)')' SIGNAL RECEIVED: STOP'
  ENDIF
  DO JROC=2,NPROC
    ITAG=MTAGSIG+JROC
!          N.B.  storage order dependence..sending NFLSTOP and NFLREST
    CALL MPE_SEND(NFLSTOP,2,MINTET,NPRCIDS(JROC),ITAG,0,0,0,IERR)
  ENDDO
ELSE
  ITAG=MTAGSIG+MYPROC
  IPROC=1
  CALL MPE_RECV(NFLSTOP,2,MINTET,IPROC,ITAG,0,0,0,ILREC,IRECD,ITAG,IERR)
  IF(NFLREST == 1) THEN
    LDSIGREST=.TRUE.
  ENDIF
  IF(NFLSTOP == 1) THEN
    LDSIGSTOP=.TRUE.
  ENDIF
ENDIF
!       reset flag in case execution continues
NFLREST=0
IF(LMESSP) CALL MPE_BARRIER(IERR)

RETURN
END SUBROUTINE SIGCHECK
