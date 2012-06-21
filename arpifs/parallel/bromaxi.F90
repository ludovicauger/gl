SUBROUTINE BROMAXI(KMAXI)

!**** *BROMAXI*  Communicate and calculate global max.
!               Broadcast the global max.


!     Purpose.
!     --------
!         Gather max integer values from all other PEs and
!         calculate the global maximum.
!         This is done in a reproducible manner. 


!**   Interface.
!     ----------
!        *CALL* *BROMAXI(KMAXI)

!        Explicit arguments : KMAXI    - MAX INTEGER VALUE
!        -------------------- 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  - communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Clive Temperton *ECMWF*   (after BROMAX)

!     Modifications.
!     --------------
!        Original: 00-02-10 
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGBRMX
USE YOMMPI   , ONLY : MINTET


IMPLICIT NONE


INTEGER_M,INTENT(INOUT) :: KMAXI        

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBFLEN, IERR, IMAX, IMSGLEN, ISENDR, ITAG1, ITAG2, ITAGR, JROC


IBFLEN=1

! Gather max wind contributions on PE1 from all other PE's

ITAG1=MTAGBRMX
IF (MYPROC == 1) THEN
  DO JROC=1,NPROC-1
    CALL MPE_RECV(IMAX,IBFLEN,MINTET,-1,ITAG1,0,0,0,IMSGLEN,&
     &ISENDR,ITAGR,IERR)
    IF (IMSGLEN /= IBFLEN) CALL ABOR1('BROMAXI : RECEIVED'//&
     &' MESSAGE LENGTH OF WRONG SIZE')

    KMAXI=MAX(KMAXI,IMAX)

  ENDDO
ELSE
  CALL MPE_SEND(KMAXI,1,MINTET,NPRCIDS(1),ITAG1,0,0,0,IERR)
  IF (IERR < 0) CALL ABOR1(' BROMAXI : ERROR IN MPE_SEND')
ENDIF

! The global max is now available on PE1. Now it will be
! broadcasted back to all other PE's.

ITAG2=MTAGBRMX+1
IF (MYPROC == 1) THEN
  DO JROC=2,NPROC
    CALL MPE_SEND(KMAXI,1,MINTET,NPRCIDS(JROC),ITAG2,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' BROMAXI : ERROR IN MPE_SEND')
  ENDDO
ELSE
  CALL MPE_RECV(KMAXI,IBFLEN,MINTET,NPRCIDS(1),ITAG2,0,0,0,&
   &IMSGLEN,ISENDR,ITAGR,IERR)
  IF (IERR < 0) CALL ABOR1(' BROMAXI : ERROR IN MPE_RECV')
  IF (IMSGLEN /= IBFLEN) CALL ABOR1('BROMAXI : RECEIVED'//&
   &' MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE BROMAXI
