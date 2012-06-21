SUBROUTINE COMMNSEC1(KSEC1,KDIM)

!**** *COMMNSEC1* Send NSEC1 from PE1 to all other PE's


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *COMMNSEC1(KSEC1,KDIM) 

!        Explicit arguments : KSEC1  - data
!        -------------------- KDIM   - dimension

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-08-08 
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSENDG
USE YOMTAG   , ONLY : MTAGLCZ
USE YOMMPI   , ONLY : MINTET


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM



INTEGER_M :: KSEC1(KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IMSGLEN, IOMASTER, ISEND, ISENDR, ITAG1, ITAGR, JROC


IOMASTER=1
ITAG1=MTAGLCZ

IF (MYPROC == IOMASTER) THEN

  DO JROC=1,NPROC-1
    ISEND=MYSENDG(JROC)
    CALL MPE_SEND(KSEC1,KDIM,MINTET,NPRCIDS(ISEND),ITAG1,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' COMMNSEC1 : ERROR IN MPE_SEND')
  ENDDO
ELSE
  CALL MPE_RECV(KSEC1,KDIM,MINTET,NPRCIDS(IOMASTER),ITAG1,0,&
   &0,0,IMSGLEN,ISENDR,ITAGR,IERR)
  IF (IERR < 0) CALL ABOR1(' COMMNSEC1 : ERROR IN MPE_RECV')
  IF (IMSGLEN /= KDIM) CALL ABOR1('COMMNSEC1 : '//&
   &' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE COMMNSEC1
