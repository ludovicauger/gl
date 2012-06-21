SUBROUTINE COMMINT(KINT,KDIM,KIOMASTER,KTAG)

!**** *COMMINT* Send KINT array from KIOMASTER to all other PE's


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *COMMINT(KINT,KDIM,KTAG)

!        Explicit arguments : KINT       - data
!        -------------------- KDIM       - dimension
!                             KIOMASTER  - the PE that sends the data
!                             KTAG       - communication tag

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  - Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original: 97-10-10 
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSENDG
USE YOMMPI   , ONLY : MINTET


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM
INTEGER_M :: KIOMASTER
INTEGER_M :: KTAG



INTEGER_M :: KINT(KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IMSGLEN, ISEND, ISENDR, ITAG, ITAGR, JROC


ITAG=KTAG

IF (MYPROC == KIOMASTER) THEN

  DO JROC=1,NPROC-1
    ISEND=MYSENDG(JROC)
    CALL MPE_SEND(KINT,KDIM,MINTET,NPRCIDS(ISEND),ITAG,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' COMMINT : ERROR IN MPE_SEND')
  ENDDO
ELSE
  CALL MPE_RECV(KINT,KDIM,MINTET,NPRCIDS(KIOMASTER),ITAG,0,&
   &0,0,IMSGLEN,ISENDR,ITAGR,IERR)
  IF (IERR < 0) CALL ABOR1(' COMMINT : ERROR IN MPE_RECV')
  IF (IMSGLEN /= KDIM) CALL ABOR1('COMMINT : '//&
   &' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE COMMINT
