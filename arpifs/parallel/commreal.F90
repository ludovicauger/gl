SUBROUTINE COMMREAL(KREAL,KDIM,KIOMASTER,KTAG)

!**** *COMMREAL* Send KREAL array from KIOMASTER to all other PE's


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *COMMREAL(KREAL,KDIM,KIOMASTER,KTAG)

!        Explicit arguments : KREAL       - data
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
USE YOMMPI   , ONLY : MREALT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM
INTEGER_M :: KIOMASTER
INTEGER_M :: KTAG



REAL_B :: KREAL(KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IMSGLEN, ISEND, ISENDR, ITAG, ITAGR, JROC


ITAG=KTAG

IF (MYPROC == KIOMASTER) THEN

  DO JROC=1,NPROC-1
    ISEND=MYSENDG(JROC)
    CALL MPE_SEND(KREAL,KDIM,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,IERR)
    IF (IERR < 0) CALL ABOR1(' COMMREAL : ERROR IN MPE_SEND')
  ENDDO
ELSE
  CALL MPE_RECV(KREAL,KDIM,MREALT,NPRCIDS(KIOMASTER),ITAG,0,&
   &0,0,IMSGLEN,ISENDR,ITAGR,IERR)
  IF (IERR < 0) CALL ABOR1(' COMMREAL : ERROR IN MPE_RECV')
  IF (IMSGLEN /= KDIM) CALL ABOR1('COMMREAL : '//&
   &' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE COMMREAL
