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
!        MPL_SEND, MPL_RECV  - Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original: 97-10-10 
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSENDG
USE YOMMPI   , ONLY : MREALT
USE MPL_MODULE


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
    CALL MPL_SEND(KREAL(1:KDIM),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
             &   CDSTRING='COMMREAL:')
  ENDDO
ELSE
  CALL MPL_RECV(KREAL(1:KDIM),KSOURCE=NPRCIDS(KIOMASTER),KTAG=ITAG, &
   & KOUNT=IMSGLEN,CDSTRING='COMMREAL:')
  IF (IMSGLEN /= KDIM) CALL ABOR1('COMMREAL : '//&
   &' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE COMMREAL
