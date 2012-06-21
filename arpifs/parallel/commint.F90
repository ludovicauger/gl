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
USE YOMMPI   , ONLY : MINTET
USE MPL_MODULE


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
    CALL MPL_SEND(KINT(1:KDIM),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
             &   CDSTRING='COMMINT:')
  ENDDO
ELSE
  CALL MPL_RECV(KINT(1:KDIM),KSOURCE=NPRCIDS(KIOMASTER),KTAG=ITAG, &
   & KOUNT=IMSGLEN,CDSTRING='COMMINT:')
  IF (IMSGLEN /= KDIM) CALL ABOR1('COMMINT : '//&
   &' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
ENDIF

RETURN
END SUBROUTINE COMMINT
